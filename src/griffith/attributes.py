"""Attribute parsing and serialization helpers.

Conventions shared by every code path (Python and Polars):

* **GTF** values are written double-quoted. A literal ``"`` inside a value is
  escaped as ``\\"`` on write and unescaped on read.
* **GFF3** values are kept exactly as they appear in column 9, i.e. still
  percent-encoded. No decoding is applied on read. On write, only the
  characters that would break the column (``;``, ``=``, ``&``, tab, CR, LF) are
  percent-encoded. That step is idempotent, so values read from a file are
  written back unchanged. Commas are left untouched because GFF3 uses them to
  separate multiple values (e.g. ``Parent=tx1,tx2``).
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from typing import Any

import polars as pl

from griffith.types import GFF_COLUMNS, Dialect

#: Characters percent-encoded in GFF3 values (``%`` itself is not re-encoded so
#: that already-encoded values stay stable).
GFF3_ESCAPES: tuple[tuple[str, str], ...] = (
    (";", "%3B"),
    ("=", "%3D"),
    ("&", "%26"),
    ("\t", "%09"),
    ("\n", "%0A"),
    ("\r", "%0D"),
)

# A value is either a double-quoted string (with backslash escapes) or a bare
# token running up to the next ``;``.
_VALUE_PATTERN = r'"(?:[^"\\]|\\.)*"|[^;]*'


def _key_pattern(key: str) -> str:
    """Regex matching ``key`` as a whole attribute name (GTF or GFF3 syntax)."""
    return rf"(?:^|;)\s*{re.escape(key)}(?:\s*=|\s+)\s*"


def normalise_attribute_value(value: Any) -> str | None:
    """Convert an attribute value to a clean string or None."""
    if value is None:
        return None

    value_str = str(value).strip()

    if value_str in {"", "."}:
        return None

    return value_str


def escape_gtf_value(value: str) -> str:
    """Escape a value for use inside a double-quoted GTF attribute."""
    return value.replace('"', '\\"')


def escape_gff3_value(value: str) -> str:
    """Percent-encode the characters that are reserved in GFF3 column 9."""
    for char, encoded in GFF3_ESCAPES:
        value = value.replace(char, encoded)
    return value


def escape_attribute_value(value: str, dialect: Dialect) -> str:
    """Escape a value for ``dialect``; see the module docstring."""
    if dialect == "gtf":
        return escape_gtf_value(value)
    return escape_gff3_value(value)


def format_attributes_py(
    attributes: Mapping[str, Any],
    dialect: Dialect,
) -> str:
    """
    Format a Python mapping as a GTF or GFF3 attribute string.

    This function is used for newly added rows. Bulk export is performed with
    Polars expressions via build_attributes_expr() / merge_attributes_expr(),
    which apply the same escaping rules.
    """
    clean_items: list[tuple[str, str]] = []

    for key, value in attributes.items():
        clean_value = normalise_attribute_value(value)
        if clean_value is not None:
            clean_items.append((key, clean_value))

    if not clean_items:
        return "."

    if dialect == "gtf":
        return " ".join(
            f'{key} "{escape_gtf_value(value)}";' for key, value in clean_items
        )

    return ";".join(f"{key}={escape_gff3_value(value)}" for key, value in clean_items)


def attribute_extract_expr(key: str, source: str = "attributes") -> pl.Expr:
    """
    Extract the first value of one attribute key from GTF- or GFF3-style text.

    Supported examples
    ------------------
    gene_id "ENSG000001";
    exon_number 1;
    ID=gene:ABC;
    Parent=transcript:XYZ;

    Repeated keys (e.g. GTF ``tag "basic"; tag "CCDS";``) yield the first
    value. The remaining occurrences are kept in column 9 on export.
    """
    raw = (
        pl.col(source)
        .cast(pl.Utf8)
        .str.extract(_key_pattern(key) + f"({_VALUE_PATTERN})", group_index=1)
        .str.strip_chars()
    )
    quoted = (
        raw.str.starts_with('"') & raw.str.ends_with('"') & (raw.str.len_chars() >= 2)
    )
    value = (
        pl.when(quoted)
        .then(
            raw.str.slice(1, raw.str.len_chars() - 2).str.replace_all(
                r"\"", '"', literal=True
            )
        )
        .otherwise(raw)
    )
    return pl.when(value != "").then(value).otherwise(None).alias(key)


def _escape_expr(value: pl.Expr, dialect: Dialect) -> pl.Expr:
    if dialect == "gtf":
        return value.str.replace_all('"', '\\"', literal=True)
    for char, encoded in GFF3_ESCAPES:
        value = value.str.replace_all(char, encoded, literal=True)
    return value


def _attribute_piece_expr(column: str, dialect: Dialect) -> pl.Expr:
    value = pl.col(column).cast(pl.Utf8).str.strip_chars()
    valid = value.is_not_null() & (value != "") & (value != ".")
    escaped = _escape_expr(value, dialect)

    if dialect == "gtf":
        piece = pl.format(f'{column} "{{}}";', escaped)
    else:
        piece = pl.format(f"{column}={{}}", escaped)

    return pl.when(valid).then(piece).otherwise(None)


def _export_columns(attribute_columns: Sequence[str]) -> list[str]:
    reserved = set(GFF_COLUMNS)
    return [
        column for column in dict.fromkeys(attribute_columns) if column not in reserved
    ]


def _join_pieces(pieces: Sequence[pl.Expr], dialect: Dialect) -> pl.Expr:
    separator = " " if dialect == "gtf" else ";"
    combined = pl.concat_str(pieces, separator=separator, ignore_nulls=True)
    return (
        pl.when(combined.is_null() | (combined == ""))
        .then(pl.lit("."))
        .otherwise(combined)
    )


def build_attributes_expr(
    attribute_columns: Sequence[str],
    dialect: Dialect,
) -> pl.Expr:
    """
    Build column 9 *only* from flattened attribute columns.

    Any key that is not a flattened column is dropped. Use
    merge_attributes_expr() to keep the rest of the original column 9.
    """
    export_columns = _export_columns(attribute_columns)

    if not export_columns:
        return pl.col("attributes").fill_null(".").alias("attributes")

    pieces = [_attribute_piece_expr(column, dialect) for column in export_columns]
    return _join_pieces(pieces, dialect).alias("attributes")


def residual_attributes_expr(
    attribute_columns: Sequence[str],
    source: str = "attributes",
) -> pl.Expr:
    """
    Column 9 with the first occurrence of each flattened key removed.

    Only the first occurrence is removed because only the first one is
    flattened by attribute_extract_expr(). Later repeats of the same key stay.
    """
    residual = pl.col(source).cast(pl.Utf8).fill_null("")
    for column in _export_columns(attribute_columns):
        residual = residual.str.replace(
            r"(^|;)\s*" + re.escape(column) + rf"(?:\s*=|\s+)\s*(?:{_VALUE_PATTERN})",
            "${1}",
        )
    return (
        residual.str.replace_all(r";(?:\s*;)+", ";")
        .str.replace(r"^[\s;]+", "")
        .str.strip_chars()
    )


def merge_attributes_expr(
    attribute_columns: Sequence[str],
    dialect: Dialect,
) -> pl.Expr:
    """
    Rebuild column 9 from flattened columns, keeping every other key.

    The result is the flattened keys (in ``attribute_columns`` order) followed
    by whatever remains of the original column 9. Nothing is lost, but key
    order and quoting of the flattened keys are normalised.
    """
    export_columns = _export_columns(attribute_columns)

    if not export_columns:
        return pl.col("attributes").fill_null(".").alias("attributes")

    residual = residual_attributes_expr(export_columns)
    if dialect == "gff3":
        residual = residual.str.replace(r";$", "")
    residual_piece = pl.when(residual != "").then(residual).otherwise(None)

    pieces = [_attribute_piece_expr(column, dialect) for column in export_columns]
    return _join_pieces([*pieces, residual_piece], dialect).alias("attributes")


def attributes_changed_expr(attribute_columns: Sequence[str]) -> pl.Expr:
    """
    True for rows whose flattened columns no longer match column 9.

    Unchanged rows can then be written verbatim.
    """
    export_columns = _export_columns(attribute_columns)
    if not export_columns:
        return pl.lit(False)

    changes = []
    for column in export_columns:
        current = pl.col(column).cast(pl.Utf8).str.strip_chars()
        current = pl.when(current.is_in(["", "."])).then(None).otherwise(current)
        original = attribute_extract_expr(column).alias(f"_orig_{column}")
        changes.append(current.ne_missing(original))

    return pl.any_horizontal(changes) | pl.col("attributes").is_null()
