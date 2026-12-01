from __future__ import annotations

import polars as pl

from griffith.attributes import (
    attribute_extract_expr,
    build_attributes_expr,
    format_attributes_py,
    merge_attributes_expr,
)


def test_format_gtf_attributes() -> None:
    attrs = format_attributes_py(
        {"gene_id": "gene1", "transcript_id": "tx1", "empty": None},
        "gtf",
    )

    assert attrs == 'gene_id "gene1"; transcript_id "tx1";'


def test_format_gff3_attributes() -> None:
    attrs = format_attributes_py(
        {"ID": "tx1", "Parent": "gene1"},
        "gff3",
    )

    assert attrs == "ID=tx1;Parent=gene1"


def test_extract_gtf_attribute() -> None:
    df = pl.DataFrame(
        {"attributes": ['gene_id "gene1"; transcript_id "tx1"; exon_number "1";']}
    )

    out = df.lazy().with_columns(attribute_extract_expr("transcript_id")).collect()

    assert out["transcript_id"][0] == "tx1"


def test_extract_gff3_attribute() -> None:
    df = pl.DataFrame({"attributes": ["ID=exon1;Parent=tx1;Name=exon-A"]})

    out = df.lazy().with_columns(attribute_extract_expr("Parent")).collect()

    assert out["Parent"][0] == "tx1"


def test_build_gtf_attributes_expr() -> None:
    df = pl.DataFrame(
        {
            "gene_id": ["gene1"],
            "transcript_id": ["tx1"],
            "exon_number": ["1"],
        }
    )

    out = (
        df.lazy()
        .with_columns(
            build_attributes_expr(
                ["gene_id", "transcript_id", "exon_number"],
                "gtf",
            )
        )
        .collect()
    )

    assert out["attributes"][0] == (
        'gene_id "gene1"; transcript_id "tx1"; exon_number "1";'
    )


def test_format_gtf_escapes_quotes() -> None:
    assert format_attributes_py({"note": 'say "hi"'}, "gtf") == 'note "say \\"hi\\"";'


def test_format_gff3_escapes_reserved_characters_only() -> None:
    attrs = format_attributes_py({"Note": "a b;c=d&e,f%3B"}, "gff3")

    assert attrs == "Note=a b%3Bc%3Dd%26e,f%3B"


def test_build_and_extract_round_trip_gtf_quotes() -> None:
    df = pl.DataFrame({"note": ['say "hi"']})
    built = df.lazy().with_columns(build_attributes_expr(["note"], "gtf")).collect()

    assert built["attributes"][0] == format_attributes_py({"note": 'say "hi"'}, "gtf")

    parsed = built.lazy().select(attribute_extract_expr("note")).collect()
    assert parsed["note"][0] == 'say "hi"'


def test_extract_does_not_match_key_suffix() -> None:
    df = pl.DataFrame({"attributes": ['gene_id "g1"; transcript_id "t1";']})

    out = df.lazy().select(attribute_extract_expr("id")).collect()

    assert out["id"][0] is None


def test_extract_key_with_regex_metacharacters() -> None:
    df = pl.DataFrame({"attributes": ["a+b=1;ab=2"]})

    out = df.lazy().select(attribute_extract_expr("a+b")).collect()

    assert out["a+b"][0] == "1"


def test_merge_keeps_residual_keys_and_repeats() -> None:
    df = pl.DataFrame(
        {
            "attributes": ['gene_id "g1"; tag "basic"; level 2; tag "CCDS";'],
            "gene_id": ["g2"],
            "tag": ["basic"],
        }
    )

    out = df.lazy().select(merge_attributes_expr(["gene_id", "tag"], "gtf")).collect()

    assert out["attributes"][0] == 'gene_id "g2"; tag "basic"; level 2; tag "CCDS";'


def test_merge_gff3() -> None:
    df = pl.DataFrame({"attributes": ["ID=e1;Parent=t1;Note=x%3By;"], "Parent": ["t2"]})

    out = df.lazy().select(merge_attributes_expr(["Parent"], "gff3")).collect()

    assert out["attributes"][0] == "Parent=t2;ID=e1;Note=x%3By"
