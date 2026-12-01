from __future__ import annotations

from pathlib import Path

import polars as pl

from griffith import Griffith

DATA = Path(__file__).parent / "data"


def test_from_file_parses_gtf_attributes() -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    df = gf.collect()

    assert df.height == 6
    assert "gene_id" in df.columns
    assert "transcript_id" in df.columns
    assert df.filter(pl.col("feature") == "transcript")["transcript_id"][0] == "tx1"


def test_subset_by_seqid_and_feature() -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    exons_chr1 = gf.subset(seqid="chr1", feature="exon").collect()

    assert exons_chr1.height == 2
    assert exons_chr1["feature"].to_list() == ["exon", "exon"]


def test_add_feature_and_export_gtf() -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    gf2 = gf.add_feature(
        seqid="chr1",
        source="griffith",
        feature="transcript",
        start=500,
        end=800,
        strand="+",
        attributes={
            "gene_id": "gene1",
            "transcript_id": "tx_alt",
            "transcript_name": "GENE1-ALT",
        },
    )

    df = gf2.by_attribute("transcript_id", "tx_alt").collect()

    assert df.height == 1
    assert df["attributes"][0] == (
        'gene_id "gene1"; transcript_id "tx_alt"; transcript_name "GENE1-ALT";'
    )

    exported = gf2.to_gff().collect()
    alt_attrs = exported.filter(pl.col("attributes").str.contains("tx_alt"))[
        "attributes"
    ][0]

    assert 'transcript_id "tx_alt";' in alt_attrs


def test_validate_gtf_parent_child_ok() -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    errors = gf.validate_parent_child()

    assert errors.height == 0


def test_validate_gtf_parent_child_broken() -> None:
    gf = Griffith.from_file(DATA / "broken.gtf")
    errors = gf.validate_parent_child()

    assert errors.height == 2
    assert set(errors["validation_error"].to_list()) == {
        "missing_transcript",
        "missing_gene",
    }


def test_parse_and_validate_gff3_ok() -> None:
    gf = Griffith.from_file(
        DATA / "toy.gff3",
        dialect="gff3",
        attribute_columns=["ID", "Parent", "Name"],
    )
    df = gf.collect()
    errors = gf.validate_parent_child()

    assert df.height == 4
    assert errors.height == 0


def test_validate_gff3_broken() -> None:
    gf = Griffith.from_file(
        DATA / "broken.gff3",
        dialect="gff3",
        attribute_columns=["ID", "Parent", "Name"],
    )
    errors = gf.validate_parent_child()

    assert errors.height == 1
    assert errors["validation_error"][0] == "missing_parent_id"


def test_write_output(tmp_path: Path) -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    output = tmp_path / "out.gtf"

    gf.by_seqid("chr1").write(output)

    text = output.read_text()
    assert "chr1" in text
    assert "chr2" not in text


GENCODE_ATTRS = ["gene_id", "transcript_id", "gene_name", "tag", "exon_number"]


def _feature_lines(path: Path) -> str:
    return "".join(
        line for line in path.read_text().splitlines(True) if not line.startswith("#")
    )


def test_write_gtf_is_not_csv_quoted(tmp_path: Path) -> None:
    output = tmp_path / "out.gtf"
    Griffith.from_file(DATA / "toy.gtf").write(output)

    text = output.read_text()
    assert '""' not in text
    assert '\tgene_id "gene1"; gene_name "GENE1";\n' in text


def test_write_round_trip_is_lossless(tmp_path: Path) -> None:
    # Keys that are not flattened (gene_type, level, exon_id, ...) and repeated
    # keys (tag) must survive a read/write cycle byte for byte.
    output = tmp_path / "out.gtf"
    Griffith.from_file(
        DATA / "gencode_like.gtf", attribute_columns=GENCODE_ATTRS
    ).write(output)

    assert output.read_text() == _feature_lines(DATA / "gencode_like.gtf")


def test_write_merges_edited_columns(tmp_path: Path) -> None:
    gf = Griffith.from_file(DATA / "gencode_like.gtf", attribute_columns=GENCODE_ATTRS)
    edited = gf.with_columns(
        pl.when(pl.col("feature") == "transcript")
        .then(pl.lit('A1 "alt"'))
        .otherwise(pl.col("gene_name"))
        .alias("gene_name")
    )
    output = tmp_path / "out.gtf"
    edited.write(output)

    lines = output.read_text().splitlines()
    transcript = next(line for line in lines if "\ttranscript\t" in line)
    assert 'gene_name "A1 \\"alt\\"";' in transcript
    assert 'gene_name "A1";' not in transcript
    for kept in (
        "level 2;",
        'tag "basic";',
        'tag "CCDS";',
        'gene_type "protein_coding";',
    ):
        assert kept in transcript
    # Untouched rows are written verbatim.
    assert lines[0] == _feature_lines(DATA / "gencode_like.gtf").splitlines()[0]

    reread = Griffith.from_file(output).by_feature("transcript").collect()
    assert reread["gene_name"][0] == 'A1 "alt"'


def test_write_without_rebuild_keeps_column_9(tmp_path: Path) -> None:
    gf = Griffith.from_file(DATA / "toy.gtf").with_columns(
        pl.lit("X").alias("gene_name")
    )
    output = tmp_path / "out.gtf"
    gf.write(output, rebuild_attributes=False)

    assert output.read_text() == _feature_lines(DATA / "toy.gtf")


def test_repeated_keys_extract_first_value() -> None:
    df = Griffith.from_file(
        DATA / "gencode_like.gtf", attribute_columns=["tag"]
    ).collect()

    assert df["tag"].to_list() == ["overlapping_locus", "basic", None, None]


def test_unquoted_gtf_values_are_parsed() -> None:
    df = Griffith.from_file(DATA / "gencode_like.gtf").collect()

    assert df["exon_number"].to_list() == [None, None, "1", "1"]


def test_default_sort_is_hierarchical() -> None:
    gf = Griffith.from_file(DATA / "gencode_like.gtf")
    shuffled = Griffith.from_frame(gf.collect().reverse(), dialect="gtf")

    assert shuffled.sort().collect()["feature"].to_list() == [
        "gene",
        "transcript",
        "exon",
        "CDS",
    ]


def test_sort_by_explicit_columns() -> None:
    df = Griffith.from_file(DATA / "toy.gtf").sort(by=["feature", "start"]).collect()

    assert df["feature"].to_list() == sorted(df["feature"].to_list())


def test_gff3_fasta_section_is_ignored() -> None:
    gf = Griffith.from_file(
        DATA / "with_fasta.gff3", dialect="gff3", attribute_columns=["ID", "Parent"]
    )

    assert gf.collect()["feature"].to_list() == ["gene", "mRNA"]
    assert gf.validate_parent_child().height == 0


def test_write_gff3_has_version_header(tmp_path: Path) -> None:
    output = tmp_path / "out.gff3"
    Griffith.from_file(
        DATA / "toy.gff3", dialect="gff3", attribute_columns=["ID", "Parent", "Name"]
    ).write(output)

    lines = output.read_text().splitlines()
    assert lines[0] == "##gff-version 3"
    assert lines[1:] == _feature_lines(DATA / "toy.gff3").splitlines()
    assert not list(tmp_path.glob("*.tmp"))


def test_write_header_can_be_disabled(tmp_path: Path) -> None:
    output = tmp_path / "out.gff3"
    Griffith.from_file(DATA / "toy.gff3", dialect="gff3").write(output, header=False)

    assert not output.read_text().startswith("#")


def test_gff3_add_feature_escapes_consistently(tmp_path: Path) -> None:
    gf = Griffith.from_file(
        DATA / "with_fasta.gff3",
        dialect="gff3",
        attribute_columns=["ID", "Parent", "Note"],
    ).add_feature(
        seqid="chr1",
        source="griffith",
        feature="exon",
        start=100,
        end=200,
        strand="+",
        attributes={"ID": "exon1", "Parent": "tx1", "Note": "a;b=c"},
    )
    output = tmp_path / "out.gff3"
    gf.write(output)

    text = output.read_text()
    assert "\tID=gene1;Name=GENE 1;Note=a%3Bb\n" in text
    assert "\tID=exon1;Parent=tx1;Note=a%3Bb%3Dc\n" in text
    assert gf.by_attribute("ID", "exon1").collect()["Note"][0] == "a%3Bb%3Dc"


def test_add_features_keeps_unflattened_keys(tmp_path: Path) -> None:
    gf = Griffith.from_file(DATA / "toy.gtf")
    incoming = pl.DataFrame(
        {
            "seqid": ["chr3"],
            "source": ["griffith"],
            "feature": ["gene"],
            "start": [10],
            "end": [20],
            "score": [None],
            "strand": ["+"],
            "phase": [None],
            "attributes": ['gene_id "gene3"; custom_key "keep me";'],
        }
    )
    combined = gf.add_features(incoming)

    row = combined.by_seqid("chr3").collect()
    assert row["gene_id"][0] == "gene3"

    output = tmp_path / "out.gtf"
    combined.write(output)
    assert 'gene_id "gene3"; custom_key "keep me";' in output.read_text()


def test_dialect_conversion_uses_flattened_columns(tmp_path: Path) -> None:
    output = tmp_path / "out.gff3"
    Griffith.from_file(DATA / "toy.gtf").by_seqid("chr2").write(output, dialect="gff3")

    assert output.read_text().splitlines() == [
        "##gff-version 3",
        "chr2\ttest\tgene\t1000\t2000\t.\t-\t.\tgene_id=gene2;gene_name=GENE2",
        "chr2\ttest\ttranscript\t1000\t2000\t.\t-\t.\tgene_id=gene2;transcript_id=tx2",
    ]
