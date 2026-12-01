from __future__ import annotations

from pathlib import Path

import pytest

from griffith.cli import main

DATA = Path(__file__).parent / "data"


def test_validate_ok(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["validate", str(DATA / "toy.gtf")]) == 0
    assert "No parent-child validation errors" in capsys.readouterr().out


def test_validate_broken_returns_1() -> None:
    assert main(["validate", str(DATA / "broken.gtf")]) == 1


def test_subset_is_lossless(tmp_path: Path) -> None:
    output = tmp_path / "chr1.gtf"
    rc = main(
        [
            "subset",
            str(DATA / "gencode_like.gtf"),
            str(output),
            "--feature",
            "transcript",
        ]
    )

    assert rc == 0
    assert output.read_text().splitlines() == [
        line
        for line in (DATA / "gencode_like.gtf").read_text().splitlines()
        if "\ttranscript\t" in line
    ]


def test_subset_where_attr_on_unflattened_key(tmp_path: Path) -> None:
    # exon_id is not a default attribute column; filtering on it must still work.
    output = tmp_path / "exon.gtf"
    rc = main(
        [
            "subset",
            str(DATA / "gencode_like.gtf"),
            str(output),
            "--where-attr",
            "exon_id=ENSE1.1",
        ]
    )

    assert rc == 0
    lines = output.read_text().splitlines()
    assert len(lines) == 1
    assert "\texon\t" in lines[0]


def test_subset_bad_where_attr_is_usage_error(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as excinfo:
        main(
            [
                "subset",
                str(DATA / "toy.gtf"),
                str(tmp_path / "o.gtf"),
                "--where-attr",
                "oops",
            ]
        )

    assert excinfo.value.code == 2
    assert "expected KEY=VALUE" in capsys.readouterr().err


def test_flatten_writes_tsv(tmp_path: Path) -> None:
    output = tmp_path / "flat.tsv"
    assert main(["flatten", str(DATA / "toy.gtf"), str(output), "--attr", "level"]) == 0

    header = output.read_text().splitlines()[0].split("\t")
    assert header[:9] == [
        "seqid",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "phase",
        "attributes",
    ]
    assert "level" in header


def test_stats(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["stats", str(DATA / "toy.gtf")]) == 0
    assert "exon" in capsys.readouterr().out
