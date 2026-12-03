"""The names annotation releases gave to genes, and the tier that looks them up."""

import gzip

import pandas as pd
import pytest

from stangene.annotation_names import (
    build_annotation_names,
    gene_names,
    load_annotation_names,
    unambiguous,
)
from stangene.harmonize import harmonize
from stangene.references import load_reference
from tests.test_harmonize import _make_ft


def _gtf(*genes):
    lines = ["##description: test"]
    for gene_id, name in genes:
        attrs = (
            f'gene_id "{gene_id}"; gene_type "lincRNA"; gene_name "{name}"; level 2;'
        )
        lines.append(f"chr1\tHAVANA\tgene\t1\t100\t.\t+\t.\t{attrs}")
        lines.append(
            f'chr1\tHAVANA\ttranscript\t1\t100\t.\t+\t.\t{attrs} transcript_name "{name}-001";'
        )
    return gzip.compress(("\n".join(lines) + "\n").encode())


def test_gene_names_reads_gene_lines_and_cleans_the_id():
    gtf = _gtf(
        ("ENSG00000235535.1", "RP11-532N4.2"),
        ("ENSG00000182378.14_PAR_Y", "PLCXD1"),
        ("ENSGR0000182378.9", "PLCXD1"),
    )
    assert gene_names(gtf) == {
        ("ENSG00000235535", "RP11-532N4.2"),
        ("ENSG00000182378", "PLCXD1"),
    }


def test_unambiguous_keeps_a_name_of_one_gene_that_the_table_does_not_know():
    used = {
        "RP11-1.1": {"ENSG01": ["24", "19"]},  # one gene, two releases
        "RP11-2.1": {"ENSG01": ["19"], "ENSG02": ["24"]},  # stood for two genes
        "tp53": {"ENSG01": ["19"]},  # a symbol of the table, whatever the case
        "RP11-3.1": {"ENSG99": ["19"]},  # a gene the table does not hold
    }
    table, left_out = unambiguous(
        used, ["19", "24"], gene_ids={"ENSG01", "ENSG02"}, known_upper={"TP53"}
    )
    assert table.to_dict("records") == [
        {
            "name": "RP11-1.1",
            "ensembl_id": "ENSG01",
            "first_release": "19",
            "last_release": "24",
        }
    ]
    assert left_out == {
        "already_in_gene_table": 1,
        "ambiguous": 1,
        "gene_not_in_gene_table": 1,
    }


def test_build_writes_the_table_next_to_the_gene_table(
    tmp_path, mock_gene_table, monkeypatch
):
    ref_dir = tmp_path / "human"
    ref_dir.mkdir()
    mock_gene_table.to_parquet(ref_dir / "gene_table.parquet", index=False)
    before = (ref_dir / "gene_table.parquet").read_bytes()
    files = {
        "19": _gtf(("ENSG00000136997.5", "RP11-1.1"), ("ENSG00000141510.3", "TP53")),
        "24": _gtf(
            ("ENSG00000136997.9", "RP11-1.1"), ("ENSG00000012048.2", "AC000001.1")
        ),
    }
    monkeypatch.setattr(
        "stangene.references._download_file",
        lambda url: files[url.split("release_")[1].split("/")[0]],
    )
    build_annotation_names("human", reference_dir=str(tmp_path), releases=["19", "24"])
    assert load_annotation_names(str(ref_dir)) == {
        "RP11-1.1": ("ENSG00000136997", "19", "24"),
        "AC000001.1": ("ENSG00000012048", "24", "24"),
    }
    assert (ref_dir / "gene_table.parquet").read_bytes() == before
    assert load_annotation_names(str(tmp_path)) == {}  # not built: no names


def test_tier_maps_an_annotation_name_after_the_symbol_tiers(mock_ref):
    ref = dict(
        mock_ref,
        annotation_names={
            "RP11-1.1": ("ENSG00000136997", "19", "27"),
            "BRCA1": ("ENSG00000136997", "19", "27"),  # a symbol wins over the table
            "RP11-9.9": ("ENSG00000000000", "19", "27"),  # gene not in the reference
        },
    )
    mt = harmonize(
        _make_ft(["RP11-1.1", "BRCA1", "RP11-9.9", "rp11-1.1"]), ref
    ).mapping_table
    row = mt.iloc[0]
    assert (
        row["mapping_status"],
        row["gene_id_harmonized"],
        row["gene_symbol_harmonized"],
    ) == (
        "annotation_name",
        "ENSG00000136997",
        "MYC",
    )
    assert row["mapping_confidence"] == "medium"
    assert row["mapping_source"] == "GENCODE:annotation_name"
    assert "releases 19-27" in row["mapping_notes"]
    assert mt.iloc[1]["gene_symbol_harmonized"] == "BRCA1"
    assert list(mt["mapping_status"].iloc[2:]) == ["unmapped", "unmapped"]


def test_without_the_table_the_name_stays_unmapped(mock_ref):
    row = harmonize(_make_ft(["RP11-1.1"]), mock_ref).mapping_table.iloc[0]
    assert row["mapping_status"] == "unmapped"
    assert pd.isna(row["gene_id_harmonized"])


@pytest.mark.parametrize(
    "species, name, symbol",
    [("human", "RP11-532N4.2", "TRDN-AS1"), ("mouse", "RP24-377C24.5", "Snorc")],
)
def test_bundled_table_maps_a_clone_name_and_adds_nothing_else(species, name, symbol):
    ref = load_reference(species)
    names = ref["annotation_names"]
    row = harmonize(_make_ft([name]), ref).mapping_table.iloc[0]
    assert (row["mapping_status"], row["gene_symbol_harmonized"]) == (
        "annotation_name",
        symbol,
    )
    # only genes of the gene table, and no name the symbol tiers already answer
    assert {v[0] for v in names.values()} <= set(ref["gene_table"]["ensembl_id"].dropna())
    assert not {n.upper() for n in names} & set(
        ref["symbol_lookup"]["lookup_string_upper"]
    )
