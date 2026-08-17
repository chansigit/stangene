"""Tests for deterministic species inference (stangene.infer_species)."""

from stangene import infer_species
from stangene.references import load_reference


def _ref_symbols(species, n=3000):
    gt = load_reference(species)["gene_table"]
    return [str(s) for s in gt["symbol"].dropna().unique()[:n]]


def test_ensg_prefix_is_decisive():
    ids = [f"ENSG{i:011d}" for i in range(100)]
    out = infer_species(ids)
    assert out["species"] == "human"
    assert out["confidence"] >= 0.99
    assert out["evidence"]["rule"] == "ensembl_prefix"


def test_ensmusg_prefix_is_decisive_and_versions_ok():
    ids = [f"ENSMUSG{i:011d}.{i % 9 + 1}" for i in range(100)]
    assert infer_species(ids)["species"] == "mouse"


def test_prefix_via_gene_ids_argument():
    symbols = [f"gene{i}" for i in range(100)]
    ids = [f"ENSDARG{i:011d}" for i in range(100)]
    out = infer_species(symbols, gene_ids=ids)
    assert out["species"] == "zebrafish"


def test_conflicting_prefixes_do_not_guess():
    ids = [f"ENSG{i:011d}" for i in range(50)] + [f"ENSMUSG{i:011d}" for i in range(50)]
    out = infer_species(ids)
    assert out["species"] is None
    assert out["evidence"]["rule"] == "conflicting_prefixes"
    assert set(out["evidence"]["ensembl_prefix_hits"]) == {"human", "mouse"}


def test_human_symbols_resolve_to_human():
    out = infer_species(_ref_symbols("human"))
    assert out["species"] == "human"
    assert out["confidence"] >= 0.75
    assert out["evidence"]["rule"] in ("symbol_overlap", "primate_default")


def test_mouse_symbols_resolve_to_mouse():
    out = infer_species(_ref_symbols("mouse"))
    assert out["species"] == "mouse"
    assert out["evidence"]["rule"] == "symbol_overlap"


def test_fly_mito_style_is_idiosyncratic():
    syms = ["mt:CoI", "mt:CoII", "mt:CoIII", "mt:Cyt-b", "mt:ND1"] + \
           [f"CG{i}" for i in range(50)]
    out = infer_species(syms)
    assert out["species"] == "fruit_fly"
    assert out["evidence"]["rule"] == "idiosyncratic_mito"


def test_gibberish_returns_none_with_evidence():
    out = infer_species([f"XXX{i}zzz{i}" for i in range(200)])
    assert out["species"] is None
    assert "symbol_overlap" in out["evidence"] or out["evidence"]["rule"] == "none"


def test_empty_input():
    out = infer_species([])
    assert out["species"] is None
