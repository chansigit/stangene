# Seven-Species Expansion Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extend `stangene` from 3 species (human, mouse, rat) to 10 by adding zebrafish, fruit fly, C. elegans (Tier 1: dedicated nomenclature authorities) and cynomolgus macaque, rhesus macaque, common marmoset, mouse lemur (Tier 2: Ensembl BioMart).

**Architecture:** Each Tier 1 species gets a dedicated reference builder that parses its authority's flat file (ZFIN, FlyBase, WormBase). The 4 Tier 2 primates share one generic Ensembl BioMart builder. Classification patterns generalize to `^ENS[A-Z]*G\d+` / `^ENS[A-Z]*T\d+` to cover all Ensembl prefixes, plus new patterns for FlyBase (`FBgn`) and WormBase (`WBGene`) IDs.

**Tech Stack:** Python 3.9+, pandas, urllib.request, pytest, parquet. No new dependencies.

---

## File Structure

**Modified files:**
- `src/stangene/species.py` — add 7 new `SpeciesConfig` entries; generalize gene/transcript patterns
- `src/stangene/references.py` — add 4 new builder functions (`_build_zebrafish_reference`, `_build_fruitfly_reference`, `_build_celegans_reference`, `_build_ensembl_biomart_reference`) and extend dispatch in `build_reference()`
- `src/stangene/io.py` — extend `_infer_reference_source()` to detect FlyBase/WormBase ID patterns
- `tests/test_species.py` — add config tests for 7 species
- `tests/test_references.py` — add builder tests for 7 species (with mocked downloads)
- `README.md` — update species table and quickstart
- `docs/adding-species.md` — append note on Tier 2 BioMart pattern

**No new files created** — the existing module structure is sufficient.

## Scope Check

This plan is a single subsystem (species expansion). All 7 additions share the same infrastructure (SpeciesConfig → reference builder → parquet), so they ship as one coherent feature. No decomposition needed.

## Key Design Decisions

1. **Classification patterns generalize.** Current patterns hard-code `ENSG`, `ENSMUSG`, `ENSRNOG`. We replace with `^ENS[A-Z]*G\d+` (gene) and `^ENS[A-Z]*T\d+` (transcript), which match all Ensembl prefixes including the 5 new ones (ENSDARG, ENSMFAG, ENSMMUG, ENSCJAG, ENSMICG). FlyBase (`FBgn\d+`, `FBtr\d+`) and WormBase (`WBGene\d{8}`) get dedicated patterns.

2. **`ensembl_prefix` field semantics broaden.** For FlyBase/WormBase species, `ensembl_prefix` stores the primary gene-ID prefix (`FBgn`, `WBGene`) even though these aren't Ensembl IDs. Rather than renaming the field (breaking change), we treat it as "primary gene ID prefix" and document this. Harmonize.py uses `ensembl_id` column from the gene_table — that column will store `FBgn.../WBGene...` values for these species. Tier 1 (exact_id) matching works transparently because it looks up in `ensembl_id_set` regardless of prefix.

3. **Tier 2 primates share one builder.** All four primates have no dedicated nomenclature authority — we query Ensembl BioMart with attributes `ensembl_gene_id`, `external_gene_name`, `external_synonym`, `gene_biotype`. One function `_build_ensembl_biomart_reference(config, ref_dir)` handles all four, dispatched via species name.

4. **Missing symbols stay missing.** Mouse lemur has many genes with no symbol. We do NOT fall back `symbol = ensembl_id` (would pollute symbol lookup). Instead we skip symbol_lookup entries for empty symbols and rely on Tier 1 (exact_id) matching for input like `ENSMICG00000012345`.

5. **BioMart failures fail the build.** The existing mouse build treats BioMart as supplementary (try/except). For Tier 2 species BioMart is the ONLY source — failures must raise, not silently produce empty tables. Timeout raised from 120s → 300s.

6. **Status field conventions.**
   - ZFIN: maps their `status` values (no explicit withdrawn concept; all listed genes are active) → hardcode `"approved"`
   - FlyBase: no status in gene file → hardcode `"approved"`
   - WormBase: `Live`/`Dead` column → map `Live` → `approved`, `Dead` → `withdrawn`
   - Ensembl BioMart: no status → hardcode `"approved"` (BioMart only returns annotated genes)

7. **Canonical species names (no aliases yet).** Users pass one of: `zebrafish`, `fruit_fly`, `c_elegans`, `cynomolgus`, `rhesus`, `marmoset`, `mouse_lemur`. Common aliases (`fly`, `celegans`, `macaca_mulatta`, etc.) are a follow-up if requested.

---

## Task 1: Species Configs + Classification Pattern Generalization

**Files:**
- Modify: `src/stangene/species.py`
- Modify: `src/stangene/io.py`
- Test: `tests/test_species.py`

- [ ] **Step 1.1: Write failing tests for all 7 new species configs**

Append to `tests/test_species.py` (after line 32 where `test_unknown_species_raises` currently sits — remove the zebrafish reference from that test since it will become valid):

```python
def test_get_zebrafish_config():
    cfg = get_species_config("zebrafish")
    assert cfg.name == "zebrafish"
    assert cfg.ensembl_prefix == "ENSDARG"
    assert cfg.transcript_prefix == "ENSDART"
    assert "zfin_genes" in cfg.reference_sources


def test_get_fruitfly_config():
    cfg = get_species_config("fruit_fly")
    assert cfg.name == "fruit_fly"
    assert cfg.ensembl_prefix == "FBgn"
    assert cfg.transcript_prefix == "FBtr"
    assert "flybase_gene_map" in cfg.reference_sources


def test_get_celegans_config():
    cfg = get_species_config("c_elegans")
    assert cfg.name == "c_elegans"
    assert cfg.ensembl_prefix == "WBGene"
    assert "wormbase_gene_ids" in cfg.reference_sources


def test_get_cynomolgus_config():
    cfg = get_species_config("cynomolgus")
    assert cfg.name == "cynomolgus"
    assert cfg.ensembl_prefix == "ENSMFAG"
    assert cfg.transcript_prefix == "ENSMFAT"
    assert cfg.reference_sources["ensembl_biomart"]["dataset"] == "mfascicularis_gene_ensembl"


def test_get_rhesus_config():
    cfg = get_species_config("rhesus")
    assert cfg.name == "rhesus"
    assert cfg.ensembl_prefix == "ENSMMUG"
    assert cfg.reference_sources["ensembl_biomart"]["dataset"] == "mmulatta_gene_ensembl"


def test_get_marmoset_config():
    cfg = get_species_config("marmoset")
    assert cfg.name == "marmoset"
    assert cfg.ensembl_prefix == "ENSCJAG"
    assert cfg.reference_sources["ensembl_biomart"]["dataset"] == "cjacchus_gene_ensembl"


def test_get_mouse_lemur_config():
    cfg = get_species_config("mouse_lemur")
    assert cfg.name == "mouse_lemur"
    assert cfg.ensembl_prefix == "ENSMICG"
    assert cfg.reference_sources["ensembl_biomart"]["dataset"] == "mmurinus_gene_ensembl"
```

Also replace the existing `test_unknown_species_raises` (currently uses `"zebrafish"` which will become valid):

```python
def test_unknown_species_raises():
    import pytest
    with pytest.raises(ValueError, match="Unknown species"):
        get_species_config("platypus")
```

And add pattern tests for the generalized Ensembl regex and new FBgn/WBGene patterns:

```python
def test_classification_patterns_detect_zebrafish_gene():
    import re
    for pattern, ftype in CLASSIFICATION_PATTERNS:
        if re.match(pattern, "ENSDARG00000012345"):
            assert ftype == "gene"
            return
    raise AssertionError("No pattern matched ENSDARG00000012345")


def test_classification_patterns_detect_macaque_gene():
    import re
    for pattern, ftype in CLASSIFICATION_PATTERNS:
        if re.match(pattern, "ENSMFAG00000056789"):
            assert ftype == "gene"
            return
    raise AssertionError("No pattern matched ENSMFAG00000056789")


def test_classification_patterns_detect_flybase_gene():
    import re
    for pattern, ftype in CLASSIFICATION_PATTERNS:
        if re.match(pattern, "FBgn0000008"):
            assert ftype == "gene"
            return
    raise AssertionError("No pattern matched FBgn0000008")


def test_classification_patterns_detect_flybase_transcript():
    import re
    for pattern, ftype in CLASSIFICATION_PATTERNS:
        if re.match(pattern, "FBtr0078163"):
            assert ftype == "transcript"
            return
    raise AssertionError("No pattern matched FBtr0078163")


def test_classification_patterns_detect_wormbase_gene():
    import re
    for pattern, ftype in CLASSIFICATION_PATTERNS:
        if re.match(pattern, "WBGene00000001"):
            assert ftype == "gene"
            return
    raise AssertionError("No pattern matched WBGene00000001")


def test_classification_patterns_transcripts_not_genes():
    """ENST/ENSMUST/ENSDART should match transcript, not gene."""
    import re
    for feature_id in ["ENST00000269305", "ENSMUST00000017146", "ENSDART00000123456"]:
        for pattern, ftype in CLASSIFICATION_PATTERNS:
            if re.match(pattern, feature_id):
                assert ftype == "transcript", f"{feature_id} matched {ftype}, expected transcript"
                break
```

- [ ] **Step 1.2: Run tests to verify they fail**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_species.py -v`
Expected: New tests FAIL with "Unknown species" for the 7 new species and AssertionError for new pattern tests.

- [ ] **Step 1.3: Generalize CLASSIFICATION_PATTERNS and add new prefixes**

Replace the `CLASSIFICATION_PATTERNS` block in `src/stangene/species.py` (lines 20-40) with:

```python
CLASSIFICATION_PATTERNS: list[tuple[re.Pattern, str]] = [
    # Ensembl transcript IDs (check before gene IDs since both start with ENS)
    # Matches ENST, ENSMUST, ENSRNOT, ENSDART, ENSMFAT, ENSMMUT, ENSCJAT, ENSMICT, etc.
    (re.compile(r"^ENS[A-Z]*T\d+", re.IGNORECASE), "transcript"),
    # Ensembl gene IDs
    # Matches ENSG, ENSMUSG, ENSRNOG, ENSDARG, ENSMFAG, ENSMMUG, ENSCJAG, ENSMICG, etc.
    (re.compile(r"^ENS[A-Z]*G\d+", re.IGNORECASE), "gene"),
    # FlyBase IDs (transcripts first)
    (re.compile(r"^FBtr\d+", re.IGNORECASE), "transcript"),
    (re.compile(r"^FBgn\d+", re.IGNORECASE), "gene"),
    # WormBase IDs
    (re.compile(r"^WBGene\d+", re.IGNORECASE), "gene"),
    # Antibody capture / protein tags
    (re.compile(r".*TotalSeq", re.IGNORECASE), "antibody_capture"),
    (re.compile(r".*_ADT$", re.IGNORECASE), "antibody_capture"),
    (re.compile(r".*_HTO$", re.IGNORECASE), "antibody_capture"),
    # CRISPR guides
    (re.compile(r"^sg-", re.IGNORECASE), "crispr_guide"),
    (re.compile(r"^gRNA-", re.IGNORECASE), "crispr_guide"),
    # Spike-ins
    (re.compile(r"^ERCC-", re.IGNORECASE), "spike_in"),
    # Genomic peaks (ATAC-seq style)
    (re.compile(r"^chr[\dXYMT]+:\d+-\d+$", re.IGNORECASE), "peak"),
]
```

- [ ] **Step 1.4: Add 7 new species configs**

Append to `_SPECIES_CONFIGS` in `src/stangene/species.py` (inside the dict, after the `"rat"` entry at line 110):

```python
    "zebrafish": SpeciesConfig(
        name="zebrafish",
        ensembl_prefix="ENSDARG",
        transcript_prefix="ENSDART",
        naming_convention="capitalized",
        reference_sources={
            "zfin_genes": {
                "url": "https://zfin.org/downloads/zfin_genes.txt",
                "description": "ZFIN zebrafish gene list with Ensembl IDs",
            },
            "zfin_aliases": {
                "url": "https://zfin.org/downloads/aliases.txt",
                "description": "ZFIN gene aliases and previous symbols",
            },
            "zfin_ensembl": {
                "url": "https://zfin.org/downloads/ensembl_1_to_1.txt",
                "description": "ZFIN to Ensembl 1:1 mapping",
            },
        },
    ),
    "fruit_fly": SpeciesConfig(
        name="fruit_fly",
        ensembl_prefix="FBgn",
        transcript_prefix="FBtr",
        naming_convention="capitalized",
        reference_sources={
            "flybase_gene_map": {
                "url": "https://ftp.flybase.net/releases/current/precomputed_files/genes/fbgn_annotation_ID.tsv.gz",
                "description": "FlyBase FBgn to annotation ID mapping with current symbols",
            },
            "flybase_synonyms": {
                "url": "https://ftp.flybase.net/releases/current/precomputed_files/synonyms/fb_synonym_fb_current.tsv.gz",
                "description": "FlyBase synonyms (aliases + secondary FBgns = previous IDs)",
            },
        },
    ),
    "c_elegans": SpeciesConfig(
        name="c_elegans",
        ensembl_prefix="WBGene",
        transcript_prefix="",  # C. elegans transcripts have varied naming; no single prefix
        naming_convention="lowercase",
        reference_sources={
            "wormbase_gene_ids": {
                "url": "https://downloads.wormbase.org/releases/current-production-release/species/c_elegans/PRJNA13758/c_elegans.PRJNA13758.current.geneIDs.txt.gz",
                "description": "WormBase C. elegans gene IDs with public names and biotypes",
            },
            "wormbase_other_ids": {
                "url": "https://downloads.wormbase.org/releases/current-production-release/species/c_elegans/PRJNA13758/c_elegans.PRJNA13758.current.geneOtherIDs.txt.gz",
                "description": "WormBase other IDs (aliases, previous symbols)",
            },
        },
    ),
    "cynomolgus": SpeciesConfig(
        name="cynomolgus",
        ensembl_prefix="ENSMFAG",
        transcript_prefix="ENSMFAT",
        naming_convention="uppercase",
        reference_sources={
            "ensembl_biomart": {
                "url": "https://www.ensembl.org/biomart/martservice?query=",
                "dataset": "mfascicularis_gene_ensembl",
                "description": "Ensembl BioMart Macaca fascicularis gene table",
            },
        },
    ),
    "rhesus": SpeciesConfig(
        name="rhesus",
        ensembl_prefix="ENSMMUG",
        transcript_prefix="ENSMMUT",
        naming_convention="uppercase",
        reference_sources={
            "ensembl_biomart": {
                "url": "https://www.ensembl.org/biomart/martservice?query=",
                "dataset": "mmulatta_gene_ensembl",
                "description": "Ensembl BioMart Macaca mulatta gene table",
            },
        },
    ),
    "marmoset": SpeciesConfig(
        name="marmoset",
        ensembl_prefix="ENSCJAG",
        transcript_prefix="ENSCJAT",
        naming_convention="uppercase",
        reference_sources={
            "ensembl_biomart": {
                "url": "https://www.ensembl.org/biomart/martservice?query=",
                "dataset": "cjacchus_gene_ensembl",
                "description": "Ensembl BioMart Callithrix jacchus gene table",
            },
        },
    ),
    "mouse_lemur": SpeciesConfig(
        name="mouse_lemur",
        ensembl_prefix="ENSMICG",
        transcript_prefix="ENSMICT",
        naming_convention="uppercase",
        reference_sources={
            "ensembl_biomart": {
                "url": "https://www.ensembl.org/biomart/martservice?query=",
                "dataset": "mmurinus_gene_ensembl",
                "description": "Ensembl BioMart Microcebus murinus gene table",
            },
        },
    ),
```

- [ ] **Step 1.5: Update `_infer_reference_source` in io.py to recognize FlyBase/WormBase**

Replace `_infer_reference_source()` in `src/stangene/io.py` (lines 42-50) with:

```python
def _infer_reference_source(feature_ids: pd.Series) -> str:
    """Infer the reference source from ID patterns."""
    if feature_ids is None or feature_ids.isna().all():
        return ""
    sample = feature_ids.dropna().head(100)
    if len(sample) == 0:
        return ""
    ensembl_count = sample.str.match(r"^ENS[A-Z]*G\d+").sum()
    if ensembl_count > len(sample) * 0.5:
        return "Ensembl/GENCODE"
    flybase_count = sample.str.match(r"^FBgn\d+").sum()
    if flybase_count > len(sample) * 0.5:
        return "FlyBase"
    wormbase_count = sample.str.match(r"^WBGene\d+").sum()
    if wormbase_count > len(sample) * 0.5:
        return "WormBase"
    return ""
```

- [ ] **Step 1.6: Run tests to verify they pass**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_species.py -v`
Expected: ALL tests pass (existing + 13 new tests).

Also run the full test suite to confirm no regression:
Run: `cd /scratch/users/chensj16/projects/stangene && pytest -x -q`
Expected: All existing tests still pass (the generalized regex should still match the original prefixes).

- [ ] **Step 1.7: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/species.py src/stangene/io.py tests/test_species.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
feat: add SpeciesConfig for 7 new species (zebrafish, fly, worm, 4 primates)

- Generalize gene/transcript patterns to ^ENS[A-Z]*G\d+ / ^ENS[A-Z]*T\d+
- Add FBgn/FBtr (FlyBase) and WBGene (WormBase) patterns
- Add reference source URLs for ZFIN, FlyBase, WormBase, and 4 Ensembl BioMart datasets
- Recognize FlyBase/WormBase ID patterns in _infer_reference_source
EOF
)"
```

---

## Task 2: Zebrafish (ZFIN) Reference Builder

**Files:**
- Modify: `src/stangene/references.py` — add `_build_zebrafish_reference()` and dispatch
- Test: `tests/test_references.py`

- [ ] **Step 2.1: Write failing tests for zebrafish builder**

Append to `tests/test_references.py`:

```python
# ---------------------------------------------------------------------------
# Zebrafish (ZFIN) tests
# ---------------------------------------------------------------------------

@pytest.fixture
def mock_zfin_genes_data():
    """Minimal ZFIN gene list (TSV, no header)."""
    # Format: ZFIN_ID, SO_ID, Symbol, EnsemblID(optional — some rows may lack it)
    return (
        "ZDB-GENE-990415-8\tSO:0001217\ttp53\tENSDARG00000035559\n"
        "ZDB-GENE-990415-72\tSO:0001217\tshha\tENSDARG00000068567\n"
        "ZDB-GENE-000000-1\tSO:0001217\tnoensgene\t\n"
    )


@pytest.fixture
def mock_zfin_aliases_data():
    """ZFIN aliases file (TSV, no header)."""
    # Format: ZFIN_ID, current_symbol, alias_symbol, alias_type
    return (
        "ZDB-GENE-990415-8\ttp53\tp53\tPREVIOUS NAME\n"
        "ZDB-GENE-990415-8\ttp53\tzp53\tPREVIOUS NAME\n"
        "ZDB-GENE-990415-72\tshha\tsonic hedgehog a\tALIAS\n"
    )


@pytest.fixture
def mock_zfin_ensembl_data():
    """ZFIN to Ensembl 1-to-1 mapping (TSV, no header)."""
    # Already covered by the inline Ensembl ID in mock_zfin_genes_data;
    # this file is typically for species where the gene file lacks it.
    return (
        "ZDB-GENE-990415-8\ttp53\tENSDARG00000035559\n"
        "ZDB-GENE-990415-72\tshha\tENSDARG00000068567\n"
    )


def test_build_zebrafish_creates_files(ref_dir, mock_zfin_genes_data, mock_zfin_aliases_data, mock_zfin_ensembl_data):
    def mock_download(url):
        if "zfin_genes" in url:
            return mock_zfin_genes_data.encode("utf-8")
        elif "aliases" in url:
            return mock_zfin_aliases_data.encode("utf-8")
        elif "ensembl" in url:
            return mock_zfin_ensembl_data.encode("utf-8")
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("zebrafish", reference_dir=ref_dir)

    zf_dir = os.path.join(ref_dir, "zebrafish")
    assert os.path.exists(os.path.join(zf_dir, "gene_table.parquet"))
    assert os.path.exists(os.path.join(zf_dir, "symbol_lookup.parquet"))
    assert os.path.exists(os.path.join(zf_dir, "build_metadata.json"))


def test_build_zebrafish_gene_table(ref_dir, mock_zfin_genes_data, mock_zfin_aliases_data, mock_zfin_ensembl_data):
    def mock_download(url):
        if "zfin_genes" in url:
            return mock_zfin_genes_data.encode("utf-8")
        elif "aliases" in url:
            return mock_zfin_aliases_data.encode("utf-8")
        elif "ensembl" in url:
            return mock_zfin_ensembl_data.encode("utf-8")
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("zebrafish", reference_dir=ref_dir)

    ref = load_reference("zebrafish", reference_dir=ref_dir)
    gt = ref["gene_table"]

    tp53 = gt[gt["symbol"] == "tp53"]
    assert len(tp53) == 1
    assert tp53.iloc[0]["ensembl_id"] == "ENSDARG00000035559"
    assert tp53.iloc[0]["source_id"] == "ZFIN:ZDB-GENE-990415-8"
    assert tp53.iloc[0]["source"] == "ZFIN"


def test_build_zebrafish_symbol_lookup(ref_dir, mock_zfin_genes_data, mock_zfin_aliases_data, mock_zfin_ensembl_data):
    def mock_download(url):
        if "zfin_genes" in url:
            return mock_zfin_genes_data.encode("utf-8")
        elif "aliases" in url:
            return mock_zfin_aliases_data.encode("utf-8")
        elif "ensembl" in url:
            return mock_zfin_ensembl_data.encode("utf-8")
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("zebrafish", reference_dir=ref_dir)

    ref = load_reference("zebrafish", reference_dir=ref_dir)
    sl = ref["symbol_lookup"]

    # Approved symbol
    tp53_approved = sl[(sl["lookup_string"] == "tp53") & (sl["lookup_type"] == "approved_symbol")]
    assert len(tp53_approved) == 1

    # "PREVIOUS NAME" alias_type → prev_symbol
    p53_prev = sl[(sl["lookup_string"] == "p53") & (sl["lookup_type"] == "prev_symbol")]
    assert len(p53_prev) == 1
    assert p53_prev.iloc[0]["ensembl_id"] == "ENSDARG00000035559"

    # "ALIAS" alias_type → alias_symbol
    shha_alias = sl[(sl["lookup_string"] == "sonic hedgehog a") & (sl["lookup_type"] == "alias_symbol")]
    assert len(shha_alias) == 1
```

- [ ] **Step 2.2: Run tests to verify they fail**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k zebrafish -v`
Expected: FAIL with `ValueError: No reference builder for species: zebrafish`.

- [ ] **Step 2.3: Implement `_build_zebrafish_reference`**

Add to `src/stangene/references.py` (after `_build_rat_reference`, before any closing code):

```python
def _build_zebrafish_reference(config, ref_dir: str) -> None:
    """Build zebrafish reference from ZFIN (Zebrafish Information Network)."""
    genes_url = config.reference_sources["zfin_genes"]["url"]
    aliases_url = config.reference_sources["zfin_aliases"]["url"]
    ensembl_url = config.reference_sources["zfin_ensembl"]["url"]

    genes_raw = _download_file(genes_url)
    aliases_raw = _download_file(aliases_url)
    ensembl_raw = _download_file(ensembl_url)

    genes_checksum = hashlib.sha256(genes_raw).hexdigest()
    aliases_checksum = hashlib.sha256(aliases_raw).hexdigest()
    ensembl_checksum = hashlib.sha256(ensembl_raw).hexdigest()

    # ZFIN files are headerless TSVs
    genes_df = pd.read_csv(
        io.BytesIO(genes_raw), sep="\t", header=None,
        names=["zfin_id", "so_id", "symbol", "ensembl_id"],
        low_memory=False, dtype=str,
    )

    # Supplementary Ensembl mapping (used only if genes file lacks it)
    ensembl_df = pd.read_csv(
        io.BytesIO(ensembl_raw), sep="\t", header=None,
        names=["zfin_id", "symbol_em", "ensembl_id_em"],
        low_memory=False, dtype=str,
    )
    ensembl_map = dict(zip(ensembl_df["zfin_id"], ensembl_df["ensembl_id_em"]))

    # Aliases file: zfin_id, current_symbol, alias_string, alias_type
    aliases_df = pd.read_csv(
        io.BytesIO(aliases_raw), sep="\t", header=None,
        names=["zfin_id", "current_symbol", "alias_string", "alias_type"],
        low_memory=False, dtype=str,
    )

    # Group aliases by zfin_id → separate PREVIOUS NAME vs ALIAS
    prev_by_id = defaultdict(list)
    alias_by_id = defaultdict(list)
    for _, a in aliases_df.iterrows():
        zid = a["zfin_id"]
        alias_str = str(a["alias_string"]).strip()
        atype = str(a["alias_type"]).strip().upper()
        if not zid or not alias_str:
            continue
        if "PREVIOUS" in atype:
            prev_by_id[zid].append(alias_str)
        else:
            alias_by_id[zid].append(alias_str)

    rows = []
    for _, g in genes_df.iterrows():
        zid = str(g["zfin_id"]).strip()
        symbol = str(g["symbol"]).strip() if pd.notna(g["symbol"]) else ""
        if not symbol or not zid:
            continue

        ensembl_id = str(g["ensembl_id"]).strip() if pd.notna(g["ensembl_id"]) and str(g["ensembl_id"]).strip() else None
        if not ensembl_id:
            ensembl_id = ensembl_map.get(zid)
        if ensembl_id and not ensembl_id.startswith("ENSDARG"):
            ensembl_id = None

        alias_symbols = "|".join(alias_by_id.get(zid, []))
        prev_symbols = "|".join(prev_by_id.get(zid, []))

        rows.append({
            "ensembl_id": ensembl_id,
            "symbol": symbol,
            "alias_symbols": alias_symbols,
            "prev_symbols": prev_symbols,
            "gene_type": "",
            "status": "approved",
            "source": "ZFIN",
            "source_id": f"ZFIN:{zid}",
        })

    gene_table = pd.DataFrame(rows)
    symbol_lookup = _build_symbol_lookup(gene_table, source="ZFIN")

    metadata = {
        "species": "zebrafish",
        "download_timestamp": datetime.now(timezone.utc).isoformat(),
        "sources": {
            "zfin_genes": {"url": genes_url, "sha256": genes_checksum, "rows": len(genes_df)},
            "zfin_aliases": {"url": aliases_url, "sha256": aliases_checksum, "rows": len(aliases_df)},
            "zfin_ensembl": {"url": ensembl_url, "sha256": ensembl_checksum, "rows": len(ensembl_df)},
        },
        "gene_count": len(gene_table),
        "lookup_count": len(symbol_lookup),
    }

    _save_reference(ref_dir, gene_table, symbol_lookup, metadata)
    logger.info("Built zebrafish reference: %d genes, %d lookup entries", len(gene_table), len(symbol_lookup))
```

Also add the import for `defaultdict` at top of file:

```python
from collections import defaultdict
```

(Check it's not already imported — at time of writing `references.py` does not import it.)

- [ ] **Step 2.4: Add dispatch in `build_reference`**

In `src/stangene/references.py`, modify the dispatch chain inside `build_reference()` (currently at lines 60-67). Add an `elif` for zebrafish:

```python
    elif config.name == "rat":
        _build_rat_reference(config, ref_dir)
    elif config.name == "zebrafish":
        _build_zebrafish_reference(config, ref_dir)
    else:
        raise ValueError(f"No reference builder for species: {species}")
```

- [ ] **Step 2.5: Run tests to verify they pass**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k zebrafish -v`
Expected: All 3 zebrafish tests PASS.

Run the full suite:
Run: `cd /scratch/users/chensj16/projects/stangene && pytest -x -q`
Expected: No regression.

- [ ] **Step 2.6: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/references.py tests/test_references.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
feat: add zebrafish reference builder using ZFIN

Parses ZFIN gene list, aliases (PREVIOUS NAME vs ALIAS), and
ensembl_1_to_1 mapping into the canonical gene_table format.
EOF
)"
```

---

## Task 3: Fruit Fly (FlyBase) Reference Builder

**Files:**
- Modify: `src/stangene/references.py` — add `_build_fruitfly_reference()`, dispatch, and gzip handling
- Test: `tests/test_references.py`

**Note on gzip:** FlyBase files are gzipped (`.gz`). We need `gzip.decompress` to read them. This is stdlib, no new dependency.

- [ ] **Step 3.1: Write failing tests for fruit fly builder**

Append to `tests/test_references.py`:

```python
# ---------------------------------------------------------------------------
# Fruit fly (FlyBase) tests
# ---------------------------------------------------------------------------

@pytest.fixture
def mock_flybase_gene_map_data():
    """Minimal FlyBase fbgn_annotation_ID.tsv format (with ## header, tab-separated)."""
    # Real file has ## comment lines then column headers:
    # ##gene_symbol  organism_abbreviation  primary_FBgn#  secondary_FBgn#(s)  annotation_ID  secondary_annotation_ID(s)
    return (
        "## fbgn_annotation_ID.tsv\n"
        "## generated: 2024-01-01\n"
        "##\n"
        "##gene_symbol\torganism_abbreviation\tprimary_FBgn#\tsecondary_FBgn#(s)\tannotation_ID\tsecondary_annotation_ID(s)\n"
        "w\tDmel\tFBgn0003996\tFBgn0000058,FBgn0000083\tCG2759\t\n"
        "Nos\tDmel\tFBgn0011676\t\tCG6713\t\n"
        "Adh\tDmel\tFBgn0000055\t\tCG3481\t\n"
    )


@pytest.fixture
def mock_flybase_synonyms_data():
    """Minimal FlyBase fb_synonym format (with ## header)."""
    # Real file: primary_FBid, organism_abbreviation, current_symbol, current_fullname, fullname_synonym(s), symbol_synonym(s)
    return (
        "## fb_synonym.tsv\n"
        "##\n"
        "##primary_FBid\torganism_abbreviation\tcurrent_symbol\tcurrent_fullname\tfullname_synonym(s)\tsymbol_synonym(s)\n"
        "FBgn0003996\tDmel\tw\twhite\twhite gene\tw[+],white protein,CG2759\n"
        "FBgn0011676\tDmel\tNos\tNitric oxide synthase\t\tdNOS,NOS1\n"
    )


def test_build_fruitfly_creates_files(ref_dir, mock_flybase_gene_map_data, mock_flybase_synonyms_data):
    import gzip as gz
    def mock_download(url):
        if "fbgn_annotation_ID" in url:
            return gz.compress(mock_flybase_gene_map_data.encode("utf-8"))
        elif "synonym" in url:
            return gz.compress(mock_flybase_synonyms_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("fruit_fly", reference_dir=ref_dir)

    fly_dir = os.path.join(ref_dir, "fruit_fly")
    assert os.path.exists(os.path.join(fly_dir, "gene_table.parquet"))
    assert os.path.exists(os.path.join(fly_dir, "symbol_lookup.parquet"))


def test_build_fruitfly_gene_table(ref_dir, mock_flybase_gene_map_data, mock_flybase_synonyms_data):
    import gzip as gz
    def mock_download(url):
        if "fbgn_annotation_ID" in url:
            return gz.compress(mock_flybase_gene_map_data.encode("utf-8"))
        elif "synonym" in url:
            return gz.compress(mock_flybase_synonyms_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("fruit_fly", reference_dir=ref_dir)

    ref = load_reference("fruit_fly", reference_dir=ref_dir)
    gt = ref["gene_table"]

    w = gt[gt["symbol"] == "w"]
    assert len(w) == 1
    # FlyBase primary gene ID goes into ensembl_id slot (our "primary gene ID" field)
    assert w.iloc[0]["ensembl_id"] == "FBgn0003996"
    assert w.iloc[0]["source_id"] == "FlyBase:FBgn0003996"
    assert w.iloc[0]["source"] == "FlyBase"
    # secondary_FBgn# are prev_symbols (old IDs for the same gene)
    assert "FBgn0000058" in w.iloc[0]["prev_symbols"]
    assert "FBgn0000083" in w.iloc[0]["prev_symbols"]


def test_build_fruitfly_symbol_lookup(ref_dir, mock_flybase_gene_map_data, mock_flybase_synonyms_data):
    import gzip as gz
    def mock_download(url):
        if "fbgn_annotation_ID" in url:
            return gz.compress(mock_flybase_gene_map_data.encode("utf-8"))
        elif "synonym" in url:
            return gz.compress(mock_flybase_synonyms_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("fruit_fly", reference_dir=ref_dir)

    ref = load_reference("fruit_fly", reference_dir=ref_dir)
    sl = ref["symbol_lookup"]

    # Approved symbol
    w_approved = sl[(sl["lookup_string"] == "w") & (sl["lookup_type"] == "approved_symbol")]
    assert len(w_approved) == 1
    assert w_approved.iloc[0]["ensembl_id"] == "FBgn0003996"

    # symbol_synonym from synonyms file → alias_symbol
    dnos_alias = sl[(sl["lookup_string"] == "dNOS") & (sl["lookup_type"] == "alias_symbol")]
    assert len(dnos_alias) == 1
    assert dnos_alias.iloc[0]["ensembl_id"] == "FBgn0011676"

    # secondary_FBgn# from gene_map → prev_symbol (by FBgn)
    old_fbgn_prev = sl[(sl["lookup_string"] == "FBgn0000058") & (sl["lookup_type"] == "prev_symbol")]
    assert len(old_fbgn_prev) == 1
```

- [ ] **Step 3.2: Run tests to verify they fail**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k fruitfly -v`
Expected: FAIL with `ValueError: No reference builder for species: fruit_fly`.

- [ ] **Step 3.3: Implement `_build_fruitfly_reference`**

Add to `src/stangene/references.py`. First, add `import gzip` near the top of the file (after `import io`):

```python
import gzip
```

Then add the builder function after `_build_zebrafish_reference`:

```python
def _build_fruitfly_reference(config, ref_dir: str) -> None:
    """Build fruit fly reference from FlyBase gene annotation + synonyms files."""
    map_url = config.reference_sources["flybase_gene_map"]["url"]
    syn_url = config.reference_sources["flybase_synonyms"]["url"]

    map_raw = _download_file(map_url)
    syn_raw = _download_file(syn_url)

    # Decompress gzip
    map_data = gzip.decompress(map_raw)
    syn_data = gzip.decompress(syn_raw)

    map_checksum = hashlib.sha256(map_raw).hexdigest()
    syn_checksum = hashlib.sha256(syn_raw).hexdigest()

    # FlyBase files have ## comment lines at top, then a ##-prefixed header line
    def _read_flybase_tsv(data: bytes) -> pd.DataFrame:
        lines = data.decode("utf-8", errors="replace").split("\n")
        header_idx = None
        for i, line in enumerate(lines):
            if line.startswith("##") and "\t" in line and not line.startswith("## "):
                header_idx = i
                break
        if header_idx is None:
            raise ValueError("FlyBase TSV header line (starting with ##) not found")
        header = lines[header_idx].lstrip("#").strip().split("\t")
        data_lines = [l for l in lines[header_idx + 1:] if l.strip() and not l.startswith("#")]
        df = pd.DataFrame(
            [line.split("\t") for line in data_lines],
            columns=header,
        )
        return df

    map_df = _read_flybase_tsv(map_data)
    syn_df = _read_flybase_tsv(syn_data)

    # Column names from the map file (after stripping leading '#')
    # gene_symbol, organism_abbreviation, primary_FBgn#, secondary_FBgn#(s), annotation_ID, secondary_annotation_ID(s)
    sym_col = next(c for c in map_df.columns if "gene_symbol" in c)
    primary_col = next(c for c in map_df.columns if "primary_FBgn" in c)
    secondary_col = next((c for c in map_df.columns if "secondary_FBgn" in c), None)

    # Filter to Dmel only (some files include other Drosophila species)
    if "organism_abbreviation" in map_df.columns:
        map_df = map_df[map_df["organism_abbreviation"] == "Dmel"]

    # From synonyms file: primary_FBid, current_symbol, current_fullname, fullname_synonym(s), symbol_synonym(s)
    syn_fbgn_col = next(c for c in syn_df.columns if "primary_FBid" in c or "primary_FBgn" in c)
    syn_symbol_col = next(c for c in syn_df.columns if "symbol_synonym" in c)
    if "organism_abbreviation" in syn_df.columns:
        syn_df = syn_df[syn_df["organism_abbreviation"] == "Dmel"]

    # Build FBgn → list of symbol synonyms
    syn_by_fbgn = {}
    for _, r in syn_df.iterrows():
        fbgn = str(r[syn_fbgn_col]).strip()
        raw = str(r[syn_symbol_col]).strip() if pd.notna(r[syn_symbol_col]) else ""
        syns = [s.strip() for s in raw.split(",") if s.strip()] if raw else []
        if fbgn:
            syn_by_fbgn[fbgn] = syns

    rows = []
    for _, m in map_df.iterrows():
        symbol = str(m[sym_col]).strip() if pd.notna(m[sym_col]) else ""
        fbgn = str(m[primary_col]).strip() if pd.notna(m[primary_col]) else ""
        if not symbol or not fbgn.startswith("FBgn"):
            continue

        # secondary FBgn# are "previous IDs" for the same gene
        prev_fbgns = []
        if secondary_col and pd.notna(m[secondary_col]):
            raw_sec = str(m[secondary_col]).strip()
            prev_fbgns = [s.strip() for s in raw_sec.split(",") if s.strip().startswith("FBgn")]

        alias_syms = syn_by_fbgn.get(fbgn, [])

        rows.append({
            "ensembl_id": fbgn,  # FlyBase FBgn is the primary gene ID
            "symbol": symbol,
            "alias_symbols": "|".join(alias_syms),
            "prev_symbols": "|".join(prev_fbgns),
            "gene_type": "",
            "status": "approved",
            "source": "FlyBase",
            "source_id": f"FlyBase:{fbgn}",
        })

    gene_table = pd.DataFrame(rows)
    symbol_lookup = _build_symbol_lookup(gene_table, source="FlyBase")

    metadata = {
        "species": "fruit_fly",
        "download_timestamp": datetime.now(timezone.utc).isoformat(),
        "sources": {
            "flybase_gene_map": {"url": map_url, "sha256": map_checksum, "rows": len(map_df)},
            "flybase_synonyms": {"url": syn_url, "sha256": syn_checksum, "rows": len(syn_df)},
        },
        "gene_count": len(gene_table),
        "lookup_count": len(symbol_lookup),
    }

    _save_reference(ref_dir, gene_table, symbol_lookup, metadata)
    logger.info("Built fruit fly reference: %d genes, %d lookup entries", len(gene_table), len(symbol_lookup))
```

- [ ] **Step 3.4: Add dispatch in `build_reference`**

Update the dispatch chain in `build_reference()`:

```python
    elif config.name == "zebrafish":
        _build_zebrafish_reference(config, ref_dir)
    elif config.name == "fruit_fly":
        _build_fruitfly_reference(config, ref_dir)
    else:
        raise ValueError(f"No reference builder for species: {species}")
```

- [ ] **Step 3.5: Run tests to verify they pass**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k fruitfly -v`
Expected: All 3 fruit fly tests PASS.

Run full suite:
Run: `cd /scratch/users/chensj16/projects/stangene && pytest -x -q`
Expected: No regression.

- [ ] **Step 3.6: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/references.py tests/test_references.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
feat: add fruit fly reference builder using FlyBase

Parses FlyBase fbgn_annotation_ID.tsv.gz + fb_synonym.tsv.gz.
FBgn stored as ensembl_id (primary gene ID slot); secondary FBgns
become prev_symbols; symbol synonyms become alias_symbols.
EOF
)"
```

---

## Task 4: C. elegans (WormBase) Reference Builder

**Files:**
- Modify: `src/stangene/references.py` — add `_build_celegans_reference()` and dispatch
- Test: `tests/test_references.py`

- [ ] **Step 4.1: Write failing tests for C. elegans builder**

Append to `tests/test_references.py`:

```python
# ---------------------------------------------------------------------------
# C. elegans (WormBase) tests
# ---------------------------------------------------------------------------

@pytest.fixture
def mock_wormbase_gene_ids_data():
    """Minimal WormBase geneIDs.txt.gz format (no header, CSV)."""
    # Format: taxon_id, WBGene, public_name, sequence_name, status, biotype
    return (
        "6239,WBGene00000001,aap-1,Y110A7A.10,Live,protein_coding_gene\n"
        "6239,WBGene00000002,aat-1,F27C8.1,Live,protein_coding_gene\n"
        "6239,WBGene00099999,oldgene,D1234.5,Dead,protein_coding_gene\n"
    )


@pytest.fixture
def mock_wormbase_other_ids_data():
    """Minimal WormBase geneOtherIDs.txt.gz format (no header, TSV)."""
    # Format: WBGene, public_name, sequence_name, other_names (space-separated), other_ids
    return (
        "WBGene00000001\taap-1\tY110A7A.10\taap1 aap_1\t\n"
        "WBGene00000002\taat-1\tF27C8.1\taat1\t\n"
    )


def test_build_celegans_creates_files(ref_dir, mock_wormbase_gene_ids_data, mock_wormbase_other_ids_data):
    import gzip as gz
    def mock_download(url):
        if "geneIDs" in url and "Other" not in url:
            return gz.compress(mock_wormbase_gene_ids_data.encode("utf-8"))
        elif "geneOtherIDs" in url:
            return gz.compress(mock_wormbase_other_ids_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("c_elegans", reference_dir=ref_dir)

    ce_dir = os.path.join(ref_dir, "c_elegans")
    assert os.path.exists(os.path.join(ce_dir, "gene_table.parquet"))
    assert os.path.exists(os.path.join(ce_dir, "symbol_lookup.parquet"))


def test_build_celegans_gene_table(ref_dir, mock_wormbase_gene_ids_data, mock_wormbase_other_ids_data):
    import gzip as gz
    def mock_download(url):
        if "geneIDs" in url and "Other" not in url:
            return gz.compress(mock_wormbase_gene_ids_data.encode("utf-8"))
        elif "geneOtherIDs" in url:
            return gz.compress(mock_wormbase_other_ids_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("c_elegans", reference_dir=ref_dir)

    ref = load_reference("c_elegans", reference_dir=ref_dir)
    gt = ref["gene_table"]

    aap1 = gt[gt["symbol"] == "aap-1"]
    assert len(aap1) == 1
    assert aap1.iloc[0]["ensembl_id"] == "WBGene00000001"
    assert aap1.iloc[0]["source_id"] == "WormBase:WBGene00000001"
    assert aap1.iloc[0]["status"] == "approved"
    assert aap1.iloc[0]["gene_type"] == "protein_coding_gene"

    # "Dead" → withdrawn
    old = gt[gt["symbol"] == "oldgene"]
    assert len(old) == 1
    assert old.iloc[0]["status"] == "withdrawn"


def test_build_celegans_symbol_lookup(ref_dir, mock_wormbase_gene_ids_data, mock_wormbase_other_ids_data):
    import gzip as gz
    def mock_download(url):
        if "geneIDs" in url and "Other" not in url:
            return gz.compress(mock_wormbase_gene_ids_data.encode("utf-8"))
        elif "geneOtherIDs" in url:
            return gz.compress(mock_wormbase_other_ids_data.encode("utf-8"))
        return b""

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("c_elegans", reference_dir=ref_dir)

    ref = load_reference("c_elegans", reference_dir=ref_dir)
    sl = ref["symbol_lookup"]

    # Approved symbol (public_name)
    approved = sl[(sl["lookup_string"] == "aap-1") & (sl["lookup_type"] == "approved_symbol")]
    assert len(approved) == 1

    # Sequence name as alias
    seq_alias = sl[(sl["lookup_string"] == "Y110A7A.10") & (sl["lookup_type"] == "alias_symbol")]
    assert len(seq_alias) == 1

    # Other names (from geneOtherIDs) as alias
    aap1_alias = sl[(sl["lookup_string"] == "aap1") & (sl["lookup_type"] == "alias_symbol")]
    assert len(aap1_alias) == 1
```

- [ ] **Step 4.2: Run tests to verify they fail**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k celegans -v`
Expected: FAIL with `ValueError: No reference builder for species: c_elegans`.

- [ ] **Step 4.3: Implement `_build_celegans_reference`**

Add to `src/stangene/references.py`:

```python
def _build_celegans_reference(config, ref_dir: str) -> None:
    """Build C. elegans reference from WormBase geneIDs + geneOtherIDs files."""
    ids_url = config.reference_sources["wormbase_gene_ids"]["url"]
    other_url = config.reference_sources["wormbase_other_ids"]["url"]

    ids_raw = _download_file(ids_url)
    other_raw = _download_file(other_url)

    ids_data = gzip.decompress(ids_raw)
    other_data = gzip.decompress(other_raw)

    ids_checksum = hashlib.sha256(ids_raw).hexdigest()
    other_checksum = hashlib.sha256(other_raw).hexdigest()

    # geneIDs.txt is CSV (not TSV): taxon_id, WBGene, public_name, sequence_name, status, biotype
    ids_df = pd.read_csv(
        io.BytesIO(ids_data), sep=",", header=None,
        names=["taxon_id", "wbgene", "public_name", "sequence_name", "status", "biotype"],
        low_memory=False, dtype=str,
    )

    # geneOtherIDs.txt is TSV: WBGene, public_name, sequence_name, other_names, other_ids
    other_df = pd.read_csv(
        io.BytesIO(other_data), sep="\t", header=None,
        names=["wbgene", "public_name", "sequence_name", "other_names", "other_ids"],
        low_memory=False, dtype=str,
    )

    other_by_wb = {}
    for _, r in other_df.iterrows():
        wb = str(r["wbgene"]).strip()
        raw = str(r["other_names"]).strip() if pd.notna(r["other_names"]) else ""
        others = [s.strip() for s in raw.split(" ") if s.strip()] if raw else []
        if wb:
            other_by_wb[wb] = others

    rows = []
    for _, g in ids_df.iterrows():
        wb = str(g["wbgene"]).strip() if pd.notna(g["wbgene"]) else ""
        public = str(g["public_name"]).strip() if pd.notna(g["public_name"]) else ""
        seq = str(g["sequence_name"]).strip() if pd.notna(g["sequence_name"]) else ""
        raw_status = str(g["status"]).strip() if pd.notna(g["status"]) else ""
        biotype = str(g["biotype"]).strip() if pd.notna(g["biotype"]) else ""

        if not wb or not wb.startswith("WBGene"):
            continue

        symbol = public if public else seq
        if not symbol:
            continue

        status = "approved" if raw_status.lower() == "live" else "withdrawn"

        # Aliases: sequence_name (if differs from symbol) + other_names
        aliases = []
        if seq and seq != symbol:
            aliases.append(seq)
        aliases.extend(other_by_wb.get(wb, []))

        rows.append({
            "ensembl_id": wb,  # WBGene is the primary gene ID
            "symbol": symbol,
            "alias_symbols": "|".join(aliases),
            "prev_symbols": "",
            "gene_type": biotype,
            "status": status,
            "source": "WormBase",
            "source_id": f"WormBase:{wb}",
        })

    gene_table = pd.DataFrame(rows)
    symbol_lookup = _build_symbol_lookup(gene_table, source="WormBase")

    metadata = {
        "species": "c_elegans",
        "download_timestamp": datetime.now(timezone.utc).isoformat(),
        "sources": {
            "wormbase_gene_ids": {"url": ids_url, "sha256": ids_checksum, "rows": len(ids_df)},
            "wormbase_other_ids": {"url": other_url, "sha256": other_checksum, "rows": len(other_df)},
        },
        "gene_count": len(gene_table),
        "lookup_count": len(symbol_lookup),
    }

    _save_reference(ref_dir, gene_table, symbol_lookup, metadata)
    logger.info("Built C. elegans reference: %d genes, %d lookup entries", len(gene_table), len(symbol_lookup))
```

- [ ] **Step 4.4: Add dispatch in `build_reference`**

```python
    elif config.name == "fruit_fly":
        _build_fruitfly_reference(config, ref_dir)
    elif config.name == "c_elegans":
        _build_celegans_reference(config, ref_dir)
    else:
        raise ValueError(f"No reference builder for species: {species}")
```

- [ ] **Step 4.5: Run tests to verify they pass**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k celegans -v`
Expected: All 3 C. elegans tests PASS.

Run full suite:
Run: `cd /scratch/users/chensj16/projects/stangene && pytest -x -q`
Expected: No regression.

- [ ] **Step 4.6: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/references.py tests/test_references.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
feat: add C. elegans reference builder using WormBase

Parses geneIDs.txt.gz (CSV) + geneOtherIDs.txt.gz (TSV).
WBGene stored as ensembl_id; public_name is symbol;
sequence_name + other_names become aliases; Live/Dead → approved/withdrawn.
EOF
)"
```

---

## Task 5: Ensembl BioMart Builder + 4 Tier 2 Primates

**Files:**
- Modify: `src/stangene/references.py` — add `_build_ensembl_biomart_reference()` and dispatch for 4 species
- Test: `tests/test_references.py`

- [ ] **Step 5.1: Write failing tests for BioMart builder (cynomolgus)**

Append to `tests/test_references.py`:

```python
# ---------------------------------------------------------------------------
# Ensembl BioMart (Tier 2: cynomolgus, rhesus, marmoset, mouse_lemur) tests
# ---------------------------------------------------------------------------

@pytest.fixture
def mock_biomart_cynomolgus_data():
    """Minimal Ensembl BioMart TSV response (header present, '' for missing).

    BioMart returns multiple rows per gene if it has multiple synonyms.
    Columns: Gene stable ID, Gene name, Gene Synonym, Gene type
    """
    return (
        "Gene stable ID\tGene name\tGene Synonym\tGene type\n"
        "ENSMFAG00000001234\tTP53\tLFS1\tprotein_coding\n"
        "ENSMFAG00000001234\tTP53\tp53\tprotein_coding\n"
        "ENSMFAG00000005678\tBRCA1\t\tprotein_coding\n"
        "ENSMFAG00000009999\t\t\tprotein_coding\n"  # gene with no symbol
    )


def test_build_cynomolgus_creates_files(ref_dir, mock_biomart_cynomolgus_data):
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = mock_biomart_cynomolgus_data.encode("utf-8")
        build_reference("cynomolgus", reference_dir=ref_dir)

    cyno_dir = os.path.join(ref_dir, "cynomolgus")
    assert os.path.exists(os.path.join(cyno_dir, "gene_table.parquet"))
    assert os.path.exists(os.path.join(cyno_dir, "symbol_lookup.parquet"))


def test_build_cynomolgus_gene_table(ref_dir, mock_biomart_cynomolgus_data):
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = mock_biomart_cynomolgus_data.encode("utf-8")
        build_reference("cynomolgus", reference_dir=ref_dir)

    ref = load_reference("cynomolgus", reference_dir=ref_dir)
    gt = ref["gene_table"]

    tp53 = gt[gt["symbol"] == "TP53"]
    assert len(tp53) == 1
    assert tp53.iloc[0]["ensembl_id"] == "ENSMFAG00000001234"
    assert tp53.iloc[0]["source_id"] == "Ensembl:ENSMFAG00000001234"
    assert tp53.iloc[0]["source"] == "Ensembl"
    # Multiple rows for same gene should collapse; synonyms pipe-joined in alias_symbols
    assert "LFS1" in tp53.iloc[0]["alias_symbols"]
    assert "p53" in tp53.iloc[0]["alias_symbols"]

    # Gene with no symbol should still appear (symbol empty)
    no_sym = gt[gt["ensembl_id"] == "ENSMFAG00000009999"]
    assert len(no_sym) == 1
    assert no_sym.iloc[0]["symbol"] == ""


def test_build_cynomolgus_symbol_lookup_skips_empty(ref_dir, mock_biomart_cynomolgus_data):
    """Genes with no symbol should NOT appear in symbol_lookup as approved_symbol."""
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = mock_biomart_cynomolgus_data.encode("utf-8")
        build_reference("cynomolgus", reference_dir=ref_dir)

    ref = load_reference("cynomolgus", reference_dir=ref_dir)
    sl = ref["symbol_lookup"]

    # ENSMFAG00000009999 has no symbol — should not leak ensembl_id into lookup
    for _, row in sl.iterrows():
        assert row["lookup_string"] != "ENSMFAG00000009999"


def test_build_rhesus_creates_files(ref_dir, mock_biomart_cynomolgus_data):
    """Smoke test: rhesus also uses the BioMart builder."""
    # Re-use cynomolgus fixture data (format is identical, just different ID prefix expected in real data)
    data = mock_biomart_cynomolgus_data.replace("ENSMFAG", "ENSMMUG")
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = data.encode("utf-8")
        build_reference("rhesus", reference_dir=ref_dir)

    rhesus_dir = os.path.join(ref_dir, "rhesus")
    assert os.path.exists(os.path.join(rhesus_dir, "gene_table.parquet"))


def test_build_marmoset_creates_files(ref_dir, mock_biomart_cynomolgus_data):
    data = mock_biomart_cynomolgus_data.replace("ENSMFAG", "ENSCJAG")
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = data.encode("utf-8")
        build_reference("marmoset", reference_dir=ref_dir)

    marm_dir = os.path.join(ref_dir, "marmoset")
    assert os.path.exists(os.path.join(marm_dir, "gene_table.parquet"))


def test_build_mouse_lemur_creates_files(ref_dir, mock_biomart_cynomolgus_data):
    data = mock_biomart_cynomolgus_data.replace("ENSMFAG", "ENSMICG")
    with patch("stangene.references._download_file") as mock_dl:
        mock_dl.return_value = data.encode("utf-8")
        build_reference("mouse_lemur", reference_dir=ref_dir)

    lemur_dir = os.path.join(ref_dir, "mouse_lemur")
    assert os.path.exists(os.path.join(lemur_dir, "gene_table.parquet"))


def test_biomart_uses_dataset_from_config(ref_dir, mock_biomart_cynomolgus_data):
    """Verify the BioMart URL includes the species-specific dataset name."""
    captured_urls = []

    def mock_download(url):
        captured_urls.append(url)
        return mock_biomart_cynomolgus_data.encode("utf-8")

    with patch("stangene.references._download_file", side_effect=mock_download):
        build_reference("marmoset", reference_dir=ref_dir)

    assert any("cjacchus_gene_ensembl" in u for u in captured_urls)
```

- [ ] **Step 5.2: Run tests to verify they fail**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k "cynomolgus or rhesus or marmoset or mouse_lemur or biomart" -v`
Expected: FAIL with `ValueError: No reference builder for species: cynomolgus`.

- [ ] **Step 5.3: Implement `_build_ensembl_biomart_reference`**

Add to `src/stangene/references.py`:

```python
def _build_ensembl_biomart_reference(config, ref_dir: str) -> None:
    """Build reference from Ensembl BioMart (Tier 2 species with no dedicated authority).

    Used for cynomolgus macaque, rhesus macaque, common marmoset, and mouse lemur.
    Symbol lookups come from BioMart's external_gene_name + external_synonym attributes.
    No previous_symbols (BioMart doesn't track those). Status hardcoded to "approved".
    """
    import urllib.parse

    src = config.reference_sources["ensembl_biomart"]
    base_url = src["url"]
    dataset = src["dataset"]

    biomart_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="1">'
        f'<Dataset name="{dataset}" interface="default">'
        '<Attribute name="ensembl_gene_id"/>'
        '<Attribute name="external_gene_name"/>'
        '<Attribute name="external_synonym"/>'
        '<Attribute name="gene_biotype"/>'
        '</Dataset></Query>'
    )
    full_url = base_url + urllib.parse.quote(biomart_xml)

    raw_data = _download_file(full_url)
    checksum = hashlib.sha256(raw_data).hexdigest()

    bm_df = pd.read_csv(io.BytesIO(raw_data), sep="\t", low_memory=False, dtype=str)
    bm_df.columns = bm_df.columns.str.strip()

    if len(bm_df) == 0:
        raise RuntimeError(
            f"Ensembl BioMart returned empty result for dataset '{dataset}'. "
            "Check network connectivity and dataset name."
        )

    # BioMart may return different column names depending on Ensembl version
    eid_col = next(c for c in bm_df.columns if "gene stable id" in c.lower() or c.lower() == "ensembl_gene_id")
    sym_col = next(c for c in bm_df.columns if "gene name" in c.lower() or c.lower() == "external_gene_name")
    syn_col = next((c for c in bm_df.columns if "synonym" in c.lower()), None)
    type_col = next((c for c in bm_df.columns if "gene type" in c.lower() or c.lower() == "gene_biotype"), None)

    # Group by ensembl_gene_id (BioMart returns one row per synonym)
    by_eid = {}
    for _, r in bm_df.iterrows():
        eid = str(r[eid_col]).strip() if pd.notna(r[eid_col]) else ""
        if not eid:
            continue
        sym = str(r[sym_col]).strip() if pd.notna(r[sym_col]) else ""
        syn = str(r[syn_col]).strip() if syn_col and pd.notna(r[syn_col]) else ""
        gtype = str(r[type_col]).strip() if type_col and pd.notna(r[type_col]) else ""

        if eid not in by_eid:
            by_eid[eid] = {"symbol": sym, "synonyms": set(), "gene_type": gtype}
        if syn:
            by_eid[eid]["synonyms"].add(syn)
        # Prefer non-empty symbol if first row happened to have an empty one
        if sym and not by_eid[eid]["symbol"]:
            by_eid[eid]["symbol"] = sym

    rows = []
    for eid, info in by_eid.items():
        # A synonym that matches the symbol is not a synonym
        synonyms = sorted(info["synonyms"] - {info["symbol"]})
        rows.append({
            "ensembl_id": eid,
            "symbol": info["symbol"],
            "alias_symbols": "|".join(synonyms),
            "prev_symbols": "",
            "gene_type": info["gene_type"],
            "status": "approved",
            "source": "Ensembl",
            "source_id": f"Ensembl:{eid}",
        })

    gene_table = pd.DataFrame(rows)
    symbol_lookup = _build_symbol_lookup(gene_table, source="Ensembl")

    metadata = {
        "species": config.name,
        "download_timestamp": datetime.now(timezone.utc).isoformat(),
        "sources": {
            "ensembl_biomart": {
                "url": full_url,
                "dataset": dataset,
                "sha256": checksum,
                "rows": len(bm_df),
            },
        },
        "gene_count": len(gene_table),
        "lookup_count": len(symbol_lookup),
    }

    _save_reference(ref_dir, gene_table, symbol_lookup, metadata)
    logger.info("Built %s reference from BioMart: %d genes, %d lookup entries", config.name, len(gene_table), len(symbol_lookup))
```

**Note on `_build_symbol_lookup`:** Re-read lines 107-149 of `references.py`. It already skips rows where `pd.notna(gene["symbol"]) and gene["symbol"]` is false — so genes with empty symbol are correctly excluded from `approved_symbol` lookup entries. No change needed.

Also bump the HTTP timeout for BioMart queries. In `_download_file()` at line 41, the current timeout is 120s. Update to:

```python
def _download_file(url: str) -> bytes:
    """Download a file from a URL and return its contents as bytes."""
    logger.info("Downloading %s", url)
    req = urllib.request.Request(url, headers={"User-Agent": "stangene/0.1.0"})
    # BioMart queries for large datasets can take 3-5 minutes
    with urllib.request.urlopen(req, timeout=300) as resp:
        return resp.read()
```

- [ ] **Step 5.4: Add dispatch for 4 Tier 2 species**

Update `build_reference()`:

```python
    elif config.name == "c_elegans":
        _build_celegans_reference(config, ref_dir)
    elif config.name in ("cynomolgus", "rhesus", "marmoset", "mouse_lemur"):
        _build_ensembl_biomart_reference(config, ref_dir)
    else:
        raise ValueError(f"No reference builder for species: {species}")
```

- [ ] **Step 5.5: Run tests to verify they pass**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest tests/test_references.py -k "cynomolgus or rhesus or marmoset or mouse_lemur or biomart" -v`
Expected: All 7 tests PASS.

Run full suite:
Run: `cd /scratch/users/chensj16/projects/stangene && pytest -x -q`
Expected: No regression; all tests pass.

- [ ] **Step 5.6: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/references.py tests/test_references.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
feat: add Ensembl BioMart builder for 4 Tier 2 primates

Supports cynomolgus macaque, rhesus macaque, common marmoset, mouse lemur.
One shared builder queries BioMart with ensembl_gene_id, external_gene_name,
external_synonym, gene_biotype. Groups multi-row synonyms per gene.
Raise timeout on _download_file to 300s to accommodate BioMart latency.
EOF
)"
```

---

## Task 6: Documentation Update

**Files:**
- Modify: `README.md`
- Modify: `docs/adding-species.md`

- [ ] **Step 6.1: Update the species table in README.md**

Read `README.md` first to locate the species section. Find the current species table (likely has 3 rows: Human/Mouse/Rat with HGNC/MGI/RGD). Replace with the expanded table:

```markdown
| Species | Common name | Authority | Primary ID prefix | Source |
|---------|-------------|-----------|-------------------|--------|
| `human` | Human (*Homo sapiens*) | HGNC | `ENSG` | [hgnc_complete_set.txt](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) |
| `mouse` | Mouse (*Mus musculus*) | MGI + Ensembl BioMart | `ENSMUSG` | MGI markers + MRK_ENSEMBL |
| `rat` | Rat (*Rattus norvegicus*) | RGD | `ENSRNOG` | [GENES_RAT.txt](https://download.rgd.mcw.edu/data_release/RAT/GENES_RAT.txt) |
| `zebrafish` | Zebrafish (*Danio rerio*) | ZFIN | `ENSDARG` | ZFIN genes + aliases |
| `fruit_fly` | Fruit fly (*D. melanogaster*) | FlyBase | `FBgn` | FlyBase annotation + synonyms |
| `c_elegans` | Roundworm (*C. elegans*) | WormBase | `WBGene` | WormBase geneIDs + geneOtherIDs |
| `cynomolgus` | Cynomolgus macaque (*M. fascicularis*) | Ensembl BioMart | `ENSMFAG` | Ensembl |
| `rhesus` | Rhesus macaque (*M. mulatta*) | Ensembl BioMart | `ENSMMUG` | Ensembl |
| `marmoset` | Common marmoset (*C. jacchus*) | Ensembl BioMart | `ENSCJAG` | Ensembl |
| `mouse_lemur` | Mouse lemur (*M. murinus*) | Ensembl BioMart | `ENSMICG` | Ensembl |
```

If the current README has a simpler structure, adapt the replacement to fit. The key is to show all 10 species with their canonical name, authority, and ID prefix.

Also find the quickstart/example section. If it shows only `species="human"` or similar, add a one-line note:

```markdown
> Supported species: `human`, `mouse`, `rat`, `zebrafish`, `fruit_fly`, `c_elegans`, `cynomolgus`, `rhesus`, `marmoset`, `mouse_lemur`.
```

If the README has a feature-classification section, update it to mention that the classifier now recognizes `FBgn` and `WBGene` IDs as genes, in addition to all `ENS*G` Ensembl prefixes.

- [ ] **Step 6.2: Append a Tier 2 BioMart note to docs/adding-species.md**

Append to `docs/adding-species.md`:

```markdown
## Tier 2: Ensembl BioMart (no dedicated authority)

For species without a curated nomenclature authority (e.g., most non-human primates), use the shared `_build_ensembl_biomart_reference()` instead of writing a custom parser.

```python
"my_species": SpeciesConfig(
    name="my_species",
    ensembl_prefix="ENS...G",
    transcript_prefix="ENS...T",
    naming_convention="uppercase",
    reference_sources={
        "ensembl_biomart": {
            "url": "https://www.ensembl.org/biomart/martservice?query=",
            "dataset": "<species_gene_ensembl>",
            "description": "Ensembl BioMart gene table for <species>",
        },
    },
),
```

Then in `build_reference()`, add your species name to the tuple:

```python
elif config.name in ("cynomolgus", "rhesus", "marmoset", "mouse_lemur", "my_species"):
    _build_ensembl_biomart_reference(config, ref_dir)
```

BioMart returns no `previous_symbols` and no `status` — the builder hardcodes `status="approved"`.
```

- [ ] **Step 6.3: Commit**

```bash
cd /scratch/users/chensj16/projects/stangene && git add README.md docs/adding-species.md
cd /scratch/users/chensj16/projects/stangene && git commit -m "$(cat <<'EOF'
docs: expand species table to 10 species; document BioMart builder

- README species table now covers all 10 supported species
- Quickstart notes the canonical species names
- adding-species.md explains Tier 2 (Ensembl BioMart) shortcut
EOF
)"
```

---

## Final Verification

- [ ] **Step F.1: Full test run**

Run: `cd /scratch/users/chensj16/projects/stangene && pytest -v`
Expected: All tests pass (existing 129 + approximately 31 new = ~160 tests).

- [ ] **Step F.2: Python import smoke test**

Run: `cd /scratch/users/chensj16/projects/stangene && python -c "
from stangene.species import get_species_config
for s in ['human', 'mouse', 'rat', 'zebrafish', 'fruit_fly', 'c_elegans', 'cynomolgus', 'rhesus', 'marmoset', 'mouse_lemur']:
    cfg = get_species_config(s)
    print(f'{s}: {cfg.ensembl_prefix}')
"`

Expected output:
```
human: ENSG
mouse: ENSMUSG
rat: ENSRNOG
zebrafish: ENSDARG
fruit_fly: FBgn
c_elegans: WBGene
cynomolgus: ENSMFAG
rhesus: ENSMMUG
marmoset: ENSCJAG
mouse_lemur: ENSMICG
```

- [ ] **Step F.3: (Optional manual validation) Real build for one Tier 1 and one Tier 2 species**

This is a manual step to validate URLs are correct (mocked tests can't catch URL typos). Run only if network is available:

```bash
cd /scratch/users/chensj16/projects/stangene && python -c "
from stangene.references import build_reference, load_reference
build_reference('zebrafish', force=True)
ref = load_reference('zebrafish')
print(f'Zebrafish: {len(ref[\"gene_table\"])} genes, {len(ref[\"symbol_lookup\"])} lookup entries')
"
cd /scratch/users/chensj16/projects/stangene && python -c "
from stangene.references import build_reference, load_reference
build_reference('cynomolgus', force=True)
ref = load_reference('cynomolgus')
print(f'Cynomolgus: {len(ref[\"gene_table\"])} genes')
"
```

Expected: Each build succeeds and prints a gene count (~30k zebrafish, ~21k cynomolgus). If a URL is broken, this step will reveal it; fix the URL in `species.py` and re-run.

- [ ] **Step F.4: Final commit (if URL fixes were needed)**

If Step F.3 revealed URL issues, commit the fixes:

```bash
cd /scratch/users/chensj16/projects/stangene && git add src/stangene/species.py
cd /scratch/users/chensj16/projects/stangene && git commit -m "fix: correct reference URL after real-build validation"
```

---

## Self-Review (performed)

**1. Spec coverage**
- Zebrafish (Tier 1) → Task 2 ✓
- Fruit fly (Tier 1) → Task 3 ✓
- C. elegans (Tier 1) → Task 4 ✓
- Cynomolgus (Tier 2) → Task 5 ✓
- Rhesus (Tier 2) → Task 5 ✓
- Marmoset (Tier 2) → Task 5 ✓
- Mouse lemur (Tier 2) → Task 5 ✓
- Classification patterns for new prefixes → Task 1 ✓
- `CLASSIFICATION_PATTERNS` generalized → Task 1 ✓
- `_infer_reference_source` updated → Task 1 ✓
- Tests per species → each task ✓
- Documentation → Task 6 ✓

**2. Placeholder scan**
No placeholders. Every step contains concrete code or specific commands.

**3. Type consistency**
- `_build_symbol_lookup(gene_table, source=...)` — used consistently across all 4 new builders with matching source names: "ZFIN", "FlyBase", "WormBase", "Ensembl".
- `gene_table` schema matches across all species: `ensembl_id, symbol, alias_symbols, prev_symbols, gene_type, status, source, source_id`.
- `source_id` prefix convention: `HGNC:`, `MGI:`, `RGD:`, `ZFIN:`, `FlyBase:`, `WormBase:`, `Ensembl:` — consistent.
- `status` values: `"approved"`, `"withdrawn"`, `"provisional"` — consistent.
- BioMart column detection uses `.lower()` fuzzy match (future-proof against header changes in Ensembl releases).

**4. Non-obvious gotchas flagged**
- FlyBase/WormBase store gene IDs (FBgn/WBGene) in the `ensembl_id` column slot. This is a deliberate design choice explained in Key Design Decision #2. Tier 1 (exact_id) matching in `harmonize.py` works because it simply looks up the value in `ensembl_id_set` regardless of prefix.
- `_build_symbol_lookup()` already skips empty symbols (verified by reading lines 107-149 of references.py). No new guards needed.
- `_download_file` timeout bumped 120s → 300s in Task 5 because BioMart queries for primates can take several minutes.

---

## Execution Handoff

**Plan complete and saved to `docs/superpowers/plans/2026-04-23-seven-species-expansion.md`. Two execution options:**

**1. Subagent-Driven (recommended)** — I dispatch a fresh subagent per task, review between tasks, fast iteration.

**2. Inline Execution** — Execute tasks in this session using `superpowers:executing-plans`, batch execution with checkpoints.

**Which approach?**
