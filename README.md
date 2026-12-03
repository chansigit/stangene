# StanGene: Gene identifier harmonization for single-cell transcriptomics datasets

<p align="center">
  <img src="docs/_static/logo.png" alt="StanGene logo" width="200">
</p>

<p align="center">
  <a href="https://github.com/chansigit/stangene/actions/workflows/tests.yml"><img src="https://github.com/chansigit/stangene/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="https://chansigit.github.io/stangene/"><img src="https://img.shields.io/badge/docs-GitHub%20Pages-blue" alt="Documentation"></a>
  <a href="https://github.com/chansigit/stangene/blob/main/LICENSE"><img src="https://img.shields.io/github/license/chansigit/stangene" alt="License"></a>
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/python-3.9%2B-blue?logo=python&logoColor=white" alt="Python 3.9+"></a>
  <a href="https://github.com/chansigit/stangene/stargazers"><img src="https://img.shields.io/github/stars/chansigit/stangene?style=social" alt="GitHub stars"></a>
</p>

Gene identifier harmonization for single-cell transcriptomics datasets.

StanGene maps gene features from individual datasets into a shared canonical gene identity system using a tiered matching cascade. It preserves all original information, tracks mapping provenance, and never silently forces ambiguous mappings.

Designed to be invoked as a Claude Code / Codex skill or used as a standalone Python library and CLI tool.

**Documentation:** https://chansigit.github.io/stangene/

---

## Before & After

A typical 10x Genomics feature table arrives with inconsistent, version-tagged, or Excel-corrupted identifiers. StanGene cleans and standardises everything in one pass:

| Original input | Problem | After harmonization |
|---|---|---|
| `ENSG00000141510.18` | Versioned Ensembl ID | → `ENSG00000141510` · `TP53` · `exact_id` · high |
| `p53` | Alias, not approved symbol | → `ENSG00000141510` · `TP53` · `alias_symbol` · medium |
| `1-Mar` | Excel auto-date corruption | → unmapped · flagged in report |
| `MARCH1` | HGNC-renamed in 2020 | → `ENSG00000145416` · `MARCHF1` · flagged |
| `RP11-532N4.2` | Clone-based name of an old GENCODE release | → `ENSG00000235535` · `TRDN-AS1` · `annotation_name` · medium |
| `CD8a` | Wrong capitalisation | → `ENSG00000153563` · `CD8A` · `exact_symbol` · high |
| `ENSMFAG00000000001` | Non-human Ensembl ID | → matched in cynomolgus reference |
| `CD3_TotalSeqB` | Antibody capture, not a gene | → labeled `non_gene_feature`, passed through |

Every original identifier is preserved. Harmonized identifiers live in new columns — nothing is overwritten.

---

## Workflow

```mermaid
flowchart TD
    Input["Input Dataset\n(.h5ad / .tsv / .csv)"]
    Load["load_features()\nExtract feature metadata"]
    Classify["classify_features()\nTriage: gene vs non-gene"]
    Gene["Gene features"]
    NonGene["Non-gene features\n(antibody, CRISPR, spike-in,\npeaks, transcripts)"]
    NonGeneLabel["Labeled non_gene_feature\nand passed through"]
    LoadRef["load_reference()\nHGNC / MGI / RGD"]
    Harmonize["harmonize()\n6-tier matching cascade"]

    T1["Tier 1\nExact ID\n(high)"]
    T2["Tier 2\nID no version\n(high)"]
    T3["Tier 3\nExact symbol\n(high)"]
    T4["Tier 4\nAlias / prev sym\n(medium)"]
    T5["Tier 5\nAnnotation name\n(medium)"]
    T6["Tier 6\nUnmapped"]
    Excel["Excel date\ndetection"]

    Result["HarmonizationResult"]
    WriteResults["write_results()\nharmonization_table.tsv\n*_harmonized.h5ad"]
    WriteReports["write_reports()\nsummary.json\nconflicts.tsv\nunmapped.tsv\nreport.md"]
    Merge["merge_features()\nstrict / symbol policy"]
    MergeOut["MergeResult\n(merged_table + provenance)"]

    Input --> Load --> Classify
    Classify --> Gene
    Classify --> NonGene --> NonGeneLabel

    Gene --> LoadRef --> Harmonize
    Harmonize --> T1
    Harmonize --> T2
    Harmonize --> T3
    Harmonize --> T4
    Harmonize --> T5
    Harmonize --> T6
    Harmonize --> Excel

    T1 --> Result
    T2 --> Result
    T3 --> Result
    T4 --> Result
    T5 --> Result
    T6 --> Result
    Excel --> Result

    Result --> WriteResults
    Result --> WriteReports
    Result -.->|"optional\nexplicit opt-in"| Merge --> MergeOut

    style Input fill:#e8f4f8,stroke:#2196F3
    style Result fill:#e8f5e9,stroke:#4CAF50
    style MergeOut fill:#e8f5e9,stroke:#4CAF50
    style NonGeneLabel fill:#fff3e0,stroke:#FF9800
    style T1 fill:#c8e6c9,stroke:#388E3C
    style T2 fill:#c8e6c9,stroke:#388E3C
    style T3 fill:#c8e6c9,stroke:#388E3C
    style T4 fill:#fff9c4,stroke:#FBC02D
    style T5 fill:#fff9c4,stroke:#FBC02D
    style T6 fill:#ffcdd2,stroke:#D32F2F
    style Excel fill:#ffcdd2,stroke:#D32F2F
```

---

## Install

### Python package

```bash
pip install git+https://github.com/chansigit/stangene.git

# Or from source with dev dependencies:
git clone https://github.com/chansigit/stangene.git
cd stangene
pip install -e ".[dev]"
```

**Dependencies:** pandas, anndata, pyarrow. Downloads use stdlib `urllib` (no `requests`).

### Claude Code plugin

```
/plugins add chansigit/stangene
```

Once installed, ask Claude to "harmonize genes" or "standardize gene names" and the skill activates automatically.

---

## Quick start

### 1. Reference data (bundled; rebuild only to refresh)

The package ships built references for all 10 species (`src/stangene/data/refs/`), so harmonization works
right after install and this step can be skipped. To refresh a species from its upstream database:

```bash
stangene build-refs --species human       # downloads HGNC (~15 MB)
stangene build-refs --species mouse       # downloads MGI + BioMart (~10 MB)
stangene build-refs --species rat         # downloads RGD (~5 MB)
stangene build-refs --species zebrafish   # downloads ZFIN
stangene build-refs --species fruit_fly   # downloads FlyBase
stangene build-refs --species c_elegans   # downloads WormBase
# Ensembl-only (BioMart) species:
stangene build-refs --species cynomolgus
stangene build-refs --species rhesus
stangene build-refs --species marmoset
stangene build-refs --species mouse_lemur
```

Or from Python:

```python
from stangene import build_reference

# Dedicated nomenclature authorities
for sp in ["human", "mouse", "rat", "zebrafish", "fruit_fly", "c_elegans"]:
    build_reference(sp)

# Ensembl BioMart (no dedicated authority)
for sp in ["cynomolgus", "rhesus", "marmoset", "mouse_lemur"]:
    build_reference(sp)
```

`build-refs` leaves an existing reference alone; add `--force` to download and rebuild it, or
`--reference-dir DIR` to build somewhere else (then pass the same `reference_dir` to `run()`).

For human and mouse the bundle also holds the GENCODE gene names that Tier 5 looks up
(`annotation_names.parquet`). They are built from the gene table and every GENCODE release
(about 2.9 GB of downloads), so rebuild them after rebuilding the gene table:

```python
from stangene.annotation_names import build_annotation_names
build_annotation_names("human", cache_dir="/path/to/gtf/cache")   # also "mouse"
```

### 2. Harmonize a dataset

```python
import stangene

result = stangene.run(
    path="my_data.h5ad",       # or .tsv / .csv / .txt
    species="human",            # or any of: mouse, rat, zebrafish, fruit_fly, c_elegans, cynomolgus, rhesus, marmoset, mouse_lemur
    output_dir="results/",      # where to write reports
    dataset_name="pbmc_10k",    # optional label
)
```

Or via CLI:

```bash
stangene harmonize --input my_data.h5ad --species human --output-dir results/
```

### 3. Review outputs

| File | Contents |
|---|---|
| `harmonization_table.tsv` | Full mapping table, one row per original feature |
| `report.md` | Human-readable markdown report with summary, conflicts, and warnings |
| `summary.json` | Dataset-level statistics as JSON |
| `conflicts.tsv` | Many-to-one collisions, ambiguities, outdated names |
| `unmapped.tsv` | Unmapped features for manual review |
| `*_harmonized.h5ad` | Enriched h5ad with harmonization columns in `adata.var` (if input was h5ad) |

### 4. Single-cell QC preparation

After harmonization, StanGene can generate the boolean masks that feed directly into scanpy/AnnData QC metrics — **no manual gene-list curation needed**.

```python
import stangene
import scanpy as sc

adata = sc.read_h5ad("my_data.h5ad")
result = stangene.run(path="my_data.h5ad", species="human")

# Canonical symbols from the harmonization result
symbols = result.mapping_table["gene_symbol_harmonized"].fillna(
    result.mapping_table["original_feature_name"]
)

# One line per QC metric
adata.var["is_mito"]  = stangene.mito_mask(symbols, "human")   # MT- prefix genes
adata.var["is_hb"]    = stangene.hb_mask(symbols, "human")     # HBA1, HBB, …
adata.var["biotype"]  = result.mapping_table["canonical_biotype"].values

# Feed into scanpy QC
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["is_mito", "is_hb"],
    inplace=True,
)
```

`canonical_biotype` uses a unified 13-category vocabulary (`protein_coding`, `lncRNA`, `pseudogene`, `miRNA`, `rRNA`, …) normalised from HGNC / MGI / RGD / Ensembl / WormBase / ZFIN / FlyBase — the same vocabulary across all 10 supported species.

---

## How it works

### Feature classification

Before harmonization, every feature is classified:

| Pattern | Type |
|---|---|
| `ENSG*` / `ENSMUSG*` / `ENSRNOG*` | `gene` |
| `ENST*` / `ENSMUST*` / `ENSRNOT*` | `transcript` |
| `*_ADT`, `*_HTO`, `*TotalSeq*` | `antibody_capture` |
| `sg-*`, `gRNA-*` | `crispr_guide` |
| `ERCC-*` | `spike_in` |
| `chrN:start-end` | `peak` |
| 10x Cell Ranger labels | Mapped directly (`Gene Expression` -> `gene`, etc.) |
| Anything else | `gene` (default, flagged) |

Non-gene features are labeled `non_gene_feature` and excluded from the matching cascade. They are preserved in the output.

### Matching cascade

Gene features are matched in strict priority order. Once a feature is resolved at a tier, lower tiers are skipped.

| Tier | Strategy | Confidence | Example |
|---|---|---|---|
| 1 | Exact Ensembl gene ID | high | `ENSG00000141510` matches directly |
| 2 | Version-stripped Ensembl ID | high | `ENSG00000141510.18` -> `ENSG00000141510` |
| 3 | Exact approved symbol | high | `TP53` matches HGNC approved symbol |
| 4 | Alias or previous symbol | medium | `p53` matches via HGNC alias for TP53 |
| 5 | Annotation gene name | medium | `RP11-532N4.2` (GENCODE 5-28) -> `TRDN-AS1` |
| 6 | Unmapped | -- | No confident match; preserved as-is |

**Symbol matching is case-insensitive**: exact case is tried first, then uppercase fallback. This ensures `tp53`, `Tp53`, and `TP53` all resolve correctly.

**Tier 5** reads `annotation_names.parquet` (human and mouse): the gene names of every GENCODE release that stood for one Ensembl gene only, that gene being in the reference, and that the reference does not already know as a symbol, alias or previous symbol. It recovers the clone-based names of old annotations (`RP11-...`, `AC013461.1`). A name that stood for two genes, and a gene without a record in the reference, stay unmapped. The match is on the exact name.

**Additional checks at each tier:**
- Withdrawn genes matched at Tier 3 are downgraded to `medium` confidence
- Non-protein-coding gene types are noted in `mapping_notes`
- Excel-corrupted date formats (`1-Mar`, `2-Sep`) are detected and marked unmapped
- Known HGNC-renamed genes (MARCH1->MARCHF1, SEPT2->SEPTIN2, etc.) are flagged

### Output schema

Every feature receives these harmonization columns:

| Column | Description |
|---|---|
| `gene_id_harmonized` | Canonical Ensembl gene ID (or source_id fallback, e.g. `RGD:2003`) |
| `gene_symbol_harmonized` | Official approved symbol |
| `mapping_status` | `exact_id`, `id_no_version`, `exact_symbol`, `alias_symbol`, `previous_symbol`, `annotation_name`, `ambiguous`, `unmapped`, or `non_gene_feature` |
| `mapping_confidence` | `high`, `medium`, `low`, or null |
| `mapping_source` | Which lookup resolved this feature (e.g., `HGNC:approved_symbol`) |
| `mapping_notes` | Warnings, candidate lists, version mismatches |
| `stangene_version` | Version of StanGene that produced the mapping |
| `reference_release` | Timestamp of the reference data used |

Original columns (`original_feature_name`, `original_feature_id`, `original_feature_type`, `feature_id_no_version`) are always preserved.

---

## Detailed API

### Top-level

```python
import stangene

# Full pipeline
result = stangene.run(path, species, output_dir=None, dataset_name=None, reference_dir=None)
# Returns: HarmonizationResult

# In-memory AnnData: no files read or written, rows aligned with adata.var_names
result = stangene.harmonize_anndata(adata, species, reference_dir=None)

# Species
stangene.resolve_species("hs")                    # -> "human"; ValueError on an unknown code
info = stangene.infer_species(names, gene_ids=None)
# {"species": name or None, "confidence": float, "evidence": {...}}; None = undecided, nothing is guessed

# Individual stages
stangene.build_reference(species, reference_dir=None, force=False)
ref = stangene.load_reference(species, reference_dir=None)
ft = stangene.load_features(path, species, dataset_name=None, column_map=None)
ft = stangene.classify_features(ft)
result = stangene.harmonize(ft, ref)

# Reporting
stats = stangene.summary(result)
conflicts = stangene.conflict_report(result)
md_report = stangene.generate_markdown_report(result)
stangene.write_reports(result, output_dir)

# Optional merge
merge_result = stangene.merge_features(result, policy="strict")

# Special gene masks (QC)
mito = stangene.mito_mask(symbols, species)   # mitochondrial genes
hb   = stangene.hb_mask(symbols, species)     # hemoglobin genes

# GENCODE gene names for Tier 5 (human, mouse); writes annotation_names.parquet next to the gene table
from stangene.annotation_names import build_annotation_names
build_annotation_names(species, reference_dir=None, releases=None, cache_dir=None)

# Biotype normalization
stangene.CANONICAL_BIOTYPES                   # frozenset of 13 canonical categories
label = stangene.normalize_biotype(raw, source)  # raw gene_type string → canonical label
```

### `stangene.run()`

Convenience function that chains the full pipeline:

1. `load_features()` -- extract feature metadata from h5ad or TSV
2. `classify_features()` -- triage gene vs. non-gene features
3. `load_reference()` -- load pre-built annotation tables (raises `ReferenceNotFoundError` if not built)
4. `harmonize()` -- run the 6-tier matching cascade
5. `write_results()` + `write_reports()` -- write outputs (if `output_dir` provided)

### `HarmonizationResult`

```python
@dataclass
class HarmonizationResult:
    mapping_table: pd.DataFrame    # full FeatureTable with harmonization columns
    conflicts: pd.DataFrame        # many-to-one collision rows
    stats: dict                    # counts per mapping_status
```

### `MergeResult`

```python
@dataclass
class MergeResult:
    merged_table: pd.DataFrame     # collapsed rows
    provenance: pd.DataFrame       # which originals contributed to each merge
    merge_log: list[str]           # human-readable merge decisions
```

---

## Conservative merge

Merge is **never automatic**. It must be explicitly requested.

```python
from stangene import merge_features

# Strict: only merge rows sharing gene_id_harmonized via Tier 1 or 2 (ID-based)
merge_result = merge_features(result, policy="strict")

# Symbol: also merge Tier 3 (exact approved symbol) matches
merge_result = merge_features(result, policy="symbol")
```

**Never merges:** Tier 4 (alias/previous symbol), Tier 5 (annotation name), ambiguous, unmapped, or non-gene features.

Every merge is recorded in `merge_result.provenance` with the original rows and merge reason, making it fully reversible.

---

## Supported species

| Species | Common name | Authority | Primary ID prefix | Source |
|---|---|---|---|---|
| `human` | Human (*Homo sapiens*) | [HGNC](https://www.genenames.org/) | `ENSG` | ~15 MB |
| `mouse` | Mouse (*Mus musculus*) | [MGI](https://www.informatics.jax.org/) + Ensembl BioMart | `ENSMUSG` | ~10 MB |
| `rat` | Rat (*Rattus norvegicus*) | [RGD](https://rgd.mcw.edu/) | `ENSRNOG` | ~5 MB |
| `zebrafish` | Zebrafish (*Danio rerio*) | [ZFIN](https://zfin.org/) | `ENSDARG` | ZFIN genes + aliases |
| `fruit_fly` | Fruit fly (*D. melanogaster*) | [FlyBase](https://flybase.org/) | `FBgn` | FlyBase annotation + synonyms |
| `c_elegans` | Roundworm (*C. elegans*) | [WormBase](https://wormbase.org/) | `WBGene` | WormBase geneIDs + geneOtherIDs |
| `cynomolgus` | Cynomolgus macaque (*M. fascicularis*) | Ensembl BioMart | `ENSMFAG` | Ensembl |
| `rhesus` | Rhesus macaque (*M. mulatta*) | Ensembl BioMart | `ENSMMUG` | Ensembl |
| `marmoset` | Common marmoset (*C. jacchus*) | Ensembl BioMart | `ENSCJAG` | Ensembl |
| `mouse_lemur` | Mouse lemur (*M. murinus*) | Ensembl BioMart | `ENSMICG` | Ensembl |

### Reference internals

References are stored as:

```
src/stangene/data/refs/<species>/
  gene_table.parquet         # one row per gene
  build_metadata.json        # source URLs, timestamps, checksums
  annotation_names.parquet   # human, mouse: GENCODE gene name -> gene (Tier 5)
  annotation_names.json      # the GENCODE releases read, their checksums, counts
```

`gene_table` columns: `ensembl_id`, `symbol`, `alias_symbols`, `prev_symbols`, `gene_type`, `canonical_biotype`, `status`, `source`, `source_id`

`annotation_names` columns: `name`, `ensembl_id`, `first_release`, `last_release`. Human: 21,737 names from GENCODE 5-50; mouse: 55,441 from M1-M39.

`symbol_lookup` is not stored: `load_reference()` derives it from `gene_table`. Its columns: `lookup_string`, `lookup_string_upper`, `ensembl_id`, `source_id`, `lookup_type`, `source`

---

## Conflict detection

The conflict report (`conflicts.tsv`) and markdown report (`report.md`) flag:

| Conflict type | Description |
|---|---|
| `many_to_one` | Multiple original features map to the same canonical gene ID |
| `unmapped` | Feature could not be matched to any reference gene |
| `ambiguous` | Feature matched multiple candidate genes |
| `outdated_name` | Feature resolved via a previous symbol (likely renamed) |

Additionally, the report detects:
- **Excel date artifacts:** Gene names corrupted by spreadsheet auto-formatting (`1-Mar`, `2-Sep`)
- **Known Excel-renamed genes:** Symbols renamed by HGNC in 2020 (e.g., MARCH1->MARCHF1, SEPT2->SEPTIN2)

---

## Input formats

### h5ad (primary)

Reads `adata.var` metadata. Extracts `gene_ids`, `feature_types`, and `genome` columns if present. Does **not** load the expression matrix.

When writing results, harmonization columns are added to `adata.var` in a new `*_harmonized.h5ad` file. Original `var_names` are never overwritten.

### TSV / CSV / TXT

Reads the table and auto-detects common column names:

| Detected column name | Maps to |
|---|---|
| `gene`, `gene_name`, `feature_name`, `gene_symbol`, `symbol` | `original_feature_name` |
| `gene_id`, `gene_ids`, `ensembl_id`, `ensembl_gene_id`, `feature_id` | `original_feature_id` |
| `feature_types`, `feature_type` | `original_feature_type` |

If no column names are recognized, the first column is used as `original_feature_name`.

Or pass an explicit `column_map`:

```python
ft = stangene.load_features(
    "features.tsv",
    species="human",
    column_map={"my_gene_col": "original_feature_name", "my_id_col": "original_feature_id"},
)
```

File extension determines the delimiter: `.tsv`/`.txt` = tab, `.csv` = comma.

---

## Design principles

1. **Never destroy original information.** All original identifiers are preserved. Harmonized identifiers live in separate columns.
2. **Stable IDs over symbols.** Ensembl gene IDs are the canonical key. Gene symbols are a display layer.
3. **Separate identity from display.** `gene_id_harmonized` (identity) and `gene_symbol_harmonized` (display) are distinct.
4. **Within-species only.** Cross-species linkage via orthology is a separate concern, not conflated with name harmonization.
5. **Conservative by default.** An explicit `ambiguous` or `unmapped` is always better than an incorrect forced mapping.
6. **Full traceability.** Every mapping records its tier, confidence, source, and notes.

---

## Adding a new species

1. Add a `SpeciesConfig` entry in `src/stangene/species.py` with the species' Ensembl prefix, naming convention, and reference source URLs.
2. Add classification patterns if needed (e.g., new Ensembl prefix patterns for both gene and transcript IDs).
3. Implement a `_build_<species>_reference()` function in `references.py` that downloads source files, builds `gene_table` and `symbol_lookup` DataFrames, and calls `_save_reference()`.
4. Add the dispatch to `build_reference()`.

See the [rat (RGD) implementation](src/stangene/references.py) for a complete example.

---

## Testing

```bash
# Run unit tests (fast, no network)
python -m pytest tests/ --ignore=tests/test_pbmc3k.py -v

# Run integration tests with real data (requires network + scanpy)
python -m pytest tests/test_pbmc3k.py -v

# Run all tests
python -m pytest tests/ -v
```

350 unit tests + integration tests covering: species config (human/mouse/rat/zebrafish/fruit_fly/c_elegans/cynomolgus/rhesus/marmoset/mouse_lemur), feature classification, I/O adapters (h5ad/TSV/CSV/TXT), reference building (HGNC/MGI/RGD/ZFIN/FlyBase/WormBase/Ensembl BioMart), all 6 harmonization tiers (including the GENCODE annotation names and non-Ensembl FBgn/WBGene IDs), building the annotation-name table, species inference, in-memory AnnData harmonization, case-insensitive matching, Excel corruption detection, withdrawn gene handling, conservative merge, markdown reporting, empty input handling, canonical biotype normalization (all sources + integration across all 10 species), and end-to-end integration on the 10x pbmc3k dataset.

---

## Project structure

```
stangene/
├── pyproject.toml
├── README.md
├── LICENSE                      # MIT
├── skill.md                     # Claude Code skill definition
├── .readthedocs.yaml            # Read the Docs config
├── src/stangene/
│   ├── __init__.py              # public API: run(), re-exports
│   ├── __main__.py              # CLI: harmonize, build-refs
│   ├── species.py               # SpeciesConfig, classification patterns, Excel lists
│   ├── classify.py              # classify_features()
│   ├── io.py                    # load_features(), write_results()
│   ├── references.py            # build_reference(), load_reference()
│   ├── annotation_names.py      # build_annotation_names(): GENCODE gene names for Tier 5
│   ├── infer.py                 # infer_species() — deterministic species inference
│   ├── harmonize.py             # harmonize(), HarmonizationResult
│   ├── merge.py                 # merge_features(), MergeResult
│   ├── report.py                # summary(), conflict_report(), generate_markdown_report(), write_reports()
│   ├── mito.py                  # mito_mask() — species-aware mitochondrial gene detection
│   ├── hb.py                    # hb_mask() — species-aware hemoglobin gene detection
│   ├── biotype.py               # CANONICAL_BIOTYPES, normalize_biotype()
│   ├── _logging.py              # structured logging
│   └── data/refs/<species>/     # bundled references (gene_table, build_metadata, annotation_names)
├── tests/
│   ├── conftest.py              # shared mock fixtures
│   ├── test_species.py
│   ├── test_classify.py
│   ├── test_io.py
│   ├── test_references.py
│   ├── test_harmonize.py
│   ├── test_harmonize_anndata.py
│   ├── test_annotation_names.py
│   ├── test_infer_species.py
│   ├── test_resolve_species.py
│   ├── test_mito_mask.py
│   ├── test_hb_mask.py
│   ├── test_biotype.py
│   ├── test_merge.py
│   ├── test_report.py
│   ├── test_markdown_report.py
│   ├── test_edge_cases.py
│   ├── test_run.py
│   └── test_pbmc3k.py           # integration test on real 10x data
├── docs/                        # Sphinx docs (GitHub Pages)
│   ├── conf.py
│   ├── index.md
│   ├── quickstart.md
│   ├── how-it-works.md
│   ├── api/                     # auto-generated API reference
│   └── _static/logo.{svg,png}
└── .github/workflows/
    ├── tests.yml                # CI: pytest on Python 3.10/3.11/3.12
    └── docs.yml                 # deploy docs to GitHub Pages
```
