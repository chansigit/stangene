# Changelog

## Unreleased

### Fixes

- `harmonize_anndata()` no longer fails on an AnnData whose `var["feature_types"]` is categorical, as anndata writes CellRanger's column to h5ad: `classify_features()` set `gene` (and the other internal labels) into that column and pandas refused them as new categories (`TypeError: Cannot setitem on a Categorical with a new category`). The column is now plain text before the labels are set (2026-12-04, the MSK pooled samples).

## v0.6.0 (2026-12-02)

### Features

- New tier before "unmapped": `annotation_name` (confidence `medium`, source `GENCODE:annotation_name`). A source annotated with an old GENCODE release names thousands of genes by clone (`RP11-532N4.2`, `AC013461.1`, mouse `RP23-8J15.4`); HGNC and MGI list none of these as an alias or a previous symbol, though many of those genes have an approved symbol today (`TRDN-AS1`, `MAP3K20`, `Gm28437`).
- New module `annotation_names.py`: `build_annotation_names(species)` reads the gene lines of every GENCODE release (human 5-50, mouse M1-M39) and writes `annotation_names.parquet` + `annotation_names.json` next to the gene table, which it does not touch. A name is kept when every release that uses it gives it to one Ensembl gene, that gene is in the gene table, and the gene table does not already know the name.
- Bundled tables: human 21,737 names (of 154,992 seen: 49,093 already in the gene table, 11,648 given to more than one gene, 72,514 of genes the gene table does not hold); mouse 55,441 names (of 148,914: 85,477, 1,544 and 6,452).
- No change to the gene tables, to the other tiers, or to any species without the table. A feature that mapped before maps as before; only features that were `unmapped` can become `annotation_name`.

## v0.5.1 (2026-09-04)

### Fixes

- `infer_species()` samples the feature names evenly across the list instead of taking the head of it. On an alphabetically sorted dataset the head was thousands of `AC*`/`AL*` clone names, which drowned the real symbols (human overlap 0.02 on human data); the even sample also helps the mito/hb hit detection (2026-08-25).

### Packaging

- PyPI metadata (`readme`, project URLs); `stangene.__version__` aligned with the package version.

## v0.5.0 (2026-08-17)

### Features

- `infer_species(symbols, gene_ids=None)`: deterministic, offline species inference. Three rules in order: stable-ID prefix voting (at least 95% dominance decides; mixed prefixes are reported as a conflict, not guessed), idiosyncratic mitochondrial naming (FlyBase `mt:`, C. elegans `nduo-*`), then the overlap of the symbols with the bundled references within the naming-convention group (a margin of at least 5 percentage points decides; a primate tie defaults to human at reduced confidence, with a note). Returns `species`, `confidence` and `evidence`; `species=None` means insufficient or conflicting evidence.

## v0.4.0 (2026-06-24)

### Features

- `canonical_biotype` column added to all 10 `gene_table.parquet` files
- New `biotype.py` module with `CANONICAL_BIOTYPES` frozenset (13 categories: `protein_coding`, `lncRNA`, `pseudogene`, `miRNA`, `snoRNA`, `snRNA`, `rRNA`, `tRNA`, `IG_gene`, `TR_gene`, `other_ncrna`, `other`, `unknown`)
- `normalize_biotype(raw, source)` function maps raw `gene_type` strings to the canonical vocabulary for all 7 upstream sources (HGNC, MGI, RGD, Ensembl, WormBase, ZFIN, FlyBase)
- Harmonization notes now include `canonical_biotype` for all mapped genes

## v0.3.0 (2026-06-20)

### Features

- `mito_mask()`: species-aware mitochondrial gene detection across all 10 species; handles per-species prefix conventions (`MT-` for mammals/zebrafish, `mt:` for fruit fly, curated symbol sets for C. elegans and bare-name primates)
- `hb_mask()`: species-aware hemoglobin gene detection across all 10 species; uses curated explicit symbol sets per species rather than a naive prefix to avoid false positives

## v0.2.0 (2026-04-23)

### Features

- 7-species expansion: rat, zebrafish, fruit_fly, c_elegans, cynomolgus, rhesus, marmoset, mouse_lemur (10 species total)
- `resolve_species()`: resolves short codes and full names to canonical species identifiers (e.g. `"hs"` → `"human"`, `"cyno"` → `"cynomolgus"`)
- `harmonize_anndata()`: in-memory / pipeline harmonization that modifies an existing AnnData object rather than writing to disk

## v0.1.0 (2026-03-24)

Initial release.

### Features

- 5-tier harmonization cascade: exact Ensembl ID, version-stripped ID, exact approved symbol, alias/previous symbol, unmapped
- Human gene harmonization via HGNC
- Mouse gene harmonization via MGI + Ensembl BioMart supplementary
- Feature classification: auto-detects gene, transcript, antibody capture, CRISPR guide, spike-in, and peak features
- h5ad and TSV/CSV input support
- Conservative merge with strict and symbol policies
- Comprehensive reporting: summary JSON, conflict TSV, unmapped TSV, markdown report
- Enriched h5ad output with harmonization columns in `adata.var`
- Excel corruption detection: date-format artifacts and HGNC-renamed gene symbols
- Withdrawn gene flagging
- CLI: `stangene harmonize` and `stangene build-refs`
- Claude Code skill integration
