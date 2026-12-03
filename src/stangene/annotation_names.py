"""Names that annotation releases gave to genes: the lookup of last resort (0.6.0).

A source annotated with an old GENCODE release names thousands of genes by clone
(``RP11-532N4.2``, ``AC013461.1``). The species' gene table lists none of these as an alias or a
previous symbol, though many of those genes have an approved symbol today (``TRDN-AS1``,
``MAP3K20``). ``build_annotation_names`` reads the gene lines of every GENCODE release and keeps a
name when

- every release that uses the name gives it to the same Ensembl gene (a name that stood for two
  genes is ambiguous and stays out),
- that gene is in the species' gene table (a gene without a record there stays unmapped),
- the name is not already a symbol, alias or previous symbol in the table (those tiers come first).

The result is ``annotation_names.parquet`` next to ``gene_table.parquet``, which is not touched.
"""

import gzip
import hashlib
import io
import json
import os
import re
from datetime import datetime, timezone

import pandas as pd

from stangene._logging import get_logger
from stangene.species import get_species_config

logger = get_logger("annotation_names")

GENCODE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_{species}/release_{release}/"
    "gencode.v{release}.annotation.gtf.gz"
)
# The releases with a file of that name on 2026-12-02 (human 1-4 are named otherwise).
RELEASES = {
    "human": [str(i) for i in range(5, 51)],
    "mouse": [f"M{i}" for i in range(1, 40)],
}
_GENE_ID = re.compile(rb'gene_id "([^"]+)"')
_GENE_NAME = re.compile(rb'gene_name "([^"]+)"')


def gene_names(gtf_gz: bytes) -> set:
    """``(Ensembl gene ID, gene name)`` of every gene line of a gzipped GTF.

    The ID loses its version and the marks of the Y copy of a pseudoautosomal gene
    (``ENSG00000182378.14_PAR_Y``, GRCh37's ``ENSGR0000182378``): one gene, one ID.
    """
    pairs = set()
    with gzip.open(io.BytesIO(gtf_gz)) as f:
        for line in f:
            cols = line.split(b"\t", 3)
            if len(cols) < 4 or cols[2] != b"gene":
                continue
            gid, name = _GENE_ID.search(line), _GENE_NAME.search(line)
            if gid and name:
                gene = gid.group(1).decode().split(".")[0].replace("ENSGR", "ENSG0", 1)
                pairs.add((gene, name.group(1).decode()))
    return pairs


def unambiguous(used: dict, releases: list, gene_ids: set, known_upper: set):
    """The names worth keeping, and how many were left out for each reason.

    ``used``: name -> {Ensembl gene ID -> [releases]}; ``gene_ids``: the Ensembl IDs of the gene
    table; ``known_upper``: its symbols, aliases and previous symbols, upper-cased.
    """
    order = {r: i for i, r in enumerate(releases)}
    rows, left_out = (
        [],
        {"already_in_gene_table": 0, "ambiguous": 0, "gene_not_in_gene_table": 0},
    )
    for name in sorted(used):
        genes = used[name]
        if name.upper() in known_upper:
            left_out["already_in_gene_table"] += 1
        elif len(genes) > 1:
            left_out["ambiguous"] += 1
        elif next(iter(genes)) not in gene_ids:
            left_out["gene_not_in_gene_table"] += 1
        else:
            ((gene, rel),) = genes.items()
            rel = sorted(rel, key=order.__getitem__)
            rows.append(
                {
                    "name": name,
                    "ensembl_id": gene,
                    "first_release": rel[0],
                    "last_release": rel[-1],
                }
            )
    table = pd.DataFrame(
        rows, columns=["name", "ensembl_id", "first_release", "last_release"]
    )
    return table, left_out


def build_annotation_names(
    species: str,
    reference_dir: str = None,
    releases: list = None,
    cache_dir: str = None,
) -> pd.DataFrame:
    """Build ``annotation_names.parquet`` for a species from the GENCODE releases.

    Needs the species' gene table (``build_reference``) and leaves it as it is. ``cache_dir``
    keeps the downloaded GTFs and reuses the ones already there.
    """
    from stangene.references import (
        _build_symbol_lookup,
        _default_reference_dir,
        _download_file,
    )

    config = get_species_config(species)
    if releases is None:
        if config.name not in RELEASES:
            raise ValueError(f"No annotation releases known for species: {species}")
        releases = RELEASES[config.name]
    ref_dir = os.path.join(reference_dir or _default_reference_dir(), config.name)
    gene_table = pd.read_parquet(os.path.join(ref_dir, "gene_table.parquet"))
    source = gene_table["source"].iloc[0] if len(gene_table) else ""
    lookup = _build_symbol_lookup(gene_table, source=source)

    used, files = {}, {}
    for release in releases:
        url = GENCODE_URL.format(species=config.name, release=release)
        cached = os.path.join(cache_dir, os.path.basename(url)) if cache_dir else None
        if cached and os.path.exists(cached):
            with open(cached, "rb") as f:
                raw = f.read()
        else:
            raw = _download_file(url)
            if cached:
                with open(cached, "wb") as f:
                    f.write(raw)
        pairs = gene_names(raw)
        if not pairs:
            raise ValueError(f"No gene lines in {url}")
        for gene, name in pairs:
            used.setdefault(name, {}).setdefault(gene, []).append(release)
        files[release] = {
            "url": url,
            "sha256": hashlib.sha256(raw).hexdigest(),
            "genes": len(pairs),
        }
        logger.info("GENCODE %s %s: %d genes", config.name, release, len(pairs))

    table, left_out = unambiguous(
        used,
        releases,
        set(gene_table["ensembl_id"].dropna()),
        set(lookup["lookup_string_upper"].dropna()),
    )
    table.to_parquet(os.path.join(ref_dir, "annotation_names.parquet"), index=False)
    metadata = {
        "species": config.name,
        "built": datetime.now(timezone.utc).isoformat(),
        "source": "GENCODE",
        "names_seen": len(used),
        "names_kept": len(table),
        "names_left_out": left_out,
        "releases": files,
    }
    with open(os.path.join(ref_dir, "annotation_names.json"), "w") as f:
        json.dump(metadata, f, indent=2)
    logger.info(
        "Built %s annotation names: %d kept of %d seen (%s)",
        config.name,
        len(table),
        len(used),
        left_out,
    )
    return table


def load_annotation_names(ref_dir: str) -> dict:
    """name -> (Ensembl gene ID, first release, last release); empty when the table was not built."""
    path = os.path.join(ref_dir, "annotation_names.parquet")
    if not os.path.exists(path):
        return {}
    t = pd.read_parquet(path)
    return dict(
        zip(t["name"], zip(t["ensembl_id"], t["first_release"], t["last_release"]))
    )
