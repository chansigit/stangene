"""Deterministic species inference from feature names/IDs. No LLM, no network.

Evidence, strongest first:

1. **Stable-ID prefixes** (ENSG/ENSMUSG/FBgn/WBGene/...): near-decisive. A single
   dominant prefix resolves the species outright; mixed prefixes are reported as
   a conflict (species=None) rather than guessed away.
2. **Idiosyncratic mitochondrial styles**: FlyBase ``mt:`` and the C. elegans
   set (nduo-*/ctc-*/...) are unique to their species.
3. **Symbol inventory overlap**: the naming convention (uppercase / capitalized /
   lowercase) shortlists a candidate group, then the fraction of dataset symbols
   present in each candidate's bundled reference decides. This separates species
   whose *marker* genes share names (mouse Hbb-bs vs rat Hbb-bs) by their full
   symbol inventories, offline and deterministically.

One documented mainline default: symbol-level evidence cannot distinguish human
from the other primates (their references carry near-identical symbols). When the
overlap tie is within the primate group, ``human`` is returned at reduced
confidence with an explanatory note — callers wanting certainty must pass an
explicit species. Everything else that is genuinely ambiguous returns
``species=None`` with the full evidence, for a driver (or an LLM tier) to decide.
"""

from __future__ import annotations

import re

import os

import pandas as pd

from stangene._logging import get_logger
from stangene.hb import hb_mask
from stangene.mito import mito_mask
from stangene.references import _default_reference_dir
from stangene.species import _SPECIES_CONFIGS

logger = get_logger("infer")

# Confidence levels by rule (also the acceptance contract for callers).
_CONF_ID = 0.99          # dominant stable-ID prefix
_CONF_IDIO = 0.9         # idiosyncratic mito style
_CONF_OVERLAP = 0.9      # clear reference-inventory winner
_CONF_PRIMATE = 0.75     # primate tie broken by the documented human default

_ID_MIN_HITS = 20        # fewer ID-like features than this: not ID evidence
_ID_DOMINANCE = 0.95     # dominant prefix share required to decide
_OVERLAP_MIN = 0.4       # winner must cover at least this fraction of symbols
_OVERLAP_MARGIN = 0.05   # winner-vs-runner-up margin required to decide
_SYMBOL_CAP = 5000       # symbols sampled (deterministic even stride) for overlap

_PRIMATES = frozenset({"human", "cynomolgus", "rhesus", "marmoset", "mouse_lemur"})

_PREFIX_RES = {
    name: re.compile(rf"^{cfg.ensembl_prefix}\d", re.IGNORECASE)
    for name, cfg in _SPECIES_CONFIGS.items()
}
_ANY_ID_RE = re.compile(r"^(ENS[A-Z]*[GT]\d|FB(gn|tr)\d|WBGene\d)", re.IGNORECASE)

_CONVENTION_GROUPS = {
    "uppercase": [n for n, c in _SPECIES_CONFIGS.items()
                  if c.naming_convention == "uppercase"],
    "capitalized": [n for n, c in _SPECIES_CONFIGS.items()
                    if c.naming_convention == "capitalized"],
    "lowercase": [n for n, c in _SPECIES_CONFIGS.items()
                  if c.naming_convention == "lowercase"],
}


def _casing(s: str) -> str | None:
    """'uppercase' | 'capitalized' | 'lowercase' for one symbol; None if unlettered."""
    letters = [c for c in s if c.isalpha()]
    if not letters:
        return None
    if all(c.isupper() for c in letters):
        return "uppercase"
    if all(c.islower() for c in letters):
        return "lowercase"
    if letters[0].isupper() and all(c.islower() for c in letters[1:]):
        return "capitalized"
    return None  # mixed within one symbol (e.g. mt:CoI) — uninformative


def _naming_convention(symbols: list[str]) -> str:
    votes = {"uppercase": 0, "capitalized": 0, "lowercase": 0}
    n = 0
    for s in symbols:
        c = _casing(s)
        if c:
            votes[c] += 1
            n += 1
    if n == 0:
        return "none"
    top = max(votes, key=votes.get)  # type: ignore[arg-type]
    return top if votes[top] / n >= 0.6 else "mixed"


_REF_SYMBOLS_CACHE: dict[str, set[str]] = {}


def _ref_symbols_upper(species: str) -> set[str]:
    """Uppercased approved-symbol inventory. Reads gene_table.parquet directly
    (load_reference would also rebuild the symbol_lookup, which inference never
    needs) and caches per process."""
    if species not in _REF_SYMBOLS_CACHE:
        path = os.path.join(_default_reference_dir(), species, "gene_table.parquet")
        gt = pd.read_parquet(path, columns=["symbol"])
        _REF_SYMBOLS_CACHE[species] = {str(s).upper() for s in gt["symbol"].dropna()}
    return _REF_SYMBOLS_CACHE[species]


def infer_species(symbols, gene_ids=None) -> dict:
    """Infer the species from feature symbols (and optional stable IDs).

    Returns ``{"species": name|None, "confidence": float, "evidence": {...}}``.
    ``species=None`` means the evidence is insufficient or conflicting — the
    evidence dict says which; nothing is guessed. Deterministic and offline.
    """
    strs = [str(s) for s in symbols if s is not None and str(s).strip()]
    ids = [str(s) for s in (gene_ids or []) if s is not None and str(s).strip()]
    pool = strs + ids

    evidence: dict = {"n_features": len(strs)}

    # --- 1. stable-ID prefixes -------------------------------------------------
    prefix_hits = {}
    for name, rx in _PREFIX_RES.items():
        n = sum(1 for s in pool if rx.match(s))
        if n:
            prefix_hits[name] = n
    evidence["ensembl_prefix_hits"] = prefix_hits
    id_total = sum(prefix_hits.values())
    if id_total >= _ID_MIN_HITS:
        top = max(prefix_hits, key=prefix_hits.get)  # type: ignore[arg-type]
        if prefix_hits[top] / id_total >= _ID_DOMINANCE:
            evidence["rule"] = "ensembl_prefix"
            return {"species": top, "confidence": _CONF_ID, "evidence": evidence}
        evidence["rule"] = "conflicting_prefixes"
        return {"species": None, "confidence": 0.0, "evidence": evidence}

    # Symbol-based evidence below: drop ID-like strings, cap deterministically.
    syms = [s for s in strs if not _ANY_ID_RE.match(s)]
    if len(syms) > _SYMBOL_CAP:
        # Even-stride sample, not a head slice: alphabetically sorted var
        # names put thousands of AC*/AL* clone names at the front, which
        # would drown the overlap signal (and can hide MT-/HB* genes).
        step = len(syms) / _SYMBOL_CAP
        syms = [syms[int(i * step)] for i in range(_SYMBOL_CAP)]
    convention = _naming_convention(syms)
    evidence["naming_convention"] = convention
    evidence["mito_hits"] = {
        sp: n for sp in _SPECIES_CONFIGS
        if (n := int(mito_mask(syms, sp).sum()))
    }
    evidence["hb_hits"] = {
        sp: n for sp in _SPECIES_CONFIGS
        if (n := int(hb_mask(syms, sp).sum()))
    }
    if not syms:
        evidence["rule"] = "none"
        return {"species": None, "confidence": 0.0, "evidence": evidence}

    # --- 2. idiosyncratic mitochondrial styles --------------------------------
    for sp in ("fruit_fly", "c_elegans"):
        if evidence["mito_hits"].get(sp, 0) >= 3:
            evidence["rule"] = "idiosyncratic_mito"
            return {"species": sp, "confidence": _CONF_IDIO, "evidence": evidence}

    # --- 3. reference symbol-inventory overlap --------------------------------
    candidates = _CONVENTION_GROUPS.get(convention) or list(_SPECIES_CONFIGS)
    up = {s.upper() for s in syms}
    overlap = {}
    for sp in candidates:
        try:
            ref = _ref_symbols_upper(sp)
        except Exception as exc:  # noqa: BLE001 - a missing reference just abstains
            logger.warning("reference unavailable for %s: %s", sp, exc)
            continue
        overlap[sp] = round(len(up & ref) / len(up), 4)
    evidence["symbol_overlap"] = overlap
    if overlap:
        ranked = sorted(overlap.items(), key=lambda kv: kv[1], reverse=True)
        top_sp, top_frac = ranked[0]
        if top_frac >= _OVERLAP_MIN:
            ties = {sp for sp, frac in ranked if frac >= top_frac - _OVERLAP_MARGIN}
            if len(ties) == 1:
                evidence["rule"] = "symbol_overlap"
                return {"species": top_sp, "confidence": _CONF_OVERLAP,
                        "evidence": evidence}
            if ties <= _PRIMATES:
                evidence["rule"] = "primate_default"
                evidence["note"] = (
                    "symbol-level evidence cannot distinguish human from other "
                    f"primates (tie: {sorted(ties)}); defaulting to human — pass "
                    "an explicit species to override")
                return {"species": "human", "confidence": _CONF_PRIMATE,
                        "evidence": evidence}

    evidence["rule"] = "insufficient"
    return {"species": None, "confidence": 0.0, "evidence": evidence}
