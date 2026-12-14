#!/usr/bin/env python3
"""PRISMA pipeline for plant-virus sequence records — ONE consolidated script.

Consolidates 17 original scripts (~5,270 lines) from
``workspace/work/prisma-scripts-original/`` into a single entry point.
Original logic is preserved step by step; only shared helpers are deduplicated
and the hardcoded ``BASE_DIR`` is parameterized. See
``PRISMA_CONSOLIDATION_NOTES.md`` for the per-step mapping, what was
deduplicated, and the logic conflicts found between the duplicate variants.

Pipeline order (subcommands, in order):
    download  (01)  Entrez nuccore download + GenBank parse -> raw TSV/JSONL/FASTA
    filter    (02)  PRISMA screening (dedup / taxonomy / noise / length >= 200 nt)
    rebuild   (02_05) ToBRFV-only fast path: filter + stratify + extract combined
    stratify  (03)  genus / ICTV species / host / country unification, genome stratum
    trends    (04)  yearly trends, top species/hosts/countries, genome x host crosstab
    extract   (05)  complete + near-complete genome FASTA extraction
    audit     (06)  sample vs. submitter/ref country mismatch audit
    complete  (07)  top-N summaries restricted to complete genomes
    fig01     (08)  PRISMA flow & complete-genome dataset (2 variants, see --variant)
    fig02     (09)  yearly trends & metadata completeness
    fig03     (10)  world map: sample vs. submitter/ref country
    fig04     (11)  bar charts: top 10 discrepancy paths + host mismatch rate
                    (--variant orig restores the original alluvial, manuscript Fig 4)
    figs1     (12)  bar charts: top 20 sample countries & hosts (Figure S1)
                    (--variant orig restores the original mismatch network, Fig 5)
    fig06     (14)  genome completeness distribution + length summary table
                    (--variant orig restores the original top-12 paths, Fig 6)
    fig07     (17)  complete-genome host & country landscape (top 15 each)
                    (--variant orig restores the original breadth scatter, Fig 7)
    tables    (13)  PRISMA summary tables 1-4 (2 variants, see --variant)
    check     (NEW) numeric audit (scripts/audit_numbers.py) on results_summary.json
    all             run the full chain in the order above (rebuild excluded; see notes)

Usage:
    python prisma.py all --base-dir ./tobrfv_prisma_data
    python prisma.py filter --base-dir <dir> [--virus tobrfv|potyviridae]
    python prisma.py filter --base-dir <dir> --species-gate --identity-tsv <blast6.tsv>
    python prisma.py tables --base-dir <dir> --variant summary
    python prisma.py check --base-dir <dir> [--summary results_summary.json]

Global options (before the subcommand):
    --base-dir   working directory holding all TSV/CSV/PNG outputs
                 (default: current directory)
    --virus      potyviridae | tobrfv (default: from --config, else tobrfv)
    --config     YAML with: virus, reference_accession, identity_threshold,
                 min_length_nt (same format as config/config.yaml)

Output filenames and directory layout are unchanged from the originals, so
existing results remain comparable. One quirk is preserved deliberately:
the originals write ToBRFV-named files (01_tobrfv_*, 03_tobrfv_*, ...) even
in potyviridae mode, so use a separate --base-dir per virus.
"""
import argparse
import csv
import json
import logging
import os
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

DEFAULT_BASE_DIR = Path(".")

# ---------------------------------------------------------------------------
# Virus profiles (parameterized; originals hardcoded the ToBRFV values)
# ---------------------------------------------------------------------------
TOBRFV_SEARCH_TERM = '("Tobamovirus fructirugosum"[Organism] OR "Tomato brown rugose fruit virus"[All Fields])'
POTYVIRIDAE_SEARCH_TERM = "Potyviridae[Organism]"

VIRUS_PROFILES = {
    "tobrfv": {
        "search_term": TOBRFV_SEARCH_TERM,
        "target_taxon_regex": r"(tobamovirus\s+fructirugosum|tomato\s+brown\s+rugose\s+fruit\s+virus|\btobrfv\b)",
        "reference_accession": "NC_028478",
        "complete_min_nt": 6000,
        "near_complete_min_nt": 4500,
        "min_seq_length": 200,
        "identity_threshold": 90.0,
    },
    "potyviridae": {
        "search_term": POTYVIRIDAE_SEARCH_TERM,
        "target_taxon_regex": r"(potyviridae|\bpotyvirus\b)",
        "reference_accession": "",
        "complete_min_nt": 6000,
        "near_complete_min_nt": 4500,
        "min_seq_length": 200,
        "identity_threshold": 90.0,
    },
    # Viroid PRISMA example (see config/config-viroid.yaml). No single
    # reference accession and no species gate: viroids span many species.
    # The original viroid manuscript records no NCBI query string, so the
    # search term below is a placeholder to replace before `download`.
    "viroid": {
        "search_term": "Viroid[Organism]",  # PLACEHOLDER — fill in the real query
        "target_taxon_regex": r"(viroid)",
        "reference_accession": "",
        "complete_min_nt": 250,
        "near_complete_min_nt": 200,
        "min_seq_length": 100,
        "max_seq_length": 2000,
        "identity_threshold": 90.0,  # unused: no species gate for viroids
    },
}

# ---------------------------------------------------------------------------
# Shared column-candidate lists (were copy-pasted in 8 figure/table scripts)
# ---------------------------------------------------------------------------
SC_CANDS = ["sample_country", "country_sample", "geo_country", "country"]
SUB_CANDS = ["submitter_ref_country", "submitter_country", "ref_country", "country_submitter"]
HOST_CANDS = ["host_scientific", "scientific_host", "host_clean", "host"]
YEAR_CANDS = ["year_analysis", "collection_year", "sample_year", "year", "release_year"]
# NOTE (fix 2026-12-11): "year_analysis" comes first. It is the pipeline's
# fallback-filled analysis year (collection_date -> create_date; rebuild also
# tries update_date), i.e. the year actually used for annual trends. Before
# this fix the list had no year_analysis, so fig01_tobrfv found no year column
# in the stratified TSV and fell back to 100% completeness, while fig02
# (reading the stratification summary) showed the real 93.6%.
STRATUM_CANDS = ["genome_stratum", "stratum", "genome_category"]
LEN_CANDS = ["length", "seq_length", "sequence_length", "nt_length"]
GC_CANDS = ["gc_content", "gc_pct", "gc"]
N_PCT_CANDS = ["n_pct", "ambiguous_pct", "pct_n"]
REGION_CANDS = ["gene_region", "target_region", "product", "definition", "title"]
EXCL_REASON_CANDS = ["exclusion_reason", "reason", "filter_reason", "category"]

INVALID_VALUE_TOKENS = {
    "na", "n/a", "nan", "none", "unknown", "missing", "unassigned",
    "null", "not provided", "not collected",
}

NON_ITALIC_TAXA = {"environmental", "domestic cat", "unknown", "n/a"}


def drop_fallback_submitter(df, logger=None):
    """Exclude records whose submitter country was filled from the sample
    country (submitter_ref_country_source contains 'fallback').

    Fix 2026-12-14: such records are concordant by construction, so counting
    them as comparable matches deflates mismatch rates (ToBRFV: 178/848 =
    20.99% with them, 178/707 = 25.18% without) and fabricates submitter
    tallies for countries with no independently derived submitter records
    (e.g. Morocco 38 and Colombia 35, all fallback). Every submitter-country
    statistic must exclude them when the source column is available.
    """
    col = "submitter_ref_country_source"
    if col not in df.columns:
        if logger is not None:
            logger.warning("submitter_ref_country_source 컬럼이 없어 fallback 제출국 기록을 제외할 수 없습니다.")
        return df
    mask = df[col].astype(str).str.strip().str.lower().str.contains("fallback", na=False)
    n = int(mask.sum())
    if n and logger is not None:
        logger.info("fallback 제출국 기록 %d건을 제출국 통계에서 제외합니다.", n)
    return df[~mask].copy()

# ---------------------------------------------------------------------------
# Mapping tables (from 03_stratify_potyviridae.py and 02_05_rebuild_tobrfv_only.py)
# ---------------------------------------------------------------------------
KNOWN_GENERA = ["Tobamovirus", "Furovirus", "Hordeivirus", "Pecluvirus", "Pomovirus", "Goravirus"]

ICTV_BINOMIAL_MAP: Dict[str, str] = {
    "tomato brown rugose fruit virus": "Tobamovirus fructirugosum",
    "tobamovirus fructirugosum": "Tobamovirus fructirugosum",
    "tomato brown rugose fruit virus isolate": "Tobamovirus fructirugosum",
}

HOST_SCIENTIFIC_MAP: Dict[str, str] = {
    "tomato": "Solanum lycopersicum",
    "solanum lycopersicum": "Solanum lycopersicum",
    "lycopersicon esculentum": "Solanum lycopersicum",
    "solanum lycopersicum var. cerasiforme": "Solanum lycopersicum",
    "cherry tomato": "Solanum lycopersicum",
    "pepper": "Capsicum annuum",
    "chili": "Capsicum annuum",
    "chilli": "Capsicum annuum",
    "sweet pepper": "Capsicum annuum",
    "bell pepper": "Capsicum annuum",
    "paprika": "Capsicum annuum",
    "capsicum annuum": "Capsicum annuum",
    "capsicum frutescens": "Capsicum frutescens",
    "capsicum chinense": "Capsicum chinense",
    "capsicum baccatum": "Capsicum baccatum",
    "capsicum spp.": "Capsicum spp.",
    "capsicum sp.": "Capsicum spp.",
    "eggplant": "Solanum melongena",
    "solanum melongena": "Solanum melongena",
    "potato": "Solanum tuberosum",
    "solanum tuberosum": "Solanum tuberosum",
    "solanum nigrum": "Solanum nigrum",
    "black nightshade": "Solanum nigrum",
    "tobacco": "Nicotiana tabacum",
    "nicotiana tabacum": "Nicotiana tabacum",
    "nicotiana benthamiana": "Nicotiana benthamiana",
    "nicotiana glutinosa": "Nicotiana glutinosa",
    "nicotiana clevelandii": "Nicotiana clevelandii",
    "nicotiana rustica": "Nicotiana rustica",
    "petunia": "Petunia hybrida",
    "petunia hybrida": "Petunia hybrida",
    "chenopodium quinoa": "Chenopodium quinoa",
    "chenopodium amaranticolor": "Chenopodium amaranticolor",
    "chenopodium murale": "Chenopodium murale",
}

COUNTRY_CANONICAL_MAP: Dict[str, str] = {
    "south korea": "South Korea", "republic of korea": "South Korea", "korea": "South Korea",
    "united states": "United States", "united states of america": "United States",
    "usa": "United States", "u.s.a.": "United States",
    "united kingdom": "United Kingdom", "uk": "United Kingdom", "england": "United Kingdom",
    "scotland": "United Kingdom", "wales": "United Kingdom",
    "china": "China", "people's republic of china": "China", "p.r. china": "China",
    "turkiye": "Turkey", "türkiye": "Turkey", "turkey": "Turkey",
    "the netherlands": "Netherlands", "netherlands": "Netherlands", "holland": "Netherlands",
    "state of palestine": "Palestine", "palestinian territory": "Palestine",
}

# 02_05 rebuild: common name -> scientific name (kept separate; see notes)
COMMON_TO_SCIENTIFIC: Dict[str, str] = {
    "tomato": "Solanum lycopersicum", "cherry tomato": "Solanum lycopersicum",
    "pepper": "Capsicum annuum", "sweet pepper": "Capsicum annuum",
    "bell pepper": "Capsicum annuum", "chili pepper": "Capsicum annuum",
    "chilli pepper": "Capsicum annuum", "hot pepper": "Capsicum annuum",
    "eggplant": "Solanum melongena", "aubergine": "Solanum melongena",
    "potato": "Solanum tuberosum", "petunia": "Petunia hybrida",
    "black nightshade": "Solanum nigrum",
}

# 02_05 rebuild: known submitter/ref countries scanned in ref_summary/description
KNOWN_COUNTRIES = [
    "Netherlands", "Belgium", "China", "United States", "Canada", "United Kingdom",
    "Mexico", "Jordan", "Israel", "France", "Turkey", "Germany", "Iran", "Spain",
    "Italy", "Poland", "Estonia", "Greece", "Portugal", "Peru", "Egypt",
    "Saudi Arabia", "Palestine", "Austria", "Norway", "Slovenia", "Switzerland",
    "Hungary", "Czech Republic", "India", "Japan", "South Korea", "Argentina",
]

ENV_OR_NON_PLANT_KEYWORDS = re.compile(
    r"\b(environmental|sewage|wastewater|water|soil|seed|surface|swab|air|dust|rattus|mus|rhizophagus|fungi|insect|bombus|apis)\b",
    flags=re.IGNORECASE,
)

YEAR_REGEX = re.compile(r"\b(19\d\d|20\d\d)\b")
MISSING_TOKENS = {
    "", "na", "n/a", "none", "null", "unknown", "not provided",
    "missing", "unidentified", "not applicable",
}

COUNTRY_PATTERNS: List[Tuple[str, re.Pattern]] = [
    ("Israel", re.compile(r"\bIsrael\b", re.IGNORECASE)),
    ("Jordan", re.compile(r"\bJordan\b", re.IGNORECASE)),
    ("Mexico", re.compile(r"\bMexico\b", re.IGNORECASE)),
    ("Netherlands", re.compile(r"\b(Netherlands|The Netherlands|Holland)\b", re.IGNORECASE)),
    ("Spain", re.compile(r"\bSpain\b", re.IGNORECASE)),
    ("Italy", re.compile(r"\bItaly\b", re.IGNORECASE)),
    ("Germany", re.compile(r"\bGermany\b", re.IGNORECASE)),
    ("United States", re.compile(r"\b(United States|USA|U\.S\.A\.)\b", re.IGNORECASE)),
    ("China", re.compile(r"\b(China|People's Republic of China|P\.R\. China)\b", re.IGNORECASE)),
    ("South Korea", re.compile(r"\b(South Korea|Republic of Korea|Korea)\b", re.IGNORECASE)),
    ("Turkey", re.compile(r"\b(Turkey|Turkiye|Türkiye)\b", re.IGNORECASE)),
    ("United Kingdom", re.compile(r"\b(United Kingdom|UK|England|Scotland|Wales)\b", re.IGNORECASE)),
    ("France", re.compile(r"\bFrance\b", re.IGNORECASE)),
    ("Belgium", re.compile(r"\bBelgium\b", re.IGNORECASE)),
    ("Poland", re.compile(r"\bPoland\b", re.IGNORECASE)),
    ("Greece", re.compile(r"\bGreece\b", re.IGNORECASE)),
    ("Egypt", re.compile(r"\bEgypt\b", re.IGNORECASE)),
    ("Iran", re.compile(r"\bIran\b", re.IGNORECASE)),
    ("Canada", re.compile(r"\bCanada\b", re.IGNORECASE)),
    ("Peru", re.compile(r"\bPeru\b", re.IGNORECASE)),
    ("Argentina", re.compile(r"\bArgentina\b", re.IGNORECASE)),
    ("Australia", re.compile(r"\bAustralia\b", re.IGNORECASE)),
    ("Japan", re.compile(r"\bJapan\b", re.IGNORECASE)),
    ("India", re.compile(r"\bIndia\b", re.IGNORECASE)),
    ("Saudi Arabia", re.compile(r"\bSaudi Arabia\b", re.IGNORECASE)),
    ("Palestine", re.compile(r"\bPalestine\b", re.IGNORECASE)),
    ("Switzerland", re.compile(r"\bSwitzerland\b", re.IGNORECASE)),
    ("Austria", re.compile(r"\bAustria\b", re.IGNORECASE)),
    ("Czech Republic", re.compile(r"\b(Czech Republic|Czechia)\b", re.IGNORECASE)),
    ("Hungary", re.compile(r"\bHungary\b", re.IGNORECASE)),
    ("Portugal", re.compile(r"\bPortugal\b", re.IGNORECASE)),
    ("Norway", re.compile(r"\bNorway\b", re.IGNORECASE)),
    ("Estonia", re.compile(r"\bEstonia\b", re.IGNORECASE)),
    ("Slovenia", re.compile(r"\bSlovenia\b", re.IGNORECASE)),
]

# Figure 3 country coordinates / label offsets / fallback continents (10_fig03)
COUNTRY_COORDS = {
    "Netherlands": (5.3, 52.2), "Belgium": (4.5, 50.6), "United Kingdom": (-2.2, 54.2),
    "Germany": (10.4, 51.2), "France": (2.2, 46.5), "Spain": (-3.7, 40.3),
    "Italy": (12.5, 42.5), "Hungary": (19.5, 47.2), "Greece": (22.0, 39.2),
    "Poland": (19.1, 52.0), "Switzerland": (8.2, 46.8), "Austria": (14.5, 47.5),
    "Turkey": (35.0, 39.0), "Iran": (53.5, 32.5), "Jordan": (36.5, 31.2),
    "Israel": (34.9, 31.5), "Palestine": (35.2, 31.9), "Saudi Arabia": (45.0, 24.0),
    "Egypt": (30.0, 26.8), "Morocco": (-7.1, 31.8), "China": (104.0, 35.5),
    "India": (78.5, 21.5), "Japan": (138.0, 36.2), "South Korea": (127.8, 36.0),
    "Uzbekistan": (64.5, 41.3), "USA": (-98.5, 39.5), "United States": (-98.5, 39.5),
    "Canada": (-106.0, 56.0), "Mexico": (-102.5, 23.6), "Colombia": (-74.3, 4.6),
    "Peru": (-75.5, -9.5), "Argentina": (-64.0, -34.0), "Brazil": (-52.0, -14.0),
    "Australia": (134.0, -25.0), "South Africa": (24.5, -29.0),
}
LABEL_OFFSETS = {
    "Netherlands": (-44, 22, "right"), "Belgium": (-46, -12, "right"),
    "United Kingdom": (-42, 30, "right"), "Germany": (36, 22, "left"),
    "France": (-38, 4, "right"), "Italy": (18, -22, "left"),
    "Turkey": (16, 18, "left"), "Iran": (34, -4, "left"),
    "Jordan": (34, -22, "left"), "Israel": (-28, -24, "right"),
    "Egypt": (-24, -22, "right"), "Morocco": (-34, -10, "right"),
    "China": (0, 18, "center"), "India": (0, -18, "center"),
    "USA": (-36, 10, "right"), "Canada": (0, 16, "center"),
    "Mexico": (-32, -10, "right"), "Colombia": (28, 6, "left"),
    "Peru": (-26, -12, "right"), "Argentina": (24, -10, "left"),
}
FALLBACK_CONTINENTS = [
    [(-168, 65), (-140, 70), (-125, 72), (-95, 74), (-80, 65), (-82, 52), (-65, 47), (-75, 35),
     (-82, 25), (-97, 26), (-96, 19), (-84, 10), (-78, 8), (-85, 12), (-105, 20), (-115, 32),
     (-125, 48), (-150, 60)],
    [(-52, 60), (-42, 60), (-20, 72), (-25, 82), (-55, 82), (-70, 76)],
    [(-80, 10), (-62, 11), (-50, 1), (-35, -6), (-38, -15), (-48, -28), (-55, -35), (-66, -46),
     (-73, -54), (-75, -45), (-71, -30), (-78, -10), (-81, -4)],
    [(-10, 36), (-9, 43), (-2, 48), (-5, 58), (5, 61), (10, 58), (20, 55), (28, 60),
     (30, 70), (42, 68), (55, 65), (50, 46), (38, 45), (28, 41), (24, 37), (15, 38),
     (12, 44), (3, 43), (-5, 36)],
    [(-17, 15), (-16, 28), (-6, 36), (11, 37), (12, 32), (25, 32), (33, 30), (43, 12),
     (51, 11), (41, -2), (40, -15), (35, -24), (28, -33), (18, -34), (14, -22), (12, -6),
     (9, 4), (2, 6), (-8, 5)],
    [(35, 39), (38, 45), (50, 46), (55, 65), (70, 72), (105, 76), (140, 72), (170, 66),
     (162, 58), (142, 53), (135, 43), (129, 35), (122, 40), (122, 31), (110, 20), (104, 9),
     (98, 16), (90, 22), (80, 8), (72, 20), (60, 25), (56, 26), (48, 30), (36, 32)],
    [(130, 31), (132, 33), (136, 35), (140, 35), (141, 41), (145, 44), (140, 43), (137, 37)],
    [(114, -22), (122, -17), (131, -12), (136, -15), (142, -11), (146, -18), (153, -28),
     (150, -37), (140, -38), (131, -32), (115, -34)],
]

# Figure 4 palettes (11_fig04)
PALETTE_STRATUM = {
    "Complete_monopartite_genome": "#0d9488",
    "Near_complete_genome_4500_5999nt": "#d97706",
    "Partial_or_subgenomic": "#2563eb",
}
STRATUM_SHORT = {
    "Complete_monopartite_genome": "Complete (>=6 kb)",
    "Near_complete_genome_4500_5999nt": "Near-complete (4.5-6 kb)",
    "Partial_or_subgenomic": "Partial (<4.5 kb)",
}
PALETTE_CTRY = ["#0f766e", "#1d4ed8", "#b45309", "#047857", "#6d28d9", "#b91c1c", "#0284c7"]


# ---------------------------------------------------------------------------
# Context: base dir + virus profile + config
# ---------------------------------------------------------------------------
class Ctx:
    """Resolved run context: base dir, virus profile, and logger."""

    def __init__(self, base_dir: Path, virus: str, config: Optional[dict] = None):
        self.base_dir = Path(base_dir)
        self.virus = virus
        profile = dict(VIRUS_PROFILES[virus])
        if config:
            for key in ("search_term", "reference_accession", "identity_threshold",
                        "min_length_nt", "complete_min_nt", "near_complete_min_nt",
                        "min_seq_length", "max_seq_length"):
                if key in config and config[key] not in (None, ""):
                    profile[key] = config[key]
        # config.yaml uses min_length_nt for the complete-genome threshold
        if config and config.get("min_length_nt"):
            profile["complete_min_nt"] = config["min_length_nt"]
        self.profile = profile
        self.search_term = profile["search_term"]
        self.target_regex = re.compile(profile["target_taxon_regex"], flags=re.IGNORECASE)
        self.complete_min_nt = int(profile["complete_min_nt"])
        self.near_min_nt = int(profile["near_complete_min_nt"])
        self.min_seq_length = int(profile["min_seq_length"])
        # Optional upper length bound (viroid window 100-2,000 nt); 0/None = no cap.
        self.max_seq_length = int(profile["max_seq_length"]) if profile.get("max_seq_length") else None
        self.identity_threshold = float(profile["identity_threshold"])
        self.reference_accession = profile.get("reference_accession", "")
        self.logger: Optional[logging.Logger] = None

    def path(self, name: str) -> Path:
        return self.base_dir / name

    def log(self, log_file: str, name: str) -> logging.Logger:
        self.base_dir.mkdir(parents=True, exist_ok=True)
        logger = setup_logger(self.base_dir, log_file, name)
        self.logger = logger
        return logger


def load_config(path: Optional[str]) -> dict:
    """Load a flat YAML config (same format as viral-pipeline/config/config.yaml)."""
    if not path:
        return {}
    text = Path(path).read_text(encoding="utf-8")
    try:
        import yaml
        data = yaml.safe_load(text) or {}
        return {str(k): v for k, v in data.items()}
    except ImportError:
        pass
    # Minimal fallback parser for flat "key: value" YAML (no PyYAML).
    out: dict = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line:
            key, _, val = line.partition(":")
            val = val.strip().strip('"').strip("'")
            try:
                val = int(val)
            except ValueError:
                try:
                    val = float(val)
                except ValueError:
                    pass
            out[key.strip()] = val
    return out


# ---------------------------------------------------------------------------
# Shared helpers (deduplicated; were copy-pasted across the originals)
# ---------------------------------------------------------------------------
def setup_logger(base_dir: Path, log_file: str, name: str) -> logging.Logger:
    """One logger factory (17 near-identical copies in the originals)."""
    base_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(base_dir / log_file, encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    """First matching column name (exact, then case-insensitive)."""
    cols_lower = {c.lower().strip(): c for c in df.columns}
    for cand in candidates:
        if cand in df.columns:
            return cand
        if cand.lower().strip() in cols_lower:
            return cols_lower[cand.lower().strip()]
    return None


def is_valid_val(val) -> bool:
    """Non-missing value check (same token set in all 8 figure/table scripts)."""
    s = str(val).strip()
    return s != "" and s.lower() not in INVALID_VALUE_TOKENS


def format_host_label(name: str) -> str:
    """Italicize binomial host names for matplotlib (mathtext); keep taxa like
    'environmental' upright. Identical in 11_fig04, 12_fig05, 14_fig06, 17_fig07."""
    clean = str(name).strip().replace("_", " ")
    if not clean:
        return ""
    if clean.lower() in NON_ITALIC_TAXA:
        return clean
    tokens = clean.split()
    out = []
    for tok in tokens:
        if tok.lower() in {"sp.", "spp.", "cf.", "aff.", "var.", "subsp.", "x", "×"}:
            out.append(tok)
        else:
            escaped = tok.replace(" ", r"\ ")
            out.append(rf"$\it{{{escaped}}}$")
    return " ".join(out)


def get_count(df: pd.DataFrame, col_match: str, val_match: str, target_col: str, default: int = 0) -> int:
    """Lookup a count cell by (column == value) — from 08_fig01 (potyviridae)."""
    sub = df[df[col_match].astype(str).str.strip() == val_match]
    if sub.empty:
        return default
    v = pd.to_numeric(sub.iloc[0][target_col], errors="coerce")
    return int(v) if pd.notna(v) else default


def get_pct(df: pd.DataFrame, dim: str, cat: str, default: float = 0.0) -> float:
    """Lookup a pct_of_included cell by (dimension, category) — from 09_fig02."""
    sub = df[(df["dimension"].str.strip() == dim) & (df["category"].str.strip() == cat)]
    if sub.empty:
        return default
    v = pd.to_numeric(sub.iloc[0]["pct_of_included"], errors="coerce")
    return float(v) if pd.notna(v) else default


def summarize_numeric(series: pd.Series) -> Dict[str, str]:
    """Median (IQR) / min-max / mean ± SD strings — from 13_table01 (detailed)."""
    vals = pd.to_numeric(series, errors="coerce").dropna()
    if vals.empty:
        return {"median_iqr": "N/A", "min_max": "N/A", "mean_sd": "N/A"}
    q25, med, q75 = np.percentile(vals, [25, 50, 75])
    sd = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
    return {
        "median_iqr": f"{med:,.1f} ({q25:,.1f}-{q75:,.1f})",
        "min_max": f"{vals.min():,.0f}-{vals.max():,.0f}",
        "mean_sd": f"{vals.mean():,.1f} ± {sd:,.1f}",
        # Numeric forms (added for Figure 6 / Table 1 length columns).
        "median": float(med), "q1": float(q25), "q3": float(q75),
        "min": float(vals.min()), "max": float(vals.max()),
        "mean": float(vals.mean()), "sd": sd,
    }


def load_fasta_map(fasta_path: Path, logger: logging.Logger, strict: bool = False) -> Dict[str, str]:
    """FASTA -> {first header token: sequence}.

    Originals differ: 05_extract_genomes raises FileNotFoundError when the file
    is missing (strict=True); 02_05_rebuild only warns and returns {} (strict=False).
    """
    seq_map: Dict[str, str] = {}
    if not fasta_path.exists():
        if strict:
            raise FileNotFoundError(f"FASTA 파일이 없습니다: {fasta_path}")
        logger.warning("FASTA 파일이 없어 서열 추출은 건너뜁니다: %s", fasta_path)
        return seq_map
    current_key = ""
    chunks: List[str] = []
    with fasta_path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if current_key:
                    seq_map[current_key] = "".join(chunks)
                header_body = line[1:].strip()
                current_key = header_body.split()[0] if header_body else ""
                chunks = []
            else:
                chunks.append(line.strip())
        if current_key:
            seq_map[current_key] = "".join(chunks)
    logger.info("FASTA 서열 로드 완료: %d개 항목", len(seq_map))
    return seq_map


def write_subset_fasta(sub_df: pd.DataFrame, seq_map: Dict[str, str], out_fasta: Path,
                       logger: logging.Logger, species_fixed: Optional[str] = None) -> int:
    """Write a subset FASTA with headers ``acc|species|host|country|year|stratum``.

    species_fixed: 02_05_rebuild hardcodes "Tobamovirus_fructirugosum";
    05_extract_genomes uses each row's ictv_species_binomial (species_fixed=None).
    """
    written = 0
    missing_seq = 0
    with out_fasta.open("w", encoding="utf-8") as out:
        for _, row in sub_df.iterrows():
            acc_ver = str(row.get("accession_version", "")).strip()
            acc = str(row.get("accession", "")).strip()
            seq = seq_map.get(acc_ver) or seq_map.get(acc) or ""
            if not seq:
                missing_seq += 1
                continue
            if species_fixed is not None:
                sp = species_fixed
            else:
                sp = str(row.get("ictv_species_binomial", row.get("organism", ""))).strip().replace(" ", "_")
            host = str(row.get("host_scientific", "")).strip().replace(" ", "_") or "NA"
            ctry = str(row.get("sample_country", "")).strip().replace(" ", "_") or "NA"
            yr = str(row.get("year_analysis", "")).strip() or "NA"
            g_stratum = str(row.get("genome_stratum", "")).strip()
            header_id = acc_ver or acc
            out.write(f">{header_id}|{sp}|{host}|{ctry}|{yr}|{g_stratum}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            written += 1
    logger.info("FASTA 작성 완료 (%s): %d건 기록, 서열 누락 %d건", out_fasta.name, written, missing_seq)
    return written


def save_both(df: pd.DataFrame, tsv_path: Path, csv_path: Path) -> None:
    """Save a table as TSV and CSV — from 13_table01_to_table04_summary_conclusions."""
    df.to_csv(tsv_path, sep="\t", index=False)
    df.to_csv(csv_path, index=False)


def df_to_markdown(df: pd.DataFrame, title: str) -> str:
    """DataFrame -> Markdown table block — from 13_table01_to_table04_summary_conclusions."""
    cols = list(df.columns)
    lines = [f"### {title}", "", "| " + " | ".join(cols) + " |",
             "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, r in df.iterrows():
        vals = [str(r[c]).replace("|", "\\|") for c in cols]
        lines.append("| " + " | ".join(vals) + " |")
    lines.append("")
    return "\n".join(lines)


def classify_host_source(h_name: str) -> str:
    """Host/source category — from 13_table01_to_table04_tobrfv (detailed)."""
    h_low = str(h_name).strip().lower()
    if "environmental" in h_low:
        return "Environmental / Wastewater / Surface"
    if any(k in h_low for k in ["rattus", "domestic cat", "apis mellifera", "rhizophagus"]):
        return "Non-plant / Fungal / Animal-associated"
    if any(k in h_low for k in ["solanum", "capsicum", "tomato plant", "tobacco"]):
        return "Solanaceae host"
    return "Non-Solanaceae / Weed / Other plant"


def classify_genome_stratum(seq_len: int, complete_min: int, near_min: int) -> str:
    """Genome completeness stratum. Thresholds parameterized (originals: 6000/4500,
    chosen because ToBRFV is ~6,392 nt)."""
    if seq_len >= complete_min:
        return "Complete_monopartite_genome"
    if seq_len >= near_min:
        return "Near_complete_genome_4500_5999nt"
    return "Partial_or_subgenomic"


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def top_n_table(df: pd.DataFrame, col: str, n_total: int, out_path: Path,
                top: int = 50, pct_label: str = "pct_of_included",
                valid_denominator: Optional[int] = None) -> pd.DataFrame:
    """Generic top-N value-counts table (04 trends / 07 complete share this logic
    with different percentage denominators)."""
    valid = df[df[col].astype(str).str.strip() != ""].copy()
    counts = valid[col].str.strip().value_counts().head(top)
    denom_valid = valid_denominator if valid_denominator is not None else len(valid)
    out = pd.DataFrame({
        col: counts.index,
        "record_count": counts.values,
        f"pct_of_{'present' if valid_denominator is not None else 'included'}": (
            100.0 * counts.values / max(1, denom_valid)).round(2),
        pct_label: (100.0 * counts.values / max(1, n_total)).round(2),
    })
    out.to_csv(out_path, index=False, encoding="utf-8-sig")
    return out


# ---------------------------------------------------------------------------
# NEW ADDITION (clearly marked): species gate, adapted from
# scripts/verify_species.py. Same rule: best BLAST % identity to the reference
# must be >= threshold, else the accession is dropped. The original
# verify_species.py exposes this rule only inside main(), so the core
# comparison is copied verbatim here rather than imported; the threshold
# semantics are identical.
# ---------------------------------------------------------------------------
def best_identity_map(identity_tsv: Path) -> Dict[str, float]:
    """BLAST outfmt 6 (qseqid sseqid pident length) -> {accession: max pident}."""
    best: Dict[str, float] = {}
    with open(identity_tsv, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                pident = float(parts[2])
            except ValueError:
                continue
            acc = parts[0]
            if acc not in best or pident > best[acc]:
                best[acc] = pident
    return best


def apply_species_gate(df: pd.DataFrame, identity_tsv: Path, threshold: float,
                       logger: logging.Logger) -> pd.DataFrame:
    """[NEW] Drop included rows whose best identity to the reference is below
    threshold (or which have no BLAST hit at all). Returns the gated frame and
    logs every dropped accession. Accessions are matched on accession_version,
    falling back to accession."""
    best = best_identity_map(identity_tsv)
    keep, dropped = [], []
    for _, row in df.iterrows():
        acc_ver = str(row.get("accession_version", "")).strip()
        acc = str(row.get("accession", "")).strip()
        ident = best.get(acc_ver, best.get(acc))
        if ident is None:
            dropped.append((acc_ver or acc, "no BLAST hit to reference"))
        elif ident < threshold:
            dropped.append((acc_ver or acc, f"identity {ident:.1f}% < {threshold}%"))
        else:
            keep.append(True)
            continue
        keep.append(False)
    gated = df[pd.Series(keep, index=df.index)].copy()
    logger.info("[species-gate] identity TSV: %s (threshold %.1f%%): kept %d / %d, dropped %d",
                identity_tsv, threshold, len(gated), len(df), len(dropped))
    for acc, reason in dropped:
        logger.info("[species-gate] dropped %s (%s)", acc, reason)
    return gated


# ---------------------------------------------------------------------------
# Step 01 — download (01_download_potyviridae.py, logic preserved verbatim
# except BASE_DIR / SEARCH_TERM parameterization)
# ---------------------------------------------------------------------------
def cmd_download(ctx: Ctx, args) -> None:
    from Bio import Entrez, SeqIO
    from urllib.error import HTTPError, URLError

    base = ctx.base_dir
    raw_jsonl = base / "01_tobrfv_raw_records.jsonl"
    raw_tsv = base / "01_tobrfv_raw_metadata.tsv"
    raw_fasta = base / "01_tobrfv_sequences.fasta"
    checkpoint_json = base / "01_download_checkpoint.json"
    search_term = getattr(args, "search_term", None) or getattr(args, "term", None) or ctx.search_term
    batch_size = args.batch_size
    fetch_retmax = getattr(args, "retmax", None) or 5000
    max_records = getattr(args, "max_records", None)
    max_retries = 6
    base_sleep = 1.5

    logger = ctx.log("01_download_potyviridae.log", "01_download_tobrfv")

    def configure_entrez():
        email = (getattr(args, "email", None) or "").strip() or os.environ.get("NCBI_EMAIL", "").strip()
        api_key = os.environ.get("NCBI_API_KEY", "").strip()
        if not email:
            raise SystemExit("NCBI_EMAIL is required. Set the NCBI_EMAIL environment variable or pass --email.")
        Entrez.email = email
        Entrez.tool = "Tobamovirus_fructirugosum_PRISMA_01_Download"
        if api_key:
            Entrez.api_key = api_key

    def entrez_call_with_retry(func, desc, **kwargs):
        delay = base_sleep
        for attempt in range(1, max_retries + 1):
            try:
                handle = func(**kwargs)
                data = Entrez.read(handle)
                handle.close()
                return data
            except (HTTPError, URLError, TimeoutError, RuntimeError, ValueError) as exc:
                if attempt == max_retries:
                    logger.error("[%s] 최대 재시도(%d회) 초과: %s", desc, max_retries, exc)
                    raise
                logger.warning("[%s] 오류 발생(%s) -> %.1f초 후 재시도 (%d/%d)",
                               desc, exc, delay, attempt, max_retries)
                time.sleep(delay)
                delay = min(delay * 2.0, 30.0)

    def fetch_all_ids():
        logger.info("NCBI nuccore 검색 시작: %s", search_term)
        init_res = entrez_call_with_retry(Entrez.esearch, "esearch_count",
                                          db="nuccore", term=search_term, retmax=0, usehistory="y")
        total_count = int(init_res["Count"])
        if max_records:
            total_count = min(total_count, int(max_records))
            logger.info("--max-records 적용: %d건으로 제한", total_count)
        logger.info("검색된 총 레코드 수: %d", total_count)
        all_ids: List[str] = []
        retmax = fetch_retmax
        for retstart in range(0, total_count, retmax):
            res = entrez_call_with_retry(Entrez.esearch, f"esearch_{retstart}",
                                         db="nuccore", term=search_term,
                                         retstart=retstart, retmax=retmax)
            batch_ids = res.get("IdList", [])
            all_ids.extend(batch_ids)
            logger.info("ID 수집 진행: %d / %d", len(all_ids), total_count)
            time.sleep(0.4)
        seen, unique_ids = set(), []
        for uid in all_ids:
            if uid not in seen:
                seen.add(uid)
                unique_ids.append(uid)
        logger.info("고유 UID 수: %d", len(unique_ids))
        return unique_ids

    def load_completed_ids():
        completed = set()
        if checkpoint_json.exists():
            try:
                ckpt = json.loads(checkpoint_json.read_text(encoding="utf-8"))
                completed.update(str(x) for x in ckpt.get("completed_ids", []))
                logger.info("체크포인트 로드 완료: 기완료 %d건", len(completed))
            except Exception as exc:
                logger.warning("체크포인트 파일 읽기 실패(%s), TSV에서 복구 시도", exc)
        if raw_tsv.exists():
            try:
                with raw_tsv.open("r", encoding="utf-8") as f:
                    header = f.readline().strip().split("\t")
                    if "uid" in header:
                        uid_idx = header.index("uid")
                        for line in f:
                            parts = line.rstrip("\n").split("\t")
                            if len(parts) > uid_idx and parts[uid_idx]:
                                completed.add(parts[uid_idx])
                logger.info("TSV 대조 후 누적 완료 UID: %d건", len(completed))
            except Exception as exc:
                logger.warning("TSV 복구 중 경고: %s", exc)
        return completed

    def save_checkpoint(completed_ids, total_ids):
        payload = {
            "search_term": search_term,
            "total_ids": total_ids,
            "completed_count": len(completed_ids),
            "completed_ids": sorted(completed_ids),
            "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
        checkpoint_json.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    def parse_genbank_features(record):
        ann = record.annotations or {}
        organism = str(ann.get("organism", ""))
        taxonomy = ann.get("taxonomy", [])
        mol_type = str(ann.get("molecule_type", ""))
        create_date = str(ann.get("create_date", ""))
        update_date = str(ann.get("date", ""))
        pubmed_list = ann.get("pubmed_id", [])
        pubmed_ids = ";".join(str(x) for x in pubmed_list) if pubmed_list else ""
        host_vals, country_vals, geo_loc_vals = [], [], []
        col_date_vals, iso_source_vals, clone_vals, isolate_vals = [], [], [], []
        for feat in record.features or []:
            quals = feat.qualifiers or {}
            for q_key, dest in [
                ("host", host_vals), ("country", country_vals), ("geo_loc_name", geo_loc_vals),
                ("collection_date", col_date_vals), ("isolation_source", iso_source_vals),
                ("clone", clone_vals), ("isolate", isolate_vals),
            ]:
                if q_key in quals:
                    for val in quals[q_key]:
                        s_val = str(val).strip()
                        if s_val and s_val not in dest:
                            dest.append(s_val)
        ref_parts: List[str] = []
        for ref in ann.get("references", []) or []:
            au = str(getattr(ref, "authors", "") or "").strip()
            jr = str(getattr(ref, "journal", "") or "").strip()
            ti = str(getattr(ref, "title", "") or "").strip()
            merged = " | ".join(x for x in (au, jr, ti) if x)
            if merged:
                ref_parts.append(merged)

        def clean_tab(s: str) -> str:
            return s.replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()

        acc_list = record.annotations.get("accessions", [record.id])
        acc_ver = str(acc_list[0]) if acc_list else str(record.id)
        return {
            "accession": clean_tab(str(record.id)),
            "accession_version": clean_tab(acc_ver),
            "seq_length": len(record.seq) if record.seq is not None else 0,
            "organism": clean_tab(organism),
            "taxonomy": clean_tab(" | ".join(str(t) for t in taxonomy)),
            "mol_type": clean_tab(mol_type),
            "host": clean_tab(" ; ".join(host_vals)),
            "isolation_source": clean_tab(" ; ".join(iso_source_vals)),
            "country": clean_tab(" ; ".join(country_vals)),
            "geo_loc_name": clean_tab(" ; ".join(geo_loc_vals)),
            "collection_date": clean_tab(" ; ".join(col_date_vals)),
            "create_date": clean_tab(create_date),
            "update_date": clean_tab(update_date),
            "isolate": clean_tab(" ; ".join(isolate_vals)),
            "clone": clean_tab(" ; ".join(clone_vals)),
            "pubmed_id": clean_tab(pubmed_ids),
            "ref_summary": clean_tab(" || ".join(ref_parts)),
            "description": clean_tab(str(record.description or "")),
            "sequence": str(record.seq) if record.seq is not None else "",
        }

    configure_entrez()
    all_ids = fetch_all_ids()
    completed_ids = load_completed_ids()
    pending_ids = [uid for uid in all_ids if uid not in completed_ids]
    logger.info("전체 %d건 중 남은 다운로드 대상: %d건", len(all_ids), len(pending_ids))

    tsv_columns = [
        "uid", "accession", "accession_version", "seq_length", "organism", "taxonomy",
        "mol_type", "host", "isolation_source", "country", "geo_loc_name", "collection_date",
        "create_date", "update_date", "isolate", "clone", "pubmed_id", "ref_summary", "description",
    ]
    need_header = not raw_tsv.exists() or raw_tsv.stat().st_size == 0
    with (raw_jsonl.open("a", encoding="utf-8") as f_jsonl,
          raw_tsv.open("a", encoding="utf-8") as f_tsv,
          raw_fasta.open("a", encoding="utf-8") as f_fasta):
        if need_header:
            f_tsv.write("\t".join(tsv_columns) + "\n")
        for start in range(0, len(pending_ids), batch_size):
            batch_ids = pending_ids[start:start + batch_size]
            id_str = ",".join(batch_ids)
            delay = base_sleep
            records = None
            for attempt in range(1, max_retries + 1):
                try:
                    handle = Entrez.efetch(db="nuccore", id=id_str, rettype="gbwithparts", retmode="text")
                    records = list(SeqIO.parse(handle, "genbank"))
                    handle.close()
                    break
                except Exception as exc:
                    if attempt == max_retries:
                        logger.error("배치(%d~%d) 다운로드 최종 실패: %s",
                                     start, start + len(batch_ids), exc)
                        save_checkpoint(completed_ids, len(all_ids))
                        raise
                    logger.warning("배치(%d~%d) 오류(%s) -> %.1f초 후 재시도 (%d/%d)",
                                   start, start + len(batch_ids), exc, delay, attempt, max_retries)
                    time.sleep(delay)
                    delay = min(delay * 2.0, 30.0)
            parsed_uids = set()
            for rec in records or []:
                row = parse_genbank_features(rec)
                uid_matched = ""
                for x in rec.dbxrefs or []:
                    if x.startswith("GI:"):
                        uid_matched = x.split(":", 1)[1].strip()
                        break
                if not uid_matched:
                    uid_matched = str(rec.annotations.get("gi", "")).strip()
                if uid_matched and uid_matched in batch_ids:
                    uid_val = uid_matched
                else:
                    unassigned = [u for u in batch_ids if u not in parsed_uids]
                    uid_val = unassigned[0] if unassigned else batch_ids[0]
                parsed_uids.add(uid_val)
                row["uid"] = uid_val
                f_jsonl.write(json.dumps(row, ensure_ascii=False) + "\n")
                f_tsv.write("\t".join(str(row.get(col, "")) for col in tsv_columns) + "\n")
                if row["sequence"]:
                    f_fasta.write(f">{row['accession_version']} uid={uid_val} | {row['organism']} | {row['description']}\n")
                    seq = row["sequence"]
                    for i in range(0, len(seq), 80):
                        f_fasta.write(seq[i:i + 80] + "\n")
            f_jsonl.flush()
            f_tsv.flush()
            f_fasta.flush()
            completed_ids.update(batch_ids)
            save_checkpoint(completed_ids, len(all_ids))
            logger.info("배치 저장 완료: 누적 %d / %d건 (%.1f%%)",
                        len(completed_ids), len(all_ids),
                        100.0 * len(completed_ids) / max(1, len(all_ids)))
            time.sleep(0.5 if os.environ.get("NCBI_API_KEY") else 1.0)
    logger.info("01단계 Tobamovirus fructirugosum 데이터 수집 완료. 저장 경로: %s", base)


# ---------------------------------------------------------------------------
# Step 02 — PRISMA filter (02_prisma_filter_potyviridae.py, logic preserved)
# ---------------------------------------------------------------------------
EXCLUDE_NOISE_REGEX = re.compile(
    r"(synthetic construct|patented|patent|cloning vector|expression vector|\bvector\b|unclassified|environmental sample|metagenome)",
    flags=re.IGNORECASE,
)
CLONE_EXP_REGEX = re.compile(
    r"(infectious clone|full-length clone|\bclone\b|\bagroinoculat\w*|\binoculat\w*|\btransgenic\b|\bmutant\b|\bchimera\b|\bglasshouse\b|\bgreenhouse\b|\bpassag\w*|\bexperimental\b)",
    flags=re.IGNORECASE,
)
MODEL_HOST_REGEX = re.compile(
    r"(nicotiana benthamiana|nicotiana glutinosa|nicotiana clevelandii|nicotiana tabacum|arabidopsis thaliana|\bn\.\s*benthamiana\b|\bn\.\s*glutinosa\b|\ba\.\s*thaliana\b)",
    flags=re.IGNORECASE,
)
CROP_HOST_REGEX = re.compile(
    r"(solanum lycopersicum|lycopersicon esculentum|capsicum|solanum tuberosum|solanum melongena|petunia|chenopodium|tomato|pepper|chili|chilli|paprika|eggplant|aubergine|potato)",
    flags=re.IGNORECASE,
)


def detect_host_context(host_str: str, iso_str: str, desc_str: str) -> str:
    combined = f"{host_str} | {iso_str} | {desc_str}".strip()
    has_model = bool(MODEL_HOST_REGEX.search(combined))
    has_crop = bool(CROP_HOST_REGEX.search(combined))
    if has_model and has_crop:
        return "Model_and_crop_mentioned"
    if has_model:
        return "Model_host_signal"
    if has_crop:
        return "Crop_host_signal"
    if host_str.strip():
        return "Other_or_unclassified_host"
    return "Missing_host"


def run_prisma_filter(ctx: Ctx, logger: logging.Logger, input_tsv: Optional[Path] = None,
                      species_gate: bool = False, identity_tsv: Optional[Path] = None,
                      identity_threshold: Optional[float] = None) -> pd.DataFrame:
    """Step 02 logic. Returns the screened (status-annotated) dataframe."""
    base = ctx.base_dir
    input_tsv = input_tsv or base / "01_tobrfv_raw_metadata.tsv"
    screened_tsv = base / "02_prisma_screened_records.tsv"
    included_tsv = base / "02_prisma_included_records.tsv"
    prisma_counts_csv = base / "02_prisma_counts.csv"
    exclusion_summary_csv = base / "02_exclusion_reasons_summary.csv"
    min_seq_length = ctx.min_seq_length
    target_re = ctx.target_regex

    if not input_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {input_tsv}")
    logger.info("원시 메타데이터 로딩: %s", input_tsv)
    df = pd.read_csv(input_tsv, sep="\t", dtype=str, keep_default_na=False)
    total_identified = len(df)
    logger.info("PRISMA Identification (총 수집 레코드): %d건", total_identified)

    df["seq_length_num"] = pd.to_numeric(df.get("seq_length", 0), errors="coerce").fillna(0).astype(int)

    # 1. 중복 Accession 제거
    acc_key = df.get("accession_version", pd.Series([""] * len(df))).str.strip()
    acc_fallback = df.get("accession", pd.Series([""] * len(df))).str.strip()
    uid_fallback = df.get("uid", pd.Series([""] * len(df))).str.strip()
    dedup_key = acc_key.where(acc_key != "", acc_fallback)
    dedup_key = dedup_key.where(dedup_key != "", uid_fallback)
    df["_dedup_key"] = dedup_key
    is_dup = df.duplicated(subset=["_dedup_key"], keep="first")
    dup_count = int(is_dup.sum())
    after_dedup = total_identified - dup_count
    logger.info("중복 Accession 제거 후: %d건 (제외: %d건)", after_dedup, dup_count)

    # 2. 비-대상 분류군 및 노이즈 제거
    tax_col = df.get("taxonomy", pd.Series([""] * len(df)))
    org_col = df.get("organism", pd.Series([""] * len(df)))
    desc_col = df.get("description", pd.Series([""] * len(df)))
    host_col = df.get("host", pd.Series([""] * len(df)))
    iso_col = df.get("isolation_source", pd.Series([""] * len(df)))
    clone_col = df.get("clone", pd.Series([""] * len(df)))
    is_target = [
        bool(target_re.search(f"{org_col.iloc[i]} | {tax_col.iloc[i]} | {desc_col.iloc[i]}"))
        for i in range(len(df))
    ]
    not_target = pd.Series([not x for x in is_target])
    noise_match = (
        org_col.apply(lambda x: bool(EXCLUDE_NOISE_REGEX.search(x)))
        | desc_col.apply(lambda x: bool(EXCLUDE_NOISE_REGEX.search(x)))
        | tax_col.apply(lambda x: bool(EXCLUDE_NOISE_REGEX.search(x)))
    )

    # 3. 최소 서열 길이 기준 (+ config에 max_seq_length가 있으면 상한도 적용)
    too_short = df["seq_length_num"] < min_seq_length
    max_seq_length = ctx.max_seq_length
    too_long = df["seq_length_num"] > max_seq_length if max_seq_length else pd.Series([False] * len(df))

    # 4. 클론/실험 및 작물/모델 기주 플래그 부여
    df["is_clone_or_experimental_flag"] = [
        bool(clone_col.iloc[i].strip()
             or CLONE_EXP_REGEX.search(f"{desc_col.iloc[i]} | {host_col.iloc[i]} | {iso_col.iloc[i]}"))
        for i in range(len(df))
    ]
    df["host_context_flag"] = [
        detect_host_context(host_col.iloc[i], iso_col.iloc[i], desc_col.iloc[i])
        for i in range(len(df))
    ]

    statuses: List[str] = []
    reasons: List[str] = []
    for i in range(len(df)):
        if is_dup.iloc[i]:
            statuses.append("Excluded")
            reasons.append("Duplicate_accession")
        elif not_target.iloc[i]:
            statuses.append("Excluded")
            reasons.append("Non_Tobamovirus_fructirugosum_taxonomy")
        elif noise_match.iloc[i]:
            statuses.append("Excluded")
            reasons.append("Synthetic_patent_vector_unclassified_noise")
        elif too_short.iloc[i]:
            statuses.append("Excluded")
            reasons.append(f"Sequence_length_lt_{min_seq_length}nt")
        elif too_long.iloc[i]:
            statuses.append("Excluded")
            reasons.append(f"Sequence_length_gt_{max_seq_length}nt")
        else:
            statuses.append("Included")
            reasons.append("None")
    df["prisma_status"] = statuses
    df["exclusion_reason"] = reasons

    # [NEW] species gate: applied AFTER the PRISMA filter, only when requested.
    if species_gate:
        if identity_tsv is None:
            raise ValueError("--species-gate requires --identity-tsv (BLAST outfmt 6).")
        included_mask = df["prisma_status"] == "Included"
        gated = apply_species_gate(df[included_mask].copy(), Path(identity_tsv),
                                   identity_threshold if identity_threshold is not None else ctx.identity_threshold,
                                   logger)
        gated_accs = set(gated.get("accession_version", pd.Series(dtype=str)).tolist())
        gated_accs |= set(gated.get("accession", pd.Series(dtype=str)).tolist())
        gate_dropped = []
        for idx in df[included_mask].index:
            row = df.loc[idx]
            key = str(row.get("accession_version", "")).strip() or str(row.get("accession", "")).strip()
            if key not in gated_accs:
                gate_dropped.append(idx)
        for idx in gate_dropped:
            df.at[idx, "prisma_status"] = "Excluded"
            df.at[idx, "exclusion_reason"] = "Species_gate_identity_below_threshold"
        logger.info("[species-gate] PRISMA filter 후 %d건 추가 제외", len(gate_dropped))

    ex_dup = int((df["exclusion_reason"] == "Duplicate_accession").sum())
    ex_tax = int((df["exclusion_reason"] == "Non_Tobamovirus_fructirugosum_taxonomy").sum())
    ex_noise = int((df["exclusion_reason"] == "Synthetic_patent_vector_unclassified_noise").sum())
    ex_len = int((df["exclusion_reason"] == f"Sequence_length_lt_{min_seq_length}nt").sum())
    ex_long = int((df["exclusion_reason"] == f"Sequence_length_gt_{max_seq_length}nt").sum()) if max_seq_length else 0
    total_excluded = int((df["prisma_status"] == "Excluded").sum())
    total_included = int((df["prisma_status"] == "Included").sum())

    length_desc = f"Records remaining after sequence length >= {min_seq_length} nt filter"
    if max_seq_length:
        length_desc = (f"Records remaining after sequence length {min_seq_length}-{max_seq_length} nt filter")
    prisma_rows: List[Tuple[str, str, int, int]] = [
        ("Identification", f"Records retrieved from NCBI nuccore ({ctx.virus})", total_identified, 0),
        ("Deduplication", "Unique records after removing duplicate accessions", after_dedup, ex_dup),
        ("Screening_Taxonomy", f"Records remaining after excluding non-{ctx.virus} taxonomy", after_dedup - ex_tax, ex_tax),
        ("Screening_Noise", "Records remaining after excluding synthetic/patent/vector/unclassified/metagenome noise",
         after_dedup - ex_tax - ex_noise, ex_noise),
        ("Eligibility_Length", length_desc,
         total_included, ex_len + ex_long),
        ("Included", "Total records included in PRISMA baseline dataset", total_included, total_excluded),
    ]
    prisma_df = pd.DataFrame(
        prisma_rows,
        columns=["prisma_stage", "description", "remaining_or_included_count", "excluded_in_step_or_total"],
    )
    prisma_df.to_csv(prisma_counts_csv, index=False, encoding="utf-8-sig")
    reason_df = (df[df["prisma_status"] == "Excluded"]["exclusion_reason"]
                 .value_counts().reset_index())
    reason_df.columns = ["exclusion_reason", "record_count"]
    reason_df.to_csv(exclusion_summary_csv, index=False, encoding="utf-8-sig")

    out_df = df.drop(columns=["_dedup_key"])
    out_df.to_csv(screened_tsv, sep="\t", index=False, encoding="utf-8")
    out_df[out_df["prisma_status"] == "Included"].to_csv(included_tsv, sep="\t", index=False, encoding="utf-8")
    logger.info("PRISMA 필터링 완료 -> 포함: %d건, 제외: %d건", total_included, total_excluded)
    logger.info("플래그 요약 (Included 기준) - is_clone_or_experimental_flag True: %d건",
                int(out_df[out_df["prisma_status"] == "Included"]["is_clone_or_experimental_flag"].sum()))
    return out_df


def cmd_filter(ctx: Ctx, args) -> None:
    logger = ctx.log("02_prisma_filter_potyviridae.log", "02_prisma_filter_tobrfv")
    run_prisma_filter(ctx, logger,
                      input_tsv=Path(args.input) if getattr(args, "input", None) else None,
                      species_gate=args.species_gate,
                      identity_tsv=args.identity_tsv,
                      identity_threshold=getattr(args, "identity_threshold", None))


# ---------------------------------------------------------------------------
# Step 02_05 — ToBRFV-only rebuild (02_05_rebuild_tobrfv_only.py).
# Combined filter + stratify + extract in one pass, with its OWN rules that
# differ from steps 02/03 (see PRISMA_CONSOLIDATION_NOTES.md). Preserved as a
# separate subcommand; the `all` chain uses the sequential steps instead.
# ---------------------------------------------------------------------------
TOBRFV_PATTERN_REBUILD = re.compile(
    r"(tobamo\s*virus\s+fructirugosum|tomato\s+brown\s+rugose\s+fruit\s+virus|\btobrfv\b)",
    flags=re.IGNORECASE,
)
EXCLUDED_NOISE_PATTERN_REBUILD = re.compile(
    r"(synthetic\s+construct|vector|plasmid|patent|clone|artificial)",
    flags=re.IGNORECASE,
)


def rebuild_is_tobrfv_row(row: pd.Series) -> bool:
    org = str(row.get("organism", "")).strip()
    tax = str(row.get("taxonomy", "")).strip()
    desc = str(row.get("description", "")).strip()
    if tax and not tax.lower().startswith("viruses"):
        return False
    if TOBRFV_PATTERN_REBUILD.search(org) or TOBRFV_PATTERN_REBUILD.search(tax):
        return True
    if (not org or org.lower() in {"unknown.", "unidentified", "virus"}) and TOBRFV_PATTERN_REBUILD.search(desc):
        return True
    return False


def rebuild_normalize_host_scientific(raw_host: str, iso_source: str = "") -> str:
    h = str(raw_host).strip()
    if not h or h.lower() in {"na", "n/a", "none", "unknown", "missing", "unidentified"}:
        iso = str(iso_source).strip()
        if iso and ENV_OR_NON_PLANT_KEYWORDS.search(iso):
            return "environmental"
        return ""
    h_clean = h.split(";")[0].strip()
    h_clean = re.sub(r"\([^)]*\)", "", h_clean).strip()
    h_clean = re.sub(r"\b(cv\.|var\.|subsp\.|f\.|cultivar|variety)\b.*$", "", h_clean, flags=re.IGNORECASE).strip()
    h_clean = re.sub(r"\s+(L\.|Mill\.|Greenm\.|Dunal|Sendtn\.|Willd\.)$", "", h_clean).strip()
    h_clean = re.sub(r"\s+", " ", h_clean).strip(" ,.-")
    low = h_clean.lower()
    if any(k in low for k in ["sewage", "wastewater", "environmental", "irrigation", "drainage"]):
        return "environmental"
    if low in COMMON_TO_SCIENTIFIC:
        return COMMON_TO_SCIENTIFIC[low]
    tokens = h_clean.split()
    if len(tokens) >= 3 and tokens[1].lower() in {"x", "×"}:
        return f"{tokens[0].capitalize()} x {tokens[2].lower()}"
    if len(tokens) >= 2 and tokens[0][0].isalpha() and tokens[1].lower() not in {"sp", "sp.", "spp", "spp."}:
        return f"{tokens[0].capitalize()} {tokens[1].lower()}"
    if len(tokens) >= 2 and tokens[1].lower() in {"sp", "sp.", "spp", "spp."}:
        return f"{tokens[0].capitalize()} sp."
    return h_clean


def rebuild_classify_host_stratum(row: pd.Series, norm_host: str) -> str:
    clone_val = str(row.get("clone", "")).strip()
    iso_src = str(row.get("isolation_source", "")).strip()
    desc = str(row.get("description", "")).strip()
    combined_exp = f"{clone_val} {iso_src} {desc}".lower()
    if re.search(r"\b(clone|infectious\s+clone|mutant|chimera|in\s+vitro|transcript)\b", combined_exp):
        return "Experimental_or_clone_context"
    if not norm_host:
        return "Missing_host"
    if ENV_OR_NON_PLANT_KEYWORDS.search(norm_host):
        return "Environmental_or_non_plant_source"
    if re.search(r"(arabidopsis|nicotiana\s+benthamiana)", norm_host, flags=re.IGNORECASE):
        return "Model_host_context"
    return "Natural_or_field_host_candidate"


def rebuild_extract_country(row: pd.Series) -> str:
    for col in ("country", "geo_loc_name"):
        val = str(row.get(col, "")).strip()
        if val and val.lower() not in {"na", "n/a", "none", "unknown", "missing"}:
            c = val.split(":")[0].strip()
            if c == "United States":
                return "USA"
            return c
    return ""


def rebuild_extract_submitter_ref_country(row: pd.Series, sample_ctry: str) -> Tuple[str, str]:
    for col in ("ref_summary", "description"):
        txt = str(row.get(col, "")).strip()
        if not txt:
            continue
        for ctry in KNOWN_COUNTRIES:
            if re.search(r"\b" + re.escape(ctry) + r"\b", txt, flags=re.IGNORECASE):
                c_norm = "USA" if ctry == "United States" else ctry
                return c_norm, col
    if sample_ctry:
        return sample_ctry, "fallback_sample_country"
    return "", ""


def rebuild_extract_year(row: pd.Series) -> str:
    for col in ("collection_date", "create_date", "update_date"):
        val = str(row.get(col, "")).strip()
        m = re.search(r"\b(19|20)\d{2}\b", val)
        if m:
            return m.group(0)
    return ""


def cmd_rebuild(ctx: Ctx, args) -> None:
    logger = ctx.log("02_05_rebuild_tobrfv_only.log", "02_05_rebuild_tobrfv_only")
    base = ctx.base_dir
    raw_meta_tsv = Path(args.input) if getattr(args, "input", None) else base / "01_tobrfv_raw_metadata.tsv"
    raw_fasta = base / "01_tobrfv_sequences.fasta"
    prisma_counts_csv = base / "02_prisma_counts.csv"
    exclusions_csv = base / "02_exclusion_reasons_summary.csv"
    included_tsv = base / "02_tobrfv_included_metadata.tsv"
    stratified_tsv = base / "03_tobrfv_stratified_records.tsv"
    strat_summary_csv = base / "03_stratification_summary.csv"
    complete_mono_tsv = base / "05_complete_monopartite_metadata.tsv"
    complete_mono_fasta = base / "05_complete_monopartite_genomes.fasta"
    near_complete_tsv = base / "05_near_complete_metadata.tsv"
    near_complete_fasta = base / "05_near_complete_genomes.fasta"
    summary_csv = base / "05_genome_extraction_summary.csv"

    t0 = time.time()
    if not raw_meta_tsv.exists():
        raise FileNotFoundError(f"원천 메타데이터 파일이 없습니다: {raw_meta_tsv}")
    df = pd.read_csv(raw_meta_tsv, sep="\t", dtype=str, keep_default_na=False)
    n_total = len(df)

    dup_mask = df.duplicated(subset=["accession_version"], keep="first") if "accession_version" in df.columns else pd.Series([False] * n_total)
    n_dup = int(dup_mask.sum())
    df_dedup = df[~dup_mask].copy()
    df_dedup["len_num"] = pd.to_numeric(df_dedup.get("seq_length", ""), errors="coerce").fillna(0).astype(int)
    df_dedup["is_tobrfv"] = df_dedup.apply(rebuild_is_tobrfv_row, axis=1)
    is_lt200 = df_dedup["len_num"] < 200
    is_noise = df_dedup.apply(
        lambda r: bool(EXCLUDED_NOISE_PATTERN_REBUILD.search(f"{r.get('organism', '')} {r.get('description', '')}")),
        axis=1,
    )
    is_non_tobrfv = ~df_dedup["is_tobrfv"]
    excl_reason = []
    for lt200, non_t, nz in zip(is_lt200, is_non_tobrfv, is_noise):
        if non_t:
            excl_reason.append("Non_Tobamovirus_fructirugosum_taxonomy")
        elif lt200:
            excl_reason.append("Sequence_length_lt_200nt")
        elif nz:
            excl_reason.append("Synthetic_patent_vector_unclassified_noise")
        else:
            excl_reason.append("INCLUDED")
    df_dedup["prisma_status"] = excl_reason
    inc_df = df_dedup[df_dedup["prisma_status"] == "INCLUDED"].copy()
    n_incl = len(inc_df)
    n_excl = len(df_dedup) - n_incl

    inc_df["ictv_species_binomial"] = "Tobamovirus fructirugosum"
    inc_df["genus_clean"] = "Tobamovirus"
    inc_df["host_raw"] = inc_df.get("host", "").str.strip()
    inc_df["host_scientific"] = inc_df.apply(
        lambda r: rebuild_normalize_host_scientific(r.get("host", ""), r.get("isolation_source", "")),
        axis=1,
    )
    inc_df["sample_country"] = inc_df.apply(rebuild_extract_country, axis=1)
    sub_pairs = inc_df.apply(lambda r: rebuild_extract_submitter_ref_country(r, r["sample_country"]), axis=1)
    inc_df["submitter_ref_country"] = [p[0] for p in sub_pairs]
    inc_df["submitter_ref_country_source"] = [p[1] for p in sub_pairs]
    inc_df["year_analysis"] = inc_df.apply(rebuild_extract_year, axis=1)
    inc_df["genome_stratum"] = inc_df["len_num"].apply(
        lambda n: classify_genome_stratum(n, ctx.complete_min_nt, ctx.near_min_nt))
    inc_df["host_stratum"] = inc_df.apply(lambda r: rebuild_classify_host_stratum(r, r["host_scientific"]), axis=1)

    inc_df.to_csv(included_tsv, sep="\t", index=False, encoding="utf-8")
    inc_df.to_csv(stratified_tsv, sep="\t", index=False, encoding="utf-8")

    prisma_rows = [
        {"prisma_stage": "Identification", "remaining_or_included_count": n_total, "excluded_in_step_or_total": 0},
        {"prisma_stage": "Deduplication", "remaining_or_included_count": len(df_dedup), "excluded_in_step_or_total": n_dup},
        {"prisma_stage": "Included", "remaining_or_included_count": n_incl, "excluded_in_step_or_total": n_excl},
    ]
    pd.DataFrame(prisma_rows).to_csv(prisma_counts_csv, index=False, encoding="utf-8-sig")
    excl_counts = df_dedup[df_dedup["prisma_status"] != "INCLUDED"]["prisma_status"].value_counts()
    excl_rows = [{"exclusion_reason": k, "record_count": int(v)} for k, v in excl_counts.items()]
    pd.DataFrame(excl_rows).to_csv(exclusions_csv, index=False, encoding="utf-8-sig")

    strat_rows = []
    for g_cat, cnt in inc_df["genome_stratum"].value_counts().items():
        strat_rows.append({"dimension": "Genome_stratum", "category": g_cat,
                           "record_count": int(cnt),
                           "pct_of_included": round(100.0 * int(cnt) / max(1, n_incl), 2)})
    for h_cat, cnt in inc_df["host_stratum"].value_counts().items():
        strat_rows.append({"dimension": "Host_stratum", "category": h_cat,
                           "record_count": int(cnt),
                           "pct_of_included": round(100.0 * int(cnt) / max(1, n_incl), 2)})
    sc_pres = int((inc_df["sample_country"] != "").sum())
    sub_pres = int((inc_df["submitter_ref_country"] != "").sum())
    yr_pres = int((inc_df["year_analysis"] != "").sum())
    hs_pres = int((inc_df["host_scientific"] != "").sum())
    for dim, pres_cnt in [
        ("ICTV_mapping_status", n_incl),
        ("Metadata_has_sample_country", sc_pres),
        ("Metadata_has_submitter_ref_country", sub_pres),
        ("Metadata_has_year", yr_pres),
        ("Metadata_has_host", hs_pres),
    ]:
        cat_name = "ictv_binomial_mapped" if dim == "ICTV_mapping_status" else "Present"
        strat_rows.append({"dimension": dim, "category": cat_name, "record_count": pres_cnt,
                           "pct_of_included": round(100.0 * pres_cnt / max(1, n_incl), 2)})
    pd.DataFrame(strat_rows).to_csv(strat_summary_csv, index=False, encoding="utf-8-sig")

    seq_map = load_fasta_map(raw_fasta, logger, strict=False)
    mono_df = inc_df[inc_df["genome_stratum"] == "Complete_monopartite_genome"].copy()
    near_df = inc_df[inc_df["genome_stratum"] == "Near_complete_genome_4500_5999nt"].copy()
    mono_df.to_csv(complete_mono_tsv, sep="\t", index=False, encoding="utf-8")
    near_df.to_csv(near_complete_tsv, sep="\t", index=False, encoding="utf-8")
    n_mono_fa = write_subset_fasta(mono_df, seq_map, complete_mono_fasta, logger,
                                   species_fixed="Tobamovirus_fructirugosum") if seq_map else len(mono_df)
    n_near_fa = write_subset_fasta(near_df, seq_map, near_complete_fasta, logger,
                                   species_fixed="Tobamovirus_fructirugosum") if seq_map else len(near_df)
    summary_rows = [
        {"subset": "Complete_monopartite_genome", "metadata_records": len(mono_df), "fasta_sequences_written": n_mono_fa},
        {"subset": "Near_complete_genome_4500_5999nt", "metadata_records": len(near_df), "fasta_sequences_written": n_near_fa},
    ]
    pd.DataFrame(summary_rows).to_csv(summary_csv, index=False, encoding="utf-8-sig")
    logger.info("ToBRFV 전용 재정리 및 기주 학명 통합 완료 (%.1f초): 원천 %d -> 포함 %d | 전장 %d건, 준전장 %d건",
                time.time() - t0, n_total, n_incl, len(mono_df), len(near_df))


# ---------------------------------------------------------------------------
# Step 03 — stratification (03_stratify_potyviridae.py, logic preserved)
# ---------------------------------------------------------------------------
def extract_genus(taxonomy: str, organism: str) -> str:
    combined = f"{taxonomy} | {organism}"
    for g in KNOWN_GENERA:
        if re.search(rf"\b{re.escape(g)}\b", combined, flags=re.IGNORECASE):
            return g
    for tok in taxonomy.split("|"):
        t = tok.strip()
        if re.match(r"^[A-Z][a-z]+virus$", t) and t.lower() != "virgaviridae":
            return t
    first_tok = organism.strip().split(" ")[0] if organism.strip() else ""
    if re.match(r"^[A-Z][a-z]+virus$", first_tok):
        return first_tok
    return "Tobamovirus"


def map_ictv_species(organism: str) -> Tuple[str, str]:
    org_clean = organism.strip()
    key = re.sub(r"\s+", " ", org_clean.lower())
    if key in ICTV_BINOMIAL_MAP:
        return ICTV_BINOMIAL_MAP[key], "ictv_binomial_mapped"
    if "fructirugosum" in key or "brown rugose fruit virus" in key:
        return "Tobamovirus fructirugosum", "ictv_binomial_mapped"
    if re.match(r"^[A-Z][a-z]+virus\s+[a-z]+$", org_clean):
        return org_clean, "ictv_binomial_as_is"
    return org_clean, "unmapped_organism"


def unify_host_scientific(host_raw: str) -> Tuple[str, str]:
    h = host_raw.strip()
    if not h or h.lower() in MISSING_TOKENS:
        return "", "missing"
    first_h = h.split(";")[0].strip()
    key = re.sub(r"\s+", " ", first_h.lower())
    if key in HOST_SCIENTIFIC_MAP:
        return HOST_SCIENTIFIC_MAP[key], "mapped_scientific"
    m = re.match(r"^([A-Za-z]+)\s+([a-z\.]+)", first_h)
    if m:
        genus_part = m.group(1).capitalize()
        sp_part = m.group(2).lower()
        return f"{genus_part} {sp_part}", "binomial_or_taxon_like"
    return first_h, "unmapped_host"


def unify_country_name(raw_name: str) -> str:
    s = raw_name.strip()
    if not s:
        return ""
    key = re.sub(r"\s+", " ", s.lower())
    if key in COUNTRY_CANONICAL_MAP:
        return COUNTRY_CANONICAL_MAP[key]
    return s


def extract_year_stratify(date_str: str) -> Optional[int]:
    if not date_str:
        return None
    m = YEAR_REGEX.search(date_str)
    if not m:
        return None
    yr = int(m.group(1))
    if 1900 <= yr <= 2026:
        return yr
    return None


def extract_sample_country_stratify(geo_loc_raw: str, country_raw: str) -> Tuple[str, str]:
    for src_name, raw_val in [("geo_loc_name", geo_loc_raw), ("country", country_raw)]:
        s = raw_val.strip()
        if s and s.lower() not in MISSING_TOKENS:
            first_entry = s.split(";")[0].strip()
            country_part = first_entry.split(":")[0].strip()
            if country_part and country_part.lower() not in MISSING_TOKENS:
                return unify_country_name(country_part), src_name
    return "", "missing"


def extract_submitter_ref_country_stratify(ref_raw: str, desc_raw: str) -> Tuple[str, str]:
    ref_s = ref_raw.strip()
    if ref_s:
        for cname, pat in COUNTRY_PATTERNS:
            if pat.search(ref_s):
                return unify_country_name(cname), "ref_summary"
    desc_s = desc_raw.strip()
    if desc_s:
        for cname, pat in COUNTRY_PATTERNS:
            if pat.search(desc_s):
                return unify_country_name(cname), "description"
    return "", "missing"


def classify_host_stratum_stratify(host_raw: str, is_exp_flag: bool, host_ctx: str) -> str:
    h_clean = host_raw.strip().lower()
    has_h = bool(h_clean and h_clean not in MISSING_TOKENS)
    if is_exp_flag:
        return "Experimental_or_clone_context"
    if host_ctx == "Model_host_signal":
        return "Model_host_context"
    if has_h:
        return "Natural_or_field_host_candidate"
    return "Missing_host"


def cmd_stratify(ctx: Ctx, args) -> None:
    logger = ctx.log("03_stratify_potyviridae.log", "03_stratify_tobrfv")
    base = ctx.base_dir
    input_tsv = Path(args.input) if args.input else base / "02_prisma_included_records.tsv"
    stratified_tsv = base / "03_tobrfv_stratified_records.tsv"
    summary_csv = base / "03_stratification_summary.csv"
    unmapped_csv = base / "03_unmapped_terms_review.csv"

    t0 = time.time()
    if not input_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {input_tsv}")
    logger.info("포함 데이터 로딩: %s", input_tsv)
    df = pd.read_csv(input_tsv, sep="\t", dtype=str, keep_default_na=False)
    n_total = len(df)
    logger.info("대상 레코드 수: %d건", n_total)

    seq_lens = pd.to_numeric(df.get("seq_length", 0), errors="coerce").fillna(0).astype(int).tolist()
    is_exp_list = (df.get("is_clone_or_experimental_flag", pd.Series(["False"] * n_total))
                   .astype(str).str.lower().isin({"true", "1", "yes"}).tolist())
    host_ctx_list = df.get("host_context_flag", pd.Series([""] * n_total)).tolist()
    tax_list = df.get("taxonomy", pd.Series([""] * n_total)).tolist()
    org_list = df.get("organism", pd.Series([""] * n_total)).tolist()
    desc_list = df.get("description", pd.Series([""] * n_total)).tolist()
    host_list = df.get("host", pd.Series([""] * n_total)).tolist()
    country_list = df.get("country", pd.Series([""] * n_total)).tolist()
    geo_loc_list = df.get("geo_loc_name", pd.Series([""] * n_total)).tolist()
    ref_list = df.get("ref_summary", pd.Series([""] * n_total)).tolist()
    col_date_list = df.get("collection_date", pd.Series([""] * n_total)).tolist()
    crt_date_list = df.get("create_date", pd.Series([""] * n_total)).tolist()

    genus_clean = [extract_genus(tax_list[i], org_list[i]) for i in range(n_total)]
    sp_pairs = [map_ictv_species(org_list[i]) for i in range(n_total)]
    ictv_species_binomial = [p[0] for p in sp_pairs]
    ictv_mapping_status = [p[1] for p in sp_pairs]
    host_pairs = [unify_host_scientific(host_list[i]) for i in range(n_total)]
    host_scientific = [p[0] for p in host_pairs]
    host_mapping_status = [p[1] for p in host_pairs]
    genome_stratum = [classify_genome_stratum(seq_lens[i], ctx.complete_min_nt, ctx.near_min_nt)
                      for i in range(n_total)]
    host_stratum = [classify_host_stratum_stratify(host_list[i], is_exp_list[i], host_ctx_list[i])
                    for i in range(n_total)]
    sample_pairs = [extract_sample_country_stratify(geo_loc_list[i], country_list[i]) for i in range(n_total)]
    sample_country = [p[0] for p in sample_pairs]
    sample_country_source = [p[1] for p in sample_pairs]
    sub_pairs = [extract_submitter_ref_country_stratify(ref_list[i], desc_list[i]) for i in range(n_total)]
    submitter_ref_country = [p[0] for p in sub_pairs]
    submitter_ref_country_source = [p[1] for p in sub_pairs]
    col_years = [extract_year_stratify(col_date_list[i]) for i in range(n_total)]
    crt_years = [extract_year_stratify(crt_date_list[i]) for i in range(n_total)]
    year_collected = [str(y) if y is not None else "" for y in col_years]
    year_created = [str(y) if y is not None else "" for y in crt_years]
    year_analysis = [str(col_years[i]) if col_years[i] is not None
                     else (str(crt_years[i]) if crt_years[i] is not None else "")
                     for i in range(n_total)]
    year_source = ["collection_date" if col_years[i] is not None
                   else ("create_date" if crt_years[i] is not None else "missing")
                   for i in range(n_total)]

    df["genus_clean"] = genus_clean
    df["ictv_species_binomial"] = ictv_species_binomial
    df["ictv_mapping_status"] = ictv_mapping_status
    df["host_scientific"] = host_scientific
    df["host_mapping_status"] = host_mapping_status
    df["genome_stratum"] = genome_stratum
    df["host_stratum"] = host_stratum
    df["sample_country"] = sample_country
    df["sample_country_source"] = sample_country_source
    df["submitter_ref_country"] = submitter_ref_country
    df["submitter_ref_country_source"] = submitter_ref_country_source
    df["year_collected"] = year_collected
    df["year_created"] = year_created
    df["year_analysis"] = year_analysis
    df["year_source"] = year_source
    df["has_host"] = df["host_scientific"] != ""
    df["has_sample_country"] = df["sample_country"] != ""
    df["has_submitter_ref_country"] = df["submitter_ref_country"] != ""
    df["has_year"] = df["year_analysis"] != ""
    df.to_csv(stratified_tsv, sep="\t", index=False, encoding="utf-8")

    unmapped_rows = []
    unmapped_org = df[df["ictv_mapping_status"] == "unmapped_organism"]["organism"].value_counts().head(100)
    for k, v in unmapped_org.items():
        unmapped_rows.append({"term_type": "organism_unmapped_ictv", "raw_term": str(k), "count": int(v)})
    unmapped_h = df[df["host_mapping_status"] == "unmapped_host"]["host"].value_counts().head(100)
    for k, v in unmapped_h.items():
        unmapped_rows.append({"term_type": "host_unmapped_scientific", "raw_term": str(k), "count": int(v)})
    pd.DataFrame(unmapped_rows).to_csv(unmapped_csv, index=False, encoding="utf-8-sig")

    rows = []
    for col, grp_name in [
        ("genus_clean", "Genus"), ("ictv_mapping_status", "ICTV_mapping_status"),
        ("host_mapping_status", "Host_mapping_status"), ("genome_stratum", "Genome_stratum"),
        ("host_stratum", "Host_stratum"), ("sample_country_source", "Sample_country_source"),
        ("submitter_ref_country_source", "Submitter_ref_country_source"), ("year_source", "Year_source"),
    ]:
        vc = df[col].value_counts()
        for k, v in vc.items():
            rows.append({"dimension": grp_name, "category": str(k), "record_count": int(v),
                         "pct_of_included": round(100.0 * int(v) / max(1, n_total), 2)})
    for flag_col, label in [
        ("has_host", "Metadata_has_host"),
        ("has_sample_country", "Metadata_has_sample_country"),
        ("has_submitter_ref_country", "Metadata_has_submitter_ref_country"),
        ("has_year", "Metadata_has_year"),
    ]:
        cnt_true = int(df[flag_col].sum())
        cnt_false = n_total - cnt_true
        rows.append({"dimension": label, "category": "Present", "record_count": cnt_true,
                     "pct_of_included": round(100.0 * cnt_true / max(1, n_total), 2)})
        rows.append({"dimension": label, "category": "Missing", "record_count": cnt_false,
                     "pct_of_included": round(100.0 * cnt_false / max(1, n_total), 2)})
    pd.DataFrame(rows).to_csv(summary_csv, index=False, encoding="utf-8-sig")
    elapsed = time.time() - t0
    logger.info("3단계 통일·층화 완료 (%.1f초 소요) -> 저장: %s", elapsed, stratified_tsv)
    logger.info("미매핑 검토 목록 저장: %s", unmapped_csv)


# ---------------------------------------------------------------------------
# Step 04 — trends (04_analyze_trends_potyviridae.py, logic preserved)
# ---------------------------------------------------------------------------
def cmd_trends(ctx: Ctx, args) -> None:
    logger = ctx.log("04_analyze_trends_potyviridae.log", "04_analyze_trends_tobrfv")
    base = ctx.base_dir
    input_tsv = base / "03_tobrfv_stratified_records.tsv"
    year_trend_csv = base / "04_yearly_trends.csv"
    species_top_csv = base / "04_top_ictv_species.csv"
    host_top_csv = base / "04_top_hosts_scientific.csv"
    sample_country_top_csv = base / "04_top_sample_countries.csv"
    submitter_country_top_csv = base / "04_top_submitter_ref_countries.csv"
    genome_host_xtab_csv = base / "04_genome_by_host_stratum.csv"

    t0 = time.time()
    if not input_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {input_tsv}")
    logger.info("층화 데이터 로딩: %s", input_tsv)
    df = pd.read_csv(input_tsv, sep="\t", dtype=str, keep_default_na=False)
    n_total = len(df)
    logger.info("총 포함 레코드 수: %d건", n_total)

    yr_valid = df[df.get("year_analysis", pd.Series([""] * n_total)).str.strip() != ""].copy()
    yr_counts = yr_valid["year_analysis"].str.strip().value_counts().sort_index()
    year_df = pd.DataFrame({"year": yr_counts.index, "record_count": yr_counts.values})
    year_df["cumulative_count"] = year_df["record_count"].cumsum()
    year_df["pct_of_dated"] = (100.0 * year_df["record_count"] / max(1, len(yr_valid))).round(2)
    year_df.to_csv(year_trend_csv, index=False, encoding="utf-8-sig")

    sp_col = df.get("ictv_species_binomial", df.get("organism", pd.Series([""] * n_total))).str.strip()
    sp_valid = df[sp_col != ""].copy()
    sp_counts = sp_valid["ictv_species_binomial"].str.strip().value_counts().head(50)
    sp_df = pd.DataFrame({
        "ictv_species_binomial": sp_counts.index,
        "record_count": sp_counts.values,
        "pct_of_included": (100.0 * sp_counts.values / max(1, n_total)).round(2),
    })
    sp_df.to_csv(species_top_csv, index=False, encoding="utf-8-sig")

    h_valid = df[df.get("host_scientific", pd.Series([""] * n_total)).str.strip() != ""].copy()
    # Unified top-host order (same rule as Table 3 and Fig05): count desc,
    # then host name asc. value_counts() alone breaks ties by first
    # occurrence, which made Fig05 and Table 3 pick different 1-record hosts.
    h_vc = h_valid["host_scientific"].str.strip().value_counts()
    h_counts = (h_vc.rename_axis("host_scientific").reset_index(name="record_count")
                .sort_values(["record_count", "host_scientific"], ascending=[False, True])
                .head(50))
    h_df = pd.DataFrame({
        "host_scientific": h_counts["host_scientific"].tolist(),
        "record_count": h_counts["record_count"].tolist(),
        "pct_of_host_present": (100.0 * h_counts["record_count"].to_numpy() / max(1, len(h_valid))).round(2),
        "pct_of_included": (100.0 * h_counts["record_count"].to_numpy() / max(1, n_total)).round(2),
    })
    h_df.to_csv(host_top_csv, index=False, encoding="utf-8-sig")

    sc_valid = df[df.get("sample_country", pd.Series([""] * n_total)).str.strip() != ""].copy()
    sc_counts = sc_valid["sample_country"].str.strip().value_counts().head(50)
    sc_df = pd.DataFrame({
        "sample_country": sc_counts.index,
        "record_count": sc_counts.values,
        "pct_of_sample_country_present": (100.0 * sc_counts.values / max(1, len(sc_valid))).round(2),
        "pct_of_included": (100.0 * sc_counts.values / max(1, n_total)).round(2),
    })
    sc_df.to_csv(sample_country_top_csv, index=False, encoding="utf-8-sig")

    sub_valid = drop_fallback_submitter(
        df[df.get("submitter_ref_country", pd.Series([""] * n_total)).str.strip() != ""].copy(), logger)
    sub_counts = sub_valid["submitter_ref_country"].str.strip().value_counts().head(50)
    sub_df = pd.DataFrame({
        "submitter_ref_country": sub_counts.index,
        "record_count": sub_counts.values,
        "pct_of_submitter_ref_country_present": (100.0 * sub_counts.values / max(1, len(sub_valid))).round(2),
        "pct_of_included": (100.0 * sub_counts.values / max(1, n_total)).round(2),
    })
    sub_df.to_csv(submitter_country_top_csv, index=False, encoding="utf-8-sig")

    xtab = pd.crosstab(df["genome_stratum"], df["host_stratum"], margins=True)
    xtab.to_csv(genome_host_xtab_csv, encoding="utf-8-sig")
    logger.info("4단계 집계 완료 (%.1f초 소요)", time.time() - t0)
    print("\n=== [상위 ICTV 종: ictv_species_binomial] ===")
    print(sp_df.head(15).to_string(index=False))
    print("\n=== [상위 15개 식물 기주: host_scientific] ===")
    print(h_df.head(15).to_string(index=False))
    print("\n=== [상위 15개 시료 채집국: sample_country] ===")
    print(sc_df.head(15).to_string(index=False))
    print("\n=== [상위 15개 제출·참고문헌국: submitter_ref_country] ===")
    print(sub_df.head(15).to_string(index=False))


# ---------------------------------------------------------------------------
# Step 05 — extract genomes (05_extract_genomes_potyviridae.py, logic preserved)
# ---------------------------------------------------------------------------
def cmd_extract(ctx: Ctx, args) -> None:
    logger = ctx.log("05_extract_genomes_potyviridae.log", "05_extract_genomes_tobrfv")
    base = ctx.base_dir
    stratified_tsv = base / "03_tobrfv_stratified_records.tsv"
    raw_fasta = base / "01_tobrfv_sequences.fasta"
    complete_mono_tsv = base / "05_complete_monopartite_metadata.tsv"
    complete_mono_fasta = base / "05_complete_monopartite_genomes.fasta"
    near_complete_tsv = base / "05_near_complete_metadata.tsv"
    near_complete_fasta = base / "05_near_complete_genomes.fasta"
    summary_csv = base / "05_genome_extraction_summary.csv"

    t0 = time.time()
    if not stratified_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {stratified_tsv}")
    df = pd.read_csv(stratified_tsv, sep="\t", dtype=str, keep_default_na=False)
    seq_map = load_fasta_map(raw_fasta, logger, strict=True)
    mono_df = df[df["genome_stratum"] == "Complete_monopartite_genome"].copy()
    near_df = df[df["genome_stratum"] == "Near_complete_genome_4500_5999nt"].copy()
    mono_df.to_csv(complete_mono_tsv, sep="\t", index=False, encoding="utf-8")
    near_df.to_csv(near_complete_tsv, sep="\t", index=False, encoding="utf-8")
    n_mono_fa = write_subset_fasta(mono_df, seq_map, complete_mono_fasta, logger)
    n_near_fa = write_subset_fasta(near_df, seq_map, near_complete_fasta, logger)
    summary_rows = [
        {"subset": "Complete_monopartite_genome", "metadata_records": len(mono_df), "fasta_sequences_written": n_mono_fa},
        {"subset": "Near_complete_genome_4500_5999nt", "metadata_records": len(near_df), "fasta_sequences_written": n_near_fa},
    ]
    pd.DataFrame(summary_rows).to_csv(summary_csv, index=False, encoding="utf-8-sig")
    logger.info("5단계 전장·준전장 게놈 추출 완료 (%.1f초 소요)", time.time() - t0)


# ---------------------------------------------------------------------------
# Step 06 — country discrepancy audit (06_audit_country_discrepancy_potyviridae.py)
# ---------------------------------------------------------------------------
def cmd_audit(ctx: Ctx, args) -> None:
    logger = ctx.log("06_audit_country_discrepancy_potyviridae.log", "06_audit_country_discrepancy_tobrfv")
    base = ctx.base_dir
    input_tsv = base / "03_tobrfv_stratified_records.tsv"
    discrepancy_tsv = base / "06_country_discrepancy_records.tsv"
    pairs_top_csv = base / "06_country_discrepancy_pairs_top.csv"
    summary_csv = base / "06_country_discrepancy_summary.csv"

    t0 = time.time()
    if not input_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {input_tsv}")
    df = pd.read_csv(input_tsv, sep="\t", dtype=str, keep_default_na=False)
    n_total = len(df)
    sc = df.get("sample_country", pd.Series([""] * n_total)).str.strip()
    sub = df.get("submitter_ref_country", pd.Series([""] * n_total)).str.strip()
    both_present = (sc != "") & (sub != "")
    both_df_all = df[both_present].copy()
    # Fix 2026-12-14: fallback-filled submitter countries are concordant by
    # construction; the comparable set excludes them (see drop_fallback_submitter).
    both_df = drop_fallback_submitter(both_df_all, logger)
    n_fallback = len(both_df_all) - len(both_df)
    sc_both = both_df["sample_country"].str.strip()
    sub_both = both_df["submitter_ref_country"].str.strip()
    is_match = sc_both.str.lower() == sub_both.str.lower()
    matched_df = both_df[is_match].copy()
    disc_df = both_df[~is_match].copy()
    disc_df["country_pair"] = (disc_df["sample_country"].str.strip() + " -> "
                               + disc_df["submitter_ref_country"].str.strip())
    keep_cols = [c for c in [
        "accession_version", "organism", "ictv_species_binomial", "genus_clean",
        "host_scientific", "sample_country", "sample_country_source",
        "submitter_ref_country", "submitter_ref_country_source", "country_pair",
        "year_analysis", "description",
    ] if c in disc_df.columns]
    disc_df[keep_cols].to_csv(discrepancy_tsv, sep="\t", index=False, encoding="utf-8")
    pair_counts = disc_df["country_pair"].value_counts().head(50)
    pairs_df = pd.DataFrame({
        "country_pair_sample_to_submitter_ref": pair_counts.index,
        "record_count": pair_counts.values,
        "pct_of_discrepant": (100.0 * pair_counts.values / max(1, len(disc_df))).round(2),
    })
    pairs_df.to_csv(pairs_top_csv, index=False, encoding="utf-8-sig")
    summary_rows = [
        {"metric": "total_included_records", "count": int(n_total)},
        {"metric": "both_sample_and_submitter_ref_present", "count": int(len(both_df_all))},
        {"metric": "excluded_fallback_submitter", "count": int(n_fallback)},
        {"metric": "comparable_after_fallback_gate", "count": int(len(both_df))},
        {"metric": "both_present_and_identical", "count": int(len(matched_df))},
        {"metric": "both_present_and_discrepant", "count": int(len(disc_df))},
        {"metric": "discrepancy_rate_pct_among_both_present",
         "count": round(100.0 * len(disc_df) / max(1, len(both_df)), 2)},
    ]
    pd.DataFrame(summary_rows).to_csv(summary_csv, index=False, encoding="utf-8-sig")
    logger.info("6단계 국가 불일치 점검 완료 (%.1f초 소요)", time.time() - t0)
    logger.info("양쪽 보유: %d건 | fallback 제외: %d건 | 비교 가능: %d건 | 일치: %d건 | 불일치: %d건 (비교 가능 중 %.2f%%)",
                len(both_df_all), n_fallback, len(both_df), len(matched_df), len(disc_df),
                100.0 * len(disc_df) / max(1, len(both_df)))
    print("\n=== [불일치 요약] ===")
    print(pd.DataFrame(summary_rows).to_string(index=False))
    print("\n=== [상위 15개 불일치 경로: sample_country -> submitter_ref_country] ===")
    print(pairs_df.head(15).to_string(index=False))
    print("\n=== [대표 불일치 레코드 샘플 10건] ===")
    sample_cols = [c for c in ["accession_version", "ictv_species_binomial", "sample_country",
                               "submitter_ref_country", "year_analysis"] if c in disc_df.columns]
    print(disc_df[sample_cols].head(10).to_string(index=False))


# ---------------------------------------------------------------------------
# Step 07 — complete-genome analysis (07_analyze_complete_genomes_potyviridae.py)
# ---------------------------------------------------------------------------
def cmd_complete(ctx: Ctx, args) -> None:
    logger = ctx.log("07_analyze_complete_genomes_potyviridae.log", "07_analyze_complete_genomes_tobrfv")
    base = ctx.base_dir
    input_tsv = base / "05_complete_monopartite_metadata.tsv"
    species_csv = base / "07_complete_top_ictv_species.csv"
    host_csv = base / "07_complete_top_hosts_scientific.csv"
    sample_ctry_csv = base / "07_complete_top_sample_countries.csv"
    sub_ctry_csv = base / "07_complete_top_submitter_ref_countries.csv"
    year_csv = base / "07_complete_yearly_trends.csv"

    t0 = time.time()
    if not input_tsv.exists():
        raise FileNotFoundError(f"입력 파일이 없습니다: {input_tsv}")
    df = pd.read_csv(input_tsv, sep="\t", dtype=str, keep_default_na=False)
    n_total = len(df)
    logger.info("전장 게놈(Complete_monopartite_genome, >=6000 nt) 대상 레코드 수: %d건", n_total)

    sp_valid = df[df.get("ictv_species_binomial", pd.Series([""] * n_total)).str.strip() != ""].copy()
    sp_counts = sp_valid["ictv_species_binomial"].str.strip().value_counts().head(50)
    sp_df = pd.DataFrame({
        "ictv_species_binomial": sp_counts.index,
        "record_count": sp_counts.values,
        "pct_of_complete_genomes": (100.0 * sp_counts.values / max(1, n_total)).round(2),
    })
    sp_df.to_csv(species_csv, index=False, encoding="utf-8-sig")

    h_valid = df[df.get("host_scientific", pd.Series([""] * n_total)).str.strip() != ""].copy()
    h_counts = h_valid["host_scientific"].str.strip().value_counts().head(50)
    h_df = pd.DataFrame({
        "host_scientific": h_counts.index,
        "record_count": h_counts.values,
        "pct_of_host_present": (100.0 * h_counts.values / max(1, len(h_valid))).round(2),
        "pct_of_complete_genomes": (100.0 * h_counts.values / max(1, n_total)).round(2),
    })
    h_df.to_csv(host_csv, index=False, encoding="utf-8-sig")

    sc_valid = df[df.get("sample_country", pd.Series([""] * n_total)).str.strip() != ""].copy()
    sc_counts = sc_valid["sample_country"].str.strip().value_counts().head(50)
    sc_df = pd.DataFrame({
        "sample_country": sc_counts.index,
        "record_count": sc_counts.values,
        "pct_of_sample_country_present": (100.0 * sc_counts.values / max(1, len(sc_valid))).round(2),
        "pct_of_complete_genomes": (100.0 * sc_counts.values / max(1, n_total)).round(2),
    })
    sc_df.to_csv(sample_ctry_csv, index=False, encoding="utf-8-sig")

    sub_valid = drop_fallback_submitter(
        df[df.get("submitter_ref_country", pd.Series([""] * n_total)).str.strip() != ""].copy(), logger)
    sub_counts = sub_valid["submitter_ref_country"].str.strip().value_counts().head(50)
    sub_df = pd.DataFrame({
        "submitter_ref_country": sub_counts.index,
        "record_count": sub_counts.values,
        "pct_of_submitter_ref_country_present": (100.0 * sub_counts.values / max(1, len(sub_valid))).round(2),
        "pct_of_complete_genomes": (100.0 * sub_counts.values / max(1, n_total)).round(2),
    })
    sub_df.to_csv(sub_ctry_csv, index=False, encoding="utf-8-sig")

    yr_valid = df[df.get("year_analysis", pd.Series([""] * n_total)).str.strip() != ""].copy()
    yr_counts = yr_valid["year_analysis"].str.strip().value_counts().sort_index()
    yr_df = pd.DataFrame({"year": yr_counts.index, "record_count": yr_counts.values})
    yr_df["cumulative_count"] = yr_df["record_count"].cumsum()
    yr_df["pct_of_dated_complete"] = (100.0 * yr_df["record_count"] / max(1, len(yr_valid))).round(2)
    yr_df.to_csv(year_csv, index=False, encoding="utf-8-sig")
    logger.info("7단계 전장 게놈 집계 완료 (%.1f초 소요)", time.time() - t0)
    print("\n=== [전장 게놈 상위 ICTV 종] ===")
    print(sp_df.head(15).to_string(index=False))
    print("\n=== [전장 게놈 상위 15개 식물 기주] ===")
    print(h_df.head(15).to_string(index=False))
    print("\n=== [전장 게놈 상위 15개 시료 채집국] ===")
    print(sc_df.head(15).to_string(index=False))
    print("\n=== [전장 게놈 상위 15개 제출·참고문헌국] ===")
    print(sub_df.head(15).to_string(index=False))


# ---------------------------------------------------------------------------
# Figure helpers (draw_box / draw_arrow existed in two different signatures:
# 08_fig01 (potyviridae) uses title+body text; 08_fig01 (tobrfv) uses a lines
# list and FancyArrowPatch. Both are kept, renamed to avoid collision.)
# ---------------------------------------------------------------------------
def draw_box_flow(ax, x, y, w, h, title, body, edge_color, face_color,
                  title_color="#111827", title_size=15.0, body_size=12.6):
    """08_fig01 (potyviridae) style box: title + free-form body text."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.005,rounding_size=0.012",
                         linewidth=2.2, edgecolor=edge_color, facecolor=face_color)
    ax.add_patch(box)
    ax.text(x + 0.013, y + h - 0.015, title, fontsize=title_size, fontweight="bold",
            color=title_color, va="top", ha="left")
    ax.text(x + 0.013, y + h - 0.056, body, fontsize=body_size, color="#111827",
            va="top", ha="left", linespacing=1.25)


def draw_arrow_flow(ax, x1, y1, x2, y2, color="#374151"):
    """08_fig01 (potyviridae) style arrow (annotate-based)."""
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", lw=2.6, color=color, shrinkA=0, shrinkB=0))


def draw_box_lines(ax, x, y, w, h, title, lines, edge_color, face_color, title_color):
    """08_fig01 (tobrfv) style box: title + list of lines."""
    from matplotlib.patches import FancyBboxPatch
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.015",
                         linewidth=1.5, edgecolor=edge_color, facecolor=face_color, zorder=2)
    ax.add_patch(box)
    ax.text(x + 0.014, y + h - 0.022, title, ha="left", va="top", fontsize=13.5,
            fontweight="bold", color=title_color, zorder=3)
    ax.text(x + 0.014, y + h - 0.062, "\n".join(lines), ha="left", va="top",
            fontsize=11.8, linespacing=1.5, color="#111827", zorder=3)


def draw_arrow_fancy(ax, x0, y0, x1, y1, color="#475569"):
    """08_fig01 (tobrfv) style arrow (FancyArrowPatch)."""
    from matplotlib.patches import FancyArrowPatch
    arr = FancyArrowPatch((x0, y0), (x1, y1),
                          arrowstyle="-|>,head_length=6.5,head_width=3.8",
                          linewidth=1.6, color=color, zorder=4)
    ax.add_patch(arr)


# ---------------------------------------------------------------------------
# Figure 01 — PRISMA flow (08_fig01, two variants preserved)
#   variant=potyviridae: reads 02/03/06/07 summary CSVs (older, 07:53).
#   variant=tobrfv:      reads the stratified TSV directly and computes counts
#                        from data (newer, 10:21; default).
# ---------------------------------------------------------------------------
def fig01_potyviridae(ctx: Ctx, logger: logging.Logger) -> None:
    import matplotlib.pyplot as plt
    base = ctx.base_dir
    prisma_df = pd.read_csv(base / "02_prisma_counts.csv", dtype=str, keep_default_na=False)
    excl_df = pd.read_csv(base / "02_exclusion_reasons_summary.csv", dtype=str, keep_default_na=False)
    strat_df = pd.read_csv(base / "03_stratification_summary.csv", dtype=str, keep_default_na=False)
    t0 = time.time()
    n_ident = get_count(prisma_df, "prisma_stage", "Identification", "remaining_or_included_count", 0)
    n_dup = get_count(prisma_df, "prisma_stage", "Deduplication", "excluded_in_step_or_total", 0)
    n_incl = get_count(prisma_df, "prisma_stage", "Included", "remaining_or_included_count", 0)
    n_excl = get_count(prisma_df, "prisma_stage", "Included", "excluded_in_step_or_total", 0)
    n_len_lt200 = get_count(excl_df, "exclusion_reason", "Sequence_length_lt_200nt", "record_count", 0)
    n_noise = get_count(excl_df, "exclusion_reason", "Synthetic_patent_vector_unclassified_noise", "record_count", 0)
    n_non_target = get_count(excl_df, "exclusion_reason", "Non_Tobamovirus_fructirugosum_taxonomy", "record_count", 0)
    n_mono = get_count(strat_df[strat_df["dimension"] == "Genome_stratum"], "category", "Complete_monopartite_genome", "record_count", 0)
    n_near = get_count(strat_df[strat_df["dimension"] == "Genome_stratum"], "category", "Near_complete_genome_4500_5999nt", "record_count", 0)
    n_partial = get_count(strat_df[strat_df["dimension"] == "Genome_stratum"], "category", "Partial_or_subgenomic", "record_count", 0)
    n_host_nat = get_count(strat_df[strat_df["dimension"] == "Host_stratum"], "category", "Natural_or_field_host_candidate", "record_count", 0)
    n_host_miss = get_count(strat_df[strat_df["dimension"] == "Host_stratum"], "category", "Missing_host", "record_count", 0)
    n_host_exp = get_count(strat_df[strat_df["dimension"] == "Host_stratum"], "category", "Experimental_or_clone_context", "record_count", 0)
    n_host_mod = get_count(strat_df[strat_df["dimension"] == "Host_stratum"], "category", "Model_host_context", "record_count", 0)
    n_sc_pres = get_count(strat_df[strat_df["dimension"] == "Metadata_has_sample_country"], "category", "Present", "record_count", 0)
    n_sub_pres = get_count(strat_df[strat_df["dimension"] == "Metadata_has_submitter_ref_country"], "category", "Present", "record_count", 0)
    n_yr_pres = get_count(strat_df[strat_df["dimension"] == "Metadata_has_year"], "category", "Present", "record_count", 0)
    mismatch_pct = 0.0
    disc_csv = base / "06_country_discrepancy_summary.csv"
    if disc_csv.exists():
        disc_df = pd.read_csv(disc_csv, dtype=str, keep_default_na=False)
        sub_m = disc_df[disc_df["metric"] == "discrepancy_rate_pct_among_both_present"]
        if not sub_m.empty:
            mismatch_pct = float(pd.to_numeric(sub_m.iloc[0]["count"], errors="coerce") or 0.0)
    top_hosts_str = "N/A"
    comp_host_csv = base / "07_complete_top_hosts_scientific.csv"
    if comp_host_csv.exists():
        ch_df = pd.read_csv(comp_host_csv, dtype=str, keep_default_na=False).head(3)
        if not ch_df.empty:
            top_hosts_str = ", ".join(f"{r['host_scientific']} ({r['record_count']})" for _, r in ch_df.iterrows())
    top_ctry_str = "N/A"
    comp_ctry_csv = base / "07_complete_top_sample_countries.csv"
    if comp_ctry_csv.exists():
        cc_df = pd.read_csv(comp_ctry_csv, dtype=str, keep_default_na=False).head(3)
        if not cc_df.empty:
            top_ctry_str = ", ".join(f"{r['sample_country']} ({r['record_count']})" for _, r in cc_df.iterrows())
    incl_pct = 100.0 * n_incl / max(1, n_ident)

    fig, ax = plt.subplots(figsize=(15.5, 7.4), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.5, 0.985, "Tobamovirus fructirugosum (ToBRFV) PRISMA Flow & Complete Genome Dataset",
            fontsize=19.5, fontweight="bold", ha="center", va="top", color="#0f172a")
    ax.text(0.5, 0.935, "NCBI nuccore | ICTV species (Tobamovirus fructirugosum), scientific hosts & sample/submitter countries",
            fontsize=13.0, ha="center", va="top", color="#334155")
    draw_box_flow(ax, x=0.012, y=0.715, w=0.465, h=0.175, title="1. Identification",
                  body=(f"• Query: Tobamovirus fructirugosum / ToBRFV\n"
                        f"• Retrieved & parsed: n = {n_ident:,}\n"
                        f"• Duplicate accessions removed: n = {n_dup:,}"),
                  edge_color="#1d4ed8", face_color="#eff6ff", title_color="#1e3a8a")
    draw_box_flow(ax, x=0.523, y=0.715, w=0.465, h=0.175, title=f"Excluded Records (Total n = {n_excl:,})",
                  body=(f"• Sequence length < 200 nt: n = {n_len_lt200:,}\n"
                        f"• Synthetic/patent/vector/noise: n = {n_noise:,}\n"
                        f"• Non-ToBRFV taxonomy / duplicates: n = {n_non_target + n_dup:,}"),
                  edge_color="#b91c1c", face_color="#fef2f2", title_color="#991b1b")
    draw_arrow_flow(ax, 0.483, 0.802, 0.517, 0.802, color="#b91c1c")
    draw_box_flow(ax, x=0.012, y=0.455, w=0.465, h=0.215, title=f"2. Included Dataset (n = {n_incl:,}; {incl_pct:.2f}%)",
                  body=(f"• Sample country present: {n_sc_pres:,} ({100.0 * n_sc_pres / max(1, n_incl):.1f}%)\n"
                        f"• Submitter/ref country: {n_sub_pres:,} ({100.0 * n_sub_pres / max(1, n_incl):.1f}%)\n"
                        f"• Analysis year present (after fallback): {n_yr_pres:,} ({100.0 * n_yr_pres / max(1, n_incl):.1f}%)\n"
                        f"• Country mismatch (comparable records): {mismatch_pct:.1f}%"),
                  edge_color="#047857", face_color="#ecfdf5", title_color="#065f46")
    draw_arrow_flow(ax, 0.244, 0.708, 0.244, 0.677, color="#047857")
    draw_box_flow(ax, x=0.523, y=0.455, w=0.465, h=0.215, title=f"Host Context Stratification (n = {n_incl:,})",
                  body=(f"• Natural/field host: {n_host_nat:,} ({100.0 * n_host_nat / max(1, n_incl):.1f}%)\n"
                        f"• Missing host: {n_host_miss:,} ({100.0 * n_host_miss / max(1, n_incl):.1f}%)\n"
                        f"• Experimental/clone: {n_host_exp:,} ({100.0 * n_host_exp / max(1, n_incl):.1f}%)\n"
                        f"• Model host: {n_host_mod:,} ({100.0 * n_host_mod / max(1, n_incl):.2f}%)"),
                  edge_color="#6d28d9", face_color="#f5f3ff", title_color="#5b21b6")
    draw_arrow_flow(ax, 0.483, 0.562, 0.517, 0.562, color="#6d28d9")
    draw_box_flow(ax, x=0.012, y=0.015, w=0.465, h=0.395, title=f"3A. Complete Genomes (>= 6,000 nt, n = {n_mono:,})",
                  body=(f"• Share of included: {100.0 * n_mono / max(1, n_incl):.2f}%\n"
                        f"• Core dataset for phylogenomics,\n"
                        f"  recombination, evolution & AI/ML\n"
                        f"Other Genome Strata (n = {n_incl - n_mono:,}):\n"
                        f"• Near-complete (4,500–5,999 nt): {n_near:,}\n"
                        f"• Partial/subgenomic (< 4,500 nt): {n_partial:,}"),
                  edge_color="#b45309", face_color="#fffbeb", title_color="#92400e")
    draw_arrow_flow(ax, 0.244, 0.448, 0.244, 0.417, color="#b45309")
    draw_box_flow(ax, x=0.523, y=0.015, w=0.465, h=0.395, title="3B. Core Dataset Highlights & Downstream Analyses",
                  body=(f"• ICTV Species: Tobamovirus fructirugosum\n"
                        f"• Top complete-genome hosts:\n"
                        f"  {top_hosts_str}\n"
                        f"• Top complete-genome sample countries:\n"
                        f"  {top_ctry_str}\n"
                        f"• Next: global distribution maps, recombination\n"
                        f"  (RDP4/5), phylodynamics & AI embeddings"),
                  edge_color="#334155", face_color="#f8fafc", title_color="#0f172a")
    plt.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
    plt.savefig(base / "08_fig01_prisma_flow_complete_genome.png", dpi=300)
    plt.savefig(base / "08_fig01_prisma_flow_complete_genome.pdf")
    plt.close(fig)
    logger.info("Saved Figure 1 PRISMA flow: %s, %s (%.1fs)",
                "08_fig01_prisma_flow_complete_genome.png", "08_fig01_prisma_flow_complete_genome.pdf",
                time.time() - t0)


def fig01_tobrfv(ctx: Ctx, logger: logging.Logger) -> None:
    import matplotlib.pyplot as plt
    base = ctx.base_dir
    t0 = time.time()
    inc_df = pd.read_csv(base / "03_tobrfv_stratified_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    n_inc = len(inc_df)
    # Retrieved / excluded counts are computed from data (fix 2026-12-11).
    # The original hardcoded n_exc=716 and the 21/4/691 split, so on the
    # filter chain (895 included) it misreported retrieved as 895+716=1,611
    # while the real retrieval was 1,571 and the real exclusion 676.
    #   retrieved: row count of 01_tobrfv_raw_metadata.tsv
    #     (fallback: Identification count in 02_prisma_counts.csv).
    #   excluded:  retrieved - included.
    #   breakdown: 02_exclusion_reasons_summary.csv (written by filter/rebuild).
    n_id = None
    raw_meta = base / "01_tobrfv_raw_metadata.tsv"
    if raw_meta.exists():
        n_id = len(pd.read_csv(raw_meta, sep="\t", dtype=str, keep_default_na=False))
    n_dup = 0
    prisma_csv = base / "02_prisma_counts.csv"
    if prisma_csv.exists():
        p_df = pd.read_csv(prisma_csv, dtype=str, keep_default_na=False)
        n_dup = get_count(p_df, "prisma_stage", "Deduplication", "excluded_in_step_or_total", 0)
        if n_id is None:
            n_id = get_count(p_df, "prisma_stage", "Identification", "remaining_or_included_count", 0)
    n_len_lt, n_noise, n_taxdup, n_other = 0, 0, 0, 0
    excl_summary = base / "02_exclusion_reasons_summary.csv"
    breakdown_ok = False
    if excl_summary.exists():
        ex_df = pd.read_csv(excl_summary, dtype=str, keep_default_na=False)
        rc = pick_col(ex_df, EXCL_REASON_CANDS)
        cnt_c = "record_count" if "record_count" in ex_df.columns else None
        if rc and cnt_c:
            ex_df[cnt_c] = pd.to_numeric(ex_df[cnt_c], errors="coerce").fillna(0).astype(int)
            reasons = ex_df[rc].astype(str).str.strip()
            n_len_lt = int(ex_df[reasons.str.match(r"Sequence_length_lt_\d+nt")][cnt_c].sum())
            n_noise = int(ex_df[reasons == "Synthetic_patent_vector_unclassified_noise"][cnt_c].sum())
            n_taxdup = int(ex_df[reasons.isin([
                "Non_Tobamovirus_fructirugosum_taxonomy",
                "Duplicate_accession",
                "Species_gate_identity_below_threshold"])][cnt_c].sum())
            if prisma_csv is None or not prisma_csv.exists():
                n_dup = int(ex_df[reasons == "Duplicate_accession"][cnt_c].sum())
            breakdown_ok = True
    if n_id is None or n_id <= 0:
        # No retrieval record available: fall back to included + excluded
        # from the breakdown (or included only if that is missing too).
        n_id = n_inc + (n_len_lt + n_noise + n_taxdup if breakdown_ok else 0)
        logger.warning("검색 건수를 원시 메타데이터/카운트 파일에서 찾지 못해 포함+제외로 추정합니다: n = %d", n_id)
    n_exc = n_id - n_inc
    if breakdown_ok:
        n_other = n_exc - (n_len_lt + n_noise + n_taxdup)
        if n_other < 0:
            logger.warning("제외 내역 합계(%d)가 제외 총계(%d)를 초과합니다. 제외 사유 요약 파일이 현재 데이터와 맞지 않을 수 있습니다.",
                           n_len_lt + n_noise + n_taxdup, n_exc)
            n_other = 0
    else:
        logger.warning("제외 사유 요약 파일이 없어 제외 내역을 표시하지 않습니다: %s", excl_summary)
    sc_c = pick_col(inc_df, SC_CANDS)
    sub_c = pick_col(inc_df, SUB_CANDS)
    host_c = pick_col(inc_df, HOST_CANDS)
    yr_c = pick_col(inc_df, YEAR_CANDS)
    st_c = pick_col(inc_df, STRATUM_CANDS)
    len_c = pick_col(inc_df, LEN_CANDS)
    sc_n = int(inc_df[sc_c].apply(is_valid_val).sum()) if sc_c else 0
    sub_n = int(inc_df[sub_c].apply(is_valid_val).sum()) if sub_c else 0
    # Fix 2026-12-11: year completeness is counted on year_analysis (now first
    # in YEAR_CANDS). The old `else n_inc` fallback reported 100% whenever no
    # raw year column existed, contradicting fig02's 93.6%.
    if yr_c:
        yr_n = int(inc_df[yr_c].apply(is_valid_val).sum())
    else:
        yr_n = 0
        logger.warning("연도 컬럼을 찾지 못했습니다 (YEAR_CANDS=%s). 분석 연도 완전성을 0으로 표시합니다.", YEAR_CANDS)
    host_n = int(inc_df[host_c].apply(is_valid_val).sum()) if host_c else 0
    mm_n, n_both, mm_pct = 178, 707, 25.18
    if sc_c and sub_c:
        both = drop_fallback_submitter(
            inc_df[inc_df[sc_c].apply(is_valid_val) & inc_df[sub_c].apply(is_valid_val)], logger)
        n_both = len(both)
        if n_both > 0:
            mm_n = int((both[sc_c].str.strip().str.lower() != both[sub_c].str.strip().str.lower()).sum())
            mm_pct = round(100.0 * mm_n / n_both, 2)
    if st_c:
        n_comp = int((inc_df[st_c].str.strip() == "Complete_monopartite_genome").sum())
        n_near = int((inc_df[st_c].str.strip() == "Near_complete_genome_4500_5999nt").sum())
        n_part = int((inc_df[st_c].str.strip() == "Partial_or_subgenomic").sum())
    else:
        n_comp, n_near, n_part = 512, 2, 341
    comp_sub = inc_df[inc_df[st_c].str.strip() == "Complete_monopartite_genome"].copy() if st_c else inc_df.copy()
    len_range_str = "6,123–6,472 nt (med 6,375)"
    if len_c and not comp_sub.empty:
        l_vals = pd.to_numeric(comp_sub[len_c], errors="coerce").dropna()
        if not l_vals.empty:
            len_range_str = f"{int(l_vals.min()):,}–{int(l_vals.max()):,} nt (med {np.median(l_vals):,.0f})"
    top_hosts_str = "Solanum lycopersicum (490), Capsicum annuum (9), environmental (3)"
    if host_c and not comp_sub.empty:
        h_vc = comp_sub[comp_sub[host_c].apply(is_valid_val)][host_c].str.strip().value_counts().head(3)
        if not h_vc.empty:
            top_hosts_str = ", ".join(f"{k.replace(chr(95), chr(32))} ({v})" for k, v in h_vc.items())
    top_ctrys_str = "Netherlands (232), Belgium (34), China (31)"
    if sc_c and not comp_sub.empty:
        c_vc = comp_sub[comp_sub[sc_c].apply(is_valid_val)][sc_c].str.strip().value_counts().head(3)
        if not c_vc.empty:
            top_ctrys_str = ", ".join(f"{k} ({v})" for k, v in c_vc.items())

    fig, ax = plt.subplots(figsize=(16.5, 5.4), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.5, 0.97, "Tobamovirus fructirugosum (ToBRFV) PRISMA Flow & Complete Genome Dataset",
            ha="center", va="top", fontsize=17, fontweight="bold", color="#0f172a")
    ax.text(0.5, 0.92, "NCBI nuccore | ICTV species (Tobamovirus fructirugosum), scientific hosts & sample/submitter countries",
            ha="center", va="top", fontsize=11.5, color="#334155")
    excl_lines = []
    if breakdown_ok:
        excl_lines.append(f"• Sequence length < {ctx.min_seq_length} nt: n = {n_len_lt:,} | Synthetic/patent/vector/noise: n = {n_noise:,}")
        excl_lines.append(f"• Non-ToBRFV taxonomy / duplicates: n = {n_taxdup:,}")
        if n_other > 0:
            excl_lines.append(f"• Other exclusion reasons: n = {n_other:,}")
    else:
        excl_lines.append("• Exclusion breakdown unavailable (no 02_exclusion_reasons_summary.csv)")
    draw_box_lines(ax, 0.025, 0.66, 0.455, 0.19, "1. Identification",
                   ["• Query: Tobamovirus fructirugosum / ToBRFV",
                    f"• Retrieved & parsed: n = {n_id:,} | Duplicates removed: n = {n_dup:,}"],
                   edge_color="#2563eb", face_color="#eff6ff", title_color="#1d4ed8")
    draw_box_lines(ax, 0.520, 0.66, 0.455, 0.19, f"Excluded Records (Total n = {n_exc:,})",
                   excl_lines,
                   edge_color="#dc2626", face_color="#fef2f2", title_color="#b91c1c")
    draw_arrow_fancy(ax, 0.486, 0.755, 0.514, 0.755, color="#b91c1c")
    inc_pct = round(100.0 * n_inc / max(1, n_id), 2)
    draw_box_lines(ax, 0.025, 0.36, 0.455, 0.23, f"2. Included Dataset (n = {n_inc:,}; {inc_pct:.2f}%)",
                   [f"• Sample country present: {sc_n:,} ({100.0*sc_n/max(1,n_inc):.1f}%) | Submitter/ref: {sub_n:,} ({100.0*sub_n/max(1,n_inc):.1f}%)",
                    f"• Analysis year present (after fallback): {yr_n:,} ({100.0*yr_n/max(1,n_inc):.1f}%)",
                    f"• Country mismatch (comparable records): {mm_n:,}/{n_both:,} ({mm_pct:.2f}%)"],
                   edge_color="#16a34a", face_color="#f0fdf4", title_color="#15803d")
    draw_box_lines(ax, 0.520, 0.36, 0.455, 0.23, f"Host Context Stratification (n = {n_inc:,})",
                   [f"• Natural/field host: {host_n:,} ({100.0*host_n/max(1,n_inc):.1f}%)",
                    f"• Missing host: {n_inc - host_n:,} ({100.0*(n_inc-host_n)/max(1,n_inc):.1f}%)",
                    "• Experimental/clone: 0 (0.0%) | Model host: 0 (0.00%)"],
                   edge_color="#7c3aed", face_color="#f5f3ff", title_color="#6d28d9")
    draw_arrow_fancy(ax, 0.2525, 0.652, 0.2525, 0.598, color="#15803d")
    draw_arrow_fancy(ax, 0.486, 0.475, 0.514, 0.475, color="#6d28d9")
    comp_pct = round(100.0 * n_comp / max(1, n_inc), 2)
    near_pct = round(100.0 * n_near / max(1, n_inc), 2)
    part_pct = round(100.0 * n_part / max(1, n_inc), 2)
    draw_box_lines(ax, 0.025, 0.04, 0.455, 0.25, f"3. Genome Completeness Stratification (n = {n_inc:,})",
                   [f"• Complete genomes (>= 6,000 nt): {n_comp:,} ({comp_pct:.2f}%)",
                    f"  Length range: {len_range_str}",
                    f"• Near-complete (4,500–5,999 nt): {n_near:,} ({near_pct:.2f}%)",
                    f"• Partial/subgenomic (< 4,500 nt): {n_part:,} ({part_pct:.2f}%)"],
                   edge_color="#d97706", face_color="#fffbeb", title_color="#b45309")
    draw_box_lines(ax, 0.520, 0.04, 0.455, 0.25, "Core Dataset Highlights",
                   ["• ICTV Species: Tobamovirus fructirugosum",
                    f"• Top hosts: {top_hosts_str}",
                    f"• Top sample countries: {top_ctrys_str}",
                    f"• Country mismatch paths audited: {mm_n:,} records across hosts/sources"],
                   edge_color="#1e293b", face_color="#f8fafc", title_color="#0f172a")
    draw_arrow_fancy(ax, 0.2525, 0.352, 0.2525, 0.298, color="#b45309")
    draw_arrow_fancy(ax, 0.486, 0.165, 0.514, 0.165, color="#334155")
    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    plt.savefig(base / "08_fig01_prisma_flow_complete_genome.png", dpi=300)
    plt.savefig(base / "08_fig01_prisma_flow_complete_genome.pdf")
    plt.close(fig)
    logger.info("Saved unified Figure 1: %s, %s (%.1fs)",
                "08_fig01_prisma_flow_complete_genome.png", "08_fig01_prisma_flow_complete_genome.pdf",
                time.time() - t0)


def cmd_fig01(ctx: Ctx, args) -> None:
    logger = ctx.log("08_fig01_prisma_flow_complete_genome_tobrfv.log", "08_fig01_tobrfv")
    if args.variant == "potyviridae":
        fig01_potyviridae(ctx, logger)
    else:
        fig01_tobrfv(ctx, logger)


# ---------------------------------------------------------------------------
# Figure 02 — yearly trends & metadata completeness (09_fig02, logic preserved)
# ---------------------------------------------------------------------------
def cmd_fig02(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("09_fig02_yearly_trends_metadata_completeness_potyviridae.log", "09_fig02_yearly_trends_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    yr_all = pd.read_csv(base / "04_yearly_trends.csv", dtype=str, keep_default_na=False)
    yr_comp = pd.read_csv(base / "07_complete_yearly_trends.csv", dtype=str, keep_default_na=False)
    strat_df = pd.read_csv(base / "03_stratification_summary.csv", dtype=str, keep_default_na=False)
    n_incl = 0
    prisma_csv = base / "02_prisma_counts.csv"
    if prisma_csv.exists():
        p_df = pd.read_csv(prisma_csv, dtype=str, keep_default_na=False)
        sub_p = p_df[p_df["prisma_stage"] == "Included"]
        if not sub_p.empty:
            n_incl = int(pd.to_numeric(sub_p.iloc[0]["remaining_or_included_count"], errors="coerce") or 0)
    n_mono = 0
    genome_csv = base / "05_genome_extraction_summary.csv"
    if genome_csv.exists():
        g_df = pd.read_csv(genome_csv, dtype=str, keep_default_na=False)
        sub_g = g_df[g_df["subset"] == "Complete_monopartite_genome"]
        if not sub_g.empty:
            n_mono = int(pd.to_numeric(sub_g.iloc[0]["metadata_records"], errors="coerce") or 0)
    yr_all["yr"] = pd.to_numeric(yr_all["year"], errors="coerce")
    yr_all["cnt_all"] = pd.to_numeric(yr_all["record_count"], errors="coerce").fillna(0)
    yr_all = yr_all.dropna(subset=["yr"])
    yr_all = yr_all[(yr_all["yr"] >= 2014) & (yr_all["yr"] <= 2026)].sort_values("yr")
    yr_comp["yr"] = pd.to_numeric(yr_comp["year"], errors="coerce")
    yr_comp["cnt_comp"] = pd.to_numeric(yr_comp["record_count"], errors="coerce").fillna(0)
    yr_comp = yr_comp.dropna(subset=["yr"])
    yr_comp = yr_comp[(yr_comp["yr"] >= 2014) & (yr_comp["yr"] <= 2026)].sort_values("yr")
    merged_yr = pd.merge(yr_all[["yr", "cnt_all"]], yr_comp[["yr", "cnt_comp"]],
                         on="yr", how="outer").fillna(0).sort_values("yr")
    meta_items = [
        ("ICTV species", get_pct(strat_df, "ICTV_mapping_status", "ictv_binomial_mapped", 0.0) + get_pct(strat_df, "ICTV_mapping_status", "ictv_binomial_as_is", 0.0)),
        ("Sample country", get_pct(strat_df, "Metadata_has_sample_country", "Present", 0.0)),
        ("Submitter/ref country", get_pct(strat_df, "Metadata_has_submitter_ref_country", "Present", 0.0)),
        ("Analysis year", get_pct(strat_df, "Metadata_has_year", "Present", 0.0)),
        ("Scientific host", get_pct(strat_df, "Metadata_has_host", "Present", 0.0)),
    ]
    meta_items_rev = list(reversed(meta_items))
    labels = [x[0] for x in meta_items_rev]
    present_pcts = [min(100.0, max(0.0, x[1])) for x in meta_items_rev]
    missing_pcts = [round(100.0 - p, 2) for p in present_pcts]

    fig, axes = plt.subplots(1, 2, figsize=(16, 7.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Temporal Trajectory & Metadata Completeness",
                 fontsize=18.5, fontweight="bold", y=0.975, color="#0f172a")
    ax_a = axes[0]
    ax_a.bar(merged_yr["yr"], merged_yr["cnt_all"], width=0.72, color="#2563eb", alpha=0.85,
             label=f"Included dataset (n = {n_incl:,})")
    ax_a.bar(merged_yr["yr"], merged_yr["cnt_comp"], width=0.72, color="#d97706", alpha=0.95,
             label=f"Complete genomes >= 6kb (n = {n_mono:,})")
    ax_a.set_title("A. Annual Records (2014–2026)", fontsize=14.5, fontweight="bold", pad=36, color="#111827")
    ax_a.set_xlabel("Year", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_a.set_ylabel("Record count", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_a.set_xlim(2013.3, 2026.7)
    ax_a.tick_params(axis="both", labelsize=11.0, colors="#1f2937")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)
    ax_a.legend(loc="upper left", fontsize=11.0, frameon=True, facecolor="white", edgecolor="#cbd5e1")
    # Submitter country: split filled field into independently derived vs
    # fallback-filled (copied from sample country) when the stratified
    # records are available, so the bar matches the fallback-gated audit.
    fallback_pct = 0.0
    strat_tsv = base / "03_tobrfv_stratified_records.tsv"
    if strat_tsv.exists():
        s_df = pd.read_csv(strat_tsv, sep="\t", dtype=str, keep_default_na=False)
        src_c = pick_col(s_df, ["submitter_ref_country_source"])
        if src_c and len(s_df) > 0:
            fallback_pct = round(100.0 * (s_df[src_c].str.strip() == "fallback_sample_country").sum() / len(s_df), 2)
    ax_b = axes[1]
    y_pos = list(range(len(labels)))
    ax_b.barh(y_pos, present_pcts, height=0.58, color="#059669", label="Present (%)")
    if fallback_pct > 0 and "Submitter/ref country" in labels:
        i_sub = labels.index("Submitter/ref country")
        indep_pct = round(present_pcts[i_sub] - fallback_pct, 2)
        ax_b.barh([i_sub], [fallback_pct], left=[indep_pct], height=0.58,
                  color="#f59e0b", alpha=0.95, label="Copied from sample country (%)")
        ax_b.text(indep_pct / 2.0, i_sub, f"{indep_pct:.1f}%", va="center", ha="center",
                  fontsize=11.5, fontweight="bold", color="white")
    ax_b.barh(y_pos, missing_pcts, left=present_pcts, height=0.58, color="#e11d48", alpha=0.88, label="Missing / Unmapped (%)")
    for i, (p, m) in enumerate(zip(present_pcts, missing_pcts)):
        if fallback_pct > 0 and labels[i] == "Submitter/ref country":
            pass  # independent share is labeled in the split-bar block above
        elif p >= 15:
            ax_b.text(p / 2.0, i, f"{p:.1f}%", va="center", ha="center",
                      fontsize=11.5, fontweight="bold", color="white")
        if m >= 10:
            m_font = 10.0 if m < 16.0 else 11.0
            ax_b.text(p + m / 2.0, i, f"{m:.1f}%", va="center", ha="center",
                      fontsize=m_font, fontweight="bold", color="white")
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(labels, fontsize=11.5, fontweight="bold", color="#111827")
    ax_b.set_xlim(0, 100)
    ax_b.set_xlabel("Share of included records (%)", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_b.set_title("B. Metadata Present vs. Missing Rate", fontsize=14.5, fontweight="bold", pad=52, color="#111827")
    ax_b.tick_params(axis="x", labelsize=11.0, colors="#1f2937")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="lower center", bbox_to_anchor=(0.47, 1.02), ncol=3, fontsize=9.2,
                frameon=True, facecolor="white", edgecolor="#cbd5e1")
    plt.subplots_adjust(left=0.055, right=0.985, top=0.81, bottom=0.11, wspace=0.52)
    plt.savefig(base / "09_fig02_yearly_trends_metadata_completeness.png", dpi=300)
    plt.savefig(base / "09_fig02_yearly_trends_metadata_completeness.pdf")
    plt.close(fig)
    logger.info("Saved Figure 2 yearly trends & metadata completeness: %s, %s (%.1fs)",
                "09_fig02_yearly_trends_metadata_completeness.png",
                "09_fig02_yearly_trends_metadata_completeness.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 03 — world map (10_fig03, logic preserved; geopandas/cartopy optional,
# falls back to built-in continent polygons when neither is available)
# ---------------------------------------------------------------------------
def load_real_world_polygons(ctx: Ctx, logger: logging.Logger):
    world_geojson_cache = ctx.base_dir / "ne_110m_admin_0_countries.geojson"
    try:
        import geopandas as gpd
    except Exception as exc:
        logger.warning("geopandas import 실패 (%s) -> cartopy/폴백 확인", exc)
        gpd = None
    if gpd is not None:
        search_roots = [ctx.base_dir, Path("/usr/share"), Path("/opt"), Path.home()]
        candidates = [world_geojson_cache] if world_geojson_cache.exists() else []
        for root in search_roots:
            if not root.exists():
                continue
            for pat in ("*110m_admin_0_countries*.shp", "*110m_admin_0_countries*.geojson", "*ne_110m*.geojson"):
                try:
                    for p in root.rglob(pat):
                        if p.is_file() and p not in candidates:
                            candidates.append(p)
                except Exception:
                    continue
        for p in candidates[:8]:
            try:
                gdf = gpd.read_file(p)
                if gdf is not None and not gdf.empty:
                    for col in ("CONTINENT", "continent", "NAME", "name", "ADMIN", "admin"):
                        if col in gdf.columns:
                            gdf = gdf[~gdf[col].astype(str).str.contains("Antarctica", case=False, na=False)]
                            break
                    logger.info("실제 세계 국경 폴리곤 로드 완료: %s (rows=%d)", p, len(gdf))
                    return ("geopandas", gdf)
            except Exception:
                continue
        urls = [
            "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_admin_0_countries.geojson",
            "https://d2ad6b4ur7yvpq.cloudfront.net/naturalearth-3.3.0/ne_110m_admin_0_countries.geojson",
        ]
        for url in urls:
            try:
                logger.info("Natural Earth 110m 실제 세계 지도 경계 다운로드 시도: %s", url)
                req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=20) as resp:
                    world_geojson_cache.write_bytes(resp.read())
                gdf = gpd.read_file(world_geojson_cache)
                if gdf is not None and not gdf.empty:
                    for col in ("CONTINENT", "continent", "NAME", "name", "ADMIN", "admin"):
                        if col in gdf.columns:
                            gdf = gdf[~gdf[col].astype(str).str.contains("Antarctica", case=False, na=False)]
                            break
                    logger.info("실제 세계 국경 GeoJSON 다운로드 및 캐싱 완료: %s", world_geojson_cache.name)
                    return ("geopandas", gdf)
            except Exception as exc:
                logger.warning("GeoJSON 다운로드 실패 (%s): %s", url, exc)
    try:
        import cartopy.io.shapereader as shpreader
        shp_path = shpreader.natural_earth(resolution="110m", category="cultural", name="admin_0_countries")
        reader = shpreader.Reader(shp_path)
        geoms = [rec.geometry for rec in reader.records()
                 if "Antarctica" not in str(rec.attributes.get("CONTINENT", ""))]
        if geoms:
            logger.info("Cartopy Natural Earth 실제 국경 폴리곤 로드 완료 (%d countries)", len(geoms))
            return ("cartopy_geoms", geoms)
    except Exception as exc:
        logger.warning("Cartopy shapereader 사용 불가: %s", exc)
    logger.warning("외부 지도 데이터 접근 불가로 기본 대륙 폴리곤을 사용합니다.")
    return ("fallback", None)


def draw_map_panel(ax, counts_series: pd.Series, title: str, cmap_name: str, map_backend, top_n: int = 8) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    ax.set_facecolor("#eef6fc")
    mode, payload = map_backend
    if mode == "geopandas" and payload is not None:
        payload.plot(ax=ax, color="#e2e8f0", edgecolor="#64748b", linewidth=0.45, zorder=1)
    elif mode == "cartopy_geoms" and payload is not None:
        from shapely.geometry import Polygon as ShpPoly, MultiPolygon as ShpMulti
        for geom in payload:
            polys = [geom] if isinstance(geom, ShpPoly) else (list(geom.geoms) if isinstance(geom, ShpMulti) else [])
            for poly in polys:
                coords = list(poly.exterior.coords)
                ax.add_patch(Polygon(coords, closed=True, facecolor="#e2e8f0", edgecolor="#64748b", linewidth=0.45, zorder=1))
    else:
        for coords in FALLBACK_CONTINENTS:
            poly = Polygon(coords, closed=True, facecolor="#e2e8f0", edgecolor="#64748b", linewidth=0.55, zorder=1)
            ax.add_patch(poly)
    valid = counts_series[counts_series.index.isin(COUNTRY_COORDS.keys())].sort_values(ascending=False)
    top_df = valid.head(top_n)
    max_v = max(1.0, float(top_df.max())) if not top_df.empty else 1.0
    cmap = plt.get_cmap(cmap_name)
    for ctry, cnt in top_df.items():
        lon, lat = COUNTRY_COORDS[ctry]
        val = int(cnt)
        norm_v = np.clip(np.sqrt(val / max_v), 0.18, 1.0)
        color = cmap(0.35 + 0.60 * norm_v)
        size = 85 + 270 * norm_v
        ax.scatter(lon, lat, s=size, color=color, edgecolors="#0f172a", linewidth=0.85, zorder=3)
        dx, dy, ha_align = LABEL_OFFSETS.get(ctry, (0, 12, "center"))
        ax.annotate(f"{ctry} ({val:,})", xy=(lon, lat), xytext=(dx, dy), textcoords="offset points",
                    ha=ha_align, va="center", fontsize=8.4, fontweight="bold", color="#0f172a",
                    bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#cbd5e1", linewidth=0.4, alpha=0.90),
                    arrowprops=dict(arrowstyle="-", color="#475569", lw=0.65, shrinkA=0, shrinkB=4), zorder=4)
    ax.set_xlim(-170, 185)
    ax.set_ylim(-58, 84)
    ax.set_xlabel("Longitude", fontsize=10.5, fontweight="bold", color="#1f2937")
    ax.set_ylabel("Latitude", fontsize=10.5, fontweight="bold", color="#1f2937")
    ax.set_title(title, fontsize=12.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(axis="both", labelsize=9.2, colors="#1f2937")
    ax.grid(True, linestyle=":", alpha=0.35, zorder=0)


def cmd_fig03(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("10_fig03_world_map_sample_vs_submitter_country_potyviridae.log", "10_fig03_world_map")
    base = ctx.base_dir
    t0 = time.time()
    strat_path = base / "03_tobrfv_stratified_records.tsv"
    comp_path = base / "05_complete_monopartite_metadata.tsv"
    inc_df = None
    comp_df = None
    if strat_path.exists() and strat_path.is_file():
        inc_df = pd.read_csv(strat_path, sep="\t", dtype=str, keep_default_na=False)
        logger.info("Loaded included records %s (rows=%d)", strat_path.name, len(inc_df))
    if comp_path.exists() and comp_path.is_file():
        comp_df = pd.read_csv(comp_path, sep="\t", dtype=str, keep_default_na=False)
        logger.info("Loaded complete genome records %s (rows=%d)", comp_path.name, len(comp_df))
    if inc_df is None and comp_df is not None:
        inc_df = comp_df.copy()
    if inc_df is None:
        for p in [base / "05_complete_monopartite_metadata.tsv", base / "03_tobrfv_stratified_records.tsv"]:
            if p.exists() and p.is_file():
                inc_df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
                break
    if inc_df is None:
        raise FileNotFoundError("No record file found for Figure 3.")
    sc_c = pick_col(inc_df, SC_CANDS)
    sub_c = pick_col(inc_df, SUB_CANDS)
    st_c = pick_col(inc_df, STRATUM_CANDS)
    if comp_df is None:
        if st_c:
            comp_df = inc_df[inc_df[st_c].str.strip() == "Complete_monopartite_genome"].copy()
        else:
            comp_df = inc_df.copy()
    elif st_c and st_c in comp_df.columns:
        exact_comp = comp_df[comp_df[st_c].str.strip() == "Complete_monopartite_genome"].copy()
        if not exact_comp.empty:
            comp_df = exact_comp
    map_backend = load_real_world_polygons(ctx, logger)
    n_inc = len(inc_df)
    n_comp = len(comp_df)
    sc_inc = inc_df[inc_df[sc_c].apply(is_valid_val)][sc_c].str.strip().value_counts() if sc_c else pd.Series(dtype=int)
    inc_indep = drop_fallback_submitter(inc_df, logger)
    comp_indep = drop_fallback_submitter(comp_df, logger)
    sub_inc = inc_indep[inc_indep[sub_c].apply(is_valid_val)][sub_c].str.strip().value_counts() if sub_c else pd.Series(dtype=int)
    sc_comp = comp_df[comp_df[sc_c].apply(is_valid_val)][sc_c].str.strip().value_counts() if sc_c else pd.Series(dtype=int)
    sub_comp = comp_indep[comp_indep[sub_c].apply(is_valid_val)][sub_c].str.strip().value_counts() if sub_c else pd.Series(dtype=int)
    n_sub_inc = int(sub_inc.sum())
    n_sub_comp = int(sub_comp.sum())
    fig, axes = plt.subplots(2, 2, figsize=(19.2, 10.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Global Distribution: Sample vs. Submitter/Ref Country",
                 fontsize=18.2, fontweight="bold", y=0.975, color="#0f172a")
    draw_map_panel(axes[0, 0], sc_inc, f"A. Sample Country (Included, n = {n_inc:,})", "Blues", map_backend, top_n=8)
    draw_map_panel(axes[0, 1], sub_inc, f"B. Submitter / Ref Country (Included, n = {n_sub_inc:,})", "Reds", map_backend, top_n=8)
    draw_map_panel(axes[1, 0], sc_comp, f"C. Sample Country (Complete Genome, n = {n_comp:,})", "Greens", map_backend, top_n=8)
    draw_map_panel(axes[1, 1], sub_comp, f"D. Submitter / Ref Country (Complete Genome, n = {n_sub_comp:,})", "Oranges", map_backend, top_n=8)
    plt.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.07, wspace=0.16, hspace=0.26)
    plt.savefig(base / "10_fig03_world_map_sample_vs_submitter_country.png", dpi=300)
    plt.savefig(base / "10_fig03_world_map_sample_vs_submitter_country.pdf")
    plt.close(fig)
    logger.info("Saved Figure 3 (Complete Genome n=%d): %s, %s (%.1fs)", n_comp,
                "10_fig03_world_map_sample_vs_submitter_country.png",
                "10_fig03_world_map_sample_vs_submitter_country.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Original manuscript Figures 4-7 (restored 2026-12-11, --variant orig)
# The original ToBRFV scripts 11_fig04 / 12_fig05 / 14_fig06 / 17_fig07
# (alluvial, mismatch network, top-12 paths, breadth scatter) were NOT
# carried into the consolidated fig04-fig07, which are redesigns (bar
# charts). The code below restores them faithfully, adapted only to the
# consolidated conventions (shared pick_col/is_valid_val/format_host_label,
# Ctx.base_dir, ctx.log, PALETTE_STRATUM/STRATUM_SHORT/PALETTE_CTRY).
# See PRISMA_CONSOLIDATION_NOTES.md §15.
# ---------------------------------------------------------------------------
def _orig_resolve_table(ctx, logger, need_sc, need_sub, need_host):
    """First candidate table with the required columns (original resolve_table).

    Candidates, in order: 03_tobrfv_stratified_records.tsv (written by
    stratify/rebuild), then 05_complete_monopartite_metadata.tsv (written
    by extract/complete). Returns (df, sc_c, sub_c, host_c, st_c); any
    column role not present in the chosen file is None.
    """
    candidates = [
        ctx.base_dir / "03_tobrfv_stratified_records.tsv",
        ctx.base_dir / "05_complete_monopartite_metadata.tsv",
    ]
    for p in candidates:
        if p.exists() and p.is_file():
            df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
            sc_c = pick_col(df, SC_CANDS)
            sub_c = pick_col(df, SUB_CANDS)
            host_c = pick_col(df, HOST_CANDS)
            st_c = pick_col(df, STRATUM_CANDS)
            if (not need_sc or sc_c) and (not need_sub or sub_c) and (not need_host or host_c):
                logger.info("Loaded %s (rows=%d)", p.name, len(df))
                return df, sc_c, sub_c, host_c, st_c
    raise FileNotFoundError("No ToBRFV record table with the required columns found.")


# Figure 04 (bar-chart version) — top 10 discrepancy paths + host mismatch.
# NOTE: this is a REDESIGN, not the original 11_fig04 alluvial. The original
# (Stratum -> Host -> Country flow + top-10 hosts) is cmd_fig04_orig below,
# reached with `fig04 --variant orig`. See PRISMA_CONSOLIDATION_NOTES.md §15.
# ---------------------------------------------------------------------------
def cmd_fig04(ctx: Ctx, args) -> None:
    if getattr(args, "variant", "bar") == "orig":
        cmd_fig04_orig(ctx, args)
        return
    import matplotlib.pyplot as plt
    logger = ctx.log("11_fig04_country_mismatch_paths_host_potyviridae.log", "11_fig04_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    pairs_df = pd.read_csv(base / "06_country_discrepancy_pairs_top.csv", dtype=str, keep_default_na=False)
    pairs_df["record_count"] = pd.to_numeric(pairs_df["record_count"], errors="coerce").fillna(0)
    pairs_df = pairs_df.head(10).copy()
    pairs_df["pair"] = pairs_df["country_pair_sample_to_submitter_ref"]
    pairs_df = pairs_df.iloc[::-1].copy()

    fig, axes = plt.subplots(1, 2, figsize=(17.6, 8.4), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Country Attribution Discrepancy & Host Patterns",
                 fontsize=18.2, fontweight="bold", y=0.985, color="#0f172a")
    ax_a = axes[0]
    ax_a.set_facecolor("white")
    cmap = plt.get_cmap("Reds")
    norm_v = (pairs_df["record_count"] - pairs_df["record_count"].min()) / max(1.0, pairs_df["record_count"].max() - pairs_df["record_count"].min())
    colors = [cmap(0.42 + 0.53 * v) for v in norm_v]
    bars = ax_a.barh(pairs_df["pair"], pairs_df["record_count"], height=0.64,
                     color=colors, edgecolor="#475569", linewidth=0.7)
    for bar, v in zip(bars, pairs_df["record_count"]):
        ax_a.text(bar.get_width() + max(0.35, pairs_df["record_count"].max() * 0.025), bar.get_y() + bar.get_height() / 2,
                  f"{int(v)}", va="center", ha="left", fontsize=11.0, fontweight="bold", color="#0f172a")
    ax_a.set_xlabel("Discrepant record count (n)", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_a.set_title("A. Top 10 Sample → Submitter/Ref Country Paths", fontsize=14.8, fontweight="bold", pad=34, color="#111827")
    ax_a.tick_params(axis="both", labelsize=11.5, colors="#1f2937")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="x", linestyle="--", alpha=0.35)
    ax_a.set_xlim(0, pairs_df["record_count"].max() * 1.30 if len(pairs_df) else 1)
    ax_b = axes[1]
    ax_b.set_facecolor("white")
    inc_df = pd.read_csv(base / "03_tobrfv_stratified_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    host_c = pick_col(inc_df, HOST_CANDS)
    sc_c = pick_col(inc_df, SC_CANDS)
    sub_c = pick_col(inc_df, SUB_CANDS)
    inc_df["mismatch"] = "No/Unknown"
    both = inc_df[inc_df[sc_c].apply(is_valid_val) & inc_df[sub_c].apply(is_valid_val)].copy()
    both["mismatch"] = np.where(both[sc_c].str.strip().str.lower() != both[sub_c].str.strip().str.lower(),
                                "Mismatch", "Match")
    host_known = both[both[host_c].apply(is_valid_val)].copy()
    host_known["host_clean"] = host_known[host_c].str.strip()
    grp = host_known.groupby("host_clean").agg(total=("mismatch", "size"), mismatch=("mismatch", lambda s: (s == "Mismatch").sum())).reset_index()
    grp["mismatch_pct"] = 100.0 * grp["mismatch"] / grp["total"]
    grp["pct_total"] = 100.0 * grp["total"] / grp["total"].sum()
    grp = grp.sort_values("total", ascending=False)
    n_ge10 = int((grp["total"] >= 10).sum())
    host_totals = grp[grp["total"] >= 10].copy()
    if host_totals.empty:
        # Small cohorts have no host with n>=10; fall back to all hosts so
        # panel B still renders (original code crashed on empty frames).
        host_totals = grp.copy()
    host_totals = host_totals.sort_values("total", ascending=False).head(10)
    # Fix 2026-12-11: the title used to hardcode "Top 10 hosts" even when
    # only 2 hosts had n>=10. The title now reflects the number actually shown.
    if n_ge10 >= 10:
        title_b = "B. Host-Specific Mismatch Rate (Top 10 hosts, n ≥ 10)"
    elif n_ge10 > 0:
        title_b = f"B. Host-Specific Mismatch Rate ({n_ge10} hosts with n ≥ 10)"
    else:
        title_b = "B. Host-Specific Mismatch Rate (all hosts)"
    host_totals["host_display"] = [f"{h} ({int(n):,})" for h, n in
                                   zip(host_totals["host_clean"], host_totals["total"])]
    bar_colors = ["#c0392b" if pct >= 25 else "#2980b9" if pct >= 15 else "#27ae60" for pct in host_totals["mismatch_pct"]]
    bars_b = ax_b.barh(host_totals["host_display"], host_totals["mismatch_pct"], height=0.60,
                       color=bar_colors, edgecolor="#475569", linewidth=0.65)
    for bar, pct, n_host in zip(bars_b, host_totals["mismatch_pct"], host_totals["total"]):
        ax_b.text(bar.get_width() + max(0.4, 0.06 * max(1, host_totals["mismatch_pct"].max())), bar.get_y() + bar.get_height() / 2,
                  f"{pct:.1f}% (n={int(n_host):,})", va="center", ha="left", fontsize=10.8, fontweight="bold", color="#0f172a")
    ax_b.set_xlabel("Mismatch rate (% of comparable records)", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_b.set_title(title_b, fontsize=14.8, fontweight="bold", pad=34, color="#111827")
    ax_b.tick_params(axis="both", labelsize=11.5, colors="#1f2937")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="x", linestyle="--", alpha=0.35)
    ax_b.set_xlim(0, max(10.0, host_totals["mismatch_pct"].max() * 1.55) if len(host_totals) else 10)
    fig.tight_layout(rect=[0.02, 0.03, 0.99, 0.95])
    fig.savefig(base / "11_fig04_country_mismatch_paths_host.png", dpi=300, bbox_inches="tight")
    fig.savefig(base / "11_fig04_country_mismatch_paths_host.pdf", bbox_inches="tight")
    plt.close(fig)
    logger.info("Saved Figure 4: %s, %s (%.1fs)",
                "11_fig04_country_mismatch_paths_host.png", "11_fig04_country_mismatch_paths_host.pdf",
                time.time() - t0)
    logger.info("Figure 4B host-level mismatch totals: %s",
                ", ".join(f"{r['host_clean']}={int(r['total'])}" for _, r in host_totals.iterrows()))


# ---------------------------------------------------------------------------
# Figure 04 orig — original 11_fig04 alluvial (manuscript Fig 4), restored.
# Original: 11_fig04_host_country_links_diversity_tobrfv.py (430 lines).
# Plotting logic preserved verbatim; only the duplicated helpers, the
# hardcoded BASE_DIR and the logger setup are consolidated. Output:
# 11_fig04_host_country_links_diversity.png/.pdf and
# 11_fig04_host_country_diversity.tsv — no collision with the bar-chart
# fig04 outputs (11_fig04_country_mismatch_paths_host.*).
# NOTE: panel A is a FILTERED flow (top 7 hosts x top 7 countries), so its
# stratum counts (e.g. 342 complete / 165 partial / 2 near-complete on the
# real rebuild data) are subset counts, not the full 512/341/2. Kept as-is.
# ---------------------------------------------------------------------------
def orig_draw_ribbon(ax, x0, y0_bot, y0_top, x1, y1_bot, y1_top, color, alpha):
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path as MplPath
    xm = 0.5 * (x0 + x1)
    verts = [
        (x0, y0_bot),
        (xm, y0_bot),
        (xm, y1_bot),
        (x1, y1_bot),
        (x1, y1_top),
        (xm, y1_top),
        (xm, y0_top),
        (x0, y0_top),
        (x0, y0_bot),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=2))


def orig_draw_flow_panel(ax, df, st_c, host_c, ctry_c):
    from matplotlib.patches import FancyBboxPatch
    ax.set_facecolor("white")
    work = df.copy()
    st_col = st_c or "_stratum"
    if not st_c:
        work[st_col] = "Complete_monopartite_genome"

    work[st_col] = work[st_col].astype(str).str.strip()
    work[host_c] = work[host_c].astype(str).str.strip()
    work[ctry_c] = work[ctry_c].astype(str).str.strip()
    work = work[work[host_c].apply(is_valid_val) & work[ctry_c].apply(is_valid_val)]

    stratum_order = [
        "Complete_monopartite_genome",
        "Partial_or_subgenomic",
        "Near_complete_genome_4500_5999nt",
    ]
    active_strata = [s for s in stratum_order if (work[st_col] == s).sum() > 0]
    for extra_s in work[st_col].value_counts().index.tolist():
        if extra_s not in active_strata and is_valid_val(extra_s):
            active_strata.append(extra_s)

    top_hosts = work[host_c].value_counts().head(7).index.tolist()
    f_sh = work[work[st_col].isin(active_strata) & work[host_c].isin(top_hosts)].copy()
    top_ctry = f_sh[ctry_c].value_counts().head(7).index.tolist()
    f_all = f_sh[f_sh[ctry_c].isin(top_ctry)].copy()

    st_cnts = f_all[st_col].value_counts().to_dict()
    host_cnts = f_all[host_c].value_counts().to_dict()
    ctry_cnts = f_all[ctry_c].value_counts().to_dict()

    active_strata = [s for s in active_strata if st_cnts.get(s, 0) > 0]
    top_hosts = [h for h in top_hosts if host_cnts.get(h, 0) > 0]
    top_ctry = [c for c in top_ctry if ctry_cnts.get(c, 0) > 0]

    x_st, x_host, x_ctry = 0.15, 0.46, 0.77
    bar_w = 0.018
    gap_frac = 0.16

    def compute_spans(items, counts_map, y_min=0.08, y_max=0.90):
        tot = max(1, sum(counts_map.get(k, 1) for k in items))
        avail = (y_max - y_min) * (1.0 - gap_frac)
        gap = ((y_max - y_min) * gap_frac) / max(1, len(items) - 1)
        cur = y_max
        spans = {}
        for k in items:
            h = max(0.036, avail * (counts_map.get(k, 1) / tot))
            spans[k] = (cur - h, cur)
            cur -= (h + gap)
        return spans

    st_spans = compute_spans(active_strata, st_cnts)
    host_spans = compute_spans(top_hosts, host_cnts)
    ctry_spans = compute_spans(top_ctry, ctry_cnts)

    # Ribbons: Genome Stratum -> Host
    sh_pairs = f_all.groupby([st_col, host_c]).size().reset_index(name="w").sort_values("w", ascending=False)
    st_cur = {k: v[1] for k, v in st_spans.items()}
    host_in_cur = {k: v[1] for k, v in host_spans.items()}

    for _, r in sh_pairs.iterrows():
        s, h, w = r[st_col], r[host_c], int(r["w"])
        if s not in st_spans or h not in host_spans or w <= 0:
            continue
        s_bot, s_top = st_spans[s]
        h_bot, h_top = host_spans[h]
        s_h = (s_top - s_bot) * (w / max(1, st_cnts.get(s, 1)))
        h_h = (h_top - h_bot) * (w / max(1, host_cnts.get(h, 1)))

        y0_top = st_cur[s]
        y0_bot = max(s_bot, y0_top - s_h)
        st_cur[s] = y0_bot

        y1_top = host_in_cur[h]
        y1_bot = max(h_bot, y1_top - h_h)
        host_in_cur[h] = y1_bot

        col = PALETTE_STRATUM.get(s, "#475569")
        orig_draw_ribbon(ax, x_st + bar_w, y0_bot, y0_top, x_host, y1_bot, y1_top, col, 0.30)

    # Ribbons: Host -> Sample Country
    hc_pairs = f_all.groupby([host_c, ctry_c]).size().reset_index(name="w").sort_values("w", ascending=False)
    host_out_cur = {k: v[1] for k, v in host_spans.items()}
    ctry_cur = {k: v[1] for k, v in ctry_spans.items()}

    for _, r in hc_pairs.iterrows():
        h, c, w = r[host_c], r[ctry_c], int(r["w"])
        if h not in host_spans or c not in ctry_spans or w <= 0:
            continue
        h_bot, h_top = host_spans[h]
        c_bot, c_top = ctry_spans[c]
        h_h = (h_top - h_bot) * (w / max(1, host_cnts.get(h, 1)))
        c_h = (c_top - c_bot) * (w / max(1, ctry_cnts.get(c, 1)))

        y0_top = host_out_cur[h]
        y0_bot = max(h_bot, y0_top - h_h)
        host_out_cur[h] = y0_bot

        y1_top = ctry_cur[c]
        y1_bot = max(c_bot, y1_top - c_h)
        ctry_cur[c] = y1_bot

        col_c = PALETTE_CTRY[top_ctry.index(c) % len(PALETTE_CTRY)]
        orig_draw_ribbon(ax, x_host + bar_w, y0_bot, y0_top, x_ctry, y1_bot, y1_top, col_c, 0.25)

    # Left nodes: Genome Stratum
    for s in active_strata:
        bot, top = st_spans[s]
        col = PALETTE_STRATUM.get(s, "#475569")
        ax.add_patch(FancyBboxPatch((x_st, bot), bar_w, top - bot, boxstyle="round,pad=0.002", facecolor=col, edgecolor="#0f172a", lw=0.8, zorder=4))
        s_lbl = STRATUM_SHORT.get(s, s)
        ax.text(
            x_st - 0.014,
            0.5 * (bot + top),
            f"{s_lbl} ({st_cnts.get(s, 0):,})",
            ha="right",
            va="center",
            fontsize=9.1,
            fontweight="bold",
            color="#0f172a",
            zorder=5,
        )

    # Center nodes: separate vertical spacing for left-side vs right-side staggered labels
    left_hosts = [h for idx, h in enumerate(top_hosts) if idx % 2 == 0]
    right_hosts = [h for idx, h in enumerate(top_hosts) if idx % 2 == 1]

    def stagger_group(grp_hosts, min_gap=0.095):
        out_y = {}
        prev = 9.9
        for h in grp_hosts:
            bot, top = host_spans[h]
            yc = 0.5 * (bot + top)
            y_val = min(yc, prev - min_gap) if prev < 9.0 else yc
            y_val = max(0.06, y_val)
            out_y[h] = y_val
            prev = y_val
        return out_y

    left_y = stagger_group(left_hosts, min_gap=0.105)
    right_y = stagger_group(right_hosts, min_gap=0.105)

    for idx_h, h in enumerate(top_hosts):
        bot, top = host_spans[h]
        yc_raw = 0.5 * (bot + top)
        on_right = idx_h % 2 == 1
        yc_lbl = right_y[h] if on_right else left_y[h]
        ax.add_patch(
            FancyBboxPatch(
                (x_host, bot),
                bar_w,
                max(0.014, top - bot),
                boxstyle="round,pad=0.001",
                facecolor="#1e293b",
                edgecolor="#0f172a",
                lw=0.7,
                zorder=4,
            )
        )
        lx = x_host + bar_w + 0.012 if on_right else x_host - 0.012
        lha = "left" if on_right else "right"
        anchor_x = x_host + bar_w if on_right else x_host
        ax.plot([anchor_x, lx], [yc_raw, yc_lbl], color="#475569", lw=0.75, ls="-", zorder=4)
        ax.text(
            lx,
            yc_lbl,
            f"{format_host_label(h)} ({host_cnts.get(h, 0):,})",
            ha=lha,
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.15", facecolor="#ffffff", edgecolor="#94a3b8", linewidth=0.6, alpha=0.96),
            zorder=6,
        )

    # Right nodes: Sample Country
    for c in top_ctry:
        bot, top = ctry_spans[c]
        col_c = PALETTE_CTRY[top_ctry.index(c) % len(PALETTE_CTRY)]
        ax.add_patch(FancyBboxPatch((x_ctry, bot), bar_w, top - bot, boxstyle="round,pad=0.002", facecolor=col_c, edgecolor="#0f172a", lw=0.8, zorder=4))
        ax.text(
            x_ctry + bar_w + 0.014,
            0.5 * (bot + top),
            f"{c} ({ctry_cnts.get(c, 0):,})",
            ha="left",
            va="center",
            fontsize=9.1,
            fontweight="bold",
            color="#0f172a",
            zorder=5,
        )

    ax.text(x_st + 0.5 * bar_w, 0.945, "Genome Stratum", ha="center", va="bottom", fontsize=10.6, fontweight="bold", color="#0f766e")
    ax.text(x_host + 0.5 * bar_w, 0.945, "Host / Source", ha="center", va="bottom", fontsize=10.6, fontweight="bold", color="#1e293b")
    ax.text(x_ctry + 0.5 * bar_w, 0.945, "Sample Country", ha="center", va="bottom", fontsize=10.6, fontweight="bold", color="#1d4ed8")

    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(0.02, 1.0)
    ax.axis("off")
    ax.set_title("A. Stratum → Host/Source → Country (Top 7)", fontsize=13.5, fontweight="bold", pad=10, color="#111827")


def orig_draw_host_summary_panel(ax, df, st_c, host_c, ctry_c, logger, out_tsv):
    work = df.copy()
    work[host_c] = work[host_c].astype(str).str.strip()
    work[ctry_c] = work[ctry_c].astype(str).str.strip()
    work = work[work[host_c].apply(is_valid_val)]
    if st_c:
        work["is_complete"] = work[st_c].astype(str).str.strip() == "Complete_monopartite_genome"
    else:
        work["is_complete"] = True

    rows = []
    for h, grp in work.groupby(host_c):
        n_rec = len(grp)
        n_comp = int(grp["is_complete"].sum())
        comp_pct = 100.0 * n_comp / max(1, n_rec)
        valid_c = grp[grp[ctry_c].apply(is_valid_val)][ctry_c]
        n_ctry = int(valid_c.nunique())
        top_c = str(valid_c.value_counts().index[0]) if len(valid_c) > 0 else "N/A"
        rows.append({
            "host_scientific": h,
            "n_records": n_rec,
            "complete_genomes": n_comp,
            "complete_genome_pct": round(comp_pct, 2),
            "unique_sample_countries": n_ctry,
            "top_sample_country": top_c,
        })

    stat_df = pd.DataFrame(rows).sort_values(["n_records", "complete_genomes"], ascending=[False, False]).reset_index(drop=True)
    stat_df.to_csv(out_tsv, sep="\t", index=False)
    logger.info("Saved host summary TSV to %s (%d hosts/sources)", out_tsv.name, len(stat_df))

    plot_df = stat_df.head(10).iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(plot_df))
    max_v = max(1.0, float(plot_df["n_records"].max()))

    ax.barh(y_pos, plot_df["n_records"], height=0.62, color="#2563eb", alpha=0.86, zorder=3)
    for idx, r in plot_df.iterrows():
        cnt = int(r["n_records"])
        c_pct = float(r["complete_genome_pct"])
        n_c = int(r["unique_sample_countries"])
        ax.text(
            cnt + max_v * 0.015,
            idx,
            f"{cnt:,} ({c_pct:.0f}% comp, {n_c} ctry)",
            va="center",
            ha="left",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([format_host_label(str(x)) for x in plot_df["host_scientific"]], fontsize=9.8, fontweight="bold", color="#111827")
    ax.set_xlim(0, max_v * 1.38)
    ax.set_xlabel("Record count (complete genome % & sample countries)", fontsize=11.2, fontweight="bold", color="#1f2937")
    ax.set_title("B. Top 10 Hosts & Environmental/Non-Plant Sources", fontsize=13.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(axis="x", labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)


def cmd_fig04_orig(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("11_fig04_host_country_links_diversity_tobrfv.log", "11_fig04_orig_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    df, sc_c, _sub_c, host_c, st_c = _orig_resolve_table(ctx, logger, need_sc=True, need_sub=False, need_host=True)

    fig, axes = plt.subplots(1, 2, figsize=(20.0, 8.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle(
        "Tobamovirus fructirugosum (ToBRFV): Host–Country Flow & Source Distribution",
        fontsize=19.0,
        fontweight="bold",
        y=0.975,
        color="#0f172a",
    )

    orig_draw_flow_panel(axes[0], df, st_c, host_c, sc_c)
    orig_draw_host_summary_panel(axes[1], df, st_c, host_c, sc_c, logger,
                                 base / "11_fig04_host_country_diversity.tsv")

    plt.subplots_adjust(left=0.09, right=0.985, top=0.87, bottom=0.09, wspace=0.20)
    plt.savefig(base / "11_fig04_host_country_links_diversity.png", dpi=300)
    plt.savefig(base / "11_fig04_host_country_links_diversity.pdf")
    plt.close(fig)
    logger.info("Saved refined Figure 4 (orig): %s, %s, %s (%.1fs)",
                "11_fig04_host_country_links_diversity.png",
                "11_fig04_host_country_links_diversity.pdf",
                "11_fig04_host_country_diversity.tsv", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 05 (bar-chart version) — top hosts & sample countries.
# NOTE: this is a REDESIGN, not the original 12_fig05 mismatch network. The
# original (bipartite country-mismatch network + mismatched-hosts panel) is
# cmd_fig05_orig below, reached with `fig05 --variant orig`.
# ---------------------------------------------------------------------------
def cmd_fig05(ctx: Ctx, args) -> None:
    if getattr(args, "variant", "bar") == "orig":
        cmd_fig05_orig(ctx, args)
        return
    import matplotlib.pyplot as plt
    logger = ctx.log("12_fig05_top_hosts_and_sample_countries_potyviridae.log", "12_fig05_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    fig, axes = plt.subplots(2, 1, figsize=(17.5, 12.0), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Sample Country & Host Landscape",
                 fontsize=18.5, fontweight="bold", y=0.975, color="#0f172a")

    def _prepare_top(df, col, val_col, n_inc, n_host, top_n=20, pct_of="pct_of_included"):
        df = df.copy()
        df["count"] = pd.to_numeric(df[val_col], errors="coerce").fillna(0)
        # Unified order (same rule as trends/Table 3): count desc, then name
        # asc, so Fig05 shows the same top hosts in the same order as Table 3
        # even when run on a trends file written before the fix.
        df = df.sort_values(["count", col], ascending=[False, True])
        df = df.head(top_n)
        df["pct"] = df["pct_of_included"] if pct_of == "pct_of_included" else df["pct_of_host_present"]
        df["pct"] = pd.to_numeric(df["pct"], errors="coerce").fillna(0)
        df["label"] = df.apply(lambda r: f"{r[col]} ({int(r['count']):,})", axis=1)
        df["count_num"] = df["count"].astype(int)
        return df

    # Panel order follows first citation in the manuscript: sample
    # countries are cited in Section 2.3 (Figure S1A), hosts in
    # Section 2.4 (Figure S1B). The combined bar figure is Supplementary
    # Figure S1 (one file, panels A and B).
    df_hosts = pd.read_csv(base / "04_top_hosts_scientific.csv", dtype=str, keep_default_na=False)
    n_inc = len(pd.read_csv(base / "03_tobrfv_stratified_records.tsv", sep="\t", dtype=str, keep_default_na=False))
    n_host_present = int(df_hosts["record_count"].astype(int).sum()) if not df_hosts.empty else 0
    df_hosts = _prepare_top(df_hosts, "host_scientific", "record_count", n_inc, n_host_present, top_n=20)
    df_countries = pd.read_csv(base / "04_top_sample_countries.csv", dtype=str, keep_default_na=False)
    df_countries = _prepare_top(df_countries, "sample_country", "record_count", n_inc, n_host_present, top_n=20)

    def _draw_panel(ax, df, col, title, cmap_name):
        ax.set_facecolor("white")
        cmap = plt.get_cmap(cmap_name)
        norm_vals = np.linspace(0.55, 0.98, len(df))
        bars = ax.bar(df[col], df["count_num"], width=0.68,
                      color=[cmap(v) for v in norm_vals[::-1]], edgecolor="#475569", linewidth=0.65)
        ax.set_title(title, fontsize=14.8, fontweight="bold", pad=32, color="#111827")
        ax.set_ylabel("Record count", fontsize=12.5, fontweight="bold", color="#1f2937")
        ax.set_xticks(range(len(df)))
        ax.set_xticklabels(df["label"], rotation=32, ha="right", fontsize=11.0, fontweight="bold", color="#111827")
        ax.tick_params(axis="y", labelsize=11.5, colors="#1f2937")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle="--", alpha=0.35)
        ymax = df["count_num"].max() if len(df) else 1
        ax.set_ylim(0, ymax * 1.18)
        for bar, cnt, pct in zip(bars, df["count_num"], df["pct"]):
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + ymax * 0.012,
                    f"{cnt:,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=10.0,
                    fontweight="bold", color="#0f172a")

    _draw_panel(axes[0], df_countries, "sample_country",
                "Figure S1A. Top 20 Sample Countries in Included Records", "Oranges")
    _draw_panel(axes[1], df_hosts, "host_scientific",
                "Figure S1B. Top 20 Hosts (Scientific Name) in Included Records", "Blues")
    fig.tight_layout(rect=[0.005, 0.005, 0.995, 0.94])
    fig.savefig(base / "Figure_S1_sample_country_and_host.png", dpi=300, bbox_inches="tight")
    fig.savefig(base / "Figure_S1_sample_country_and_host.pdf", bbox_inches="tight")
    plt.close(fig)

    logger.info("Saved Figure S1 (combined A/B panels): %s, %s (%.1fs)",
                "Figure_S1_sample_country_and_host.png",
                "Figure_S1_sample_country_and_host.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 05 orig — original 12_fig05 mismatch network (manuscript Fig 5),
# restored. Original: 12_fig05_mismatch_host_source_network_tobrfv.py
# (333 lines). Plotting logic preserved verbatim; only the duplicated
# helpers, the hardcoded BASE_DIR and the logger setup are consolidated.
# Output: 12_fig05_mismatch_host_source_network.png/.pdf and
# 12_fig05_mismatch_pairs_and_sources.tsv — no collision with the
# bar-chart fig05 outputs (12_fig05_top_hosts_and_sample_countries.*).
# ---------------------------------------------------------------------------
def orig_bezier_point(p0, p1, p2, t):
    u = 1.0 - t
    x = u * u * p0[0] + 2 * u * t * p1[0] + t * t * p2[0]
    y = u * u * p0[1] + 2 * u * t * p1[1] + t * t * p2[1]
    return (x, y)


def orig_draw_mismatch_network(ax, df, sc_c, sub_c, logger, out_tsv):
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    ax.set_facecolor("white")
    work = df.copy()
    work[sc_c] = work[sc_c].astype(str).str.strip()
    work[sub_c] = work[sub_c].astype(str).str.strip()
    both_valid = drop_fallback_submitter(
        work[work[sc_c].apply(is_valid_val) & work[sub_c].apply(is_valid_val)].copy(), logger)
    n_both = len(both_valid)

    mm = both_valid[both_valid[sc_c].str.lower() != both_valid[sub_c].str.lower()].copy()
    n_mm = len(mm)
    mm_pct = 100.0 * n_mm / max(1, n_both)
    logger.info("Country mismatch: %d / %d (%.2f%%)", n_mm, n_both, mm_pct)

    pair_df = (
        mm.groupby([sc_c, sub_c])
        .size()
        .reset_index(name="records")
        .sort_values("records", ascending=False)
        .reset_index(drop=True)
    )
    pair_df["pct_of_mismatch"] = (100.0 * pair_df["records"] / max(1, n_mm)).round(2)
    pair_df["pct_of_comparable"] = (100.0 * pair_df["records"] / max(1, n_both)).round(2)
    pair_df.to_csv(out_tsv, sep="\t", index=False)

    top_pairs = pair_df.head(12).copy()
    left_nodes = top_pairs[sc_c].value_counts().index.tolist()
    right_nodes = top_pairs[sub_c].value_counts().index.tolist()

    def y_positions(items, y_bot=0.08, y_top=0.88):
        if len(items) == 1:
            return {items[0]: 0.5 * (y_bot + y_top)}
        vals = np.linspace(y_top, y_bot, len(items))
        return {k: float(v) for k, v in zip(items, vals)}

    y_left = y_positions(left_nodes)
    y_right = y_positions(right_nodes)

    x_l, x_r = 0.24, 0.76
    max_w = max(1.0, float(top_pairs["records"].max())) if not top_pairs.empty else 1.0
    q75 = np.percentile(top_pairs["records"], 75) if not top_pairs.empty else 1.0

    placed_labels = []

    for idx_p, r in top_pairs.iterrows():
        s_ctry = str(r[sc_c])
        d_ctry = str(r[sub_c])
        cnt = int(r["records"])
        frac = cnt / max_w
        lw = 1.1 + 5.0 * np.sqrt(frac)
        alpha = 0.34 + 0.54 * frac
        is_high = cnt >= q75
        color = "#dc2626" if is_high else "#2563eb"

        y0 = y_left[s_ctry]
        y1 = y_right[d_ctry]
        rad = -0.14
        arrow = FancyArrowPatch(
            (x_l + 0.02, y0),
            (x_r - 0.02, y1),
            connectionstyle=f"arc3,rad={rad}",
            arrowstyle="-|>,head_length=6,head_width=3.5",
            linewidth=lw,
            color=color,
            alpha=alpha,
            zorder=2,
        )
        ax.add_patch(arrow)

        p0 = (x_l + 0.02, y0)
        p2 = (x_r - 0.02, y1)
        mx, my = 0.5 * (p0[0] + p2[0]), 0.5 * (p0[1] + p2[1])
        dx, dy = p2[0] - p0[0], p2[1] - p0[1]
        p1 = (mx - rad * dy, my + rad * dx)

        t_cand = 0.34 if (idx_p % 2 == 0) else 0.66
        lx, ly = orig_bezier_point(p0, p1, p2, t_cand)

        for prev_x, prev_y in placed_labels:
            if abs(lx - prev_x) < 0.09 and abs(ly - prev_y) < 0.036:
                ly += 0.038 if ly < 0.78 else -0.038
        placed_labels.append((lx, ly))

        ax.text(
            lx,
            ly,
            f"{cnt:,}",
            ha="center",
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color="#991b1b" if is_high else "#1e3a8a",
            bbox=dict(
                boxstyle="round,pad=0.14",
                facecolor="#fff5f5" if is_high else "#eff6ff",
                edgecolor="#fca5a5" if is_high else "#93c5fd",
                linewidth=0.5,
                alpha=0.96,
            ),
            zorder=5,
        )

    left_totals = mm.groupby(sc_c).size().to_dict()
    for c in left_nodes:
        yc = y_left[c]
        ax.add_patch(FancyBboxPatch((x_l - 0.02, yc - 0.022), 0.04, 0.044, boxstyle="round,pad=0.003", facecolor="#0f766e", edgecolor="#0f172a", lw=0.8, zorder=3))
        ax.text(x_l - 0.032, yc, f"{c} ({left_totals.get(c, 0):,})", ha="right", va="center", fontsize=9.2, fontweight="bold", color="#0f172a", zorder=5)

    right_totals = mm.groupby(sub_c).size().to_dict()
    for c in right_nodes:
        yc = y_right[c]
        ax.add_patch(FancyBboxPatch((x_r - 0.02, yc - 0.022), 0.04, 0.044, boxstyle="round,pad=0.003", facecolor="#b45309", edgecolor="#0f172a", lw=0.8, zorder=3))
        ax.text(x_r + 0.032, yc, f"{c} ({right_totals.get(c, 0):,})", ha="left", va="center", fontsize=9.2, fontweight="bold", color="#0f172a", zorder=5)

    ax.text(x_l, 0.94, "Sample Country", ha="center", va="bottom", fontsize=10.8, fontweight="bold", color="#0f766e")
    ax.text(x_r, 0.94, "Submitter / Ref Country", ha="center", va="bottom", fontsize=10.8, fontweight="bold", color="#b45309")

    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(0.02, 1.0)
    ax.axis("off")
    ax.set_title(
        f"A. Country Mismatch Network ({n_mm:,} / {n_both:,}, {mm_pct:.2f}%)",
        fontsize=13.5,
        fontweight="bold",
        pad=10,
        color="#111827",
    )
    return mm


def orig_draw_mismatch_host_panel(ax, mm_df, host_c, st_c):
    if mm_df.empty or not host_c:
        ax.text(0.5, 0.5, "Host metadata unavailable in mismatch subset", ha="center", va="center", fontsize=11)
        ax.axis("off")
        return

    work = mm_df.copy()
    work[host_c] = work[host_c].astype(str).str.strip()
    work = work[work[host_c].apply(is_valid_val)]
    if work.empty:
        ax.text(0.5, 0.5, "No valid host records in mismatch subset", ha="center", va="center", fontsize=11)
        ax.axis("off")
        return

    if st_c:
        work["stratum_grp"] = np.where(
            work[st_c].astype(str).str.strip() == "Complete_monopartite_genome",
            "Complete (>=6 kb)",
            "Non-complete (<6 kb)",
        )
    else:
        work["stratum_grp"] = "Complete (>=6 kb)"

    piv = work.pivot_table(index=host_c, columns="stratum_grp", aggfunc="size", fill_value=0)
    for col_name in ["Complete (>=6 kb)", "Non-complete (<6 kb)"]:
        if col_name not in piv.columns:
            piv[col_name] = 0
    piv["total"] = piv["Complete (>=6 kb)"] + piv["Non-complete (<6 kb)"]
    piv = piv.sort_values("total", ascending=False).head(10).iloc[::-1]

    y_pos = np.arange(len(piv))
    max_v = max(1.0, float(piv["total"].max()))

    ax.barh(y_pos, piv["Complete (>=6 kb)"], height=0.60, color="#0d9488", label="Complete (>=6 kb)", zorder=3)
    ax.barh(
        y_pos,
        piv["Non-complete (<6 kb)"],
        left=piv["Complete (>=6 kb)"],
        height=0.60,
        color="#f59e0b",
        label="Non-complete (<6 kb)",
        zorder=3,
    )

    for idx, (h_name, row) in enumerate(piv.iterrows()):
        tot = int(row["total"])
        comp = int(row["Complete (>=6 kb)"])
        ax.text(
            tot + max_v * 0.015,
            idx,
            f"{tot:,} ({comp:,} comp)",
            va="center",
            ha="left",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([format_host_label(str(x)) for x in piv.index], fontsize=9.8, fontweight="bold", color="#111827")
    ax.set_xlim(0, max_v * 1.32)
    ax.set_xlabel("Mismatched records by genome completeness", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_title("B. Hosts & Environmental Sources in Mismatched Records", fontsize=13.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(axis="x", labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=9.2)


def cmd_fig05_orig(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("12_fig05_mismatch_host_source_network_tobrfv.log", "12_fig05_orig_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    df, sc_c, sub_c, host_c, st_c = _orig_resolve_table(ctx, logger, need_sc=True, need_sub=True, need_host=False)

    fig, axes = plt.subplots(1, 2, figsize=(19.8, 8.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle(
        "Tobamovirus fructirugosum (ToBRFV): Country Mismatch & Host/Source Coupling",
        fontsize=19.0,
        fontweight="bold",
        y=0.975,
        color="#0f172a",
    )

    mm_df = orig_draw_mismatch_network(axes[0], df, sc_c, sub_c, logger,
                                       base / "12_fig05_mismatch_pairs_and_sources.tsv")
    orig_draw_mismatch_host_panel(axes[1], mm_df, host_c, st_c)

    plt.subplots_adjust(left=0.14, right=0.98, top=0.87, bottom=0.09, wspace=0.25)
    plt.savefig(base / "12_fig05_mismatch_host_source_network.png", dpi=300)
    plt.savefig(base / "12_fig05_mismatch_host_source_network.pdf")
    plt.close(fig)
    logger.info("Saved refined Figure 5 (orig): %s, %s, %s (%.1fs)",
                "12_fig05_mismatch_host_source_network.png",
                "12_fig05_mismatch_host_source_network.pdf",
                "12_fig05_mismatch_pairs_and_sources.tsv", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 06 (bar-chart version) — genome completeness.
# NOTE: this is a REDESIGN, not the original 14_fig06 top-mismatch-paths
# figure. The original (top-12 stacked paths + total-vs-mismatched hosts)
# is cmd_fig06_orig below, reached with `fig06 --variant orig`.
# ---------------------------------------------------------------------------
def cmd_fig06(ctx: Ctx, args) -> None:
    if getattr(args, "variant", "bar") == "orig":
        cmd_fig06_orig(ctx, args)
        return
    import matplotlib.pyplot as plt
    logger = ctx.log("14_fig06_genome_completeness_distribution_potyviridae.log", "14_fig06_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    summary_path = base / "05_genome_extraction_summary.csv"
    counts = {"Complete_monopartite_genome": 0, "Near_complete_genome_4500_5999nt": 0}
    if summary_path.exists():
        g_df = pd.read_csv(summary_path, dtype=str, keep_default_na=False)
        for _, r in g_df.iterrows():
            if r["subset"] in counts:
                counts[r["subset"]] = int(pd.to_numeric(r["metadata_records"], errors="coerce") or 0)
    n_inc = 0
    prisma_csv = base / "02_prisma_counts.csv"
    if prisma_csv.exists():
        p_df = pd.read_csv(prisma_csv, dtype=str, keep_default_na=False)
        sub_p = p_df[p_df["prisma_stage"] == "Included"]
        if not sub_p.empty:
            n_inc = int(pd.to_numeric(sub_p.iloc[0]["remaining_or_included_count"], errors="coerce") or 0)
    n_comp = counts["Complete_monopartite_genome"]
    n_near = counts["Near_complete_genome_4500_5999nt"]
    n_partial = max(0, n_inc - n_comp - n_near)

    strat_path = base / "03_tobrfv_stratified_records.tsv"
    length_stats = {}
    if strat_path.exists():
        df = pd.read_csv(strat_path, sep="\t", dtype=str, keep_default_na=False)
        len_c = pick_col(df, LEN_CANDS)
        st_c = pick_col(df, STRATUM_CANDS)
        if len_c and st_c:
            df["len_num"] = pd.to_numeric(df[len_c], errors="coerce")
            for label in ["Complete_monopartite_genome", "Near_complete_genome_4500_5999nt", "Partial_or_subgenomic"]:
                sub_df = df[df[st_c].str.strip() == label]["len_num"].dropna()
                if not sub_df.empty:
                    length_stats[label] = summarize_numeric(sub_df)

    labels = ["Complete\n(>=6,000 nt)", "Near-complete\n(4,500–5,999 nt)", "Partial / subgenomic\n(<4,500 nt)"]
    vals = [n_comp, n_near, n_partial]
    pcts = [100.0 * v / max(1, n_inc) for v in vals]
    fig, axes = plt.subplots(1, 2, figsize=(16.5, 7.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Genome Completeness Stratification",
                 fontsize=18.5, fontweight="bold", y=0.985, color="#0f172a")
    ax_a = axes[0]
    ax_a.set_facecolor("white")
    bar_colors = ["#059669", "#d97706", "#64748b"]
    bars = ax_a.bar(labels, vals, width=0.62, color=bar_colors, edgecolor="#334155", linewidth=1.0)
    for bar, v, p in zip(bars, vals, pcts):
        ax_a.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(8, n_inc * 0.012),
                  f"{v:,}\n({p:.2f}%)", ha="center", va="bottom", fontsize=12.5, fontweight="bold", color="#0f172a")
    ax_a.set_title("A. Genome Completeness Stratification", fontsize=15.0, fontweight="bold", pad=30, color="#111827")
    ax_a.set_ylabel("Record count", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_a.tick_params(axis="both", labelsize=11.5, colors="#1f2937")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)
    ax_a.set_ylim(0, max(vals) * 1.22 if max(vals) > 0 else 1)
    ax_b = axes[1]
    ax_b.set_facecolor("white")
    # Fix 2026-12-11: Mean ± SD column removed. Sequence length is bimodal,
    # so the manuscript revision dropped mean ± SD; only median / range / IQR
    # remain. Column widths are set explicitly so the "Partial/subgenomic"
    # row label is no longer clipped at the left edge.
    rows_b = [["Stratum", "n", "Median (nt)", "Range (nt)", "IQR (nt)"]]
    order = ["Complete_monopartite_genome", "Near_complete_genome_4500_5999nt", "Partial_or_subgenomic"]
    short_label = {"Complete_monopartite_genome": "Complete",
                   "Near_complete_genome_4500_5999nt": "Near-complete",
                   "Partial_or_subgenomic": "Partial/subgenomic"}
    for key in order:
        st = length_stats.get(key)
        n_key = {"Complete_monopartite_genome": n_comp, "Near_complete_genome_4500_5999nt": n_near, "Partial_or_subgenomic": n_partial}[key]
        if st:
            rows_b.append([short_label[key], f"{n_key:,}", f"{st['median']:,.0f}",
                           f"{st['min']:,.0f}–{st['max']:,.0f}", f"{st['q1']:,.0f}–{st['q3']:,.0f}"])
        else:
            rows_b.append([short_label[key], f"{n_key:,}", "—", "—", "—"])
    table_b = ax_b.table(cellText=rows_b, loc="center", cellLoc="center",
                         colWidths=[0.30, 0.10, 0.17, 0.22, 0.21])
    table_b.auto_set_font_size(False)
    table_b.set_fontsize(10.8)
    table_b.scale(1.0, 1.85)
    for (row, col), cell in table_b.get_celld().items():
        cell.set_edgecolor("#94a3b8")
        cell.set_linewidth(0.8)
        if row == 0:
            cell.set_facecolor("#1e293b")
            cell.set_text_props(color="white", weight="bold")
        elif row % 2 == 0:
            cell.set_facecolor("#f1f5f9")
    ax_b.set_title("B. Sequence Length Summary by Genome Stratum", fontsize=15.0, fontweight="bold", pad=30, color="#111827")
    ax_b.axis("off")
    fig.tight_layout(rect=[0.02, 0.02, 0.99, 0.94])
    fig.savefig(base / "14_fig06_genome_completeness_distribution.png", dpi=300, bbox_inches="tight")
    fig.savefig(base / "14_fig06_genome_completeness_distribution.pdf", bbox_inches="tight")
    plt.close(fig)
    logger.info("Saved Figure 6: %s, %s (%.1fs)",
                "14_fig06_genome_completeness_distribution.png",
                "14_fig06_genome_completeness_distribution.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 06 orig — original 14_fig06 top paths (manuscript Fig 6), restored.
# Original: 14_fig06_mismatch_top_paths_and_host_source_tobrfv.py (273 lines).
# Plotting logic preserved verbatim; only the duplicated helpers, the
# hardcoded BASE_DIR and the logger setup are consolidated. Output:
# 14_fig06_mismatch_top_paths_and_host_source.png/.pdf and
# 14_fig06_mismatch_paths_and_host_source.tsv — no collision with the
# bar-chart fig06 outputs (14_fig06_genome_completeness_distribution.*).
# NOTE (kept faithfully, not "fixed"): panel A shows the TOP 12 paths while
# the manuscript caption/text say "Top 10". That is a separate editorial
# decision; the code reproduces the original figure as written.
# ---------------------------------------------------------------------------
def orig_draw_top_mismatch_paths(ax, df, sc_c, sub_c, st_c, logger, out_tsv):
    work = df.copy()
    work[sc_c] = work[sc_c].astype(str).str.strip()
    work[sub_c] = work[sub_c].astype(str).str.strip()
    both = drop_fallback_submitter(
        work[work[sc_c].apply(is_valid_val) & work[sub_c].apply(is_valid_val)].copy(), logger)
    n_both = len(both)

    mm = both[both[sc_c].str.lower() != both[sub_c].str.lower()].copy()
    n_mm = len(mm)
    mm_pct = 100.0 * n_mm / max(1, n_both)

    if st_c:
        mm["is_complete"] = mm[st_c].astype(str).str.strip() == "Complete_monopartite_genome"
    else:
        mm["is_complete"] = True

    pair_rows = []
    for (s_ctry, d_ctry), grp in mm.groupby([sc_c, sub_c]):
        cnt = len(grp)
        comp = int(grp["is_complete"].sum())
        pair_rows.append({
            "path": f"{s_ctry} → {d_ctry}",
            "sample_country": s_ctry,
            "submitter_ref_country": d_ctry,
            "mismatch_records": cnt,
            "complete_genomes": comp,
            "non_complete_records": cnt - comp,
            "pct_of_mismatch": round(100.0 * cnt / max(1, n_mm), 2),
        })

    path_df = pd.DataFrame(pair_rows).sort_values(["mismatch_records", "complete_genomes"], ascending=[False, False]).reset_index(drop=True)
    path_df.to_csv(out_tsv, sep="\t", index=False)
    logger.info("Saved mismatch path table to %s (%d paths, %d/%d=%.2f%%)", out_tsv.name, len(path_df), n_mm, n_both, mm_pct)

    top_p = path_df.head(12).iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(top_p))
    max_v = max(1.0, float(top_p["mismatch_records"].max()))

    ax.barh(y_pos, top_p["complete_genomes"], height=0.62, color="#dc2626", label="Complete (>=6 kb)", zorder=3)
    ax.barh(
        y_pos,
        top_p["non_complete_records"],
        left=top_p["complete_genomes"],
        height=0.62,
        color="#f97316",
        alpha=0.82,
        label="Non-complete (<6 kb)",
        zorder=3,
    )

    for idx, r in top_p.iterrows():
        cnt = int(r["mismatch_records"])
        pct = float(r["pct_of_mismatch"])
        ax.text(
            cnt + max_v * 0.015,
            idx,
            f"{cnt:,} ({pct:.1f}%)",
            va="center",
            ha="left",
            fontsize=9.1,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(top_p["path"], fontsize=9.6, fontweight="bold", color="#111827")
    ax.set_xlim(0, max_v * 1.28)
    ax.set_xlabel("Mismatched records (Sample → Submitter/Ref)", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_title(
        f"A. Top 12 Country Mismatch Paths ({n_mm:,} / {n_both:,}, {mm_pct:.2f}%)",
        fontsize=13.5,
        fontweight="bold",
        pad=10,
        color="#111827",
    )
    ax.tick_params(axis="x", labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=9.2)
    return mm


def orig_draw_host_source_comparison(ax, all_df, mm_df, host_c):
    if not host_c:
        ax.text(0.5, 0.5, "Host column unavailable", ha="center", va="center", fontsize=11)
        ax.axis("off")
        return

    w_all = all_df.copy()
    w_all[host_c] = w_all[host_c].astype(str).str.strip()
    w_all = w_all[w_all[host_c].apply(is_valid_val)]
    w_all["_host_key"] = w_all[host_c].str.lower()

    w_mm = mm_df.copy()
    w_mm[host_c] = w_mm[host_c].astype(str).str.strip()
    w_mm = w_mm[w_mm[host_c].apply(is_valid_val)]
    w_mm["_host_key"] = w_mm[host_c].str.lower()

    key_to_label = (
        w_all.groupby("_host_key")[host_c]
        .agg(lambda s: s.value_counts().index[0])
        .to_dict()
    )
    all_k = w_all["_host_key"].value_counts()
    mm_k = w_mm["_host_key"].value_counts()

    top_keys = all_k.head(10).index.tolist()
    plot_df = pd.DataFrame({
        "host": [key_to_label.get(k, k) for k in top_keys],
        "all_records": [int(all_k.get(k, 0)) for k in top_keys],
        "mismatch_records": [int(mm_k.get(k, 0)) for k in top_keys],
    }).iloc[::-1].reset_index(drop=True)

    y_pos = np.arange(len(plot_df))
    max_v = max(1.0, float(plot_df["all_records"].max()))

    ax.barh(y_pos + 0.17, plot_df["all_records"], height=0.32, color="#2563eb", alpha=0.88, label="All included records", zorder=3)
    ax.barh(y_pos - 0.17, plot_df["mismatch_records"], height=0.32, color="#0d9488", alpha=0.92, label="Mismatched records", zorder=3)

    for idx, r in plot_df.iterrows():
        a_cnt = int(r["all_records"])
        m_cnt = int(r["mismatch_records"])
        ax.text(
            max(a_cnt, m_cnt) + max_v * 0.015,
            idx,
            f"{a_cnt:,} all / {m_cnt:,} mm",
            va="center",
            ha="left",
            fontsize=8.9,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([format_host_label(str(x)) for x in plot_df["host"]], fontsize=9.6, fontweight="bold", color="#111827")
    ax.set_xlim(0, max_v * 1.34)
    ax.set_xlabel("Record count (All included vs. Country-mismatched)", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_title("B. Top 10 Hosts & Sources: Total vs. Mismatched", fontsize=13.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(axis="x", labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=9.2)


def cmd_fig06_orig(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("14_fig06_mismatch_top_paths_and_host_source_tobrfv.log", "14_fig06_orig_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    df, sc_c, sub_c, host_c, st_c = _orig_resolve_table(ctx, logger, need_sc=True, need_sub=True, need_host=False)

    fig, axes = plt.subplots(1, 2, figsize=(20.2, 8.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle(
        "Tobamovirus fructirugosum (ToBRFV): Top Mismatch Paths & Host/Source Distribution",
        fontsize=19.0,
        fontweight="bold",
        y=0.975,
        color="#0f172a",
    )

    mm_df = orig_draw_top_mismatch_paths(axes[0], df, sc_c, sub_c, st_c, logger,
                                         base / "14_fig06_mismatch_paths_and_host_source.tsv")
    orig_draw_host_source_comparison(axes[1], df, mm_df, host_c)

    plt.subplots_adjust(left=0.16, right=0.98, top=0.87, bottom=0.09, wspace=0.30)
    plt.savefig(base / "14_fig06_mismatch_top_paths_and_host_source.png", dpi=300)
    plt.savefig(base / "14_fig06_mismatch_top_paths_and_host_source.pdf")
    plt.close(fig)
    logger.info("Saved Figure 6 (orig): %s, %s, %s (%.1fs)",
                "14_fig06_mismatch_top_paths_and_host_source.png",
                "14_fig06_mismatch_top_paths_and_host_source.pdf",
                "14_fig06_mismatch_paths_and_host_source.tsv", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 07 (bar-chart version) — complete-genome host/country landscape.
# NOTE: this is a REDESIGN, not the original 17_fig07 breadth scatter. The
# original (country host/source breadth scatter + host mismatch rates) is
# cmd_fig07_orig below, reached with `fig07 --variant orig`.
# ---------------------------------------------------------------------------
def cmd_fig07(ctx: Ctx, args) -> None:
    if getattr(args, "variant", "bar") == "orig":
        cmd_fig07_orig(ctx, args)
        return
    import matplotlib.pyplot as plt
    logger = ctx.log("17_fig07_complete_genome_host_country_landscape_potyviridae.log", "17_fig07_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    hosts_df = pd.read_csv(base / "07_complete_top_hosts_scientific.csv", dtype=str, keep_default_na=False)
    countries_df = pd.read_csv(base / "07_complete_top_sample_countries.csv", dtype=str, keep_default_na=False)
    n_comp = 0
    genome_csv = base / "05_genome_extraction_summary.csv"
    if genome_csv.exists():
        g_df = pd.read_csv(genome_csv, dtype=str, keep_default_na=False)
        sub_g = g_df[g_df["subset"] == "Complete_monopartite_genome"]
        if not sub_g.empty:
            n_comp = int(pd.to_numeric(sub_g.iloc[0]["metadata_records"], errors="coerce") or 0)

    fig, axes = plt.subplots(2, 1, figsize=(17.5, 12.0), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle("Tobamovirus fructirugosum (ToBRFV) Complete Genome Host & Country Landscape",
                 fontsize=18.5, fontweight="bold", y=0.975, color="#0f172a")
    hosts_top = hosts_df.copy()
    hosts_top["record_count_num"] = pd.to_numeric(hosts_top["record_count"], errors="coerce").fillna(0)
    hosts_top["pct_of_complete"] = pd.to_numeric(hosts_top["pct_of_complete_genomes"], errors="coerce").fillna(0)
    hosts_top = hosts_top.head(15).copy()
    hosts_top["display"] = hosts_top.apply(lambda r: f"{r['host_scientific']} ({int(r['record_count_num']):,})", axis=1)
    ax_a = axes[0]
    ax_a.set_facecolor("white")
    cmap_a = plt.get_cmap("Greens")
    norm_a = np.linspace(0.60, 0.98, len(hosts_top))
    bars_a = ax_a.bar(hosts_top["host_scientific"], hosts_top["record_count_num"], width=0.68,
                      color=[cmap_a(v) for v in norm_a[::-1]], edgecolor="#475569", linewidth=0.65)
    ax_a.set_title("A. Top 15 Hosts in Complete Genomes", fontsize=14.8, fontweight="bold", pad=32, color="#111827")
    ax_a.set_ylabel("Record count", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_a.set_xticks(range(len(hosts_top)))
    ax_a.set_xticklabels(hosts_top["display"], rotation=32, ha="right", fontsize=11.0, fontweight="bold", color="#111827")
    ax_a.tick_params(axis="y", labelsize=11.5, colors="#1f2937")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)
    ax_a.set_ylim(0, hosts_top["record_count_num"].max() * 1.18 if len(hosts_top) else 1)
    for bar, cnt, pct in zip(bars_a, hosts_top["record_count_num"], hosts_top["pct_of_complete"]):
        ax_a.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + hosts_top["record_count_num"].max() * 0.012,
                  f"{int(cnt):,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=10.0, fontweight="bold", color="#0f172a")
    countries_top = countries_df.copy()
    countries_top["record_count_num"] = pd.to_numeric(countries_top["record_count"], errors="coerce").fillna(0)
    countries_top["pct_of_complete"] = pd.to_numeric(countries_top["pct_of_complete_genomes"], errors="coerce").fillna(0)
    countries_top = countries_top.head(15).copy()
    countries_top["display"] = countries_top.apply(lambda r: f"{r['sample_country']} ({int(r['record_count_num']):,})", axis=1)
    ax_b = axes[1]
    ax_b.set_facecolor("white")
    cmap_b = plt.get_cmap("Purples")
    norm_b = np.linspace(0.60, 0.98, len(countries_top))
    bars_b = ax_b.bar(countries_top["sample_country"], countries_top["record_count_num"], width=0.68,
                      color=[cmap_b(v) for v in norm_b[::-1]], edgecolor="#475569", linewidth=0.65)
    ax_b.set_title("B. Top 15 Sample Countries in Complete Genomes", fontsize=14.8, fontweight="bold", pad=32, color="#111827")
    ax_b.set_ylabel("Record count", fontsize=12.5, fontweight="bold", color="#1f2937")
    ax_b.set_xticks(range(len(countries_top)))
    ax_b.set_xticklabels(countries_top["display"], rotation=32, ha="right", fontsize=11.0, fontweight="bold", color="#111827")
    ax_b.tick_params(axis="y", labelsize=11.5, colors="#1f2937")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="y", linestyle="--", alpha=0.35)
    ax_b.set_ylim(0, countries_top["record_count_num"].max() * 1.18 if len(countries_top) else 1)
    for bar, cnt, pct in zip(bars_b, countries_top["record_count_num"], countries_top["pct_of_complete"]):
        ax_b.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + countries_top["record_count_num"].max() * 0.012,
                  f"{int(cnt):,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=10.0, fontweight="bold", color="#0f172a")
    fig.tight_layout(rect=[0.005, 0.005, 0.995, 0.94])
    fig.savefig(base / "17_fig07_complete_genome_host_country_landscape.png", dpi=300, bbox_inches="tight")
    fig.savefig(base / "17_fig07_complete_genome_host_country_landscape.pdf", bbox_inches="tight")
    plt.close(fig)
    logger.info("Saved Figure 7 (n_comp=%d): %s, %s (%.1fs)", n_comp,
                "17_fig07_complete_genome_host_country_landscape.png",
                "17_fig07_complete_genome_host_country_landscape.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# Figure 07 orig — original 17_fig07 breadth scatter (manuscript Fig 7),
# restored. Original: 17_fig07_country_host_breadth_and_host_mismatch_tobrfv.py
# (303 lines). Plotting logic preserved verbatim, including the
# Netherlands/Jordan special-case label placement and the dense-label
# deconfliction; only the duplicated helpers, the hardcoded BASE_DIR and
# the logger setup are consolidated. Output:
# 17_fig07_country_host_breadth_and_host_mismatch.png/.pdf,
# 17_fig07_country_host_breadth.tsv and 17_fig07_host_mismatch_rate.tsv —
# no collision with the bar-chart fig07 outputs
# (17_fig07_complete_genome_host_country_landscape.*).
# ---------------------------------------------------------------------------
def orig_draw_country_host_breadth(ax, fig, df, sc_c, host_c, st_c, logger, out_tsv_ctry):
    work = df.copy()
    work[sc_c] = work[sc_c].astype(str).str.strip()
    work[host_c] = work[host_c].astype(str).str.strip()
    work["is_complete"] = (work[st_c].astype(str).str.strip() == "Complete_monopartite_genome") if st_c else True

    sub = work[work[sc_c].apply(is_valid_val) & work[host_c].apply(is_valid_val)].copy()
    # records_n is the total sampled records in the country (as in the
    # text and Table 3), not only the host-annotated subset used for H.
    total_by_ctry = work[work[sc_c].apply(is_valid_val)].groupby(sc_c).size().to_dict()
    rows = []
    for ctry, grp in sub.groupby(sc_c):
        n_rec = int(total_by_ctry.get(ctry, len(grp)))
        n_hosts = int(grp[host_c].nunique())
        n_comp = int(grp["is_complete"].sum())
        comp_pct = 100.0 * n_comp / max(1, n_rec)
        rows.append({
            "sample_country": ctry,
            "records_n": n_rec,
            "unique_hosts_sources": n_hosts,
            "complete_genomes_n": n_comp,
            "complete_genome_pct": round(comp_pct, 2),
        })

    c_df = pd.DataFrame(rows).sort_values(["unique_hosts_sources", "records_n"], ascending=[False, False]).reset_index(drop=True)
    c_df.to_csv(out_tsv_ctry, sep="\t", index=False)
    logger.info("Saved country host breadth TSV: %s (%d countries)", out_tsv_ctry.name, len(c_df))

    max_rec = max(1.0, float(c_df["records_n"].max()))
    sizes = 35.0 + 150.0 * np.sqrt(c_df["records_n"] / max_rec)
    sc = ax.scatter(
        c_df["records_n"],
        c_df["unique_hosts_sources"],
        s=sizes,
        c=c_df["complete_genome_pct"],
        cmap="viridis",
        vmin=0.0,
        vmax=100.0,
        edgecolors="#0f172a",
        linewidths=0.75,
        alpha=0.88,
        zorder=3,
    )

    x_min, x_max = -12.0, max(260.0, max_rec * 1.12)
    y_min, y_max = 0.2, max(16.5, float(c_df["unique_hosts_sources"].max()) + 1.5)
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)

    # 상위 10개 핵심 국가만 선별 후 좌측/우측 열을 분리하고 y 간격을 넓게 확보
    top_lbl = c_df.sort_values(["unique_hosts_sources", "records_n"], ascending=[False, False]).head(10).copy()
    top_lbl = top_lbl.sort_values(["unique_hosts_sources", "records_n"], ascending=[False, True]).reset_index(drop=True)

    min_dy = (y_max - y_min) * 0.085
    placed = []  # (tx, ty)

    def has_conflict(tx, ty):
        for ox, oy in placed:
            if abs(tx - ox) < 78.0 and abs(ty - oy) < min_dy:
                return True
        return False

    for _, r in top_lbl.iterrows():
        px = float(r["records_n"])
        py = float(r["unique_hosts_sources"])
        ctry_name = str(r["sample_country"])

        if ctry_name == "Netherlands":
            tx, ty, ha_align = px - 12.0, py + 1.4, "right"
        elif ctry_name == "Jordan":
            tx, ty, ha_align = px + 10.0, py + 0.3, "left"
        elif px < 40.0:
            # 좌측 밀집 국가군은 위쪽/좌측 레인으로 분리
            tx = px + 6.0 if px > 12.0 else px + 10.0
            ha_align = "left"
            candidates_y = [py + 0.55 + k * min_dy for k in range(8)] + [py - 0.55 - k * min_dy for k in range(8)]
            ty = next((cy for cy in candidates_y if (y_min + 0.5) <= cy <= (y_max - 0.5) and not has_conflict(tx, cy)), py + 0.6)
        else:
            # 중간/우측 국가군은 아래쪽/우측 레인으로 분리
            tx = px + 10.0
            ha_align = "left"
            candidates_y = [py - 0.55 - k * min_dy for k in range(8)] + [py + 0.55 + k * min_dy for k in range(8)]
            ty = next((cy for cy in candidates_y if (y_min + 0.5) <= cy <= (y_max - 0.5) and not has_conflict(tx, cy)), py - 0.6)

        ty = min(y_max - 0.45, max(y_min + 0.45, ty))
        placed.append((tx, ty))

        ax.annotate(
            f"{ctry_name} (H={int(r['unique_hosts_sources'])}, {int(r['records_n'])})",
            xy=(px, py),
            xytext=(tx, ty),
            ha=ha_align,
            va="center",
            fontsize=8.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#cbd5e1", linewidth=0.5, alpha=0.94),
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=0, shrinkB=3),
            zorder=4,
        )

    cbar = fig.colorbar(sc, ax=ax, pad=0.02, aspect=28)
    cbar.set_label("Complete genome share (%)", fontsize=10.2, fontweight="bold", color="#1f2937")
    cbar.ax.tick_params(labelsize=9.2)

    ax.set_xlabel("Sampled records in country (n)", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_ylabel("Unique hosts / environmental sources (n)", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_title("A. Country Host/Source Breadth vs. Records & Completeness", fontsize=13.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.35, zorder=0)


def orig_draw_host_mismatch_rate(ax, df, sc_c, sub_c, host_c, logger, out_tsv_host):
    if not sub_c:
        ax.text(0.5, 0.5, "Submitter/Ref country column missing", ha="center", va="center", fontsize=11)
        ax.axis("off")
        return

    work = drop_fallback_submitter(df.copy(), logger)
    work[sc_c] = work[sc_c].astype(str).str.strip()
    work[sub_c] = work[sub_c].astype(str).str.strip()
    work[host_c] = work[host_c].astype(str).str.strip()

    comp_pair = work[
        work[sc_c].apply(is_valid_val)
        & work[sub_c].apply(is_valid_val)
        & work[host_c].apply(is_valid_val)
    ].copy()
    comp_pair["is_mismatch"] = comp_pair[sc_c].str.lower() != comp_pair[sub_c].str.lower()

    h_rows = []
    for h_name, grp in comp_pair.groupby(host_c):
        n_comp_pair = len(grp)
        n_mm = int(grp["is_mismatch"].sum())
        mm_rate = 100.0 * n_mm / max(1, n_comp_pair)
        h_rows.append({
            "host_scientific": h_name,
            "comparable_country_records": n_comp_pair,
            "mismatched_records": n_mm,
            "country_mismatch_rate_pct": round(mm_rate, 2),
        })

    h_df = pd.DataFrame(h_rows)
    h_df.to_csv(out_tsv_host, sep="\t", index=False)
    logger.info("Saved host mismatch rate TSV: %s (%d hosts/sources)", out_tsv_host.name, len(h_df))

    plot_df = h_df.sort_values(["country_mismatch_rate_pct", "comparable_country_records"], ascending=[False, False]).head(10).iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(plot_df))
    colors = ["#dc2626" if v >= 50.0 else ("#d97706" if v >= 20.0 else "#0d9488") for v in plot_df["country_mismatch_rate_pct"]]

    ax.barh(y_pos, plot_df["country_mismatch_rate_pct"], height=0.60, color=colors, alpha=0.88, zorder=3)
    for idx, r in plot_df.iterrows():
        rate = float(r["country_mismatch_rate_pct"])
        mm_n = int(r["mismatched_records"])
        tot_n = int(r["comparable_country_records"])
        ax.text(
            rate + 1.5,
            idx,
            f"{rate:.1f}% ({mm_n}/{tot_n})",
            va="center",
            ha="left",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([format_host_label(str(x)) for x in plot_df["host_scientific"]], fontsize=9.6, fontweight="bold", color="#111827")
    ax.set_xlim(0, 124)
    ax.set_xlabel("Country mismatch rate (% of comparable records)", fontsize=11.0, fontweight="bold", color="#1f2937")
    ax.set_title("B. Country Mismatch Rate (%) Across Hosts & Sources", fontsize=13.5, fontweight="bold", pad=10, color="#111827")
    ax.tick_params(axis="x", labelsize=10.0, colors="#1f2937")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)


def cmd_fig07_orig(ctx: Ctx, args) -> None:
    import matplotlib.pyplot as plt
    logger = ctx.log("17_fig07_country_host_breadth_and_host_mismatch_tobrfv.log", "17_fig07_orig_tobrfv")
    base = ctx.base_dir
    t0 = time.time()
    df, sc_c, sub_c, host_c, st_c = _orig_resolve_table(ctx, logger, need_sc=True, need_sub=False, need_host=True)

    fig, axes = plt.subplots(1, 2, figsize=(20.4, 8.8), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle(
        "Tobamovirus fructirugosum (ToBRFV): Country Breadth, Completeness & Mismatch Rate",
        fontsize=19.0,
        fontweight="bold",
        y=0.975,
        color="#0f172a",
    )

    orig_draw_country_host_breadth(axes[0], fig, df, sc_c, host_c, st_c, logger,
                                   base / "17_fig07_country_host_breadth.tsv")
    orig_draw_host_mismatch_rate(axes[1], df, sc_c, sub_c, host_c, logger,
                                 base / "17_fig07_host_mismatch_rate.tsv")

    plt.subplots_adjust(left=0.14, right=0.98, top=0.87, bottom=0.09, wspace=0.28)
    plt.savefig(base / "17_fig07_country_host_breadth_and_host_mismatch.png", dpi=300)
    plt.savefig(base / "17_fig07_country_host_breadth_and_host_mismatch.pdf")
    plt.close(fig)
    logger.info("Saved Figure 7 (orig): %s, %s (%.1fs)",
                "17_fig07_country_host_breadth_and_host_mismatch.png",
                "17_fig07_country_host_breadth_and_host_mismatch.pdf", time.time() - t0)


# ---------------------------------------------------------------------------
# Tables (13_table01_to_table04, two variants preserved)
#   variant=detailed:  T1 PRISMA flow (verbatim from 01_prisma_selection_counts)
#                      + excluded reasons + strata with completeness;
#                      T2 gene-region/GC/N metrics from metadata columns;
#                      T3 top-20 countries + mismatch audit;
#                      T4 all hosts/sources.
#                      Outputs: 13_table01_prisma_selection_and_stratification.tsv,
#                      13_table02_genome_regions_and_gene_completeness.tsv,
#                      13_table03_top_countries_and_mismatch_audit.tsv,
#                      13_table04_host_and_environmental_sources.tsv,
#                      13_tobrfv_prisma_tables_01_to_04.xlsx.
#   variant=summary:   T1 stage/stratum + length range, T2 metadata completeness
#                      + top-10 mismatch paths, T3 top-15 hosts, T4 F1–F4 key
#                      findings. Outputs: 13_table01..04 with
#                      _prisma_selection_and_stratification /
#                      _metadata_completeness_and_mismatch_paths /
#                      _top_hosts_and_country_summary /
#                      _key_findings_and_genomic_followups suffixes (TSV+CSV)
#                      plus 13_tobrfv_prisma_tables_01_to_04_summary.md.
#                      Default = summary (matches the .md document).
#   NOTE: both variants read the PRISMA counts from
#   01_prisma_selection_counts.tsv (the originals' input), NOT from
#   02_prisma_counts.csv written by the filter step — the two files have
#   different formats. If 01_prisma_selection_counts.tsv is absent, the
#   PRISMA-flow rows are simply omitted.
# ---------------------------------------------------------------------------
GENE_PATTERNS = [
    ("126_kDa_replicase_p126", r"126\s*kda|p126|replicase|methyltransferase|helicase"),
    ("183_kDa_RdRp_p183", r"183\s*kda|p183|rna-dependent rna polymerase|rdrp"),
    ("30_kDa_movement_protein_MP", r"30\s*kda|movement protein|\bmp\b"),
    ("17.5_kDa_coat_protein_CP", r"17\.5\s*kda|coat protein|capsid|\bcp\b"),
]


def _load_complete_df(ctx: Ctx, inc_df: pd.DataFrame) -> pd.DataFrame:
    comp_file = ctx.base_dir / "05_complete_monopartite_metadata.tsv"
    if comp_file.exists():
        comp_df = pd.read_csv(comp_file, sep="\t", dtype=str, keep_default_na=False)
        st_c = pick_col(comp_df, STRATUM_CANDS)
        if st_c:
            exact = comp_df[comp_df[st_c].str.strip() == "Complete_monopartite_genome"]
            if not exact.empty:
                return exact
        return comp_df
    st_c = pick_col(inc_df, STRATUM_CANDS)
    if st_c:
        return inc_df[inc_df[st_c].str.strip() == "Complete_monopartite_genome"].copy()
    return inc_df.copy()


def tables_detailed(ctx: Ctx, logger: logging.Logger) -> None:
    base = ctx.base_dir
    t0 = time.time()
    inc_df = pd.read_csv(base / "03_tobrfv_stratified_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    comp_df = _load_complete_df(ctx, inc_df)
    n_total = len(inc_df)

    # --- Table 1: PRISMA flow + excluded reasons + strata -------------------
    rows = []
    prisma_counts_file = base / "01_prisma_selection_counts.tsv"
    if prisma_counts_file.exists():
        pc = pd.read_csv(prisma_counts_file, sep="\t", dtype=str, keep_default_na=False)
        for _, r in pc.iterrows():
            vals = [str(x).strip() for x in r.tolist()]
            rows.append({
                "section": "PRISMA_Flow",
                "category": vals[0] if len(vals) > 0 else "",
                "records_n": vals[1] if len(vals) > 1 else "",
                "pct_of_included": "",
                "length_median_iqr_nt": "",
                "length_min_max_nt": "",
                "sample_country_completeness_pct": "",
                "host_completeness_pct": "",
                "analysis_year_completeness_pct": vals[2] if len(vals) > 2 else "",
            })
    excluded_file = base / "02_excluded_records.tsv"
    if excluded_file.exists():
        ex_df = pd.read_csv(excluded_file, sep="\t", dtype=str, keep_default_na=False)
        rc = pick_col(ex_df, EXCL_REASON_CANDS)
        if rc:
            for reason, grp in ex_df.groupby(rc):
                rows.append({
                    "section": "Excluded_Records",
                    "category": str(reason).strip() or "Unspecified exclusion",
                    "records_n": str(len(grp)),
                    "pct_of_included": "",
                    "length_median_iqr_nt": "",
                    "length_min_max_nt": "",
                    "sample_country_completeness_pct": "",
                    "host_completeness_pct": "",
                    "analysis_year_completeness_pct": "",
                })
    st_c = pick_col(inc_df, STRATUM_CANDS)
    len_c = pick_col(inc_df, LEN_CANDS)
    sc_c = pick_col(inc_df, SC_CANDS)
    sub_c = pick_col(inc_df, SUB_CANDS)
    host_c = pick_col(inc_df, HOST_CANDS)
    yr_c = pick_col(inc_df, YEAR_CANDS)
    strata_list = [("Included_Total", inc_df)]
    if st_c:
        for s_name in ["Complete_monopartite_genome", "Near_complete_genome_4500_5999nt", "Partial_or_subgenomic"]:
            sub = inc_df[inc_df[st_c].str.strip() == s_name]
            if not sub.empty:
                strata_list.append((s_name, sub))
        for other_s in inc_df[st_c].str.strip().unique():
            if other_s not in {"Complete_monopartite_genome", "Near_complete_genome_4500_5999nt", "Partial_or_subgenomic"} and is_valid_val(other_s):
                strata_list.append((other_s, inc_df[inc_df[st_c].str.strip() == other_s]))
    elif not comp_df.empty:
        strata_list.append(("Complete_monopartite_genome", comp_df))
    for label, sub in strata_list:
        n_sub = len(sub)
        l_stat = summarize_numeric(sub[len_c]) if len_c else {"median_iqr": "N/A", "min_max": "N/A"}
        rows.append({
            "section": "Included_Stratification",
            "category": label,
            "records_n": str(n_sub),
            "pct_of_included": f"{100.0 * n_sub / max(1, n_total):.2f}",
            "length_median_iqr_nt": l_stat["median_iqr"],
            "length_min_max_nt": l_stat["min_max"],
            "sample_country_completeness_pct": f"{100.0 * sub[sc_c].apply(is_valid_val).mean():.2f}" if sc_c else "N/A",
            "host_completeness_pct": f"{100.0 * sub[host_c].apply(is_valid_val).mean():.2f}" if host_c else "N/A",
            "analysis_year_completeness_pct": f"{100.0 * sub[yr_c].apply(is_valid_val).mean():.2f}" if yr_c else "N/A",
        })
    t1 = pd.DataFrame(rows)
    t1.to_csv(base / "13_table01_prisma_selection_and_stratification.tsv", sep="\t", index=False)

    # --- Table 2: genome regions / gene completeness (metadata columns) ----
    rows = []
    for ds_label, df in [("Included_Dataset (All)", inc_df),
                         ("Complete_Genomes (>=6,000 nt)", comp_df if not comp_df.empty else inc_df)]:
        n_ds = len(df)
        len_c2 = pick_col(df, LEN_CANDS)
        gc_c = pick_col(df, GC_CANDS)
        np_c = pick_col(df, N_PCT_CANDS)
        reg_c = pick_col(df, REGION_CANDS)
        if len_c2:
            st = summarize_numeric(df[len_c2])
            rows.append({"dataset": ds_label, "metric_or_target": "Sequence length (nt)",
                         "n_records": n_ds, "pct_of_dataset": "100.00",
                         "median_iqr": st["median_iqr"], "mean_sd": st["mean_sd"], "min_max": st["min_max"]})
        if gc_c:
            st = summarize_numeric(df[gc_c])
            rows.append({"dataset": ds_label, "metric_or_target": "GC content (%)",
                         "n_records": int(pd.to_numeric(df[gc_c], errors="coerce").notna().sum()),
                         "pct_of_dataset": f"{100.0 * pd.to_numeric(df[gc_c], errors='coerce').notna().mean():.2f}",
                         "median_iqr": st["median_iqr"], "mean_sd": st["mean_sd"], "min_max": st["min_max"]})
        if np_c:
            st = summarize_numeric(df[np_c])
            rows.append({"dataset": ds_label, "metric_or_target": "Ambiguous bases N (%)",
                         "n_records": int(pd.to_numeric(df[np_c], errors="coerce").notna().sum()),
                         "pct_of_dataset": f"{100.0 * pd.to_numeric(df[np_c], errors='coerce').notna().mean():.2f}",
                         "median_iqr": st["median_iqr"], "mean_sd": st["mean_sd"], "min_max": st["min_max"]})
        text_cols = [c for c in df.columns if c.lower() in {"gene_region", "target_region", "product", "definition", "title", "feature_summary"}]
        if not text_cols and reg_c:
            text_cols = [reg_c]
        if text_cols:
            combined_txt = df[text_cols].astype(str).agg(" | ".join, axis=1)
            for g_name, pat in GENE_PATTERNS:
                mask = combined_txt.str.contains(pat, case=False, regex=True, na=False)
                cnt = int(mask.sum())
                st_g = summarize_numeric(df.loc[mask, len_c2]) if (len_c2 and cnt > 0) else {"median_iqr": "N/A", "mean_sd": "N/A", "min_max": "N/A"}
                rows.append({"dataset": ds_label, "metric_or_target": f"Annotated/targeted: {g_name}",
                             "n_records": cnt, "pct_of_dataset": f"{100.0 * cnt / max(1, n_ds):.2f}",
                             "median_iqr": st_g["median_iqr"], "mean_sd": st_g["mean_sd"], "min_max": st_g["min_max"]})
    t2 = pd.DataFrame(rows)
    t2.to_csv(base / "13_table02_genome_regions_and_gene_completeness.tsv", sep="\t", index=False)

    # --- Table 3: top 20 countries + mismatch audit -------------------------
    if not sc_c:
        raise KeyError("Sample country column missing for Table 3.")
    work = inc_df.copy()
    work[sc_c] = work[sc_c].astype(str).str.strip()
    if sub_c:
        work[sub_c] = work[sub_c].astype(str).str.strip()
    work["is_complete"] = (work[st_c].astype(str).str.strip() == "Complete_monopartite_genome") if st_c else True
    sc_valid = work[work[sc_c].apply(is_valid_val)]
    sub_valid = work[work[sub_c].apply(is_valid_val)] if sub_c else pd.DataFrame(columns=work.columns)
    # Rank by sampled records only (caption: "ranked by sampled records").
    # The old key (sample + submitter) let Argentina (7 sampled + 7 submitter = 14)
    # outrank Albania (13 sampled + 0 submitter = 13), so the top 20 missed Albania
    # and summed to 779 instead of the correct 785.
    all_countries = sorted(
        set(sc_valid[sc_c].unique()).union(set(sub_valid[sub_c].unique()) if sub_c else set()),
        key=lambda c: (-int((sc_valid[sc_c] == c).sum()), str(c)),
    )
    rows = []
    for rank, ctry in enumerate(all_countries[:20], start=1):
        s_grp = sc_valid[sc_valid[sc_c] == ctry]
        n_sample = len(s_grp)
        n_comp_s = int(s_grp["is_complete"].sum())
        comp_pct_s = round(100.0 * n_comp_s / max(1, n_sample), 2) if n_sample > 0 else 0.0
        n_sub = int((sub_valid[sub_c] == ctry).sum()) if sub_c else 0
        net_diff = n_sub - n_sample
        if sub_c and n_sample > 0:
            s_both = s_grp[s_grp[sub_c].apply(is_valid_val)]
            mm_out = s_both[s_both[sub_c].str.lower() != ctry.lower()]
            n_mm_out = len(mm_out)
            top_dest = (f"{mm_out[sub_c].value_counts().index[0]} ({mm_out[sub_c].value_counts().iloc[0]})"
                        if n_mm_out > 0 else "None")
        else:
            n_mm_out = 0
            top_dest = "N/A"
        rows.append({
            "rank": rank, "country": ctry, "sample_records_n": n_sample,
            "sample_pct_of_included": round(100.0 * n_sample / max(1, len(inc_df)), 2),
            "sample_complete_genomes_n": n_comp_s, "sample_complete_genome_pct": comp_pct_s,
            "submitter_ref_records_n": n_sub, "submitter_minus_sample_diff": net_diff,
            "outgoing_mismatch_n": n_mm_out, "top_submitter_destination_when_mismatched": top_dest,
        })
    t3 = pd.DataFrame(rows)
    t3.to_csv(base / "13_table03_top_countries_and_mismatch_audit.tsv", sep="\t", index=False)

    # --- Table 4: all hosts/sources -----------------------------------------
    if not host_c:
        raise KeyError("Host column missing for Table 4.")
    work = inc_df.copy()
    work[host_c] = work[host_c].astype(str).str.strip()
    work["is_complete"] = (work[st_c].astype(str).str.strip() == "Complete_monopartite_genome") if st_c else True
    valid_h = work[work[host_c].apply(is_valid_val)].copy()
    rows = []
    for h_name, grp in valid_h.groupby(host_c):
        n_rec = len(grp)
        n_comp = int(grp["is_complete"].sum())
        comp_pct = round(100.0 * n_comp / max(1, n_rec), 2)
        if sc_c:
            c_ser = grp[grp[sc_c].apply(is_valid_val)][sc_c]
            n_ctry = int(c_ser.nunique())
            top_ctry = f"{c_ser.value_counts().index[0]} ({c_ser.value_counts().iloc[0]})" if len(c_ser) > 0 else "N/A"
        else:
            n_ctry = 0
            top_ctry = "N/A"
        if yr_c:
            yrs = pd.to_numeric(grp[yr_c], errors="coerce").dropna().astype(int)
            yr_span = f"{yrs.min()}-{yrs.max()}" if len(yrs) > 0 else "N/A"
        else:
            yr_span = "N/A"
        rows.append({
            "host_or_source": h_name, "source_category": classify_host_source(h_name),
            "records_n": n_rec, "pct_of_included": round(100.0 * n_rec / max(1, n_total), 2),
            "complete_genomes_n": n_comp, "complete_genome_pct": comp_pct,
            "unique_sample_countries_n": n_ctry, "top_sample_country": top_ctry,
            "collection_year_span": yr_span,
        })
    t4 = pd.DataFrame(rows).sort_values(["records_n", "complete_genomes_n"], ascending=[False, False]).reset_index(drop=True)
    t4.insert(0, "rank", np.arange(1, len(t4) + 1))
    t4.to_csv(base / "13_table04_host_and_environmental_sources.tsv", sep="\t", index=False)

    try:
        with pd.ExcelWriter(base / "13_tobrfv_prisma_tables_01_to_04.xlsx", engine="openpyxl") as writer:
            t1.to_excel(writer, sheet_name="Table1_PRISMA_Strata", index=False)
            t2.to_excel(writer, sheet_name="Table2_Genome_Metrics", index=False)
            t3.to_excel(writer, sheet_name="Table3_Country_Audit", index=False)
            t4.to_excel(writer, sheet_name="Table4_Hosts_Sources", index=False)
        logger.info("Saved combined Excel workbook: %s", "13_tobrfv_prisma_tables_01_to_04.xlsx")
    except Exception as exc:
        logger.warning("Excel export skipped (%s); TSV tables saved successfully.", exc)
    logger.info("Tables (detailed variant) written (%.1fs)", time.time() - t0)


def tables_summary(ctx: Ctx, logger: logging.Logger) -> None:
    base = ctx.base_dir
    t0 = time.time()
    inc_df = pd.read_csv(base / "03_tobrfv_stratified_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    comp_df = _load_complete_df(ctx, inc_df)
    n_inc = len(inc_df)

    # --- Table 1: PRISMA selection + stratification -------------------------
    rows = []
    prisma_counts_file = base / "01_prisma_selection_counts.tsv"
    if prisma_counts_file.exists():
        pc = pd.read_csv(prisma_counts_file, sep="\t", dtype=str, keep_default_na=False)
        for _, r in pc.iterrows():
            v = [str(x).strip() for x in r.tolist()]
            rows.append({"group": "PRISMA_Stage", "stratum_or_step": v[0] if len(v) > 0 else "",
                         "records_n": v[1] if len(v) > 1 else "", "share_pct": "", "length_range_nt": "",
                         "notes": v[2] if len(v) > 2 else ""})
    excluded_file = base / "02_excluded_records.tsv"
    if excluded_file.exists():
        ex_df = pd.read_csv(excluded_file, sep="\t", dtype=str, keep_default_na=False)
        rc = pick_col(ex_df, EXCL_REASON_CANDS)
        if rc:
            for reason, grp in ex_df.groupby(rc):
                rows.append({"group": "Excluded_Reason", "stratum_or_step": str(reason).strip() or "Unspecified",
                             "records_n": str(len(grp)), "share_pct": "", "length_range_nt": "",
                             "notes": "Excluded during PRISMA screening/eligibility"})
    st_c = pick_col(inc_df, STRATUM_CANDS)
    len_c = pick_col(inc_df, LEN_CANDS)

    def fmt_len(sub: pd.DataFrame) -> str:
        if not len_c or sub.empty:
            return "N/A"
        vals = pd.to_numeric(sub[len_c], errors="coerce").dropna()
        if vals.empty:
            return "N/A"
        return f"{int(vals.min()):,}–{int(vals.max()):,} (med {np.median(vals):,.0f})"

    rows.append({"group": "Included_Cohort", "stratum_or_step": "Total_Included_ToBRFV",
                 "records_n": str(n_inc), "share_pct": "100.00%", "length_range_nt": fmt_len(inc_df),
                 "notes": "Curated Tobamovirus fructirugosum dataset"})
    if st_c:
        ordered = ["Complete_monopartite_genome", "Near_complete_genome_4500_5999nt", "Partial_or_subgenomic"]
        seen = []
        for s in ordered:
            sub = inc_df[inc_df[st_c].str.strip() == s]
            if not sub.empty:
                seen.append(s)
                rows.append({"group": "Genome_Stratum", "stratum_or_step": s, "records_n": str(len(sub)),
                             "share_pct": f"{100.0 * len(sub) / max(1, n_inc):.2f}%", "length_range_nt": fmt_len(sub),
                             "notes": "Stratified by genome length/completeness"})
        for s in inc_df[st_c].str.strip().unique():
            if s not in seen and is_valid_val(s):
                sub = inc_df[inc_df[st_c].str.strip() == s]
                rows.append({"group": "Genome_Stratum", "stratum_or_step": s, "records_n": str(len(sub)),
                             "share_pct": f"{100.0 * len(sub) / max(1, n_inc):.2f}%", "length_range_nt": fmt_len(sub),
                             "notes": "Additional stratum"})
    t1 = pd.DataFrame(rows)
    save_both(t1, base / "13_table01_prisma_selection_and_stratification.tsv",
              base / "13_table01_prisma_selection_and_stratification.csv")

    # --- Table 2: metadata completeness + mismatch paths --------------------
    sc_c = pick_col(inc_df, SC_CANDS)
    sub_c = pick_col(inc_df, SUB_CANDS)
    host_c = pick_col(inc_df, HOST_CANDS)
    yr_c = pick_col(inc_df, YEAR_CANDS)
    rows = []
    for grp_lbl, f_name, col_name in [("Metadata_Completeness", "sample_country", sc_c),
                                      ("Metadata_Completeness", "submitter_ref_country", sub_c),
                                      ("Metadata_Completeness", "host_scientific", host_c),
                                      ("Metadata_Completeness", "analysis_year (after fallback)", yr_c)]:
        if col_name:
            v_cnt = int(inc_df[col_name].apply(is_valid_val).sum())
            rows.append({"section": grp_lbl, "metric_or_path": f_name, "records_n": v_cnt,
                         "pct_of_reference": f"{100.0 * v_cnt / max(1, n_inc):.2f}%",
                         "detail": f"Valid non-missing entries out of n={n_inc:,} included records"})
    if sc_c and sub_c:
        both = drop_fallback_submitter(
            inc_df[inc_df[sc_c].apply(is_valid_val) & inc_df[sub_c].apply(is_valid_val)].copy())
        n_both = len(both)
        mm = both[both[sc_c].str.strip().str.lower() != both[sub_c].str.strip().str.lower()].copy()
        n_mm = len(mm)
        mm_pct = 100.0 * n_mm / max(1, n_both)
        rows.append({"section": "Country_Mismatch_Summary",
                     "metric_or_path": "Sample vs. Submitter/Ref country mismatch",
                     "records_n": n_mm, "pct_of_reference": f"{mm_pct:.2f}%",
                     "detail": f"Mismatched records among {n_both:,} comparable records with independently derived submitter country"})
        path_cnts = (mm.groupby([sc_c, sub_c]).size().reset_index(name="cnt")
                     .sort_values("cnt", ascending=False).head(10))
        for rank_i, (_, r) in enumerate(path_cnts.iterrows(), start=1):
            c_val = int(r["cnt"])
            rows.append({"section": "Top_Mismatch_Path",
                         "metric_or_path": f"#{rank_i}: {str(r[sc_c]).strip()} → {str(r[sub_c]).strip()}",
                         "records_n": c_val, "pct_of_reference": f"{100.0 * c_val / max(1, n_mm):.2f}%",
                         "detail": f"Share of all {n_mm:,} country-mismatched records"})
    t2 = pd.DataFrame(rows)
    save_both(t2, base / "13_table02_metadata_completeness_and_mismatch_paths.tsv",
              base / "13_table02_metadata_completeness_and_mismatch_paths.csv")

    # --- Table 3: top 15 hosts ----------------------------------------------
    if not host_c:
        raise KeyError("Host column missing for Table 3.")
    work = inc_df.copy()
    work[host_c] = work[host_c].astype(str).str.strip()
    work["is_comp"] = (work[st_c].astype(str).str.strip() == "Complete_monopartite_genome") if st_c else True
    valid_h = work[work[host_c].apply(is_valid_val)]
    rows = []
    for h_name, grp in valid_h.groupby(host_c):
        n_rec = len(grp)
        n_comp = int(grp["is_comp"].sum())
        comp_pct = 100.0 * n_comp / max(1, n_rec)
        s_ctrys = grp[grp[sc_c].apply(is_valid_val)][sc_c].astype(str).str.strip() if sc_c else pd.Series(dtype=str)
        grp_indep = drop_fallback_submitter(grp)
        sub_ctrys = grp_indep[grp_indep[sub_c].apply(is_valid_val)][sub_c].astype(str).str.strip() if sub_c else pd.Series(dtype=str)
        top_s = f"{s_ctrys.value_counts().index[0]} ({s_ctrys.value_counts().iloc[0]})" if len(s_ctrys) > 0 else "N/A"
        top_sub = f"{sub_ctrys.value_counts().index[0]} ({sub_ctrys.value_counts().iloc[0]})" if len(sub_ctrys) > 0 else "N/A"
        rows.append({"host_or_source": h_name, "records_n": n_rec,
                     "share_of_included_pct": round(100.0 * n_rec / max(1, len(inc_df)), 2),
                     "complete_genomes_n": n_comp, "complete_genome_pct": round(comp_pct, 2),
                     "unique_sample_countries_n": int(s_ctrys.nunique()),
                     "top_sample_country": top_s, "top_submitter_ref_country": top_sub})
    # Unified top-host order (same rule as trends/Fig05): count desc, then host name asc.
    t3 = pd.DataFrame(rows).sort_values(["records_n", "host_or_source"], ascending=[False, True]).head(15).reset_index(drop=True)
    t3.insert(0, "rank", np.arange(1, len(t3) + 1))
    save_both(t3, base / "13_table03_top_hosts_and_country_summary.tsv",
              base / "13_table03_top_hosts_and_country_summary.csv")

    # --- Table 4: F1–F4 key findings -----------------------------------------
    n_comp = len(comp_df)
    n_ctry = int(inc_df[sc_c].apply(lambda x: str(x).strip() if is_valid_val(x) else np.nan).dropna().nunique()) if sc_c else 0
    n_hosts = int(inc_df[host_c].apply(lambda x: str(x).strip() if is_valid_val(x) else np.nan).dropna().nunique()) if host_c else 0
    mm_str = "N/A"
    if sc_c and sub_c:
        both = drop_fallback_submitter(
            inc_df[inc_df[sc_c].apply(is_valid_val) & inc_df[sub_c].apply(is_valid_val)])
        mm_n = int((both[sc_c].str.strip().str.lower() != both[sub_c].str.strip().str.lower()).sum())
        mm_str = f"{mm_n:,}/{len(both):,} ({100.0 * mm_n / max(1, len(both)):.2f}%)"
    rows = [
        {"finding_id": "F1_Genome_Stratification",
         "prisma_finding": f"Included dataset comprises n={n_inc:,} ToBRFV records with n={n_comp:,} complete monopartite genomes ({100.0*n_comp/max(1,n_inc):.2f}%).",
         "downstream_genomic_analysis": "Use complete genomes (>=6,000 nt) for whole-genome phylogenetic reconstruction, recombination scanning, and selection pressure analysis; retain partial/subgenomic records for targeted CP/MP/RdRp regional screening."},
        {"finding_id": "F2_Geographic_Submission_Bias",
         "prisma_finding": f"Records span {n_ctry} sample countries with country mismatch rate {mm_str} (submitter/reference vs. sample location).",
         "downstream_genomic_analysis": "Separate sample origin from submitter/reference country in phylogeographic and temporal clock modeling to avoid hub-country reporting bias."},
        {"finding_id": "F3_Host_And_Environmental_Scope",
         "prisma_finding": f"Curated entries span {n_hosts} host/source categories dominated by Solanum lycopersicum and Capsicum annuum, alongside environmental and non-plant/fungal/animal-associated records.",
         "downstream_genomic_analysis": "Compare viral variant/clade structure across primary tomato/pepper crops, weed/alternative hosts, and environmental/non-plant sources for cross-host transmission inference."},
        {"finding_id": "F4_Metadata_Harmonization",
         "prisma_finding": "Standardized host scientific names and genome strata resolve annotation heterogeneity across public repositories.",
         "downstream_genomic_analysis": "Maintain reproducible accession-to-metadata mapping tables for downstream variant calling, motif/epitope conservation, and diagnostic primer/CRISPR target evaluation."},
    ]
    t4 = pd.DataFrame(rows)
    save_both(t4, base / "13_table04_key_findings_and_genomic_followups.tsv",
              base / "13_table04_key_findings_and_genomic_followups.csv")

    md_parts = [
        "# Tobamovirus fructirugosum (ToBRFV) PRISMA Summary Tables (Tables 1–4)",
        "",
        df_to_markdown(t1, "Table 1. PRISMA Selection and Genome/Host Stratification"),
        df_to_markdown(t2, "Table 2. Metadata Completeness and Country Mismatch Summary"),
        df_to_markdown(t3, "Table 3. Top Hosts/Sources and Sample vs. Submitter/Ref Country Summary"),
        df_to_markdown(t4, "Table 4. Key PRISMA Findings and Downstream Genomic Analysis Links"),
    ]
    (base / "13_tobrfv_prisma_tables_01_to_04_summary.md").write_text("\n".join(md_parts), encoding="utf-8")
    logger.info("Tables (summary variant) written (%.1fs)", time.time() - t0)


def cmd_tables(ctx: Ctx, args) -> None:
    logger = ctx.log("13_table01_to_table04_tobrfv.log", "13_table01_to_table04_tobrfv")
    if args.variant == "detailed":
        tables_detailed(ctx, logger)
    else:
        tables_summary(ctx, logger)


# ---------------------------------------------------------------------------
# NEW subcommand: check — runs scripts/audit_numbers.py on results_summary.json
# (shells out via subprocess; the audit script exposes its checks inside main()
# and is not importable as a library, so import is not used.)
# ---------------------------------------------------------------------------
def cmd_check(ctx: Ctx, args) -> None:
    summary_path = Path(args.summary) if args.summary else ctx.base_dir / "results_summary.json"
    audit_script = Path(__file__).resolve().parent / "scripts" / "audit_numbers.py"
    print(f"results_summary.json: {summary_path}")
    if not summary_path.exists():
        print(f"결과 요약 파일이 없습니다: {summary_path}")
        print("  figures/tables 단계가 results_summary.json을 먼저 생성해야 합니다.")
        sys.exit(1)
    if not audit_script.exists():
        print(f"audit 스크립트를 찾을 수 없습니다: {audit_script}")
        sys.exit(1)
    # audit_numbers.py requires --summary (positional path is not accepted).
    result = subprocess.run([sys.executable, str(audit_script), "--summary", str(summary_path)],
                            capture_output=False)
    sys.exit(result.returncode)


# ---------------------------------------------------------------------------
# all — full chain in pipeline order (fig01 default variant, tables default)
# ---------------------------------------------------------------------------
def run_all(ctx: Ctx, args) -> None:
    steps = [
        ("download", cmd_download, argparse.Namespace(email=args.email, term=args.term,
                                                      max_records=args.max_records, batch_size=args.batch_size,
                                                      retmax=args.retmax)),
        ("filter", cmd_filter, argparse.Namespace(input=None, species_gate=False, identity_tsv=None,
                                                  identity_threshold=ctx.identity_threshold)),
        ("stratify", cmd_stratify, argparse.Namespace(input=None)),
        ("trends", cmd_trends, argparse.Namespace()),
        ("extract", cmd_extract, argparse.Namespace()),
        ("audit", cmd_audit, argparse.Namespace()),
        ("complete", cmd_complete, argparse.Namespace()),
        ("fig01", cmd_fig01, argparse.Namespace(variant=args.fig01_variant)),
        ("fig02", cmd_fig02, argparse.Namespace()),
        ("fig03", cmd_fig03, argparse.Namespace()),
        ("fig04", cmd_fig04, argparse.Namespace(variant="bar")),
        ("figs1", cmd_fig05, argparse.Namespace(variant="bar")),
        ("fig06", cmd_fig06, argparse.Namespace(variant="bar")),
        ("fig07", cmd_fig07, argparse.Namespace(variant="bar")),
        ("tables", cmd_tables, argparse.Namespace(variant=args.tables_variant)),
    ]
    for name, func, ns in steps:
        print(f"\n===== STEP: {name} =====")
        try:
            func(ctx, ns)
        except Exception as exc:
            print(f"STEP FAILED: {name}: {exc}", file=sys.stderr)
            raise


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="prisma.py",
        description="PRISMA-guided curation and metadata audit of NCBI nuccore "
                    "records (Potyviridae family and Tobamovirus fructirugosum). "
                    "One script, one subcommand per original step, in pipeline order.",
    )
    p.add_argument("--base-dir", default=".",
                   help="작업 기본 디렉토리 (기본값: 현재 디렉토리)")
    p.add_argument("--virus", choices=["potyviridae", "tobrfv", "viroid"], default=None,
                   help="분석 대상 (기본값: config 또는 tobrfv)")
    p.add_argument("--config", default=None,
                   help="선택적 YAML 설정 파일 (virus, reference_accession, identity_threshold, min_length_nt, min_seq_length, max_seq_length)")
    sub = p.add_subparsers(dest="command", required=True)

    p_dl = sub.add_parser("download", help="01: Entrez 다운로드 + GenBank 파싱")
    p_dl.add_argument("--email", default=None,
                      help="NCBI Entrez 이메일 (미지정 시 NCBI_EMAIL 환경변수, 없으면 기본값)")
    p_dl.add_argument("--term", default=None, help="검색어 (미지정 시 virus 프로파일 기본값)")
    p_dl.add_argument("--max-records", type=int, default=None, help="다운로드할 최대 레코드 수")
    p_dl.add_argument("--batch-size", type=int, default=100)
    p_dl.add_argument("--retmax", type=int, default=5000, help="esearch 1회 조회 수")

    p_fl = sub.add_parser("filter", help="02: PRISMA 필터 (species-gate 옵션 포함)")
    p_fl.add_argument("--input", default=None)
    p_fl.add_argument("--species-gate", action="store_true",
                      help="NEW: identity TSV를 이용해 종 검증 통과 실패 레코드 제외")
    p_fl.add_argument("--identity-tsv", default=None)
    p_fl.add_argument("--identity-threshold", type=float, default=None)

    p_rb = sub.add_parser("rebuild", help="02_05: ToBRFV 전용 재구성 (필터+층화+추출 일괄)")
    p_rb.add_argument("--input", default=None, help="원천 메타데이터 TSV (미지정 시 01_tobrfv_raw_metadata.tsv)")

    p_st = sub.add_parser("stratify", help="03: 통일·층화")
    p_st.add_argument("--input", default=None, help="포함 레코드 TSV (미지정 시 02_prisma_included_records.tsv)")
    sub.add_parser("trends", help="04: 연도/종/기주/국가 집계")
    sub.add_parser("extract", help="05: 전장·준전장 게놈 추출")
    sub.add_parser("audit", help="06: 국가 불일치 점검")
    sub.add_parser("complete", help="07: 전장 게놈 집계")

    p_f1 = sub.add_parser("fig01", help="08: PRISMA 흐름도 (그림 1)")
    p_f1.add_argument("--variant", choices=["potyviridae", "tobrfv"], default="tobrfv")
    sub.add_parser("fig02", help="09: 연도 추이·메타데이터 완전성 (그림 2)")
    sub.add_parser("fig03", help="10: 세계 지도 (그림 3)")
    p_f4 = sub.add_parser("fig04", help="11: 국가 불일치 경로·기주 (그림 4)")
    p_f4.add_argument("--variant", choices=["bar", "orig"], default="bar",
                      help="bar: 막대 그림 (기본값), orig: 원본 앨러뷰얼 (원고 그림 4)")
    sub.add_parser("figs1", help="12: 상위 채집국·기주 막대 그림 (보조 그림 S1)")
    p_f5 = sub.add_parser("fig05", help="12: 원본 불일치 네트워크 (원고 그림 5)")
    p_f5.add_argument("--variant", choices=["bar", "orig"], default="orig",
                      help="orig: 원본 불일치 네트워크 (기본값, 원고 그림 5), bar: 보조 그림 S1 막대 그림")
    p_f6 = sub.add_parser("fig06", help="14: 게놈 완전성 분포 (그림 6)")
    p_f6.add_argument("--variant", choices=["bar", "orig"], default="bar",
                      help="bar: 완전성 분포 (기본값), orig: 원본 상위 12개 경로 (원고 그림 6)")
    p_f7 = sub.add_parser("fig07", help="17: 전장 게놈 기주·국가 (그림 7)")
    p_f7.add_argument("--variant", choices=["bar", "orig"], default="bar",
                      help="bar: 전장 게놈 현황 (기본값), orig: 원본 국가 breadth 산점도 (원고 그림 7)")

    p_tb = sub.add_parser("tables", help="13: 표 1–4")
    p_tb.add_argument("--variant", choices=["detailed", "summary"], default="summary")

    p_ck = sub.add_parser("check", help="NEW: results_summary.json 숫자 감사 (audit_numbers.py 실행)")
    p_ck.add_argument("--summary", default=None)

    p_all = sub.add_parser("all", help="전 단계 순서대로 실행 (download → ... → tables)")
    p_all.add_argument("--email", default=None)
    p_all.add_argument("--term", default=None)
    p_all.add_argument("--max-records", type=int, default=None)
    p_all.add_argument("--batch-size", type=int, default=100)
    p_all.add_argument("--retmax", type=int, default=5000)
    p_all.add_argument("--fig01-variant", choices=["potyviridae", "tobrfv"], default="tobrfv")
    p_all.add_argument("--tables-variant", choices=["detailed", "summary"], default="summary")
    return p


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    cfg = load_config(args.config)
    virus = args.virus or cfg.get("virus") or "tobrfv"
    ctx = Ctx(args.base_dir, virus, cfg)
    cmd = args.command
    if cmd == "download":
        cmd_download(ctx, args)
    elif cmd == "filter":
        cmd_filter(ctx, args)
    elif cmd == "rebuild":
        cmd_rebuild(ctx, args)
    elif cmd == "stratify":
        cmd_stratify(ctx, args)
    elif cmd == "trends":
        cmd_trends(ctx, args)
    elif cmd == "extract":
        cmd_extract(ctx, args)
    elif cmd == "audit":
        cmd_audit(ctx, args)
    elif cmd == "complete":
        cmd_complete(ctx, args)
    elif cmd == "fig01":
        cmd_fig01(ctx, args)
    elif cmd == "fig02":
        cmd_fig02(ctx, args)
    elif cmd == "fig03":
        cmd_fig03(ctx, args)
    elif cmd == "fig04":
        cmd_fig04(ctx, args)
    elif cmd == "figs1":
        cmd_fig05(ctx, argparse.Namespace(variant="bar"))
    elif cmd == "fig05":
        cmd_fig05(ctx, args)
    elif cmd == "fig06":
        cmd_fig06(ctx, args)
    elif cmd == "fig07":
        cmd_fig07(ctx, args)
    elif cmd == "tables":
        cmd_tables(ctx, args)
    elif cmd == "check":
        cmd_check(ctx, args)
    elif cmd == "all":
        run_all(ctx, args)


if __name__ == "__main__":
    main()
