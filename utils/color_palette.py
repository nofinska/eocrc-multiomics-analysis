#!/usr/bin/env python3
# Python mirror of color_palette_japan.R and color_palette_china.R.
# Import JAPAN, CHINA, or use get_palette("japan"/"china") to retrieve
# four_group, CRC_vs_HC, EO_vs_LO, and stage (Japan only) colour dicts.

from __future__ import annotations
from typing import Dict

# --- Japan palette (mirrors color_palette_japan.R) ---
JAPAN: Dict[str, Dict[str, str]] = {
    # Collapsed 2-class CRC vs HC
    "CRC_vs_HC": {
        "CRC": "#D75452",
        "HC":  "#2C7FB8",
    },

    # Four age x disease groups
    "four_group": {
        "eoCRC": "#C94C6A",   # pink-red
        "loCRC": "#6A51A3",   # purple
        "yHC":   "#9ECAE1",   # light blue
        "oHC":   "#08519C",   # dark blue
    },

    # Early-onset vs late-onset (collapsed)
    "EO_vs_LO": {
        "EO": "#C94C6A",
        "LO": "#6A51A3",
    },

    # Stage sub-groups (EO pink gradient, LO purple gradient)
    # Japan only — China has no stage data.
    "stage": {
        "eoCRC_S0":      "#F4A3B5",
        "eoCRC_SI_II":   "#E76F8A",
        "eoCRC_SIII_IV": "#C94C6A",
        "loCRC_S0":      "#B9A3D6",
        "loCRC_SI_II":   "#8B6FB8",
        "loCRC_SIII_IV": "#6A51A3",
    },
}

# --- China palette (mirrors color_palette_china.R) ---
# NOTE: China has no "stage" entry — do not add one.
CHINA: Dict[str, Dict[str, str]] = {
    # Collapsed 2-class CRC vs HC
    "CRC_vs_HC": {
        "CRC": "#8C510A",   # brown-orange (disease)
        "HC":  "#1B7837",   # dark green (healthy)
    },

    # Four age x disease groups
    "four_group": {
        "eoCRC": "#BF812D",  # lighter brown
        "loCRC": "#543005",  # deep brown
        "yHC":   "#5AAE61",  # lighter green
        "oHC":   "#1B7837",  # dark green
    },

    # Early-onset vs late-onset (collapsed)
    "EO_vs_LO": {
        "EO": "#BF812D",
        "LO": "#543005",
    },
    # No "stage" key for China — intentional.
}


# --- Registry + accessor ---

_PALETTES: Dict[str, Dict[str, Dict[str, str]]] = {
    "japan": JAPAN,
    "china": CHINA,
}


def get_palette(cohort: str) -> Dict[str, Dict[str, str]]:
    """
    Return the full palette dict for a cohort.

    Args:
        cohort: "japan" or "china" (case-insensitive)

    Returns:
        Dict with keys "CRC_vs_HC", "four_group", "EO_vs_LO",
        and "stage" (Japan only).

    Raises:
        KeyError if cohort is unknown.
    """
    key = cohort.lower().strip()
    if key not in _PALETTES:
        raise KeyError(
            f"Unknown cohort '{cohort}'. Available: {list(_PALETTES.keys())}"
        )
    return _PALETTES[key]


def pair_line_color(cohort: str, pair: str) -> str:
    """
    ROC/PR line colour: the CRC group's four_group colour for the pair.
      eocrc_vs_yhc -> four_group["eoCRC"]
      locrc_vs_ohc -> four_group["loCRC"]
    """
    pal4 = get_palette(cohort)["four_group"]
    pk = pair.lower().strip()
    if pk == "eocrc_vs_yhc":
        return pal4["eoCRC"]
    if pk == "locrc_vs_ohc":
        return pal4["loCRC"]
    raise ValueError(
        f"Unknown pair '{pair}'. Expected 'eocrc_vs_yhc' or 'locrc_vs_ohc'."
    )


def pair_bar_palette(cohort: str, pair: str) -> Dict[str, str]:
    """
    Feature importance / stability bar colours.
    Returns {"CRC": <hex>, "HC": <hex>} using four_group colours
    for the specific age groups in the pair.
      eocrc_vs_yhc -> CRC=eoCRC colour, HC=yHC colour
      locrc_vs_ohc -> CRC=loCRC colour, HC=oHC colour
    """
    pal4 = get_palette(cohort)["four_group"]
    pk = pair.lower().strip()
    if pk == "eocrc_vs_yhc":
        return {"CRC": pal4["eoCRC"], "HC": pal4["yHC"]}
    if pk == "locrc_vs_ohc":
        return {"CRC": pal4["loCRC"], "HC": pal4["oHC"]}
    raise ValueError(
        f"Unknown pair '{pair}'. Expected 'eocrc_vs_yhc' or 'locrc_vs_ohc'."
    )


def withinage_line_color(cohort: str, pair: str) -> str:
    """
    ROC/PR line colour for within-age comparisons.
      eocrc_vs_locrc -> four_group["eoCRC"]
      yhc_vs_ohc     -> four_group["yHC"]
    """
    pal4 = get_palette(cohort)["four_group"]
    pk = pair.lower().strip()
    if pk == "eocrc_vs_locrc":
        return pal4["eoCRC"]
    if pk == "yhc_vs_ohc":
        return pal4["yHC"]
    raise ValueError(
        f"Unknown within-age pair '{pair}'. "
        f"Expected 'eocrc_vs_locrc' or 'yhc_vs_ohc'."
    )


def withinage_bar_palette(cohort: str, pair: str) -> Dict[str, str]:
    """
    Bar colours for within-age feature plots.
    Returns {pos_label: <hex>, neg_label: <hex>}.
      eocrc_vs_locrc -> {"eoCRC": ..., "loCRC": ...}
      yhc_vs_ohc     -> {"yHC":   ..., "oHC":   ...}
    """
    pal4 = get_palette(cohort)["four_group"]
    pk = pair.lower().strip()
    if pk == "eocrc_vs_locrc":
        return {"eoCRC": pal4["eoCRC"], "loCRC": pal4["loCRC"]}
    if pk == "yhc_vs_ohc":
        return {"yHC": pal4["yHC"], "oHC": pal4["oHC"]}
    raise ValueError(
        f"Unknown within-age pair '{pair}'. "
        f"Expected 'eocrc_vs_locrc' or 'yhc_vs_ohc'."
    )


# --- Dataset comparison colours ---
# Base: metaG=#E69F00, KO=#CC79A7, metabolomics=#56B4E9
# Combinations use perceptual mixes; all are colourblind-safe (Wong 2011 base).
DATASET_COLORS: Dict[str, str] = {
    "metaG":         "#E69F00",   # vivid orange       — species only
    "metaB":         "#56B4E9",   # sky blue           — metabolomics only
    "ko":            "#CC79A7",   # magenta-purple     — KO only
    "species_ko":    "#C4607B",   # dusty rose-red     — species + KO
    "species_metaB": "#61C2A0",   # sage green         — species + metabolomics
    "all":           "#000000",   # black (lw=3)       — all omics combined
}

DATASET_LINEWIDTHS: Dict[str, float] = {
    "metaG":         1.8,
    "metaB":         1.8,
    "ko":            1.8,
    "species_ko":    1.8,
    "species_metaB": 1.8,
    "all":           3.0,   # thicker for combined
}

DATASET_LABELS: Dict[str, str] = {
    "metaG":         "Metagenomics (species)",
    "metaB":         "Metabolomics",
    "ko":            "KEGG orthologs (KO)",
    "species_ko":    "Species + KO",
    "species_metaB": "Species + Metabolomics",
    "all":           "All omics (combined)",
}
