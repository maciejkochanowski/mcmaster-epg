"""Multiplication factors for the McMaster method with Raynaud's modification.

Procedure (Kochanowski et al. 2013, Folia Parasitol 60:264-272,
doi:10.14411/fp.2013.030): 2 g of faeces suspended in 28 ml of saturated
MgSO4, read in a McMaster chamber (volume 1.5 ml, grid 10 mm x 10 mm) after
3 min, or on a cover slip from a 14 ml flotation tube after 20 min.
"""

FAECES_G = 2.0
FLOTATION_ML = 28.0

VARIANTS = ("one_grid", "two_grids", "whole_chamber", "flotation_slide")

# Nominal factors of Raynaud (1970) as used in the paper.
RAYNAUD_FACTORS = {
    "one_grid": 100.0,
    "two_grids": 50.0,
    "whole_chamber": 15.0,
    "flotation_slide": 7.0,
}

# Volume (ml) that each nominal factor implies for 2 g in 30 ml.
# one grid: 10 mm x 10 mm x 1.5 mm = 0.15 ml. The whole-chamber factor 15
# implies 1.0 ml although the chamber holds 1.5 ml (geometric factor 10);
# see README, "Whole-chamber factor".
NOMINAL_COUNTED_ML = {"one_grid": 0.15, "two_grids": 0.30, "whole_chamber": 1.0}
CHAMBER_ML = 1.5

# Empirical whole-chamber factors from spiked samples (1 / slope of the
# regression of detected on added eggs, Fig. 2 of the paper).
EMPIRICAL_WHOLE_CHAMBER_FACTORS = {
    "toxocara_canis": 46.0,
    "trichuris": 28.0,
    "ascaris_suum": 21.0,
}

# Published regressions y = a*x + b (y: eggs counted in the whole chamber,
# x: eggs added per gram) and the range of levels they were fitted on.
PUBLISHED_REGRESSIONS = {
    ("toxocara_canis", "dog"): {"slope": 0.0218, "intercept": 0.9161, "range": (150, 300)},
    ("trichuris", "dog"): {"slope": 0.0356, "intercept": 1.7049, "range": (50, 300)},
    ("ascaris_suum", "dog"): {"slope": 0.0484, "intercept": 0.4981, "range": (100, 300)},
    ("ascaris_suum", "pig"): {"slope": 0.0474, "intercept": 0.1557, "range": (50, 300)},
}


def geometric_factor(counted_ml, faeces_g=FAECES_G, flotation_ml=FLOTATION_ML):
    """Factor converting a count in `counted_ml` of suspension to eggs per gram.

    Assumes 1 g of faeces adds 1 ml to the suspension, as in the nominal
    factors (2 g + 28 ml = 30 ml, i.e. 15 ml per gram).
    """
    if counted_ml <= 0 or faeces_g <= 0 or flotation_ml < 0:
        raise ValueError("volumes and mass must be positive")
    return (faeces_g + flotation_ml) / (faeces_g * counted_ml)


def raynaud_factor(variant):
    try:
        return RAYNAUD_FACTORS[variant]
    except KeyError:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}") from None


def empirical_factor(species):
    """Recovery-corrected whole-chamber factor for a validated species."""
    try:
        return EMPIRICAL_WHOLE_CHAMBER_FACTORS[species]
    except KeyError:
        raise ValueError(
            f"no empirical factor for {species!r}; validated: "
            f"{sorted(EMPIRICAL_WHOLE_CHAMBER_FACTORS)}"
        ) from None
