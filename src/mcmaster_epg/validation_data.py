"""Validation data transcribed from Kochanowski et al. 2013
(Folia Parasitol 60:264-272, doi:10.14411/fp.2013.030), Tables 1-5.

Spiked samples: 8 levels, 20 replicates per level and combination.
Keys are (species, matrix, variant).
"""

LEVELS = (15, 25, 50, 100, 150, 200, 250, 300)
N_REPLICATES = 20

# Table 3: percentage of positive results at each level.
POSITIVE_PERCENT = {
    ("toxocara_canis", "dog", "one_grid"): (10, 20, 15, 30, 50, 45, 75, 70),
    ("toxocara_canis", "dog", "two_grids"): (20, 30, 40, 60, 80, 85, 80, 90),
    ("toxocara_canis", "dog", "whole_chamber"): (30, 55, 65, 95, 100, 95, 95, 100),
    ("toxocara_canis", "dog", "flotation_slide"): (15, 50, 70, 90, 85, 90, 90, 95),
    ("trichuris", "dog", "one_grid"): (25, 35, 40, 55, 85, 80, 85, 100),
    ("trichuris", "dog", "two_grids"): (40, 45, 55, 80, 80, 95, 90, 100),
    ("trichuris", "dog", "whole_chamber"): (70, 75, 100, 100, 100, 100, 100, 100),
    ("trichuris", "dog", "flotation_slide"): (45, 55, 40, 75, 85, 80, 100, 100),
    ("ascaris_suum", "dog", "one_grid"): (30, 30, 35, 65, 70, 85, 85, 75),
    ("ascaris_suum", "dog", "two_grids"): (45, 65, 55, 95, 90, 90, 100, 90),
    ("ascaris_suum", "dog", "whole_chamber"): (70, 85, 95, 100, 100, 100, 100, 100),
    ("ascaris_suum", "dog", "flotation_slide"): (45, 60, 75, 95, 85, 100, 100, 100),
    ("ascaris_suum", "pig", "one_grid"): (15, 40, 50, 65, 90, 90, 90, 90),
    ("ascaris_suum", "pig", "two_grids"): (35, 60, 80, 90, 90, 90, 90, 100),
    ("ascaris_suum", "pig", "whole_chamber"): (60, 75, 100, 100, 100, 100, 100, 100),
    ("ascaris_suum", "pig", "flotation_slide"): (35, 50, 75, 85, 95, 100, 100, 100),
}

# Table 4: limit of detection (eggs per gram): the lowest level from which
# at least 50% of replicates were positive at that and every higher level.
PUBLISHED_LOD = {
    ("toxocara_canis", "dog", "one_grid"): 250,
    ("toxocara_canis", "dog", "two_grids"): 100,
    ("toxocara_canis", "dog", "whole_chamber"): 25,
    ("toxocara_canis", "dog", "flotation_slide"): 25,
    ("trichuris", "dog", "one_grid"): 100,
    ("trichuris", "dog", "two_grids"): 50,
    ("trichuris", "dog", "whole_chamber"): 15,
    ("trichuris", "dog", "flotation_slide"): 100,
    ("ascaris_suum", "dog", "one_grid"): 100,
    ("ascaris_suum", "dog", "two_grids"): 25,
    ("ascaris_suum", "dog", "whole_chamber"): 15,
    ("ascaris_suum", "dog", "flotation_slide"): 25,
    ("ascaris_suum", "pig", "one_grid"): 50,
    ("ascaris_suum", "pig", "two_grids"): 25,
    ("ascaris_suum", "pig", "whole_chamber"): 15,
    ("ascaris_suum", "pig", "flotation_slide"): 25,
}

# Table 5: sensitivity (%) above the limit of detection.
PUBLISHED_SENSITIVITY = {
    ("toxocara_canis", "dog", "one_grid"): 85.00,
    ("toxocara_canis", "dog", "two_grids"): 86.25,
    ("toxocara_canis", "dog", "whole_chamber"): 91.66,
    ("toxocara_canis", "dog", "flotation_slide"): 85.00,
    ("trichuris", "dog", "one_grid"): 88.75,
    ("trichuris", "dog", "two_grids"): 94.00,
    ("trichuris", "dog", "whole_chamber"): 96.43,
    ("trichuris", "dog", "flotation_slide"): 91.25,
    ("ascaris_suum", "dog", "one_grid"): 85.00,
    ("ascaris_suum", "dog", "two_grids"): 90.83,
    ("ascaris_suum", "dog", "whole_chamber"): 96.43,
    ("ascaris_suum", "dog", "flotation_slide"): 92.50,
    ("ascaris_suum", "pig", "one_grid"): 80.00,
    ("ascaris_suum", "pig", "two_grids"): 90.83,
    ("ascaris_suum", "pig", "whole_chamber"): 97.14,
    ("ascaris_suum", "pig", "flotation_slide"): 90.83,
}

# Tables 1 and 2: mean and standard deviation of ln(count + 1) over the 20
# replicates at each level (count = eggs seen in the counted area).
COUNT_LN_MEAN = {
    ("toxocara_canis", "dog", "one_grid"): (0.07, 0.14, 0.16, 0.35, 0.37, 0.37, 0.58, 0.78),
    ("toxocara_canis", "dog", "two_grids"): (0.16, 0.21, 0.33, 0.27, 0.75, 0.86, 0.89, 1.22),
    ("toxocara_canis", "dog", "whole_chamber"): (0.25, 0.44, 0.8, 1.13, 1.52, 1.63, 1.7, 2.09),
    ("toxocara_canis", "dog", "flotation_slide"): (0.16, 0.52, 0.68, 1.12, 1.17, 1.42, 1.46, 1.83),
    ("trichuris", "dog", "one_grid"): (0.21, 0.3, 0.24, 0.54, 0.71, 0.8, 0.79, 1.17),
    ("trichuris", "dog", "two_grids"): (0.37, 0.44, 0.49, 0.92, 1.11, 1.31, 1.32, 1.62),
    ("trichuris", "dog", "whole_chamber"): (0.72, 0.83, 1.33, 1.76, 1.8, 2.16, 2.31, 2.58),
    ("trichuris", "dog", "flotation_slide"): (0.35, 0.4, 0.37, 0.76, 0.98, 1.16, 1.43, 1.55),
    ("ascaris_suum", "dog", "one_grid"): (0.21, 0.23, 0.39, 0.66, 0.67, 0.79, 1.04, 1.28),
    ("ascaris_suum", "dog", "two_grids"): (0.31, 0.51, 0.64, 1.08, 1.14, 1.29, 1.52, 1.87),
    ("ascaris_suum", "dog", "whole_chamber"): (0.62, 0.85, 1.11, 1.69, 1.93, 2.29, 2.37, 2.73),
    ("ascaris_suum", "dog", "flotation_slide"): (0.35, 0.49, 0.74, 1.07, 1.37, 1.59, 1.95, 2.07),
    ("ascaris_suum", "pig", "one_grid"): (0.12, 0.37, 0.44, 0.53, 0.96, 1.07, 1.13, 0.96),
    ("ascaris_suum", "pig", "two_grids"): (0.28, 0.54, 0.75, 0.94, 1.3, 1.35, 1.66, 1.68),
    ("ascaris_suum", "pig", "whole_chamber"): (0.46, 0.86, 1.23, 1.64, 1.94, 2.32, 2.61, 2.68),
    ("ascaris_suum", "pig", "flotation_slide"): (0.28, 0.45, 0.8, 1.07, 1.41, 1.74, 1.84, 2.03),
}

COUNT_LN_SD = {
    ("toxocara_canis", "dog", "one_grid"): (0.21, 0.28, 0.34, 0.48, 0.39, 0.44, 0.44, 0.59),
    ("toxocara_canis", "dog", "two_grids"): (0.34, 0.33, 0.45, 0.44, 0.48, 0.49, 0.56, 0.62),
    ("toxocara_canis", "dog", "whole_chamber"): (0.4, 0.43, 0.66, 0.49, 0.46, 0.62, 0.68, 0.58),
    ("toxocara_canis", "dog", "flotation_slide"): (0.4, 0.56, 0.53, 0.59, 0.7, 0.75, 0.9, 0.71),
    ("trichuris", "dog", "one_grid"): (0.39, 0.44, 0.34, 0.53, 0.36, 0.51, 0.56, 0.38),
    ("trichuris", "dog", "two_grids"): (0.5, 0.54, 0.5, 0.55, 0.43, 0.49, 0.64, 0.33),
    ("trichuris", "dog", "whole_chamber"): (0.52, 0.57, 0.41, 0.32, 0.45, 0.29, 0.39, 0.37),
    ("trichuris", "dog", "flotation_slide"): (0.42, 0.38, 0.5, 0.57, 0.56, 0.73, 0.59, 0.59),
    ("ascaris_suum", "dog", "one_grid"): (0.33, 0.37, 0.41, 0.49, 0.51, 0.55, 0.57, 0.67),
    ("ascaris_suum", "dog", "two_grids"): (0.35, 0.42, 0.53, 0.49, 0.56, 0.54, 0.52, 0.66),
    ("ascaris_suum", "dog", "whole_chamber"): (0.53, 0.49, 0.5, 0.47, 0.44, 0.23, 0.38, 0.36),
    ("ascaris_suum", "dog", "flotation_slide"): (0.42, 0.45, 0.51, 0.5, 0.73, 0.47, 0.63, 0.65),
    ("ascaris_suum", "pig", "one_grid"): (0.31, 0.44, 0.44, 0.43, 0.44, 0.44, 0.53, 0.71),
    ("ascaris_suum", "pig", "two_grids"): (0.41, 0.51, 0.48, 0.45, 0.61, 0.57, 0.5, 0.56),
    ("ascaris_suum", "pig", "whole_chamber"): (0.4, 0.62, 0.41, 0.38, 0.56, 0.15, 0.21, 0.32),
    ("ascaris_suum", "pig", "flotation_slide"): (0.41, 0.52, 0.56, 0.65, 0.54, 0.5, 0.5, 0.5),
}

COMBINATIONS = tuple(POSITIVE_PERCENT)


def positives(key):
    """Number of positive replicates (out of N_REPLICATES) at each level."""
    return tuple(round(p * N_REPLICATES / 100) for p in POSITIVE_PERCENT[key])


def published_lod_rule(fractions, levels=LEVELS, threshold=0.5):
    """Limit of detection as defined in the paper, from observed fractions."""
    for i, level in enumerate(levels):
        if all(f >= threshold for f in fractions[i:]):
            return level
    return None
