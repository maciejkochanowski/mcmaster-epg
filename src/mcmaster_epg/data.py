"""Published reference values for the McMaster method in Raynaud's modification.

Source: Kochanowski M, Dabrowska J, Karamon J, Cencek T, Osinski Z (2013).
Analysis of the accuracy and precision of the McMaster method in detection of
the eggs of Toxocara and Trichuris species (Nematoda) in dog faeces.
Folia Parasitologica 60(3): 264-272. doi:10.14411/fp.2013.030

Method: 2 g of faeces in 28 ml of saturated magnesium sulphate (specific
gravity 1.28). The full tables used by the fitted models are in
``mcmaster_epg.validation_data``; tests check that both agree.
"""

# Multiplication factors according to Raynaud (1970), as used in the source.
RAYNAUD_MULTIPLIER = {
    "one_grid": 100,
    "two_grids": 50,
    "whole_chamber": 15,
    "flotation_slide": 7,
}

# Multiplication factors estimated by regression for the whole-chamber variant.
EMPIRICAL_MULTIPLIER = {
    "Toxocara canis": 46,
    "Trichuris ovis": 28,
    "Ascaris suum": 21,
}

# Limit of detection in eggs per gram (Table 4 of the source): the lowest
# spiking level at which eggs were found in at least 50% of 20 replicates.
# Spiking levels were 15, 25, 50, 100, 150, 200, 250 and 300 eggs per gram.
LIMIT_OF_DETECTION = {
    "one_grid": {
        "Toxocara canis, dog": 250,
        "Trichuris ovis, dog": 100,
        "Ascaris suum, dog": 100,
        "Ascaris suum, pig": 50,
    },
    "two_grids": {
        "Toxocara canis, dog": 100,
        "Trichuris ovis, dog": 50,
        "Ascaris suum, dog": 25,
        "Ascaris suum, pig": 25,
    },
    "whole_chamber": {
        "Toxocara canis, dog": 25,
        "Trichuris ovis, dog": 15,
        "Ascaris suum, dog": 15,
        "Ascaris suum, pig": 15,
    },
    "flotation_slide": {
        "Toxocara canis, dog": 25,
        "Trichuris ovis, dog": 100,
        "Ascaris suum, dog": 25,
        "Ascaris suum, pig": 25,
    },
}
