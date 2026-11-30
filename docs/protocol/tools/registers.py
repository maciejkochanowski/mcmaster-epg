"""Registers of the protocol: every laboratory or numeric parameter stated in the text,
with its source, and the statements taken from the method paper.

`{{par:KEY}}` in protocol.toml inserts the value of PARAMETERS[KEY]; `{{paper:KEY}}`
inserts PAPER[KEY]. protocol.toml may add entries under [parameters] and [paper]; an
entry given in both places must be identical. Values use the inline markup of
protocol.toml (*italic*, ~sub~, ^sup^). Nothing here is computed.
"""

PAPER_SOURCE = ("Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, "
                "Materials and Methods (p. 265)")

# key: (value, source)
PARAMETERS = {
    "faeces_g": ("2 g", "factors.py docstring and FAECES_G; data.py docstring; README introduction"),
    "flotation_ml": ("28 ml", "factors.py docstring and FLOTATION_ML; data.py docstring; README introduction"),
    "solution": ("saturated magnesium sulphate solution (MgSO~4~)",
                 "data.py docstring; " + PAPER_SOURCE),
    "solution_sg": ("1.28", "data.py docstring (saturated magnesium sulphate, specific gravity 1.28); "
                            "Kochanowski et al. 2013, Discussion"),
    "suspension_ml": ("30 ml", "factors.geometric_factor docstring"),
    "ml_per_g": ("15 ml per gram", "factors.geometric_factor docstring"),
    "ratio": ("1:14", "Kochanowski et al. 2013, Discussion (ratio of Raynaud's modification)"),
    "chamber_ml": ("1.5 ml", "factors.py CHAMBER_ML and docstring; README, Whole-chamber factor"),
    "grid_mm": ("10 mm × 10 mm", "factors.py docstring; " + PAPER_SOURCE),
    "half_mm": ("24 mm × 21 mm", PAPER_SOURCE + "; geometry confirmed by the author"),
    "magnification": ("100×", PAPER_SOURCE),
    "wait_chamber_min": ("3 min", "factors.py docstring; " + PAPER_SOURCE),
    "tube_ml": ("14 ml", "factors.py docstring; " + PAPER_SOURCE),
    "wait_slide_min": ("20 min", "factors.py docstring; " + PAPER_SOURCE),
    "factors": ("100, 50, 15, 7", "RAYNAUD_FACTORS and data.RAYNAUD_MULTIPLIER (Raynaud 1970 via "
                                  "Kochanowski et al. 2013); README"),
    "factor_one_grid": ("100", "RAYNAUD_FACTORS"),
    "factor_two_grids": ("50", "RAYNAUD_FACTORS"),
    "factor_whole_chamber": ("15", "RAYNAUD_FACTORS"),
    "factor_flotation_slide": ("7", "RAYNAUD_FACTORS"),
    "counted_ml": ("0.15, 0.30, 1.0 ml (nominal)", "NOMINAL_COUNTED_ML; README"),
    "counted_one_grid": ("0.15 ml", "NOMINAL_COUNTED_ML"),
    "counted_two_grids": ("0.30 ml", "NOMINAL_COUNTED_ML"),
    "counted_whole_chamber": ("1.0 ml", "NOMINAL_COUNTED_ML; README, Whole-chamber factor"),
    "empirical_wc": ("46 (*T. canis*), 28 (*Trichuris* spp.), 21 (*A. suum*)",
                     "EMPIRICAL_WHOLE_CHAMBER_FACTORS; README, Output"),
    "spiking_levels": ("15, 25, 50, 100, 150, 200, 250, 300 eggs/g; 20 replicates",
                       "data.py comments (Table 4 of the paper)"),
    "slide_effective_factor": ("38 to 65", "README, Flotation slide"),
    "p_derived": ("0.4088 (*A. suum*, pig faeces), 0.3 (nominal profiles)",
                  "README, Sequential reading protocol and Validation"),
    "calib_design": ("8 levels × 20 samples: recovery about ±12%; 5 levels × 10 samples: about ±21%",
                     "README, Your own method"),
    "calib_example": ("60 samples, 6 levels from 25 to 800 eggs/g, 10 each, factor 50, true recovery 0.6, k = 6",
                      "examples/README.md"),
    "herd_boot": ("200 bootstrap herds below 60 animals", "README, Herds; CHANGELOG"),
    "conf_levels": ("0.90, 0.95, 0.975 (sequential_epg); 0.95, 0.975, 0.9875 (protocol_lod)",
                    "README, Sequential reading protocol, Limits"),
    "max_level": ("300 eggs/g", "README, Limits"),
    "pyodide_time": ("10 to 20 s at the first visit; up to a minute for the herd bootstrap or calibrate",
                     "README, Run in the browser"),
    "python_min": ("3.10", "pyproject.toml"),
    "numpy_min": ("1.22", "pyproject.toml"),
    "scipy_min": ("1.8", "pyproject.toml"),
}

# key: (text, locator)
PAPER = {
    "paper_faeces": ("faeces of dogs and pigs of solid consistence, free of parasite eggs (confirmed by "
                     "double flotation according to Fülleborn 1921), samples of 2 g", "p. 265"),
    "paper_eggs": ("eggs of *T. canis* from females defecated by naturally infected dogs, of *T. ovis* "
                   "from females from the caecum of experimentally infected mice and of *A. suum* from "
                   "females from slaughtered pigs, suspended in 0.9% NaCl and stored at 4 °C until use",
                   "p. 265"),
    "paper_dose": ("each dose was prepared by counting the eggs individually in a drop of about 0.1 ml of "
                   "saline on a slide; the eggs were rinsed into the faecal sample with flotation "
                   "solution, the rinsing volume was subtracted from the 28 ml, and the slide was "
                   "re-examined to make sure that all eggs had been removed", "p. 265"),
    "paper_chamber": ("FiBL McMaster chambers (Research Institute of Organic Agriculture, Frick, "
                      "Switzerland): whole chamber 1.5 ml, one grid 10 mm × 10 mm, half of the chamber "
                      "24 mm × 21 mm; tube of 14 ml", "p. 265"),
    "paper_geometry": ("the chamber has two halves, left and right; each half (24 mm × 21 mm) carries one "
                       "engraved grid of 10 mm × 10 mm and the field of that half outside the grid. One "
                       "grid is the engraved grid of one half; two grids are the engraved grids of both "
                       "halves; the whole chamber is every field of both halves, inside and outside the "
                       "grids", "p. 265; confirmed by the author"),
    "paper_prep": ("28 ml of saturated magnesium sulphate solution were added to 2 g of faeces; the "
                   "chamber or the tube was filled with the suspension, the tube until a convex "
                   "meniscus formed, with a cover slip on top; the chamber was examined after 3 min and "
                   "the tube after 20 min; eggs were counted at 100× magnification in one grid, two "
                   "grids, the whole chamber and on the flotation slide", "p. 265"),
    "paper_design": ("levels of 15, 25, 50, 100, 150, 200, 250 and 300 eggs/g, 20 repetitions each; "
                     "160 dog samples per egg type (*T. canis*, *T. ovis*, *A. suum*) and 160 pig samples "
                     "with *A. suum*; 20 further samples of 100 eggs/g examined by different persons "
                     "for reproducibility", "p. 265"),
    "paper_sg": ("saturated magnesium sulphate solution of specific gravity 1.28; specific gravity of "
                 "the eggs: *Toxocara* 1.10, *Ascaris* 1.13, *Trichuris* 1.15; ratio of faeces to "
                 "solution 1:14 as in Raynaud's modification", "Discussion"),
    "paper_factors": ("Raynaud's factors: 100 for one grid, 50 for two grids, 15 for the whole chamber "
                      "and 7 for the flotation slide", "Discussion"),
    "paper_not_stated": ("sieving or filtering, homogenisation or mixing, centrifugation of the tube, "
                         "storage of the faeces and details of the filling technique are not stated",
                         "Materials and Methods"),
    "paper_obs": ("eggs tended to accumulate in the central part of the chamber, in the grids; the tube "
                  "variant gave the lowest numbers of *Trichuris* eggs; the detection of *Toxocara* eggs "
                  "in the chamber was about half of that assumed by Raynaud, that of *Ascaris* close to "
                  "Raynaud's assumptions", "Discussion"),
}
