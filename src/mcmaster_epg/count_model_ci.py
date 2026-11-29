"""Parametric-bootstrap percentiles of the count model (recovery, k) for the
validated combinations: 1000 replicates of the spiking design (8 levels x 20),
seed 2013, generated with `bootstrap_count_model`. tests/test_herd.py checks
the table against a fresh bootstrap.
"""

import math

COUNT_MODEL_PERCENTILES = (0.625, 1.25, 2.5, 97.5, 98.75, 99.375)
COUNT_MODEL_BOOTSTRAP = {
    ('toxocara_canis', 'dog', 'one_grid'): ((0.3201, 0.3298, 0.3443, 0.5332, 0.5432, 0.5542),
        (1.363, 1.711, 1.825, math.inf, math.inf, math.inf)),
    ('toxocara_canis', 'dog', 'two_grids'): ((0.3424, 0.3457, 0.3540, 0.4938, 0.5037, 0.5143),
        (1.839, 2.140, 2.340, math.inf, math.inf, math.inf)),
    ('toxocara_canis', 'dog', 'whole_chamber'): ((0.3393, 0.3414, 0.3471, 0.4431, 0.4510, 0.4535),
        (2.320, 2.450, 2.621, 10.051, 11.392, 13.258)),
    ('toxocara_canis', 'dog', 'flotation_slide'): ((0.1286, 0.1333, 0.1354, 0.1870, 0.1929, 0.1957),
        (1.047, 1.107, 1.144, 2.972, 3.249, 3.535)),
    ('trichuris', 'dog', 'one_grid'): ((0.6601, 0.6738, 0.6962, 0.9277, 0.9398, 0.9552),
        (3.384, 3.843, 4.574, math.inf, math.inf, math.inf)),
    ('trichuris', 'dog', 'two_grids'): ((0.6946, 0.7012, 0.7180, 0.8889, 0.9030, 0.9126),
        (4.154, 4.418, 5.276, math.inf, math.inf, math.inf)),
    ('trichuris', 'dog', 'whole_chamber'): ((0.6337, 0.6418, 0.6484, 0.7533, 0.7565, 0.7643),
        (9.410, 10.013, 11.010, math.inf, math.inf, math.inf)),
    ('trichuris', 'dog', 'flotation_slide'): ((0.0867, 0.0896, 0.0913, 0.1229, 0.1261, 0.1276),
        (1.683, 1.763, 1.873, 11.148, 16.400, 22.300)),
    ('ascaris_suum', 'dog', 'one_grid'): ((0.7748, 0.7920, 0.8221, 1.1415, 1.1601, 1.1749),
        (1.592, 1.727, 1.861, 156.488, math.inf, math.inf)),
    ('ascaris_suum', 'dog', 'two_grids'): ((0.8288, 0.8387, 0.8522, 1.1080, 1.1235, 1.1389),
        (2.327, 2.537, 2.706, 23.287, 35.582, 48.433)),
    ('ascaris_suum', 'dog', 'whole_chamber'): ((0.6506, 0.6608, 0.6697, 0.7774, 0.7875, 0.8008),
        (9.090, 9.850, 10.468, math.inf, math.inf, math.inf)),
    ('ascaris_suum', 'dog', 'flotation_slide'): ((0.1568, 0.1600, 0.1632, 0.2093, 0.2132, 0.2144),
        (2.267, 2.366, 2.462, 8.974, 10.595, 11.939)),
    ('ascaris_suum', 'pig', 'one_grid'): ((0.8291, 0.8549, 0.8809, 1.1786, 1.1987, 1.2202),
        (1.864, 2.015, 2.188, math.inf, math.inf, math.inf)),
    ('ascaris_suum', 'pig', 'two_grids'): ((0.8551, 0.8701, 0.8821, 1.1419, 1.1556, 1.1672),
        (2.749, 2.994, 3.174, 29.141, 40.127, 73.659)),
    ('ascaris_suum', 'pig', 'whole_chamber'): ((0.6779, 0.6896, 0.6972, 0.7956, 0.8027, 0.8110),
        (20.402, 25.505, 31.342, math.inf, math.inf, math.inf)),
    ('ascaris_suum', 'pig', 'flotation_slide'): ((0.1570, 0.1590, 0.1617, 0.2018, 0.2046, 0.2076),
        (3.253, 3.417, 3.741, 29.376, 35.255, 51.247)),
}
