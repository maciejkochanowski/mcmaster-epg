"""Python library calls of the protocol, run line by line (protocol example E20).

Printed like an interactive session (see sequential_example.py). Run from the
repository root with PYTHONPATH=src.
"""

from sequential_example import run

SESSION = '''\
from mcmaster_epg import (epg, epg_ci, detection_limit, replicates_for_cv,
                          fitted_limits, multiplier)
from mcmaster_epg.profile import manual_profile
epg(7, 15)
epg_ci(7, 15)
round(detection_limit(15, probability=0.95), 1)
replicates_for_cv(150, 15, target_cv=0.1)
lim = fitted_limits("toxocara_canis", "dog", "whole_chamber")
{k: tuple(round(x, 1) for x in v) for k, v in lim.items()}
multiplier(mass_g=2, suspension_ml=30, counted_ml=0.15)
paper = manual_profile(50, recovery=0.6, k=6, recovery_ci=(0.5, 0.7))
print(paper.describe())
'''

if __name__ == "__main__":
    run(SESSION)
