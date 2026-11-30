"""Stage probabilities of the sequential protocol for figure 8 (protocol example E22).

Prints JSON: for A. suum in pig faeces with the built-in profiles, the share of
samples that stop at each stage (stage_probabilities), the detection of the whole
protocol (protocol_detection) and of the two grids alone (stage_detection), at
twelve true EPG values. Values are printed as the library returns them, rounded to
six decimals. Run from the repository root with PYTHONPATH=src.
"""

import json

from mcmaster_epg import (SequentialProtocol, protocol_detection, stage_detection,
                          stage_probabilities)

EPG = (2, 5, 10, 15, 25, 40, 60, 100, 150, 200, 400, 800)


def main():
    pig = SequentialProtocol(species="ascaris_suum", matrix="pig")
    rows = []
    for x in EPG:
        shares = stage_probabilities(x, pig)
        rows.append({"epg": x,
                     **{k: round(float(v), 6) for k, v in shares.items()},
                     "protocol_detection": round(float(protocol_detection(x, pig)), 6),
                     "two_grids_alone": round(float(stage_detection(x, pig)["two_grids"]), 6)})
    record = {"species": "ascaris_suum", "matrix": "pig", "p": pig.p,
              "factors": list(pig.factors), "rows": rows}
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
