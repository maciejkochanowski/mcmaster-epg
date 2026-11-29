import csv
import io
import json
import os
import subprocess
import sys

import pytest

from mcmaster_epg import interpret
from mcmaster_epg.cli import main


def test_nominal_only_without_species():
    r = interpret(2, "two_grids")
    assert r["epg_nominal"] == 100 and "epg_corrected" not in r and "lod50" not in r


def test_corrected_epg_and_its_source():
    whole = interpret(5, "whole_chamber", "toxocara_canis")
    assert whole["epg_nominal"] == 75 and whole["epg_corrected"] == 230
    assert whole["within_quantitative_range"] is True
    assert whole["correction_source"] == "published factor" and whole["factor_corrected"] == 46
    grid = interpret(5, "one_grid", "toxocara_canis")
    assert grid["correction_source"] == "count model" and grid["published_lod"] == 250
    assert grid["factor_corrected"] == pytest.approx(229, abs=2)
    assert "quantitative_range" not in grid


def test_outside_quantitative_range_is_flagged():
    assert interpret(1, "whole_chamber", "toxocara_canis")["within_quantitative_range"] is False


def test_negative_result_note_and_limits():
    r = interpret(0, "whole_chamber", "toxocara_canis")
    assert r["positive"] is False and r["note"].startswith("negative")
    assert r["lod50_ci"][0] < r["lod50"] < r["lod50_ci"][1] < r["lod95"]
    assert r["lod95_extrapolated"] is False
    assert interpret(0, "one_grid", "toxocara_canis")["lod95_extrapolated"] is True
    assert "note" not in interpret(2, "whole_chamber", "toxocara_canis")


def test_corrected_interval_includes_between_sample_variation():
    r = interpret(6, "whole_chamber", "toxocara_canis")
    assert r["dispersion_k"] == pytest.approx(4.36, abs=0.05)
    width_nominal = (r["epg_nominal_ci"][1] - r["epg_nominal_ci"][0]) / r["epg_nominal"]
    width_corrected = (r["epg_corrected_ci"][1] - r["epg_corrected_ci"][0]) / r["epg_corrected"]
    assert width_corrected > width_nominal
    poisson_like = interpret(6, "whole_chamber", "ascaris_suum", matrix="pig")
    assert poisson_like["dispersion_k"] is None


def test_unvalidated_combination_gives_no_limits():
    r = interpret(3, "whole_chamber", "toxocara_canis", matrix="pig")
    assert r["epg_corrected"] == 138 and r["dispersion_k"] is None
    assert "lod50" not in r and "quantitative_range" not in r
    assert "epg_corrected" not in interpret(3, "one_grid", "toxocara_canis", matrix="pig")


def test_replicates_report_dispersion():
    r = interpret([0, 0, 0, 40], "one_grid")
    assert r["readings"] == 4 and r["dispersion_p"] < 1e-6


def test_raw_count_and_correction_factor_reproduce_epg():
    for counts in (7, [3, 5], [0, 1, 2]):
        r = interpret(counts, "whole_chamber")
        assert r["total_count"] * r["cf_total"] == pytest.approx(r["epg_nominal"])


def test_unknown_variant():
    with pytest.raises(ValueError):
        interpret(1, "half_chamber")


# ---------------------------------------------------------------- CLI
def test_cli_original_commands(capsys):
    main(["epg", "7", "--variant", "whole_chamber"])
    assert capsys.readouterr().out == "EPG 105 (95% CI 42.2 to 216.3)\n"
    main(["lod", "--variant", "one_grid", "--probability", "0.5"])
    assert capsys.readouterr().out.startswith("69.3 EPG")
    main(["plan", "150", "--multiplier", "15", "--cv", "0.1"])
    assert capsys.readouterr().out.startswith("10 replicate")
    main(["epg", "7", "--multiplier", "15"])
    assert capsys.readouterr().out == "EPG 105 (95% CI 42.2 to 216.3)\n"


def test_cli_epg_with_species(capsys):
    main(["epg", "6", "--variant", "whole_chamber", "--species", "toxocara_canis"])
    out = capsys.readouterr().out.splitlines()
    assert out[0] == "EPG 90 (95% CI 33.0 to 195.9)"
    assert out[1].startswith("Corrected EPG 276") and "factor 46 (published factor)" in out[1]
    assert "k = 4.4" in out[2]
    assert out[-1].startswith("LOD50 25 EPG") and out[-1].endswith("published LOD 25 EPG")


def test_cli_epg_replicates(capsys):
    main(["epg", "0", "0", "0", "40", "--variant", "one_grid"])
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("EPG 1000 ") and out[0].endswith("mean of 4 readings")
    assert "interval is too narrow" in out[1]


def test_cli_json(capsys):
    main(["epg", "3", "--variant", "whole_chamber", "--species", "ascaris_suum",
          "--matrix", "pig", "--json"])
    out = json.loads(capsys.readouterr().out)
    assert out["epg_nominal"] == 45 and out["epg_corrected"] == 63


def test_cli_lod_fitted(capsys):
    main(["lod", "--variant", "whole_chamber", "--species", "toxocara_canis"])
    out = capsys.readouterr().out
    assert out.startswith("25.1 EPG detected with probability 0.5 (95% CI 14.2 to 37.2)") and "curve fitted to spiked samples" in out
    assert out.rstrip().endswith("published LOD 25 EPG")
    main(["lod", "--variant", "one_grid", "--species", "toxocara_canis", "--probability", "0.95"])
    assert "(extrapolated)" in capsys.readouterr().out


def test_cli_plan_with_species_needs_more_replicates(capsys):
    main(["plan", "150", "--variant", "whole_chamber", "--cv", "0.2"])
    nominal = int(capsys.readouterr().out.split()[0])
    main(["plan", "150", "--variant", "whole_chamber", "--cv", "0.2",
          "--species", "toxocara_canis"])
    out = capsys.readouterr().out
    assert int(out.split()[0]) > nominal and "recovery 0.40" in out


def test_cli_rejects_bad_species_use():
    with pytest.raises(SystemExit):
        main(["epg", "3", "--multiplier", "15", "--species", "trichuris"])
    with pytest.raises(SystemExit):
        main(["epg", "3", "--variant", "whole_chamber", "--species", "trichuris",
              "--matrix", "pig"])


def test_cli_batch(tmp_path, capsys):
    src = tmp_path / "in.csv"
    src.write_text("sample_id,counts,variant,species,matrix\n"
                   "a,3,whole_chamber,trichuris,dog\n"
                   "b,1;2,two_grids,,\n")
    assert main(["batch", str(src)]) == 0
    rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out)))
    assert [r["sample_id"] for r in rows] == ["a", "b"]
    assert float(rows[0]["epg_corrected"]) == 84 and float(rows[1]["epg_nominal"]) == 75
    assert rows[1]["epg_corrected"] == "" and rows[0]["correction_source"] == "published factor"
    assert (rows[1]["total_count"], float(rows[1]["cf_total"])) == ("3", 25.0)


def test_cli_requires_command():
    with pytest.raises(SystemExit):
        main([])


def test_python_dash_m():
    out = subprocess.run([sys.executable, "-m", "mcmaster_epg", "epg", "7",
                          "--variant", "whole_chamber"], capture_output=True, text=True,
                         check=True, env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
                         ).stdout
    assert out == "EPG 105 (95% CI 42.2 to 216.3)\n"


# ---------------------------------------------------------------- method options
def test_cli_manual_parameters(capsys):
    main(["epg", "3", "--multiplier", "50", "--recovery", "0.5", "--k", "4"])
    out = capsys.readouterr().out.splitlines()
    assert out[0] == "EPG 150 (95% CI 30.9 to 438.4)"
    assert out[1].startswith("Corrected EPG 300 ") and "factor 100 (entered recovery)" in out[1]
    main(["lod", "--multiplier", "50", "--recovery", "0.5", "--recovery-ci", "0.4", "0.6"])
    assert "95% CI" in capsys.readouterr().out
    main(["lod", "--multiplier", "50", "--recovery", "0.5"])
    assert capsys.readouterr().out.startswith("69.3 EPG detected with probability 0.5 (count model")
    main(["plan", "150", "--multiplier", "15", "--cv", "0.2", "--recovery", "0.4", "--k", "4.4"])
    # (1/4 + 1/4.4) / 0.2**2 = 11.9 -> 12
    assert capsys.readouterr().out.startswith("12 replicate")


def test_cli_geometry(capsys):
    # 3 g in 42 ml, 0.5 ml read: (3 + 42) / (3 * 0.5) = 30
    main(["epg", "2", "--counted-ml", "0.5", "--faeces-g", "3", "--flotation-ml", "42"])
    assert capsys.readouterr().out.startswith("EPG 60 ")


def test_cli_profile_export(tmp_path, capsys):
    f = tmp_path / "tc.json"
    main(["profile", "--variant", "whole_chamber", "--species", "toxocara_canis", "--out", str(f)])
    out = capsys.readouterr().out
    assert "recovery 0.396" in out and "LOD50 25.1" in out
    main(["epg", "6", "--profile", str(f)])
    a = capsys.readouterr().out
    main(["epg", "6", "--variant", "whole_chamber", "--species", "toxocara_canis"])
    assert capsys.readouterr().out == a


@pytest.mark.parametrize("argv", [
    ["epg", "3", "--variant", "whole_chamber", "--species", "trichuris", "--recovery", "0.5"],
    ["epg", "3", "--profile", "x.json", "--variant", "whole_chamber"],
    ["epg", "3", "--recovery", "0.5"],
    ["epg", "3", "--multiplier", "15", "--recovery", "0.5", "--recovery-ci", "0.6", "0.7"],
])
def test_cli_method_errors(argv):
    with pytest.raises(SystemExit):
        main(argv)


def test_cli_batch_with_shared_method(tmp_path, capsys):
    src = tmp_path / "in.csv"
    src.write_text("sample_id,counts\na,3\nb,1;2\n")
    main(["batch", str(src), "--multiplier", "50", "--recovery", "0.5"])
    rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out)))
    assert [float(r["epg_corrected"]) for r in rows] == [300.0, 150.0]
    bad = tmp_path / "bad.csv"
    bad.write_text("sample_id,counts,variant\na,3,one_grid\n")
    with pytest.raises(SystemExit):
        main(["batch", str(bad), "--multiplier", "50"])
