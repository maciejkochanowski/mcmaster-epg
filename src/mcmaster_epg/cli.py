"""Command line interface."""

import argparse
import csv
import json
import math
import sys

from . import core
from . import herd as herd_mod
from .calibrate import calibrate, read_spiked, report as calibration_report
from .factors import FAECES_G, FLOTATION_ML, VARIANTS, geometric_factor, raynaud_factor
from .profile import builtin_profile, load_profile, manual_profile, nominal_profile, save_profile
from .report import interpret_profile

SPECIES = ("toxocara_canis", "trichuris", "ascaris_suum")


def _num(x):
    return f"{x:.3g}"


def _fmt_k(k):
    return "none (Poisson)" if math.isinf(k) else f"{k:.3g}"


# ---------------------------------------------------------------- options
def _add_method(p):
    g = p.add_argument_group("factor (one of)")
    fx = g.add_mutually_exclusive_group()
    fx.add_argument("--variant", choices=VARIANTS,
                    help="counting variant of Raynaud's modification (factors 100, 50, 15, 7)")
    fx.add_argument("--multiplier", type=float, help="multiplication factor of one reading")
    fx.add_argument("--counted-ml", type=float,
                    help="volume read (ml); factor = (faeces + flotation volume) / "
                         "(faeces x volume read)")
    g.add_argument("--faeces-g", type=float, default=FAECES_G,
                   help=f"with --counted-ml (default {FAECES_G:g})")
    g.add_argument("--flotation-ml", type=float, default=FLOTATION_ML,
                   help=f"with --counted-ml (default {FLOTATION_ML:g})")
    q = p.add_argument_group("egg loss and dispersion (one source; none = nominal method)")
    q.add_argument("--profile", help="method profile (JSON) written by `calibrate` or `profile`; "
                                     "contains its own factor")
    q.add_argument("--species", choices=SPECIES,
                   help="built-in combination of Kochanowski et al. (2013); needs --variant")
    q.add_argument("--matrix", choices=("dog", "pig"), default="dog",
                   help="faeces of the built-in combination (default dog)")
    q.add_argument("--recovery", type=float,
                   help="fraction of eggs reaching the counted volume (1 = no loss)")
    q.add_argument("--recovery-ci", type=float, nargs=2, metavar=("LOW", "HIGH"),
                   help="95%% interval of the recovery")
    q.add_argument("--k", type=float,
                   help="dispersion between samples (negative binomial; inf = Poisson)")
    q.add_argument("--k-ci", type=float, nargs=2, metavar=("LOW", "HIGH"),
                   help="95%% interval of k (HIGH may be inf)")


def _manual_given(args):
    return any(v is not None for v in (args.recovery, args.recovery_ci, args.k, args.k_ci))


def _factor(parser, args):
    if args.variant is not None:
        return raynaud_factor(args.variant)
    if args.multiplier is not None:
        return args.multiplier
    if args.counted_ml is not None:
        try:
            return geometric_factor(args.counted_ml, args.faeces_g, args.flotation_ml)
        except ValueError as e:
            parser.error(str(e))
    return None


def _profile(parser, args):
    """Method profile from the command-line options."""
    sources = sum((args.profile is not None, args.species is not None, _manual_given(args)))
    if sources > 1:
        parser.error("give only one of --profile, --species or --recovery/--k")
    factor = _factor(parser, args)
    if args.profile is not None:
        if factor is not None:
            parser.error("--profile contains its own factor; leave out "
                         "--variant, --multiplier and --counted-ml")
        try:
            return load_profile(args.profile)
        except (OSError, ValueError, TypeError, KeyError) as e:
            parser.error(f"cannot read the profile: {e}")
    if factor is None:
        parser.error("give --variant, --multiplier, --counted-ml or --profile")
    if args.species is not None:
        if args.variant is None:
            parser.error("--species needs --variant")
        try:
            return builtin_profile(args.variant, args.species, args.matrix, strict=True)
        except ValueError as e:
            parser.error(str(e))
    if _manual_given(args):
        try:
            return manual_profile(factor,
                                  args.recovery if args.recovery is not None else 1.0,
                                  args.k if args.k is not None else math.inf,
                                  tuple(args.recovery_ci) if args.recovery_ci else None,
                                  tuple(args.k_ci) if args.k_ci else None)
        except ValueError as e:
            parser.error(str(e))
    return nominal_profile(factor, variant=args.variant)


def _flat(record):
    out = {}
    for k, v in record.items():
        if isinstance(v, tuple):
            out[k + "_low"], out[k + "_high"] = v
        else:
            out[k] = v
    return out


# ---------------------------------------------------------------- commands
def _cmd_epg(args, prof):
    conf = args.confidence
    rec = interpret_profile(args.count, prof, conf)
    if args.json:
        json.dump(rec, sys.stdout, indent=2)
        print()
        return
    low, high = rec["epg_nominal_ci"]
    line = f"EPG {rec['epg_nominal']:g} ({conf:.0%} CI {low:.1f} to {high:.1f})"
    if rec["readings"] > 1:
        line += f", mean of {rec['readings']} readings"
    print(line)
    if "dispersion_index" in rec:
        verdict = ("readings vary more than counting error; the interval is too narrow"
                   if rec["dispersion_p"] < 0.05 else "compatible with counting error")
        print(f"Index of dispersion {rec['dispersion_index']:.2f} "
              f"(p = {rec['dispersion_p']:.3g}): {verdict}")
    if "epg_corrected" not in rec:
        return
    low, high = rec["epg_corrected_ci"]
    print(f"Corrected EPG {rec['epg_corrected']:.0f} ({conf:.0%} CI {low:.0f} to {high:.0f}), "
          f"factor {_num(rec['factor_corrected'])} ({rec['correction_source']})")
    if rec.get("dispersion_k"):
        print(f"  interval includes between-sample dispersion k = {rec['dispersion_k']:.1f}")
    if rec.get("within_quantitative_range") is False:
        lo, hi = rec["quantitative_range"]
        print(f"  outside {lo}-{hi} EPG, the range on which the factor was fitted")
    if "lod50" in rec:
        extra = " (extrapolated)" if rec["lod95_extrapolated"] else ""
        tail = f"; published LOD {rec['published_lod']} EPG" if "published_lod" in rec else ""
        print(f"LOD50 {rec['lod50']:.0f} EPG ({rec['lod50_ci'][0]:.0f} to "
              f"{rec['lod50_ci'][1]:.0f}), LOD95 {rec['lod95']:.0f} EPG "
              f"({rec['lod95_ci'][0]:.0f} to {rec['lod95_ci'][1]:.0f}){extra}{tail}")
    if "note" in rec:
        print(f"  {rec['note']}")


def _cmd_lod(args, prof):
    p = args.probability
    if not prof.gives_limits:
        limit = core.detection_limit(prof.factor, p)
        print(f"{limit:.1f} EPG detected with probability {p:g}")
        return
    est, low, high = prof.lod(p, args.confidence)
    if prof.lod_source == "count model" and not prof.has_ranges:
        print(f"{est:.1f} EPG detected with probability {p:g} "
              f"(count model, recovery {_num(prof.recovery)}, k {_fmt_k(prof.k)})")
        return
    src = prof.lod_source
    extra = " (extrapolated)" if prof.extrapolated(est) else ""
    tail = f"; published LOD {prof.published_lod:g} EPG" if prof.published_lod is not None else ""
    print(f"{est:.1f} EPG detected with probability {p:g} "
          f"({args.confidence:.0%} CI {low:.1f} to {high:.1f}){extra}, {src}{tail}")


def _cmd_plan(args, prof):
    n = core.replicates_for_cv(args.true_epg, prof.factor, args.cv, prof.recovery, prof.k)
    line = f"{n} replicate count(s) for CV {args.cv:g} at {args.true_epg:g} EPG"
    if prof.has_correction:
        line += (f" (recovery {prof.recovery:.2f}, dispersion k "
                 f"{'none detected' if math.isinf(prof.k) else f'{prof.k:.1f}'}, {prof.source})")
    print(line)


def _read_counts(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        text = fh.read()
    first = text.splitlines()[0] if text.strip() else ""
    delim = max((";", "\t", ","), key=first.count)
    if "counts" in [c.strip().lower() for c in first.split(delim)]:
        return [int(r["counts"]) for r in csv.DictReader(text.splitlines(), delimiter=delim)]
    return [int(v) for v in text.replace(",", " ").replace(";", " ").split()]


def _uncertainty_note(prof):
    if not prof.has_correction:
        print("Nominal method (no egg loss, Poisson): give --species, --profile or "
              "--recovery; otherwise the limits for thresholds are too narrow and the "
              "mean EPG too low")
    elif not prof.has_ranges:
        print("Recovery and k are treated as known; give --recovery-ci and --k-ci to "
              "include their uncertainty")


def _cmd_herd(parser, args, prof):
    counts = list(args.count) + (_read_counts(args.file) if args.file else [])
    if not counts:
        parser.error("give the counts or --file")
    rec = herd_mod.summarise_herd(counts, thresholds=args.threshold, conf=args.confidence,
                                  aggregation=not args.no_aggregation, profile=prof,
                                  calibrate=args.calibrate_intervals, n_boot=args.n_boot,
                                  seed=args.seed)
    if args.json:
        json.dump(rec, sys.stdout, indent=2, default=str)
        print()
        return
    c = args.confidence
    lo, hi = rec["apparent_prevalence_ci"]
    print(f"{rec['animals']} animals, {rec['positive']} positive "
          f"({rec['apparent_prevalence']:.1%}, {c:.0%} CI {lo:.1%} to {hi:.1%})")
    m = rec["mean"]
    agg_k = "none detected" if math.isinf(m["aggregation_k"]) else f"{m['aggregation_k']:.2f}"
    hi_txt = "no upper limit" if math.isinf(m["ci"][1]) else f"{m['ci'][1]:.0f}"
    print(f"Mean EPG {m['mean_epg']:.0f} ({c:.0%} CI {m['ci'][0]:.0f} to {hi_txt}), "
          f"factor {m['factor']:.1f}; aggregation between animals k {agg_k}")
    print("Without assumptions about the distribution of EPG among animals:")
    print(f"  infected (any eggs): at least {lo:.1%}; McMaster counts give no upper limit")
    for a in rec["above"]:
        extra = " (threshold above the tested range)" if a["extrapolated"] else ""
        print(f"  true EPG >= {a['threshold']:g}: {a['lower']:.1%} to {a['upper']:.1%} "
              f"of animals ({c:.0%} CI; detection at {a['threshold']:g} EPG "
              f"{a['detection_at_threshold']:.2f}){extra}")
        if not a["consistent"]:
            print("    the counts do not fit the count model of this method")
    agg = rec["aggregation"]
    if agg is not None:
        cal = agg["calibration"]
        how = (f"; intervals calibrated by a parametric bootstrap, {cal['n_boot']} herds"
               if cal["calibrated"] else "")
        print(f"Gamma aggregation model (negative binomial between animals{how}):")
        chk = agg["model_check"]
        if chk is not None and not chk["ok"]:
            if chk["gof_p"] < chk["alpha"]:
                print(f"  WARNING: the model does not fit the counts (goodness of fit "
                      f"p = {chk['gof_p']:.3f}); rely on the limits without assumptions")
            if not all(chk["inside_free_limits"]):
                print("  WARNING: an estimate lies outside the limits without assumptions; "
                      "the model does not describe this herd")
        plo, phi = agg["prevalence_ci"]
        print(f"  infected {agg['prevalence']:.1%} ({plo:.1%} to {phi:.1%}); "
              f"mean EPG of infected {agg['mean_infected_epg']:.0f}, shape {agg['shape']:.2f}")
        for a in agg["above"]:
            alo, ahi = a["ci"]
            print(f"  true EPG >= {a['threshold']:g}: {a['estimate']:.1%} "
                  f"({alo:.1%} to {ahi:.1%})")
    _uncertainty_note(prof)


def _cmd_survey(args, prof):
    n, s = herd_mod.animals_needed(args.prevalence, args.threshold, prof, args.confidence)
    print(f"{n} animals: a positive is found with probability {args.confidence:g} if at "
          f"least {args.prevalence:.0%} of the herd has {args.threshold:g} EPG or more "
          f"(detection at {args.threshold:g} EPG at least {s:.2f})")
    if not prof.has_correction:
        print("  nominal method (no egg loss): detection is overestimated")


def _cmd_batch(parser, args):
    shared = any(v is not None for v in (args.profile, args.multiplier, args.counted_ml)) \
        or _manual_given(args) or args.variant is not None or args.species is not None
    prof = _profile(parser, args) if shared else None
    with open(args.csv, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    records = []
    for i, row in enumerate(rows, start=2):
        counts = [int(c) for c in row["counts"].split(";")]
        if prof is not None:
            if row.get("variant") or row.get("species"):
                parser.error(f"line {i}: the file names a variant or species, but the method "
                             "is also given on the command line; use one of them")
            p = prof
        else:
            if not row.get("variant"):
                parser.error(f"line {i}: no variant (or give the method on the command line)")
            try:
                p = builtin_profile(row["variant"], row.get("species") or None,
                                    row.get("matrix") or "dog", strict=False)
            except (KeyError, ValueError) as e:
                parser.error(f"line {i}: {e}")
        rec = interpret_profile(counts, p, args.confidence)
        records.append({"sample_id": row.get("sample_id", ""), **_flat(rec)})
    fields = []
    for r in records:
        fields += [k for k in r if k not in fields]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields)
    writer.writeheader()
    writer.writerows(records)


def _cmd_calibrate(parser, args):
    factor = _factor(parser, args)
    if factor is None:
        parser.error("give the factor of the reading: --variant, --multiplier or --counted-ml")
    try:
        levels, counts = read_spiked(args.csv)
        cal = calibrate(levels, counts, factor, name=args.name or args.csv,
                        n_gof=args.gof_replicates, seed=args.seed)
    except (OSError, ValueError) as e:
        parser.error(str(e))
    save_profile(cal.profile, args.out)
    text = calibration_report(cal)
    if args.report:
        with open(args.report, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"profile written to {args.out}, report to {args.report}")
        print(cal.profile.describe())
    else:
        print(text, end="")
        print(f"profile written to {args.out}")


def _cmd_profile(parser, args, prof):
    print(prof.describe())
    limits = prof.limits()
    if limits is not None:
        (l50, a, b), (l95, c, d) = limits["lod50"], limits["lod95"]
        print(f"LOD50 {l50:.1f} EPG ({a:.1f} to {b:.1f}), LOD95 {l95:.1f} EPG ({c:.1f} to {d:.1f})")
    if args.out:
        save_profile(prof, args.out)
        print(f"written to {args.out}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="mcmaster-epg",
        description="EPG for the McMaster method, for samples and herds, with method "
                    "profiles that are built in, entered by hand or calibrated from "
                    "spiked samples.")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("epg", help="eggs per gram with exact confidence limits")
    p.add_argument("count", type=int, nargs="+",
                   help="number of eggs counted; several values are replicate readings")
    _add_method(p)
    p.add_argument("--confidence", type=float, default=0.95)
    p.add_argument("--json", action="store_true", help="print the full result as JSON")

    p = sub.add_parser("lod", help="eggs per gram detected with a given probability")
    _add_method(p)
    p.add_argument("--probability", type=float, default=0.5)
    p.add_argument("--confidence", type=float, default=0.95)

    p = sub.add_parser("plan", help="replicate counts needed for a target CV")
    p.add_argument("true_epg", type=float, help="expected eggs per gram")
    _add_method(p)
    p.add_argument("--cv", type=float, required=True, help="target CV, e.g. 0.25")

    p = sub.add_parser("herd", help="herd results from one count per animal")
    p.add_argument("count", type=int, nargs="*", help="eggs counted, one value per animal")
    p.add_argument("--file", help="text or CSV file with one count per animal "
                                  "(column 'counts' in a CSV with a header)")
    _add_method(p)
    p.add_argument("--threshold", type=float, nargs="*", default=[],
                   help="EPG thresholds for the fraction of animals at or above them")
    p.add_argument("--confidence", type=float, default=0.95, choices=(0.90, 0.95))
    p.add_argument("--no-aggregation", action="store_true",
                   help="skip the gamma aggregation model")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--calibrate-intervals", dest="calibrate_intervals", action="store_const",
                   const=True, default=None,
                   help="calibrate the aggregation-model intervals by a parametric bootstrap "
                        f"(default: only below {herd_mod.CALIBRATE_BELOW} animals)")
    g.add_argument("--no-calibrate-intervals", dest="calibrate_intervals", action="store_const",
                   const=False, help="chi-square cutoffs for the aggregation-model intervals")
    p.add_argument("--n-boot", type=int, default=200,
                   help="bootstrap herds for the calibration and the model check (default 200)")
    p.add_argument("--seed", type=int, default=0, help="seed of the bootstrap (default 0)")
    p.add_argument("--json", action="store_true", help="print the full result as JSON")

    p = sub.add_parser("survey", help="animals to examine to find a positive")
    _add_method(p)
    p.add_argument("--prevalence", type=float, required=True,
                   help="smallest fraction of animals with EPG >= threshold to detect")
    p.add_argument("--threshold", type=float, required=True, help="EPG")
    p.add_argument("--confidence", type=float, default=0.95)

    p = sub.add_parser("batch", help="results for many samples from a CSV file")
    p.add_argument("csv", help="columns sample_id,counts[,variant,species,matrix]; replicate "
                               "readings separated by ';'. Without method options on the "
                               "command line each row needs a variant")
    _add_method(p)
    p.add_argument("--confidence", type=float, default=0.95)

    p = sub.add_parser("calibrate", help="method profile from one's own spiked samples")
    p.add_argument("csv", help="CSV with the columns level (eggs/g) and count (eggs counted "
                               "in one reading), one row per spiked sample")
    g = p.add_argument_group("factor of the reading (one of)")
    fx = g.add_mutually_exclusive_group()
    fx.add_argument("--variant", choices=VARIANTS)
    fx.add_argument("--multiplier", type=float)
    fx.add_argument("--counted-ml", type=float)
    g.add_argument("--faeces-g", type=float, default=FAECES_G)
    g.add_argument("--flotation-ml", type=float, default=FLOTATION_ML)
    p.add_argument("--out", required=True, help="profile file to write (JSON)")
    p.add_argument("--report", help="write the calibration report (Markdown) here")
    p.add_argument("--name", help="name of the method, e.g. 'McMaster, sheep, strongyles'")
    p.add_argument("--gof-replicates", type=int, default=1000,
                   help="bootstrap replicates of the goodness-of-fit test of the detection curve")
    p.add_argument("--seed", type=int, default=2013)

    p = sub.add_parser("profile", help="show a method profile or write it to a file")
    _add_method(p)
    p.add_argument("--out", help="write the profile here (JSON)")

    args = parser.parse_args(argv)

    if args.command == "calibrate":
        _cmd_calibrate(parser, args)
        return 0
    if args.command == "batch":
        _cmd_batch(parser, args)
        return 0
    prof = _profile(parser, args)
    if args.command == "epg":
        _cmd_epg(args, prof)
    elif args.command == "lod":
        _cmd_lod(args, prof)
    elif args.command == "plan":
        _cmd_plan(args, prof)
    elif args.command == "herd":
        _cmd_herd(parser, args, prof)
    elif args.command == "survey":
        _cmd_survey(args, prof)
    else:
        _cmd_profile(parser, args, prof)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
