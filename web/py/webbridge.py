"""Bridge between the web page and the mcmaster_epg package (runs inside Pyodide).

run_cli calls mcmaster_epg.cli.main(argv), so the page behaves exactly like the
command line. The package has no command-line subcommand for the sequential
protocol; run_sequential calls its library functions and prints in the style of
the CLI.
"""
import contextlib
import io
import json
import os
import shutil
import tempfile
import traceback

WORK = os.environ.get("MCMASTER_WEB_WORK", os.path.join(tempfile.gettempdir(), "mcmaster_web"))


def _fresh_workdir(files):
    os.chdir(os.path.dirname(WORK))          # never delete the current directory
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    os.chdir(WORK)
    for name, text in (files or {}).items():
        if os.path.basename(name) != name:
            raise ValueError("bad file name")
        with open(os.path.join(WORK, name), "w", encoding="utf-8", newline="") as fh:
            fh.write(text)


def _collect(names):
    out = {}
    for name in names or ():
        path = os.path.join(WORK, name)
        if os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                out[name] = fh.read()
    return out


def _run(func, files, outputs):
    out, err = io.StringIO(), io.StringIO()
    code = 0
    try:
        _fresh_workdir(files)
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                rc = func()
                code = 0 if rc is None else rc
            except SystemExit as e:            # argparse errors and parser.error()
                code = e.code if isinstance(e.code, int) else (0 if e.code is None else 2)
                if isinstance(e.code, str):
                    err.write(e.code + "\n")
    except Exception as e:                     # a failure inside the package
        code = 1
        err.write(f"error: {type(e).__name__}: {e}\n")
        err.write("".join(traceback.format_exception(e)))
    return {"exit": code, "stdout": out.getvalue(), "stderr": err.getvalue(),
            "files": _collect(outputs) if code == 0 else {}}


def run_cli(argv, files=None, outputs=None):
    from mcmaster_epg.cli import main
    return _run(lambda: main(list(argv)), files, outputs)


# ------------------------------------------------------------------ sequential protocol
def _protocol(q):
    from mcmaster_epg import SequentialProtocol
    stages = (q.get("stage1") or "two_grids", q.get("stage2") or "whole_chamber",
              q.get("stage3") or "flotation_slide")
    p = q.get("p")
    return SequentialProtocol(stages, p=None if p in (None, "") else float(p),
                              species=q.get("species") or None, matrix=q.get("matrix") or "dog")


def _stage_arg(value, allow_unknown):
    if value in (None, "", "unknown"):
        if allow_unknown:
            return None
        raise ValueError("stage is required")
    return int(value) if str(value).lstrip("-").isdigit() else value


def _fmt_stage(res):
    return "negative at all three stages" if res.stage == 0 else \
        f"stage {res.stage} ({res.label}), {res.count} egg(s)"


def _sequential(q):
    from mcmaster_epg import (check_record, protocol_detection, protocol_lod,
                              sequential_epg, stage_probabilities)
    mode = q["mode"]
    prot = _protocol(q)
    conf = float(q.get("confidence") or 0.95)
    print(prot.describe())
    if mode == "record":
        r = sequential_epg(_stage_arg(q.get("record_stage"), False), int(q["count"]), prot, conf)
        print(f"Record: {_fmt_stage(r)}; stored count x factor {r.recorded_epg:g} EPG")
        print(f"EPG {r.epg:.1f} ({conf:.0%} CI {r.ci_low:.1f} to {r.ci_high:.1f})")
        if r.parameter_uncertainty:
            print("  interval includes the uncertainty of recovery and k of the profiles")
    elif mode == "lod":
        lod = protocol_lod(prot, conf)
        for key in ("lod50", "lod95"):
            est, lo, hi = lod[key]
            print(f"{key.upper()} {est:.1f} EPG ({lo:.1f} to {hi:.1f})")
    elif mode == "detection":
        for e in [float(x) for x in str(q["epg"]).replace(",", " ").split()]:
            sp = stage_probabilities(e, prot)
            print(f"{e:g} EPG: detected {protocol_detection(e, prot):.3f}; "
                  f"stops at stage 1 {sp['stage_1']:.3f}, stage 2 {sp['stage_2']:.3f}, "
                  f"stage 3 {sp['stage_3']:.3f}, negative {sp['negative']:.3f}")
    elif mode == "check":
        c = check_record(float(q["value"]), prot, _stage_arg(q.get("record_stage"), True))
        flags = ", ".join(c.flags) if c.flags else "none"
        print(f"Stored value {c.value:g}: flags {flags}")
        for cand in c.candidates:
            print(f"  stage {cand.stage} ({cand.label}), {cand.count} egg(s): "
                  f"weight {cand.weight:.3f}, EPG {cand.epg_hat:.1f}")
        if c.best is not None and c.best.p_grids_zero is not None:
            print(f"  probability that the grids are empty with these eggs in the chamber: "
                  f"{c.best.p_grids_zero:.4f}")
    else:
        raise ValueError(f"unknown mode {mode!r}")
    return 0


def run_sequential(params):
    return _run(lambda: _sequential(params), None, None)


# ------------------------------------------------------------------ entry point
def handle(request_json):
    """JSON string in, JSON string out (no Pyodide proxies cross the boundary)."""
    req = json.loads(request_json)
    kind = req["type"]
    if kind == "cli":
        res = run_cli(req["argv"], req.get("files"), req.get("outputs"))
    elif kind == "sequential":
        res = run_sequential(req["params"])
    else:
        res = {"exit": 2, "stdout": "", "stderr": f"error: unknown request type {kind!r}\n",
               "files": {}}
    return json.dumps(res)
