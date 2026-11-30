"""Run every example of the protocol and store its real output.

Usage, from the repository root:

    python docs/protocol/tools/capture_outputs.py           write docs/protocol/outputs/
    python docs/protocol/tools/capture_outputs.py --check   run again and compare

Every command of the registry below is run with the current interpreter, the
package from src/ (PYTHONPATH) and UTF-8 output, in one temporary directory that
holds copies of the example files at their repository paths, so the commands
shown to readers run unchanged from the repository root. Standard output and
standard error are stored as printed; outputs/MANIFEST.json records each command,
its exit code, the SHA-256 of the stored text and the versions of Python, NumPy,
SciPy and mcmaster-epg. Nothing is typed by hand. Standard library only.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
PROTOCOL = TOOLS.parent
REPO = PROTOCOL.parent.parent
OUTPUTS = PROTOCOL / "outputs"
CLI = "mcmaster-epg"

# Files copied into the working directory, at the same relative path.
INPUT_FILES = ("examples/spiked_example.csv",
               "docs/protocol/data/animals_example.csv",
               "docs/protocol/data/samples_example.csv")

HERD_COUNTS = "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 2 4 5 6 7 8 11 18 22".split()
HERD_METHOD = ["--variant", "whole_chamber", "--species", "ascaris_suum", "--matrix", "pig",
               "--threshold", "50", "150"]
VARIANTS = ("one_grid", "two_grids", "whole_chamber", "flotation_slide")
COMBINATIONS = (("toxocara_canis", "dog"), ("trichuris", "dog"),
                ("ascaris_suum", "dog"), ("ascaris_suum", "pig"))


class CaptureError(Exception):
    pass


def curve_probabilities():
    """The probabilities of the detection curve of the web app (web/assets/app.js)."""
    text = (REPO / "web" / "assets" / "app.js").read_text(encoding="utf-8")
    m = re.search(r"const CURVE_P = \[([^\]]*)\]", text)
    if not m:
        raise CaptureError("CURVE_P not found in web/assets/app.js")
    values = re.findall(r'"([0-9.]+)"', m.group(1))
    if len(values) != 7:
        raise CaptureError(f"expected 7 probabilities in CURVE_P, found {len(values)}")
    return values


def cli(*argv):
    return {"kind": "cli", "argv": [str(a) for a in argv]}


def script(name):
    return {"kind": "script", "path": f"docs/protocol/tools/{name}"}


def registry():
    """Ordered list of examples: id, commands, output suffix, expected exit code."""
    ex = []

    def add(eid, *commands, suffix=".txt", exit_code=0, **extra):
        ex.append({"id": eid, "commands": list(commands), "suffix": suffix,
                   "exit": exit_code, **extra})

    add("E01", cli("epg", 7, "--variant", "whole_chamber"))
    add("E02", cli("epg", 6, "--variant", "whole_chamber", "--species", "toxocara_canis"))
    add("E03", cli("epg", 0, 0, 0, 40, "--variant", "one_grid"))
    add("E04", cli("epg", 6, "--variant", "whole_chamber", "--species", "toxocara_canis",
                   "--json"), suffix=".json")
    add("E05", cli("epg", 7, "--counted-ml", "1.0", "--faeces-g", 2, "--flotation-ml", 28))
    add("E06", cli("lod", "--variant", "one_grid", "--probability", "0.95"))
    add("E07", cli("lod", "--variant", "whole_chamber", "--species", "toxocara_canis"))
    for letter, p in zip("abcdefg", curve_probabilities()):
        add(f"E08{letter}", cli("lod", "--variant", "whole_chamber", "--species", "ascaris_suum",
                                "--matrix", "pig", "--probability", p))
    for letter, variant in zip("hijk", VARIANTS):
        add(f"E08{letter}",
            *[cli("lod", "--variant", variant, "--species", "ascaris_suum", "--matrix", "pig",
                  "--probability", p) for p in ("0.5", "0.95")])
    add("E09", cli("plan", 150, "--variant", "whole_chamber", "--cv", "0.2",
                   "--species", "toxocara_canis"))
    letters = iter("abcdefghijklmnop")
    for species, matrix in COMBINATIONS:
        for variant in VARIANTS:
            add(f"E10{next(letters)}", cli("profile", "--variant", variant, "--species", species,
                                           "--matrix", matrix))
    add("E11", cli("profile", "--multiplier", 50, "--recovery", "0.6", "--recovery-ci", "0.5",
                   "0.7", "--k", 6, "--out", "paper.json"),
        cli("epg", 3, "--multiplier", 50, "--recovery", "0.6", "--recovery-ci", "0.5", "0.7",
            "--k", 6))
    add("E12", cli("calibrate", "examples/spiked_example.csv", "--multiplier", 50,
                   "--name", "example lab, two grids", "--out", "lab.json",
                   "--report", "lab.md"))
    add("E12b", {"kind": "file", "path": "lab.md"}, suffix=".md")
    add("E13", cli("epg", 3, "--profile", "lab.json"))
    add("E14", cli("survey", "--profile", "lab.json", "--prevalence", "0.1",
                   "--threshold", 200))
    add("E15", cli("herd", *HERD_COUNTS, *HERD_METHOD))
    add("E15b", cli("herd", "--file", "docs/protocol/data/animals_example.csv", *HERD_METHOD),
        same_as="E15")
    add("E16", cli("herd", *HERD_COUNTS, *HERD_METHOD, "--json"), suffix=".json")
    add("E17", cli("survey", "--variant", "whole_chamber", "--species", "toxocara_canis",
                   "--prevalence", "0.1", "--threshold", 50))
    add("E18", cli("batch", "docs/protocol/data/samples_example.csv"), suffix=".csv")
    add("E19", script("sequential_example.py"))
    add("E20", script("api_example.py"))
    add("E21", cli("herd", 0, 0, 1, 5, 12, "--variant", "whole_chamber"))
    add("E22", script("figure_data.py"), suffix=".json")
    # illustrative replicate readings of one sample (not data of the laboratory protocol)
    add("E23", cli("epg", 6, 4, 9, "--variant", "whole_chamber", "--species", "toxocara_canis"))
    add("E24", script("profile_p.py"))
    add("T01", cli("epg", 3), exit_code=2)
    add("T02", cli("epg", 3, "--variant", "two_grids", "--species", "toxocara_canis",
                   "--recovery", "0.5"), exit_code=2)
    add("T03", cli("epg", 3, "--variant", "whole_chamber", "--species", "toxocara_canis",
                   "--matrix", "pig"), exit_code=2)
    add("T04", cli("batch", "docs/protocol/data/samples_example.csv", "--species",
                   "ascaris_suum", "--matrix", "pig"), exit_code=2)
    return ex


def quote(arg):
    """Shell quoting for display (POSIX style, double quotes when needed)."""
    if arg and re.fullmatch(r"[A-Za-z0-9_./:=+,-]+", arg):
        return arg
    return '"' + arg.replace("\\", "\\\\").replace('"', '\\"') + '"'


def display(command):
    if command["kind"] == "cli":
        return " ".join([CLI] + [quote(a) for a in command["argv"]])
    if command["kind"] == "script":
        return "python " + command["path"]
    return command["path"]


def lf(text):
    """Line ends as LF: the csv module ends rows with CRLF, which Windows text mode
    turns into CR CR LF; stored outputs are the same on every platform."""
    return text.replace("\r\r\n", "\n").replace("\r\n", "\n")


def environment():
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO / "src")
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    env["COLUMNS"] = "80"
    env.pop("PYTHONSTARTUP", None)
    return env


def run_command(command, work, env):
    if command["kind"] == "file":
        path = work / command["path"]
        if not path.is_file():
            raise CaptureError(f"{command['path']} was not written by the previous example")
        return lf(path.read_bytes().decode("utf-8")), "", 0
    if command["kind"] == "cli":
        argv = [sys.executable, "-m", "mcmaster_epg"] + command["argv"]
    else:
        argv = [sys.executable, str(REPO / command["path"])]
    proc = subprocess.run(argv, cwd=work, env=env, capture_output=True, timeout=1800)
    out = lf(proc.stdout.decode("utf-8"))
    err = lf(proc.stderr.decode("utf-8"))
    return out, err, proc.returncode


def versions(env):
    code = ("import json, platform, numpy, scipy, mcmaster_epg; print(json.dumps({"
            "'python': platform.python_version(), 'numpy': numpy.__version__, "
            "'scipy': scipy.__version__, 'mcmaster_epg': mcmaster_epg.__version__}))")
    proc = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True,
                          check=True)
    return json.loads(proc.stdout.decode("utf-8"))


def run_example(ex, work, env):
    """Run the commands of one example; return (text, command entries)."""
    parts = []
    commands = []
    for command in ex["commands"]:
        out, err, code = run_command(command, work, env)
        if code != ex["exit"]:
            raise CaptureError(f"{ex['id']}: {display(command)} exited with {code}, "
                               f"expected {ex['exit']}\n{out}{err}")
        if ex["suffix"] == ".json" and code == 0:
            json.loads(out)
        text = out + err
        if len(ex["commands"]) > 1:
            text = f"$ {display(command)}\n{text}"
        parts.append(text)
        entry = {"display": display(command), "exit": code}
        if command["kind"] == "cli":
            entry["argv"] = command["argv"]
        if err:
            entry["stderr"] = True
        commands.append(entry)
    return "".join(parts), commands


def jobs(examples):
    """Groups of examples run in order: those that use files written by an earlier one
    (lab.json of E12) form one group; every other example is a group of its own."""
    chain = {"E12", "E12b", "E13", "E14"}
    groups = [[ex for ex in examples if ex["id"] in chain]]
    groups += [[ex] for ex in examples if ex["id"] not in chain]
    return groups


def capture(workers=None):
    """Run the registry; return {file name: text} including MANIFEST.json."""
    env = environment()
    examples = registry()
    manifest = {"tool": "docs/protocol/tools/capture_outputs.py",
                "run_from": "repository root",
                "environment": {"PYTHONPATH": "src", "PYTHONIOENCODING": "utf-8"},
                "shown_as": f"{CLI} = python -m mcmaster_epg",
                "versions": versions(env), "examples": {}}
    results = {}
    with tempfile.TemporaryDirectory(prefix="mcmaster-epg-protocol-") as tmp:
        work = Path(tmp)
        for rel in INPUT_FILES:
            (work / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(REPO / rel, work / rel)

        def run_group(group):
            return [(ex["id"], run_example(ex, work, env)) for ex in group]

        with ThreadPoolExecutor(max_workers=workers or min(8, os.cpu_count() or 2)) as pool:
            for done in pool.map(run_group, jobs(examples)):
                results.update(dict(done))
    files = {}
    for ex in examples:
        text, commands = results[ex["id"]]
        name = ex["id"] + ex["suffix"]
        files[name] = text
        item = {"file": name, "commands": commands,
                "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest()}
        if "same_as" in ex:
            if files[ex["same_as"] + ".txt"] != text:
                raise CaptureError(f"{ex['id']} differs from {ex['same_as']}")
            item["same_as"] = ex["same_as"]
        manifest["examples"][ex["id"]] = item
    files["MANIFEST.json"] = json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
    return files


def read_outputs():
    if not OUTPUTS.is_dir():
        return {}
    return {p.name: lf(p.read_bytes().decode("utf-8"))
            for p in sorted(OUTPUTS.iterdir()) if p.is_file()}


def compare(new, old):
    """Names of files that differ, are missing or are left over."""
    names = sorted(set(new) | set(old))
    return [n for n in names if new.get(n) != old.get(n)]


def main(argv=None):
    parser = argparse.ArgumentParser(description="Run the protocol examples and store "
                                                 "their output in docs/protocol/outputs/.")
    parser.add_argument("--check", action="store_true",
                        help="run again and compare with the stored output; write nothing")
    parser.add_argument("--workers", type=int, default=None,
                        help="examples run at the same time (default: up to 8)")
    args = parser.parse_args(argv)
    try:
        files = capture(args.workers)
    except (CaptureError, subprocess.SubprocessError, OSError, ValueError) as e:
        print(f"capture_outputs: error: {e}", file=sys.stderr)
        return 1
    if args.check:
        diff = compare(files, read_outputs())
        if diff:
            print("capture_outputs: output differs from docs/protocol/outputs/: "
                  + ", ".join(diff), file=sys.stderr)
            return 1
        print(f"capture_outputs: {len(files)} files identical")
        return 0
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    for p in OUTPUTS.iterdir():
        if p.is_file() and p.name not in files:
            p.unlink()
    for name, text in files.items():
        with open(OUTPUTS / name, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    print(f"capture_outputs: wrote {len(files)} files to docs/protocol/outputs/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
