"""Assemble the static web site of mcmaster-epg.

Usage: python web/build_site.py --wheel <wheel file or directory> --out <dir>

The output directory is deleted and recreated. It receives index.html, the
protocol page protocol.html (when web/ has one), the folders assets/ and py/, the
wheel with wheel/manifest.json, the example file of `calibrate` and an empty
.nojekyll. Standard library only.
"""

import argparse
import hashlib
import json
import shutil
import sys
import zipfile
from pathlib import Path

WEB = Path(__file__).resolve().parent
REPO = WEB.parent


class BuildError(Exception):
    pass


def find_wheel(path):
    path = Path(path)
    if path.is_dir():
        wheels = sorted(path.glob("mcmaster_epg-*.whl"))
        if len(wheels) != 1:
            raise BuildError(f"expected exactly one mcmaster_epg-*.whl in {path}, "
                             f"found {len(wheels)}")
        return wheels[0]
    if path.is_file() and path.name.startswith("mcmaster_epg-") and path.suffix == ".whl":
        return path
    raise BuildError(f"not a mcmaster_epg wheel or a directory: {path}")


def wheel_version(wheel):
    with zipfile.ZipFile(wheel) as zf:
        metadata = [n for n in zf.namelist()
                    if n.endswith(".dist-info/METADATA") and n.count("/") == 1]
        if len(metadata) != 1:
            raise BuildError(f"{wheel.name}: expected one *.dist-info/METADATA")
        text = zf.read(metadata[0]).decode("utf-8")
    for line in text.splitlines():
        if line.startswith("Version:"):
            return line.split(":", 1)[1].strip()
        if not line.strip():
            break
    raise BuildError(f"{wheel.name}: no Version in METADATA")


def build(wheel_arg, out):
    out = Path(out).resolve()
    if out in (WEB, REPO) or WEB.is_relative_to(out):
        raise BuildError(f"refusing to delete {out}")
    wheel = find_wheel(wheel_arg)
    version = wheel_version(wheel)
    if f"-{version}-" not in wheel.name:
        raise BuildError(f"{wheel.name} does not carry the version {version} of its METADATA")
    example = REPO / "examples" / "spiked_example.csv"
    if not example.is_file():
        raise BuildError(f"missing {example}")

    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    shutil.copy2(WEB / "index.html", out / "index.html")
    if (WEB / "protocol.html").is_file():
        shutil.copy2(WEB / "protocol.html", out / "protocol.html")
    for folder in ("assets", "py"):
        shutil.copytree(WEB / folder, out / folder,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (out / "wheel").mkdir()
    shutil.copy2(wheel, out / "wheel" / wheel.name)
    manifest = {"name": "mcmaster-epg", "version": version, "wheel": wheel.name,
                "sha256": hashlib.sha256(wheel.read_bytes()).hexdigest()}
    (out / "wheel" / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                                 encoding="utf-8")
    (out / "examples").mkdir()
    shutil.copy2(example, out / "examples" / "spiked_example.csv")
    (out / ".nojekyll").write_text("", encoding="utf-8")
    return out, manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description="Assemble the static web site.")
    parser.add_argument("--wheel", required=True,
                        help="the mcmaster_epg wheel, or a directory holding exactly one")
    parser.add_argument("--out", required=True, help="output directory (deleted and recreated)")
    args = parser.parse_args(argv)
    try:
        out, manifest = build(args.wheel, args.out)
    except (BuildError, OSError, zipfile.BadZipFile) as e:
        print(f"build_site: error: {e}", file=sys.stderr)
        return 1
    for path in sorted(p for p in out.rglob("*") if p.is_file()):
        print(path.relative_to(out).as_posix())
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
