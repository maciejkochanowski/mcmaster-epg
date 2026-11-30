"""Render the standalone SVG figures to PNG for protocols.io (local use only).

Usage, from the repository root:

    python docs/protocol/tools/render_png.py OUT_DIR [SVG ...]

Without SVG arguments every docs/protocol/figures/fig*.svg is rendered. Each PNG is
the light colour scheme on an opaque white background at device scale factor 2
(a 1200 px wide figure gives 2400 px). A headless Chromium does the rendering:
Playwright when it can be imported (its own browser, else the installed Chrome or
Edge), otherwise chrome.exe or msedge.exe with --headless=new --screenshot. Nothing
is downloaded or installed; without a browser the script stops with a message.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
FIGDIR = TOOLS.parent / "figures"
SCALE = 2


class RenderError(Exception):
    pass


def svg_size(text):
    m = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', text)
    if not m:
        raise RenderError("SVG without a viewBox")
    return int(round(float(m.group(1)))), int(round(float(m.group(2))))


def page_html(svg_text, width, height):
    """A page that shows the SVG at its own size on white, light scheme."""
    return ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<meta name='color-scheme' content='light'>"
            "<style>html,body{margin:0;padding:0;background:#ffffff}"
            f"svg{{display:block;width:{width}px;height:{height}px}}</style></head><body>"
            + svg_text + "</body></html>")


def with_playwright(jobs):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as pw:
        browser = None
        errors = []
        for kwargs in ({}, {"channel": "chrome"}, {"channel": "msedge"}):
            try:
                browser = pw.chromium.launch(**kwargs)
                break
            except Exception as e:  # browser not present: try the next one
                errors.append(str(e).splitlines()[0])
        if browser is None:
            raise RenderError("Playwright found no browser: " + "; ".join(errors))
        try:
            for svg_path, png_path in jobs:
                text = svg_path.read_text(encoding="utf-8")
                w, h = svg_size(text)
                page = browser.new_page(viewport={"width": w, "height": h},
                                        device_scale_factor=SCALE, color_scheme="light")
                page.set_content(page_html(text, w, h))
                page.screenshot(path=str(png_path), clip={"x": 0, "y": 0, "width": w, "height": h},
                                omit_background=False)
                page.close()
        finally:
            browser.close()


def find_browser():
    candidates = [shutil.which("chrome"), shutil.which("msedge"), shutil.which("chromium"),
                  shutil.which("google-chrome")]
    for base in (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)"),
                 os.environ.get("LOCALAPPDATA")):
        if base:
            candidates += [os.path.join(base, "Google", "Chrome", "Application", "chrome.exe"),
                           os.path.join(base, "Microsoft", "Edge", "Application", "msedge.exe")]
    for c in candidates:
        if c and os.path.isfile(c):
            return c
    return None


def with_cli(jobs):
    exe = find_browser()
    if not exe:
        raise RenderError("no headless browser found: install Playwright with a browser, or "
                          "Chrome or Edge, and run again")
    with tempfile.TemporaryDirectory() as tmp:
        for svg_path, png_path in jobs:
            text = svg_path.read_text(encoding="utf-8")
            w, h = svg_size(text)
            page = Path(tmp) / "page.html"
            page.write_text(page_html(text, w, h), encoding="utf-8")
            subprocess.run([exe, "--headless=new", "--disable-gpu", "--hide-scrollbars",
                            f"--force-device-scale-factor={SCALE}", f"--window-size={w},{h}",
                            f"--screenshot={png_path}", page.as_uri()],
                           check=True, capture_output=True, timeout=120)


def render(svg_paths, out_dir):
    """Render each SVG to OUT_DIR/<name>.png; returns the PNG paths."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(Path(p), out_dir / (Path(p).stem + ".png")) for p in svg_paths]
    try:
        import playwright.sync_api  # noqa: F401
        have_pw = True
    except ImportError:
        have_pw = False
    if have_pw:
        try:
            with_playwright(jobs)
        except RenderError:
            with_cli(jobs)
    else:
        with_cli(jobs)
    for _, png in jobs:
        if not png.is_file():
            raise RenderError(f"{png} was not written")
    return [png for _, png in jobs]


def main(argv=None):
    parser = argparse.ArgumentParser(description="Render the figures of the protocol to PNG.")
    parser.add_argument("out", help="output folder")
    parser.add_argument("svg", nargs="*", help="SVG files (default: docs/protocol/figures/fig*.svg)")
    args = parser.parse_args(argv)
    svgs = args.svg or sorted(str(p) for p in FIGDIR.glob("fig*.svg"))
    if not svgs:
        print("render_png: no SVG files", file=sys.stderr)
        return 1
    try:
        for png in render(svgs, args.out):
            print(png)
    except (RenderError, subprocess.SubprocessError, OSError) as e:
        print(f"render_png: error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
