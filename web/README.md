# Web page (GitHub Pages)

Static site that runs the `mcmaster-epg` package in the browser with
[Pyodide](https://pyodide.org) (WebAssembly). Public address:
https://maciejkochanowski.github.io/mcmaster-epg/

## Layout

| Path | Content |
|---|---|
| `index.html` | the page: hero with engine status and privacy note, task navigation, one section per tool, printable-report dialog, footer |
| `protocol.html` | the protocol page (https://maciejkochanowski.github.io/mcmaster-epg/protocol.html), written from `docs/protocol/protocol.toml` by `docs/protocol/tools/build_protocol.py`; do not edit by hand. Text and figures CC BY 4.0 |
| `assets/protocol.css` | layout of the protocol page, on top of the tokens of `style.css`; the figure classes at its end are written by `build_protocol.py` |
| `assets/protocol.js` | small script of the protocol page (colour theme, table of contents, copy and print buttons); stores nothing |
| `assets/config.js` | constants: the pinned Pyodide version, the PyPI fallback version, links |
| `assets/app.js` | form definitions, the argv builder, the engine client, the output and the printable report |
| `assets/results.js` | reads the program output into the result card (figures, notes, charts) and the report sheet |
| `assets/charts.js` | hand-written SVG charts (interval plot, ranges, detection curve, stacked shares, bars) |
| `assets/worker.js` | module Web Worker that starts Pyodide and runs the requests |
| `assets/style.css` | light and dark colour schemes, print styles; fonts from pinned `@fontsource` packages on cdn.jsdelivr.net |
| `py/webbridge.py` | calls `mcmaster_epg.cli.main(argv)` with stdout and stderr captured; the sequential protocol through its library functions |
| `build_site.py` | assembles the site (standard library only) |
| `tests/` | browser tests, not part of `python -m pytest` |

Each form builds the argument list of the command line, so the page behaves
exactly like `mcmaster-epg`; the equivalent command is shown under each form.

## Results and charts

The result card, its charts and the printable report show only what the
package printed; nothing is recomputed in JavaScript. Text values are copied
as printed, and charts place those values on an axis:

| Tool | Source of the card and chart |
|---|---|
| `epg` | text output (figures); `--json` record of a second run (interval plot, detection limits as markers) |
| `herd` | text output, or the JSON record with `--json` (mean EPG, share of animals: ranges without assumptions and gamma-model intervals) |
| `lod` | text output; with "Draw the detection curve" the same command is run at seven more probabilities and each printed line is one point of the curve (the commands are listed under the card) |
| `plan`, `survey` | text output (one square per replicate count or animal) |
| `profile` | text output (recovery, dispersion, LOD50 and LOD95 intervals) |
| `calibrate` | text output and the written report: Estimates table (detection limits), Levels table (observed and predicted share of positive samples) |
| `batch` | the CSV printed by the command (interval plot per sample) |
| `sequential` | text printed by the bridge from the library functions (interval plot, stage probabilities, candidate weights) |

When a line is not recognised the card is left out and the program output is
still shown. "Printable report" opens a sheet with the inputs, the equivalent
command, the result, the program output, the versions of mcmaster-epg, Pyodide
and Python, the date and time and the citation; it is printed or saved as PDF
with the browser's print dialog. Nothing of it is stored.
Files chosen in the page are written to an in-memory file system under fixed
names (`profile.json`, `counts.txt`, `samples.csv`, `spiked.csv`) and are
deleted before the next run.

## Build and preview

```bash
python -m build --wheel --outdir dist
python web/build_site.py --wheel dist --out _site
python -m http.server -d _site 8000
# open http://localhost:8000/
```

`build_site.py` copies `index.html`, `protocol.html` (when present), `assets/` and `py/`, the wheel with
`wheel/manifest.json` (name, version, file name and SHA-256 of the wheel),
`examples/spiked_example.csv` and an empty `.nojekyll` into the output
directory, which it deletes first. The worker checks the SHA-256 and that the
imported package reports the version of the manifest.

Serving `web/` directly, without the wheel, also works: the worker then
installs the PyPI release named by `FALLBACK_VERSION` in `assets/config.js` and
the page shows a banner saying so. Keep `FALLBACK_VERSION` equal to the version
in `pyproject.toml`.

Pyodide is loaded from `https://cdn.jsdelivr.net/pyodide/v<PYODIDE_VERSION>/full/`.
For offline work on a local host only (`localhost`, `127.0.0.1`, `[::1]`), a
local copy of Pyodide can be used with
`http://localhost:8000/?pyodide=http://localhost:9000/pyodide/` (the value must
end with `/`; for example the `pyodide` npm package of the pinned version
served by a second static server). The parameter is ignored on any other host.

The page uses a module worker: current Pyodide releases refuse classic
workers. The Content-Security-Policy meta tag of `index.html` was checked with
Chrome: the engine starts with it. The policy applies to the page; the worker
script is served without one. `font-src` allows cdn.jsdelivr.net for the web
fonts (Source Serif 4, IBM Plex Sans and IBM Plex Mono, `@fontsource` packages
at pinned versions, declared in `style.css`); no other host is contacted.

## Packaging

`web/` is not part of the wheel (hatch builds it from `src/mcmaster_epg` only)
nor of the sdist (explicit `include` list in `pyproject.toml`), and
`python -m pytest` collects only `tests/`.

## Deployment

`.github/workflows/pages.yml` builds the wheel, assembles the site, runs the
command line once on the wheel and deploys to GitHub Pages. It runs on pushes
to `main` that change `web/**`, `src/**`, `pyproject.toml`,
`examples/spiked_example.csv` or the workflow, and by hand
(`workflow_dispatch`). The site therefore runs the code of `main`; it is not
tied to PyPI releases.

Once per repository: Settings, Pages, Source: GitHub Actions; the
`github-pages` environment must allow deployments from `main`.

## Tests

See `tests/README.md`. They need a browser (Playwright with Chromium) and,
unless a local copy of Pyodide is used, access to cdn.jsdelivr.net.
