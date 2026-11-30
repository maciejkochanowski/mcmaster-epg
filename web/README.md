# Web page (GitHub Pages)

Static site that runs the `mcmaster-epg` package in the browser with
[Pyodide](https://pyodide.org) (WebAssembly). Public address:
https://maciejkochanowski.github.io/mcmaster-epg/

## Layout

| Path | Content |
|---|---|
| `index.html` | the page: header, privacy note, engine status, navigation, one section per tool, footer |
| `assets/config.js` | constants: the pinned Pyodide version, the PyPI fallback version, links |
| `assets/app.js` | form definitions, the argv builder, the engine client and the output |
| `assets/worker.js` | module Web Worker that starts Pyodide and runs the requests |
| `assets/style.css` | light and dark colour schemes, system fonts |
| `py/webbridge.py` | calls `mcmaster_epg.cli.main(argv)` with stdout and stderr captured; the sequential protocol through its library functions |
| `build_site.py` | assembles the site (standard library only) |
| `tests/` | browser tests, not part of `python -m pytest` |

Each form builds the argument list of the command line, so the page behaves
exactly like `mcmaster-epg`; the equivalent command is shown under each form.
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

`build_site.py` copies `index.html`, `assets/` and `py/`, the wheel with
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
script is served without one.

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
