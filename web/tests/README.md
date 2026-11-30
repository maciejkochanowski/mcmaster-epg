# Browser tests of the web page

These tests open the built site in Chromium and are not part of the normal test
run (`python -m pytest` collects only `tests/`). Run them from the repository
root:

```bash
python -m pip install pytest playwright build
python -m playwright install chromium      # or set PLAYWRIGHT_CHROMIUM_EXECUTABLE
python -m pytest web/tests
```

The fixtures in `conftest.py`:

- `site_dir`: builds the wheel (`python -m build --wheel`) and the site
  (`web/build_site.py`) in a temporary directory; `--wheel <file or directory>`
  uses an existing wheel and `--site-dir <dir>` an already built site.
- `site_url`: serves the site on `127.0.0.1` with a random port.
- `page`: a fresh Chromium page with `body[data-engine=ready]` (up to 180 s).
- `run_tool(tool, fill={field id: value}, check=[ids])`: opens a tool, fills
  it, presses Run and returns the status line once the run is over.

`test_smoke.py` checks the engine and one command; `test_results.py` the
result card, the detection curve, the printable report and that the page only
contacts its own origin and cdn.jsdelivr.net, with no cookies or storage.

Without Playwright the browser tests are skipped; `test_bridge_runs_the_cli_natively`
still runs. The page loads Pyodide from cdn.jsdelivr.net, so the tests need
internet access, unless a local copy of Pyodide of the pinned version is served
and passed with `--pyodide-base http://127.0.0.1:9000/` (honoured on local hosts
only).
