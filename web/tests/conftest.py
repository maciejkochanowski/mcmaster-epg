"""Fixtures for the browser tests of the web page.

Run from the repository root with `python -m pytest web/tests` (the default
`python -m pytest` collects only `tests/`). Needs Playwright with Chromium;
without it the browser tests are skipped.
"""

import functools
import http.server
import os
import re
import shutil
import subprocess
import sys
import threading
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
ENGINE_TIMEOUT_MS = 180_000
RUN_TIMEOUT_MS = 180_000


def pytest_addoption(parser):
    group = parser.getgroup("web", "browser tests of the web page")
    group.addoption("--site-dir", default=None,
                    help="an already built site (output of web/build_site.py)")
    group.addoption("--wheel", default=None,
                    help="wheel file or directory used to build the site")
    group.addoption("--pyodide-base", default=None,
                    help="base URL of a local Pyodide copy, ending with / "
                         "(honoured by the page on local hosts only)")


def pyproject_version():
    text = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    return re.search(r'^version\s*=\s*"([^"]+)"', text, re.M).group(1)


@pytest.fixture(scope="session")
def site_dir(request, tmp_path_factory):
    given = request.config.getoption("--site-dir")
    if given:
        return Path(given).resolve()
    work = tmp_path_factory.mktemp("web")
    wheel = request.config.getoption("--wheel")
    if not wheel:
        dist = work / "dist"
        subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", str(dist)],
                       cwd=REPO, check=True)
        wheel = str(dist)
    out = work / "site"
    subprocess.run([sys.executable, str(REPO / "web" / "build_site.py"), "--wheel", wheel,
                    "--out", str(out)], check=True)
    yield out
    shutil.rmtree(work, ignore_errors=True)


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


@pytest.fixture(scope="session")
def site_url(site_dir):
    handler = functools.partial(_QuietHandler, directory=str(site_dir))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{server.server_address[1]}/"
    server.shutdown()
    server.server_close()


@pytest.fixture(scope="session")
def browser():
    sync_api = pytest.importorskip("playwright.sync_api")
    executable = os.environ.get("PLAYWRIGHT_CHROMIUM_EXECUTABLE") or None
    with sync_api.sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=executable)
        yield browser
        browser.close()


@pytest.fixture(scope="session")
def page_url(request, site_url):
    base = request.config.getoption("--pyodide-base")
    return site_url + (f"?pyodide={base}" if base else "")


@pytest.fixture
def page(browser, page_url):
    """A fresh page whose Python engine is ready."""
    context = browser.new_context(accept_downloads=True)
    pg = context.new_page()
    pg.goto(page_url)
    pg.wait_for_selector("body[data-engine=ready]", state="attached", timeout=ENGINE_TIMEOUT_MS)
    yield pg
    context.close()


def _run_tool(page, tool, fill=None, check=None):
    """Open a tool, fill text fields ({field id: value}), tick or select
    radios and checkboxes (ids in `check`), press Run and wait for the result.
    Returns the result status line."""
    page.goto(page.url.split("#")[0] + "#" + tool)
    for field_id, value in (fill or {}).items():
        page.fill("#" + field_id, value)
    for field_id in check or ():
        page.check("#" + field_id)
    page.click("#run-" + tool)
    page.wait_for_function(
        "t => { const s = document.getElementById('status-' + t).textContent;"
        " return s.startsWith('Done') || s.startsWith('Finished') || s === 'Stopped.'"
        " || document.querySelector('#form-' + t + ' .field-error') !== null; }",
        arg=tool, timeout=RUN_TIMEOUT_MS)
    return page.text_content("#status-" + tool)


@pytest.fixture
def run_tool(page):
    """run_tool(tool, fill=None, check=None) on the ready page; see _run_tool."""
    return functools.partial(_run_tool, page)
