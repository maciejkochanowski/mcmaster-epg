"""Smoke tests of the harness: the engine starts and one command runs."""

import json
import os
import sys
from pathlib import Path

from conftest import REPO, pyproject_version


def test_bridge_runs_the_cli_natively():
    sys.path.insert(0, str(REPO / "web" / "py"))
    try:
        import webbridge
    finally:
        sys.path.pop(0)
    cwd = os.getcwd()
    try:
        res = json.loads(webbridge.handle(json.dumps(
            {"type": "cli", "argv": ["epg", "7", "--variant", "whole_chamber"]})))
    finally:
        os.chdir(cwd)
    assert res == {"exit": 0, "stdout": "EPG 105 (95% CI 42.2 to 216.3)\n", "stderr": "",
                   "files": {}}


def test_engine_ready_and_version(page):
    footer = page.text_content("#footer-version")
    assert footer.startswith(f"mcmaster-epg {pyproject_version()} (built from the repository)")


def test_epg_form(page, run_tool):
    status = run_tool("epg", fill={"epg-count": "7"})
    assert status.startswith("Done")
    assert page.text_content("#out-epg-text") == "EPG 105 (95% CI 42.2 to 216.3)\n"
    assert page.text_content("#cmd-epg") == "mcmaster-epg epg 7 --variant whole_chamber"
