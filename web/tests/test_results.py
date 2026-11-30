"""Result cards, charts, the printable report and the privacy promises of the page."""

from urllib.parse import urlsplit

from conftest import ENGINE_TIMEOUT_MS, pyproject_version


def test_epg_card_shows_the_program_numbers(page, run_tool):
    status = run_tool("epg", fill={"epg-count": "7"})
    assert status.startswith("Done")
    text = page.text_content("#out-epg-text")
    assert text == "EPG 105 (95% CI 42.2 to 216.3)\n"
    assert page.is_visible("#card-epg")
    figures = page.eval_on_selector_all("#card-epg .fig-value", "e => e.map(x => x.textContent)")
    assert figures == ["105EPG"]
    assert "42.2 to 216.3" in page.text_content("#card-epg .fig-ci")
    # The interval plot is labelled with the printed values.
    labels = page.eval_on_selector_all("#card-epg svg text", "e => e.map(x => x.textContent)")
    for value in ("105", "42.2", "216.3"):
        assert value in labels


def test_report_sheet(page, run_tool):
    run_tool("epg", fill={"epg-count": "7"})
    page.click("#report-epg")
    assert page.evaluate("document.getElementById('report-dialog').open")
    sheet = page.text_content("#report-sheet")
    assert "mcmaster-epg epg 7 --variant whole_chamber" in sheet
    assert "EPG 105 (95% CI 42.2 to 216.3)" in sheet
    assert pyproject_version() in sheet
    assert "10.5281/zenodo.24662026" in sheet
    page.click("#report-close")
    assert not page.evaluate("document.getElementById('report-dialog').open")


def test_lod_curve_points_come_from_the_command(page, run_tool):
    status = run_tool("lod", check=["lod-loss-source-species"])
    assert status.startswith("Done")
    main = page.text_content("#out-lod-text").strip()
    rows = page.eval_on_selector_all(
        "#out-lod-curve-table tbody tr",
        "r => r.map(x => [...x.children].map(c => c.textContent))")
    assert len(rows) == 7
    chosen = [r for r in rows if r[0] == "0.5"]
    assert chosen and chosen[0][1] == main
    for probability, line, command in rows:
        assert f"detected with probability {probability} " in line
        if probability != "0.5":     # the default probability is the command itself
            assert command.endswith(f"--probability {probability}")


def test_only_own_origin_and_jsdelivr(browser, page_url):
    context = browser.new_context()
    page = context.new_page()
    hosts = set()
    errors = []
    page.on("request", lambda r: hosts.add(urlsplit(r.url).netloc) if r.url.startswith("http") else None)
    page.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
    page.goto(page_url)
    page.wait_for_selector("body[data-engine=ready]", state="attached", timeout=ENGINE_TIMEOUT_MS)
    own = urlsplit(page_url).netloc
    assert hosts <= {own, "cdn.jsdelivr.net"}, hosts
    assert page.evaluate("[localStorage.length, sessionStorage.length, document.cookie]") == [0, 0, ""]
    assert context.cookies() == []
    assert errors == []
    context.close()
