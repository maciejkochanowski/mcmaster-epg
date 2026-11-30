"""The protocol (docs/protocol): built files are current and the examples reproduce.

build_protocol.py --check rebuilds PROTOCOL.md, web/protocol.html, the figures and the
figure classes of web/assets/protocol.css in memory and compares them with the
committed files; capture_outputs.py --check runs every example again and compares
its output with docs/protocol/outputs/. The build tool needs tomllib (Python 3.11).
"""

import json
import re
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
PROTOCOL = REPO / "docs" / "protocol"
TOOLS = PROTOCOL / "tools"

pytestmark = [
    pytest.mark.skipif(sys.version_info < (3, 11), reason="the build tool needs tomllib"),
    pytest.mark.skipif(not (PROTOCOL / "protocol.toml").is_file(), reason="no docs/protocol"),
]


def run_tool(name, *args, timeout=900):
    return subprocess.run([sys.executable, str(TOOLS / name), *args], cwd=REPO,
                          capture_output=True, text=True, encoding="utf-8", timeout=timeout)


def test_built_files_are_current():
    proc = run_tool("build_protocol.py", "--check")
    assert proc.returncode == 0, proc.stderr


def test_figures_are_current():
    proc = run_tool("figures.py", "--check")
    assert proc.returncode == 0, proc.stderr


def manifest():
    return json.loads((PROTOCOL / "outputs" / "MANIFEST.json").read_text(encoding="utf-8"))


def test_examples_reproduce():
    import numpy
    import scipy

    recorded = manifest()["versions"]
    here = {"numpy": numpy.__version__, "scipy": scipy.__version__,
            "python": ".".join(map(str, sys.version_info[:2]))}
    if (here["numpy"] != recorded["numpy"] or here["scipy"] != recorded["scipy"]
            or not recorded["python"].startswith(here["python"] + ".")):
        pytest.skip(f"outputs were captured with {recorded}; this is {here}")
    proc = run_tool("capture_outputs.py", "--check")
    assert proc.returncode == 0, proc.stderr


def test_every_output_file_is_in_the_manifest():
    m = manifest()
    files = {e["file"] for e in m["examples"].values()}
    on_disk = {p.name for p in (PROTOCOL / "outputs").iterdir() if p.name != "MANIFEST.json"}
    assert files == on_disk


def test_page_follows_the_site_policy():
    page = (REPO / "web" / "protocol.html").read_text(encoding="utf-8")
    csp = re.search(r'http-equiv="Content-Security-Policy" content="([^"]+)"', page).group(1)
    assert "unsafe-inline" not in csp and "unsafe-eval" not in csp
    assert "style-src 'self'" in csp and "script-src 'self'" in csp
    hosts = set(re.findall(r"https://([^/'\s;]+)", csp))
    assert hosts <= {"cdn.jsdelivr.net"}
    assert "<style" not in page and " style=" not in page
    assert re.search(r"<script(?![^>]*\bsrc=)", page) is None
    assert re.search(r"\son[a-z]+=", page) is None
    js = (REPO / "web" / "assets" / "protocol.js").read_text(encoding="utf-8")
    assert "localStorage" not in js and "sessionStorage" not in js and "document.cookie" not in js


def test_no_email_in_public_files():
    for path in (PROTOCOL / "PROTOCOL.md", REPO / "web" / "protocol.html"):
        assert not re.search(r"[\w.+-]+@[\w-]+\.[\w.]+", path.read_text(encoding="utf-8")), path


def test_standalone_figures_have_both_themes():
    figs = sorted((PROTOCOL / "figures").glob("fig*.svg"))
    assert len(figs) == 8
    for path in figs:
        text = path.read_text(encoding="utf-8")
        assert 'role="img"' in text and "<title" in text and "<desc" in text, path.name
        assert "prefers-color-scheme: dark" in text, path.name


def test_site_build_copies_the_protocol_page(tmp_path):
    sys.path.insert(0, str(REPO / "web"))
    try:
        import build_site
    finally:
        sys.path.pop(0)
    version = re.search(r'^version\s*=\s*"([^"]+)"', (REPO / "pyproject.toml").read_text(encoding="utf-8"),
                        re.M).group(1)
    wheel = tmp_path / f"mcmaster_epg-{version}-py3-none-any.whl"
    with zipfile.ZipFile(wheel, "w") as zf:
        zf.writestr(f"mcmaster_epg-{version}.dist-info/METADATA",
                    f"Metadata-Version: 2.1\nName: mcmaster-epg\nVersion: {version}\n\n")
    out, _ = build_site.build(wheel, tmp_path / "site")
    assert (out / "protocol.html").is_file()
    assert (out / "assets" / "protocol.css").is_file()
    assert (out / "assets" / "protocol.js").is_file()


def github_slug(text, seen):
    """GitHub's heading anchor: lower case, punctuation removed except hyphens, spaces
    to hyphens, repeated anchors numbered -1, -2."""
    slug = re.sub(r"[^\w\- ]", "", text.strip().lower()).replace(" ", "-")
    n = seen.get(slug, 0)
    seen[slug] = n + 1
    return slug if n == 0 else f"{slug}-{n}"


def rendered_heading(md):
    """Text of a Markdown heading as GitHub renders it (links, tags, emphasis removed)."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", md)
    text = re.sub(r"<[^>]+>", "", text)
    text = text.replace("`", "").replace("**", "").replace("*", "")
    return re.sub(r"\\(.)", r"\1", text)


def markdown_anchors_and_links(text):
    anchors, links, seen, fenced = set(), [], {}, False
    for line in text.split("\n"):
        if line.startswith("```"):
            fenced = not fenced
            continue
        if fenced:
            continue
        m = re.match(r"(#{1,6}) (.*)", line)
        if m:
            anchors.add(github_slug(rendered_heading(m.group(2)), seen))
        anchors.update(re.findall(r'<a id="([^"]+)"></a>', line))
        links += re.findall(r"\]\(#([^)]+)\)", line)
    return anchors, links


def test_markdown_anchors_resolve():
    anchors, links = markdown_anchors_and_links((PROTOCOL / "PROTOCOL.md").read_text(encoding="utf-8"))
    assert links
    broken = sorted({x for x in links if x not in anchors})
    assert not broken, broken


def test_slug_check_finds_a_broken_anchor():
    anchors, links = markdown_anchors_and_links("## 8. References\n\nsee [\\[1\\]](#references)\n")
    assert anchors == {"8-references"} and links == ["references"]
