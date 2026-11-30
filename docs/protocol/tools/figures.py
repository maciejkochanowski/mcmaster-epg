"""Figures of the protocol as SVG, drawn from the captured outputs and protocol.toml.

Usage, from the repository root:

    python docs/protocol/tools/figures.py            write docs/protocol/figures/*.svg
    python docs/protocol/tools/figures.py --check    draw again and compare

Every number drawn is read from docs/protocol/outputs/ (captured program output) or
from the parameter register (registers.py); this module only places those values.
Each figure has one drawing function with two layouts: "wide" (viewBox 1200 wide,
the standalone file) and "narrow" (600 wide, shown on the web page below 720 px).
A drawing is rendered either as a standalone file with its own <style> (light and
dark colours through prefers-color-scheme) or as an inline fragment for
web/protocol.html, which uses the same classes styled by web/assets/protocol.css.
Standard library only (tomllib from Python 3.11).
"""

import argparse
import ast
import json
import math
import re
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
PROTOCOL = TOOLS.parent
REPO = PROTOCOL.parent.parent
OUTPUTS = PROTOCOL / "outputs"
FIGDIR = PROTOCOL / "figures"
SOURCE = PROTOCOL / "protocol.toml"

sys.path.insert(0, str(TOOLS))
from registers import PARAMETERS  # noqa: E402


class FigureError(Exception):
    pass


# ====================================================================== colours
# Tokens of web/assets/style.css (light and dark). The page uses var(--token).
TOKENS = {
    "paper": ("#f3f6f5", "#0d1413"),
    "surface": ("#ffffff", "#131c1a"),
    "surface-2": ("#e9efed", "#1a2523"),
    "ink": ("#16201e", "#e2e9e6"),
    "ink-2": ("#364240", "#c2cdc9"),
    "muted": ("#55625e", "#9aa8a4"),
    "rule": ("#c6d0cc", "#2b3836"),
    "rule-strong": ("#7c8c87", "#64776f"),
    "accent": ("#0b5d5b", "#5fc1b4"),
    "accent-ink": ("#ffffff", "#052220"),
    "accent-soft": ("#d9eae6", "#15332f"),
    "accent-text": ("#0a5553", "#7fd0c5"),
    "signal": ("#a9670f", "#e2a84a"),
    "signal-soft": ("#f3e3c4", "#3a2d15"),
    "signal-text": ("#7c4a06", "#edc078"),
    "stage-1": ("#0b5d5b", "#6fcabd"),
    "stage-2": ("#4a948b", "#2a7067"),
    "stage-3": ("#93c6bd", "#1c3f3b"),
    "stage-1-ink": ("#ffffff", "#052220"),
    "stage-2-ink": ("#16201e", "#e2e9e6"),
    "stage-3-ink": ("#16201e", "#e2e9e6"),
}

# class: declarations with {token} placeholders
RULES = [
    ("fg-bg", "fill:{surface}"),
    ("fg-lane", "fill:{paper};stroke:{rule};stroke-width:1"),
    ("fg-box", "fill:{surface};stroke:{rule-strong};stroke-width:1.5"),
    ("fg-box-soft", "fill:{surface-2};stroke:{rule};stroke-width:1"),
    ("fg-box-acc", "fill:{accent-soft};stroke:{accent};stroke-width:1.5"),
    ("fg-box-sig", "fill:{signal-soft};stroke:{signal};stroke-width:1.5"),
    ("fg-box-ex", "fill:{surface};stroke:{signal};stroke-width:1.5"),
    ("fg-box-dash", "fill:{surface};stroke:{rule-strong};stroke-width:1.5;stroke-dasharray:6 4"),
    ("fg-fill-acc", "fill:{accent}"),
    ("fg-tag", "fill:{surface};stroke:{accent};stroke-width:1.2"),
    ("fg-t", "fill:{ink}"),
    ("fg-t2", "fill:{ink-2}"),
    ("fg-tm", "fill:{muted}"),
    ("fg-ta", "fill:{accent-text}"),
    ("fg-ts", "fill:{signal-text}"),
    ("fg-ton", "fill:{accent-ink}"),
    ("fg-flow", "fill:none;stroke:{accent};stroke-width:2;stroke-linecap:round;stroke-linejoin:round"),
    ("fg-head", "fill:{accent}"),
    ("fg-line", "fill:none;stroke:{ink-2};stroke-width:1.5"),
    ("fg-thin", "fill:none;stroke:{rule-strong};stroke-width:1"),
    ("fg-dim", "fill:none;stroke:{muted};stroke-width:1.2"),
    ("fg-grid", "fill:none;stroke:{rule};stroke-width:1"),
    ("fg-axis", "fill:none;stroke:{rule-strong};stroke-width:1.2"),
    ("fg-ci", "fill:none;stroke:{signal};stroke-width:3.5;stroke-linecap:butt"),
    ("fg-cap", "fill:none;stroke:{signal};stroke-width:2"),
    ("fg-pt", "fill:{accent};stroke:{surface};stroke-width:2"),
    ("fg-pt-open", "fill:{surface};stroke:{accent};stroke-width:2.5"),
    ("fg-curve", "fill:none;stroke:{accent};stroke-width:2;stroke-linejoin:round"),
    ("fg-mark", "fill:{surface};stroke:{ink-2};stroke-width:2"),
    ("fg-mark-fill", "fill:{ink-2};stroke:{surface};stroke-width:1.5"),
    ("fg-ref1", "fill:none;stroke:{ink-2};stroke-width:1.5;stroke-dasharray:2 4"),
    ("fg-ref2", "fill:none;stroke:{ink-2};stroke-width:1.5;stroke-dasharray:9 5"),
    ("fg-band-bg", "fill:{signal-soft}"),
    ("fg-hatch", "stroke:{signal};stroke-opacity:0.6;stroke-width:1.2"),
    ("fg-band", "fill:none;stroke:{signal};stroke-width:1.2;stroke-dasharray:5 3"),
    ("fg-open", "fill:{signal}"),
    ("fg-s1", "fill:{stage-1}"),
    ("fg-s2", "fill:{stage-2}"),
    ("fg-s3", "fill:{stage-3}"),
    ("fg-neg", "fill:{surface-2};stroke:{rule-strong};stroke-width:1;stroke-dasharray:3 2"),
    ("fg-ts1", "fill:{stage-1-ink}"),
    ("fg-ts2", "fill:{stage-2-ink}"),
    ("fg-ts3", "fill:{stage-3-ink}"),
    ("fg-gap", "fill:none;stroke:{surface};stroke-width:2"),
    ("fg-slide", "fill:{surface};stroke:{rule-strong};stroke-width:1.5"),
    ("fg-field", "fill:{surface-2};stroke:{ink-2};stroke-width:1.5"),
    ("fg-grid-fill", "fill:{accent};fill-opacity:0.2;stroke:{accent};stroke-width:1.8"),
    ("fg-engr", "fill:none;stroke:{accent};stroke-width:1;stroke-opacity:0.8"),
    ("fg-read", "fill:{accent};fill-opacity:0.42;stroke:{accent};stroke-width:2.5"),
    ("fg-unread", "fill:{surface};stroke:{rule-strong};stroke-width:1.2;stroke-dasharray:4 3"),
    ("fg-liquid", "fill:{accent-soft};stroke:none"),
    ("fg-glass", "fill:none;stroke:{ink-2};stroke-width:2.2;stroke-linejoin:round"),
    ("fg-slip", "fill:{surface};stroke:{ink-2};stroke-width:1.8"),
    ("fg-egg", "fill:{signal-soft};stroke:{signal};stroke-width:1.4"),
    ("fg-halo", "paint-order:stroke;stroke:{surface};stroke-width:5px;stroke-linejoin:round"),
    ("fg-halo-paper", "paint-order:stroke;stroke:{paper};stroke-width:5px;stroke-linejoin:round"),
]

FONT_SANS = '"IBM Plex Sans", system-ui, -apple-system, "Segoe UI", Roboto, Arial, sans-serif'
FONT_SERIF = '"Source Serif 4", "Source Serif Pro", Georgia, "Times New Roman", serif'
FONT_MONO = '"IBM Plex Mono", ui-monospace, Menlo, Consolas, monospace'


def css_rules(mode):
    """CSS of the figure classes: mode "light", "dark" (hex) or "page" (var(--token))."""
    def value(token):
        if mode == "page":
            return f"var(--{token})"
        return TOKENS[token][0 if mode == "light" else 1]
    lines = []
    for cls, decl in RULES:
        body = re.sub(r"\{([a-z0-9-]+)\}", lambda m: value(m.group(1)), decl)
        lines.append(f".{cls}{{{body}}}")
    return lines


def standalone_style():
    fonts = [f"svg{{font-family:{FONT_SANS}}}", f".fg-h{{font-family:{FONT_SERIF}}}",
             f".fg-mono{{font-family:{FONT_MONO}}}"]
    light = "\n".join(fonts + css_rules("light"))
    dark = "\n".join("  " + r for r in css_rules("dark"))
    return f"{light}\n@media (prefers-color-scheme: dark) {{\n{dark}\n}}"


def page_css():
    """The figure classes for web/assets/protocol.css (between its markers)."""
    head = [".fig-svg{font-family:var(--sans)}", ".fig-svg .fg-h{font-family:var(--serif)}",
            ".fig-svg .fg-mono{font-family:var(--mono)}"]
    return "\n".join(head + [".fig-svg " + r for r in css_rules("page")]) + "\n"


# ====================================================================== text
def esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


_NARROW = set("il.,:;'|!1()[] fjrtI")
_WIDE = set("mwMW%@")


def tw(text, size, serif=False, mono=False):
    """Approximate width of a text in px (no markup)."""
    if mono:
        return len(text) * size * 0.6
    w = 0.0
    for ch in text:
        if ch in _NARROW:
            w += 0.30
        elif ch in _WIDE:
            w += 0.86
        elif ch.isupper():
            w += 0.66
        elif ch.isdigit():
            w += 0.57
        else:
            w += 0.53
    return w * size * (0.97 if serif else 1.0)


def runs(text):
    """Split '*italic*' markup into [(word, italic)] tokens; spaces separate words."""
    out = []
    italic = False
    for part in re.split(r"(\*)", text):
        if part == "*":
            italic = not italic
            continue
        for i, word in enumerate(part.split(" ")):
            if i > 0:
                out.append((" ", italic))
            if word:
                out.append((word, italic))
    return out


def plain(text):
    return SCRIPT_RE.sub(lambda m: m.group(2), text.replace("*", ""))


def wrap(text, size, width, serif=False):
    """Wrap marked-up text into lines (each a marked-up string) no wider than width."""
    words = [w for w in re.split(r"(?<!\S) (?=\S)|(?<=\S) (?=\S)", text)]
    lines = []
    cur = ""
    for word in text.split(" "):
        cand = word if not cur else cur + " " + word
        if cur and tw(plain(cand), size, serif) > width:
            lines.append(cur)
            cur = word
        else:
            cur = cand
    if cur:
        lines.append(cur)
    del words
    # Keep italic markers balanced on each line.
    fixed = []
    italic = False
    for line in lines:
        prefix = "*" if italic else ""
        n = line.count("*")
        if n % 2:
            italic = not italic
        suffix = "*" if italic else ""
        fixed.append(prefix + line + suffix)
    return fixed


SCRIPT_RE = re.compile(r"([_^])\{([^{}]*)\}")


def scripts(text, size):
    """Escaped text with _{sub} and ^{sup} runs as shifted tspans of the given size."""
    out = []
    pos = 0
    for m in SCRIPT_RE.finditer(text):
        out.append(esc(text[pos:m.start()]))
        shift = fmt_n(-0.25 * size if m.group(1) == "_" else 0.42 * size)
        out.append(f'<tspan baseline-shift="{shift}" font-size="{fmt_n(size)}">{esc(m.group(2))}</tspan>')
        pos = m.end()
    out.append(esc(text[pos:]))
    return "".join(out)


def spacing(lines, lh):
    """Line spacing (in units of the text size): wrapped lines with sub- or superscripts
    need more room."""
    if len(lines) > 1 and any(SCRIPT_RE.search(line) for line in lines):
        return max(lh, 1.9)
    return lh


def tspans(text, script_size=None):
    """Text content with italic runs as <tspan font-style="italic">, and _{sub}, ^{sup}
    in script_size."""
    out = []
    for i, part in enumerate(re.split(r"\*", text)):
        if not part:
            continue
        if i % 2:
            out.append(f'<tspan font-style="italic">{scripts(part, script_size)}</tspan>')
        else:
            out.append(scripts(part, script_size))
    return "".join(out)


# ====================================================================== canvas
class Svg:
    def __init__(self, width, height, fid, title, desc):
        self.w = width
        self.h = height
        self.fid = fid
        self.title = title
        self.desc = desc
        self.items = []
        self.defs = []

    def add(self, s):
        self.items.append(s)

    def rect(self, x, y, w, h, cls, rx=0):
        r = f' rx="{fmt_n(rx)}"' if rx else ""
        self.add(f'<rect x="{fmt_n(x)}" y="{fmt_n(y)}" width="{fmt_n(w)}" height="{fmt_n(h)}"{r} '
                 f'class="{cls}"/>')

    def line(self, x1, y1, x2, y2, cls):
        self.add(f'<line x1="{fmt_n(x1)}" y1="{fmt_n(y1)}" x2="{fmt_n(x2)}" y2="{fmt_n(y2)}" '
                 f'class="{cls}"/>')

    def path(self, d, cls):
        self.add(f'<path d="{d}" class="{cls}"/>')

    def circle(self, cx, cy, r, cls):
        self.add(f'<circle cx="{fmt_n(cx)}" cy="{fmt_n(cy)}" r="{fmt_n(r)}" class="{cls}"/>')

    def ellipse(self, cx, cy, rx, ry, cls, rotate=0):
        t = f' transform="rotate({fmt_n(rotate)} {fmt_n(cx)} {fmt_n(cy)})"' if rotate else ""
        self.add(f'<ellipse cx="{fmt_n(cx)}" cy="{fmt_n(cy)}" rx="{fmt_n(rx)}" ry="{fmt_n(ry)}"{t} '
                 f'class="{cls}"/>')

    def text(self, x, y, s, size, cls="fg-t", anchor="start", weight=None, serif=False,
             mono=False, italic=False):
        c = cls + (" fg-h" if serif else "") + (" fg-mono" if mono else "")
        a = f' text-anchor="{anchor}"' if anchor != "start" else ""
        wgt = f' font-weight="{weight}"' if weight else ""
        it = ' font-style="italic"' if italic else ""
        self.add(f'<text x="{fmt_n(x)}" y="{fmt_n(y)}" font-size="{fmt_n(size)}"{a}{wgt}{it} '
                 f'class="{c}">{tspans(s, self.script_size(size))}</text>')

    def script_size(self, size):
        """Sub- and superscripts: smaller than the text, never below the smallest size of the
        layout (see Style)."""
        return max(19 if self.w >= 1200 else 27, round(size * 0.8))

    def para(self, x, y, text, size, width, cls="fg-t", anchor="start", weight=None,
             serif=False, lh=1.32):
        """Wrapped text; y is the first baseline. Returns the y below the last line."""
        lines = wrap(text, size, width, serif)
        lh = spacing(lines, lh)
        for i, line in enumerate(lines):
            self.text(x, y + i * size * lh, line, size, cls, anchor, weight, serif)
        return y + (len(lines) - 1) * size * lh + size * 0.45

    def arrow(self, points, cls="fg-flow", head="fg-head", size=9):
        """Polyline through points with an arrowhead at the last point."""
        d = "M" + " L".join(f"{fmt_n(x)} {fmt_n(y)}" for x, y in points)
        (x1, y1), (x2, y2) = points[-2], points[-1]
        ang = math.atan2(y2 - y1, x2 - x1)
        bx = x2 - size * math.cos(ang)
        by = y2 - size * math.sin(ang)
        # shorten the line so it ends inside the head
        pts = list(points[:-1]) + [(bx + 0.4 * size * math.cos(ang), by + 0.4 * size * math.sin(ang))]
        d = "M" + " L".join(f"{fmt_n(x)} {fmt_n(y)}" for x, y in pts)
        self.path(d, cls)
        px = -math.sin(ang) * size * 0.55
        py = math.cos(ang) * size * 0.55
        self.add(f'<path d="M{fmt_n(x2)} {fmt_n(y2)} L{fmt_n(bx + px)} {fmt_n(by + py)} '
                 f'L{fmt_n(bx - px)} {fmt_n(by - py)} Z" class="{head}"/>')

    def hatch(self):
        pid = f"{self.fid}-hatch"
        if not self.defs:
            self.defs.append(
                f'<pattern id="{pid}" width="7" height="7" patternUnits="userSpaceOnUse" '
                f'patternTransform="rotate(45)"><rect width="7" height="7" class="fg-band-bg"/>'
                f'<line x1="0" y1="0" x2="0" y2="7" class="fg-hatch"/></pattern>')
        return f"url(#{pid})"

    def render(self, standalone):
        tid = f"{self.fid}-title"
        did = f"{self.fid}-desc"
        head = [f'<title id="{tid}">{esc(self.title)}</title>', f'<desc id="{did}">{esc(self.desc)}</desc>']
        if standalone:
            open_tag = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {fmt_n(self.h)}" '
                        f'width="{self.w}" height="{fmt_n(self.h)}" role="img" '
                        f'aria-labelledby="{tid} {did}">')
            head.append(f"<style>\n{standalone_style()}\n</style>")
        else:
            variant = "fig-wide" if self.w > 700 else "fig-narrow"
            open_tag = (f'<svg class="fig-svg {variant}" viewBox="0 0 {self.w} {fmt_n(self.h)}" '
                        f'role="img" aria-labelledby="{tid} {did}" focusable="false">')
        body = []
        if self.defs:
            body.append("<defs>" + "".join(self.defs) + "</defs>")
        body.append(f'<rect x="0" y="0" width="{self.w}" height="{fmt_n(self.h)}" class="fg-bg"/>')
        return "\n".join([open_tag] + head + body + self.items + ["</svg>"]) + "\n"


def fmt_n(v):
    """Coordinates with at most one decimal."""
    v = round(float(v), 1)
    return str(int(v)) if v == int(v) else f"{v:.1f}"


# ====================================================================== data
def read_output(name):
    path = OUTPUTS / name
    if not path.is_file():
        raise FigureError(f"missing captured output {path.relative_to(REPO).as_posix()}; "
                          "run docs/protocol/tools/capture_outputs.py")
    return path.read_bytes().decode("utf-8").replace("\r\n", "\n")


def read_json(name):
    return json.loads(read_output(name))


def par(key):
    if key not in PARAMETERS:
        raise FigureError(f"unknown parameter {key}")
    value = PARAMETERS[key][0]
    value = re.sub(r"~([0-9]+)~", lambda m: m.group(1).translate(SUBSCRIPT), value)
    # keep a number with its unit on one line
    return re.sub(r"(\d) (ml|mm|min|g)(?![a-z])", "\\1\u00a0\\2", value)


SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def num(text):
    return float(text)


LOD_RE = re.compile(r"^(?P<est>[\d.]+) EPG detected with probability (?P<p>[\d.]+)"
                    r"(?: \(95% CI (?P<lo>[\d.]+) to (?P<hi>[\d.]+)\))?(?P<ext> \(extrapolated\))?")


def parse_lod(text):
    """Lines of `lod` output (with or without "$ command" lines)."""
    out = []
    for line in text.splitlines():
        m = LOD_RE.match(line)
        if m:
            out.append({"est": num(m["est"]), "p": num(m["p"]), "est_text": m["est"],
                        "lo": num(m["lo"]) if m["lo"] else None,
                        "hi": num(m["hi"]) if m["hi"] else None,
                        "lo_text": m["lo"], "hi_text": m["hi"], "extrapolated": bool(m["ext"])})
    if not out:
        raise FigureError("no detection-limit line found")
    return out


def session_values(text):
    """(statement lines, value) pairs of a transcript printed by sequential_example.py."""
    pairs = []
    stmt = []
    for line in text.splitlines():
        if line.startswith(">>> "):
            stmt = [line[4:]]
        elif line.startswith("... "):
            stmt.append(line[4:])
        else:
            pairs.append(("\n".join(stmt), line))
    return pairs


def literal(s):
    try:
        return ast.literal_eval(s)
    except (ValueError, SyntaxError):
        raise FigureError(f"cannot read the value {s!r}") from None


def sequential_data():
    """Numbers of E19: p and factors, the four example records, 25-EPG detection."""
    text = read_output("E19.txt")
    data = {"records": []}
    last_call = None
    for line in text.splitlines():
        m = re.match(r">>> r = sequential_epg\((.*), pig\)$", line)
        if m:
            last_call = literal("(" + m.group(1) + ",)")
    for stmt, value in session_values(text):
        if stmt == "pig.p, pig.factors":
            data["p"], data["factors"] = literal(value)
        elif stmt.startswith("round(r.epg)") or stmt.startswith("round(r.epg, 1)"):
            data["records"].append(literal(value))
        elif stmt.startswith("round(protocol_detection(25"):
            data["detect25"] = literal(value)
    calls = re.findall(r">>> r = sequential_epg\((.*), pig\)", text)
    if len(calls) != len(data["records"]) or "p" not in data or "detect25" not in data:
        raise FigureError("E19.txt does not have the expected statements")
    data["calls"] = [literal("(" + c + ",)") for c in calls]
    del last_call
    return data


PROFILE_RE = re.compile(
    r"^(?P<species>\w+), (?P<matrix>dog|pig), (?P<variant>[a-z ]+) \(Kochanowski et al\. 2013\): "
    r"factor (?P<factor>[\d.]+), recovery (?P<rec>[\d.]+) \(95% range (?P<rlo>[\d.]+) to (?P<rhi>[\d.]+)\), "
    r"dispersion k (?P<k>none \(Poisson\)|[\d.]+) \(95% range (?P<klo>[\d.]+|inf) to (?P<khi>[\d.]+|inf)\)$")
PLIM_RE = re.compile(r"^LOD50 (?P<l50>[\d.]+) EPG \((?P<a>[\d.]+) to (?P<b>[\d.]+)\), "
                     r"LOD95 (?P<l95>[\d.]+) EPG \((?P<c>[\d.]+) to (?P<d>[\d.]+)\)$")
SPECIES_NAME = {"toxocara_canis": "*Toxocara canis*", "trichuris": "*Trichuris* spp.",
                "ascaris_suum": "*Ascaris suum*"}


def infinity(text):
    """The program prints an infinite bound as "inf"; figures show the infinity sign."""
    return re.sub(r"\binf\b", "∞", text)


def profiles_table():
    """Rows of the 16 built-in profiles, parsed from the captured E10a to E10p."""
    rows = []
    for letter in "abcdefghijklmnop":
        lines = read_output(f"E10{letter}.txt").splitlines()
        m = PROFILE_RE.match(lines[0])
        n = PLIM_RE.match(lines[1]) if len(lines) > 1 else None
        if not m or not n:
            raise FigureError(f"E10{letter}.txt: unexpected profile output")
        rows.append({"species": m["species"], "species_name": SPECIES_NAME[m["species"]],
                     "matrix": m["matrix"], "variant": m["variant"], "factor": m["factor"],
                     "recovery": m["rec"], "recovery_range": f"{m['rlo']} to {m['rhi']}",
                     "k": m["k"], "k_range": f"{m['klo']} to {m['khi']}",
                     "lod50": m and n["l50"], "lod50_ci": f"{n['a']} to {n['b']}",
                     "lod95": n["l95"], "lod95_ci": f"{n['c']} to {n['d']}",
                     "example": f"E10{letter}"})
    return rows


# ====================================================================== layout helpers
class Style:
    def __init__(self, wide):
        self.wide = wide
        self.W = 1200 if wide else 600
        # The page shows the wide layout only in plates of at least 760 px (scale >= 0.63)
        # and the narrow one down to plates of about 280 px (scale >= 0.45): the smallest
        # text (fs) is then at least 12 px on screen. The PNG of the deposit is the wide
        # layout at 2400 px.
        self.m = 28 if wide else 20          # outer margin
        self.f = 21 if wide else 29          # body text
        self.fs = 19 if wide else 27         # small text, the smallest size used
        self.fh = 25 if wide else 33         # titles
        self.fp = 30 if wide else 37         # panel letters
        self.pad = 16 if wide else 18


def node(svg, st, x, y, w, title, body="", tags=(), cls="fg-box", title_cls="fg-t", body_cls="fg-t2",
         dry=False, chips=()):
    """A box with a title, wrapped body text, optional step tags (right) and option chips.
    Returns the height. With dry=True nothing is drawn."""
    pad = st.pad
    tag_w = 0
    tag_text = " ".join(tags)
    if tags:
        tag_w = tw(tag_text, st.fs, mono=True) + 14
    title_lines = wrap(title, st.f + 1, w - 2 * pad - (tag_w + 8 if tag_w else 0))
    body_lines = wrap(body, st.fs, w - 2 * pad) if body else []
    h = pad + len(title_lines) * (st.f + 1) * 1.3
    if body_lines:
        h += 4 + len(body_lines) * st.fs * 1.35
    chip_h = st.fs + 14
    if chips:
        h += 10 + len(chips) * (chip_h + 8) - 8
    h += pad
    if dry:
        return h
    svg.rect(x, y, w, h, cls, rx=10)
    ty = y + pad + (st.f + 1) * 0.95
    for i, line in enumerate(title_lines):
        svg.text(x + pad, ty + i * (st.f + 1) * 1.3, line, st.f + 1, title_cls, weight=600)
    if tags:
        th = st.fs + 10
        svg.rect(x + w - pad - tag_w + 4, y + pad - 3, tag_w - 4, th, "fg-tag", rx=th / 2)
        svg.text(x + w - pad - tag_w / 2 + 2, y + pad - 3 + th * 0.72, tag_text, st.fs, "fg-ta",
                 anchor="middle", mono=True)
    by = y + pad + len(title_lines) * (st.f + 1) * 1.3 + 4
    for i, line in enumerate(body_lines):
        svg.text(x + pad, by + st.fs * 0.95 + i * st.fs * 1.35, line, st.fs, body_cls)
    cy = by + (len(body_lines) * st.fs * 1.35 if body_lines else -4) + 10
    for label, tag in chips:
        svg.rect(x + pad, cy, w - 2 * pad, chip_h, "fg-box-soft", rx=chip_h / 2)
        svg.text(x + pad + 12, cy + chip_h * 0.68, label, st.fs, "fg-t")
        if tag:
            svg.text(x + w - pad - 12, cy + chip_h * 0.68, tag, st.fs, "fg-ta", anchor="end",
                     mono=True)
        cy += chip_h + 8
    return h


def figure_meta(doc, n):
    for f in (doc or {}).get("figure", []):
        if int(f.get("number", 0)) == n:
            return f
    return {}


def title_desc(doc, n, default_title):
    meta = figure_meta(doc, n)
    title = plain(meta.get("title", default_title))
    desc = plain(meta.get("alt", default_title))
    return title, desc


def section_steps(doc, letter):
    for sec in (doc or {}).get("section", []):
        if str(sec.get("id")) == letter:
            return [str(s.get("id")) for s in sec.get("step", [])]
    return []


def step_range(doc, letter):
    ids = section_steps(doc, letter)
    if not ids:
        return letter
    if len(ids) == 1:
        return ids[0]
    if len(ids) == 2:
        return f"{ids[0]}, {ids[1]}"
    return f"{ids[0]} to {ids[-1]}"


def need_steps(doc, ids):
    if not doc:
        return
    known = {str(s.get("id")) for sec in doc.get("section", []) for s in sec.get("step", [])}
    missing = [i for i in ids if i not in known]
    if missing:
        raise FigureError("figure refers to steps missing from protocol.toml: " + ", ".join(missing))


# ====================================================================== figure 1
def fig1(doc, wide):
    st = Style(wide)
    need_steps(doc, ["A1", "A2", "A3", "A4", "B1", "B2", "B3", "B4", "G1", "G2", "G3"])
    bench = [
        ("Bench work: see P1",
         "suspension, two-cell chamber, reading and record of the raw counts", ()),
        ("Take the inputs",
         "counting variant or stage, raw count per egg type, readings, host and egg type",
         ("A1", "A2")),
        ("Replicates", "independent preparations, not re-readings", ("A3",)),
        ("Check the method profile", "variant, dilution and factor of the procedure", ("A4",)),
    ]
    software = [
        ("Choose the method profile", "", ("B4",),
         [("built-in, 2013 procedure", "B1"), ("entered from a publication", "B2"),
          ("calibrated from spiked samples", "B3")]),
        ("Run the task", "", (),
         [("epg, batch", step_range(doc, "C")), ("lod, plan", step_range(doc, "D")),
          ("sequential reading", step_range(doc, "E")), ("herd, survey", step_range(doc, "F"))]),
        ("Result", "EPG with exact confidence limits, corrected EPG, LOD50 and LOD95, "
                   "herd fractions, survey size", (), []),
    ]
    report = [
        ("Export the result", "JSON, TXT or CSV; printable report", ("G1",)),
        ("Keep a reproducibility record", "package version, profile file, command line, seed",
         ("G2",)),
        ("Cite", "P1, software, method paper and this protocol", ("G3",)),
    ]
    first_b = (section_steps(doc, "B") or ["B"])[0]
    last_f = (section_steps(doc, "F") or ["F"])[-1]
    lanes = [("From the bench (P1)", "steps " + step_range(doc, "A"), [(t, b, g, ()) for t, b, g in bench]),
             ("In mcmaster-epg", f"steps {first_b} to {last_f}",
              [(t, b, g, c) for t, b, g, c in software]),
             ("Report", "steps " + step_range(doc, "G"), [(t, b, g, ()) for t, b, g in report])]
    gap_v = 34 if wide else 40
    head_h = 80 if wide else 100
    title, desc = title_desc(doc, 1, "Workflow from sample to report")
    if wide:
        gap = 46
        widths = [372, 372, 1200 - 2 * st.m - 2 * gap - 744]
        xs = [st.m, st.m + widths[0] + gap, st.m + widths[0] + widths[1] + 2 * gap]
        heights = []
        for (name, sub, nodes), w in zip(lanes, widths):
            hs = [node(None, st, 0, 0, w - 28, t, b, g, dry=True, chips=c) for t, b, g, c in nodes]
            heights.append(head_h + sum(hs) + gap_v * (len(hs) - 1) + 22)
        lane_h = max(heights)
        H = st.m + lane_h + st.m
        svg = Svg(1200, H, "f1w", title, desc)
        tops = []
        for (name, sub, nodes), w, x in zip(lanes, widths, xs):
            y0 = st.m
            svg.rect(x, y0, w, lane_h, "fg-lane", rx=16)
            svg.text(x + 18, y0 + 34, name, st.fh + 3, "fg-t", serif=True, weight=600)
            svg.text(x + 18, y0 + 64, sub, st.fs, "fg-tm")
            y = y0 + head_h
            prev = None
            tops.append([])
            for t, b, g, c in nodes:
                h = node(svg, st, x + 14, y, w - 28, t, b, g, chips=c)
                tops[-1].append((y, h))
                if prev is not None:
                    svg.arrow([(x + w / 2, prev), (x + w / 2, y - 2)])
                prev = y + h + 2
                y += h + gap_v
        # between lanes: from the last bench node to the profile, from result to export
        for i, label in ((0, "stage and count"), (1, "result and profile")):
            src_y, src_h = tops[i][-1] if i == 0 else tops[i][-1]
            ya = src_y + src_h / 2
            x1 = xs[i] + widths[i] - 14
            x2 = xs[i + 1] + 14
            tgt_y, tgt_h = tops[i + 1][0]
            yb = tgt_y + 26
            mid = (x1 + x2) / 2
            svg.arrow([(x1 + 2, ya), (mid, ya), (mid, yb), (x2 - 2, yb)])
            ym = (ya + yb) / 2
            svg.add(f'<text x="{fmt_n(mid)}" y="{fmt_n(ym)}" font-size="{st.fs}" text-anchor="middle" '
                    f'dy="-8" transform="rotate(-90 {fmt_n(mid)} {fmt_n(ym)})" class="fg-tm fg-halo">'
                    f'{esc(label)}</text>')
        return svg
    # narrow: lanes one below the other
    w = st.W - 2 * st.m
    blocks = []
    total = st.m
    for name, sub, nodes in lanes:
        hs = [node(None, st, 0, 0, w - 32, t, b, g, dry=True, chips=c) for t, b, g, c in nodes]
        lh = head_h + sum(hs) + gap_v * (len(hs) - 1) + 24
        blocks.append(lh)
        total += lh + 64
    H = total - 64 + st.m
    svg = Svg(600, H, "f1n", title, desc)
    y0 = st.m
    for (name, sub, nodes), lh in zip(lanes, blocks):
        svg.rect(st.m, y0, w, lh, "fg-lane", rx=16)
        svg.text(st.m + 18, y0 + 40, name, st.fh + 3, "fg-t", serif=True, weight=600)
        svg.text(st.m + 18, y0 + 80, sub, st.fs, "fg-tm")
        y = y0 + head_h
        prev = None
        for t, b, g, c in nodes:
            h = node(svg, st, st.m + 16, y, w - 32, t, b, g, chips=c)
            if prev is not None:
                svg.arrow([(st.W / 2, prev), (st.W / 2, y - 2)])
            prev = y + h + 2
            y += h + gap_v
        if y0 + lh + 64 < H:
            svg.arrow([(st.W / 2, y0 + lh + 4), (st.W / 2, y0 + lh + 60)])
        y0 += lh + 64
    return svg


# ====================================================================== figure 2
def dims(key):
    vals = re.findall(r"[\d.]+", par(key))
    return [float(v) for v in vals]


def chamber_thumb(svg, x, y, scale):
    """Outline of the two-cell chamber with its two grids (a thumbnail only).
    Returns (width, height)."""
    hw, hh = dims("half_mm")
    g = dims("grid_mm")[0]
    gap = 7 * scale
    frame = 6 * scale
    W = 2 * hw * scale + gap + 2 * frame
    H = hh * scale + 2 * frame
    svg.rect(x, y, W, H, "fg-slide", rx=4 * scale)
    for i in range(2):
        cx = x + frame + i * (hw * scale + gap)
        cy = y + frame
        svg.rect(cx, cy, hw * scale, hh * scale, "fg-field", rx=2.5 * scale)
        svg.rect(cx + (hw - g) / 2 * scale, cy + (hh - g) / 2 * scale, g * scale, g * scale, "fg-grid-fill")
    return W, H


VARIANT_ROWS = [
    ("one grid", "One grid", "the engraved grid of one cell", "counted_one_grid", "factor_one_grid"),
    ("two grids", "Two grids", "one grid in each cell", "counted_two_grids", "factor_two_grids"),
    ("whole chamber", "Whole chamber", "whole area of both cells", "counted_whole_chamber",
     "factor_whole_chamber"),
    ("flotation slide", "Flotation slide", "a separate preparation: the cover slip of the tube",
     None, "factor_flotation_slide"),
]


def variant_model_data():
    """Per counting variant: volume read and factor (register), recovery and k of the
    built-in profiles of T. canis in dog faeces (E10a to E10d)."""
    profiles = {r["variant"]: r for r in profiles_table()
                if r["species"] == "toxocara_canis" and r["matrix"] == "dog"}
    chamber = dims("chamber_ml")[0]
    out = []
    for variant, name, area, vol_key, fac_key in VARIANT_ROWS:
        prof = profiles.get(variant)
        if prof is None:
            raise FigureError(f"no built-in profile of T. canis, dog, {variant}")
        if fac_key and prof["factor"] != par(fac_key):
            raise FigureError(f"{variant}: factor {prof['factor']} of the profile differs from the register")
        vol = dims(vol_key)[0] if vol_key else None
        out.append({"name": name, "area": area, "vol": vol, "vol_text": par(vol_key) if vol_key else None,
                    "factor": par(fac_key), "r": prof["recovery"], "r_range": prof["recovery_range"],
                    "k": prof["k"], "k_range": prof["k_range"], "example": prof["example"]})
    return out, chamber


def variant_card(svg, st, x, y, w, v, chamber, dry=False, area_n=None):
    """One counting variant as a sampling fraction; returns the height. area_n: lines
    reserved for the description, so that the rows of neighbouring cards align."""
    pad = st.pad
    lh = st.fs * 1.32
    area_lines = wrap(v["area"], st.fs, w - 2 * pad)
    area_n = max(area_n or 0, len(area_lines))
    rows = [("Nominal factor f", v["factor"], None),
            ("Recovery r", v["r"], v["r_range"]),
            ("Dispersion k", v["k"], v["k_range"])]
    head = pad + (st.f + 2) + 8 + area_n * lh
    vol_block = 12 + st.fs + 10 + 18 + 8 + st.fs + 4
    row_h = st.fs * 1.32 * 2 + 14
    h = head + vol_block + len(rows) * row_h + pad
    if dry:
        return h
    svg.rect(x, y, w, h, "fg-box", rx=12)
    yy = y + pad + st.f + 2
    svg.text(x + pad, yy, v["name"], st.f + 2, "fg-t", weight=600)
    yy += 8
    for i, line in enumerate(area_lines):
        svg.text(x + pad, yy + (i + 1) * lh - 4, line, st.fs, "fg-tm")
    yy += area_n * lh
    # volume read on the scale of the chamber
    yy += 12 + st.fs
    svg.text(x + pad, yy, "Volume read", st.fs, "fg-t2", weight=600)
    yy += 10
    bw = w - 2 * pad
    if v["vol"] is not None:
        svg.rect(x + pad, yy, bw, 18, "fg-unread", rx=3)
        svg.rect(x + pad, yy, bw * min(1.0, v["vol"] / chamber), 18, "fg-read", rx=3)
        yy += 18 + 8 + st.fs
        svg.text(x + pad, yy, v["vol_text"], st.fs, "fg-t", weight=600)
    else:
        svg.rect(x + pad, yy, bw, 18, "fg-unread", rx=3)
        yy += 18 + 8 + st.fs
        svg.text(x + pad, yy, "not defined by a volume", st.fs, "fg-tm")
    yy += 4
    for label, value, rng in rows:
        svg.line(x + pad, yy + 6, x + w - pad, yy + 6, "fg-grid")
        yy += 6 + st.fs * 1.2
        svg.text(x + pad, yy, label, st.fs, "fg-t2")
        svg.text(x + w - pad, yy, value, st.f + 2, "fg-t", anchor="end", weight=600)
        yy += st.fs * 1.32
        if rng:
            svg.text(x + w - pad, yy, f"95% range {infinity(rng)}", st.fs, "fg-tm", anchor="end")
        yy += row_h - 6 - st.fs * 1.2 - st.fs * 1.32
    return h


def flow_box(svg, st, x, y, w, title, lines, example, cls="fg-box", dry=False, height=None):
    """A box of the estimation flow: title, formula lines (body text), worked example."""
    pad = st.pad
    bs = st.f
    t_lines = wrap(title, st.f + 1, w - 2 * pad)
    body = [ln for item in lines for ln in wrap(item, bs, w - 2 * pad)]
    ex = [ln for item in example for ln in wrap(item, st.fs, w - 2 * pad)]
    lh = bs * spacing(body, 1.32)
    elh = st.fs * spacing(ex, 1.32)
    tlh = (st.f + 1) * spacing(t_lines, 1.25)
    h = (pad + len(t_lines) * tlh + 6 + len(body) * lh + (10 + len(ex) * elh if ex else 0)
         + pad + st.f * 0.7)
    if dry:
        return h
    h = max(h, height or 0)
    svg.rect(x, y, w, h, cls, rx=12)
    yy = y + pad + (st.f + 1) * 0.95
    for line in t_lines:
        svg.text(x + pad, yy, line, st.f + 1, "fg-t", weight=600)
        yy += tlh
    yy += 6 - (tlh - (st.f + 1))
    for line in body:
        yy += lh
        svg.text(x + pad, yy - 4, line, bs, "fg-t2")
    if ex:
        yy += 10
        svg.line(x + pad, yy - 4, x + w - pad, yy - 4, "fg-grid")
        for line in ex:
            yy += elh
            svg.text(x + pad, yy - 2, line, st.fs, "fg-ta", weight=600)
    return h


def profile_p():
    """Share p of the chamber's eggs on the two grids, T. canis in dog faeces (E24)."""
    for stmt, value in session_values(read_output("E24.txt")):
        if stmt == "dog.p, dog.factors":
            return literal(value)[0]
    raise FigureError("E24.txt does not have the statement dog.p, dog.factors")


NB = "\u00a0"   # no break inside a formula


def flow_data():
    """Boxes of panel B: (title, formula lines, example lines). Values of example E04."""
    d = read_json("E04.json")
    if d["correction_source"] != "published factor":
        raise FigureError("E04: the corrected EPG is expected to use the published factor")
    k = d["dispersion_k"]
    nom = f"{d['epg_nominal']:.0f} ({d['epg_nominal_ci'][0]:.1f} to {d['epg_nominal_ci'][1]:.1f})"
    cor = f"{d['epg_corrected']:.0f} ({d['epg_corrected_ci'][0]:.0f} to {d['epg_corrected_ci'][1]:.0f})"
    count = ("Count N", ["eggs counted in the area read; replicate readings are pooled"],
             [f"E04: N = {d['total_count']}, whole chamber, *T.{NB}canis*, dog"])
    nominal = ("Nominal EPG = N × f",
               ["Interval: exact Poisson; counting error only, no egg loss."],
               [f"{nom}; f = {fmt_n(d['factor_nominal'])}"])
    corrected = ("Corrected EPG = N × f_{c}", [
        "f_{c} = f / r, except for the whole chamber of a built-in profile, where f_{c} is the "
        f"published factor: {par('empirical_wc').replace('. ', '.' + NB)}.",
        "Interval: exact Poisson, or negative binomial with dispersion k; it does not include "
        "the uncertainty of r or k."],
        [f"{cor}; f_{{c}} = {fmt_n(d['factor_corrected'])} (published factor), k = {k:.1f}"])
    lod = ("Limits of detection LOD_{π}: the EPG detected with probability π (0.5 or 0.95) in a single "
           "examination", [
        "Entered profiles: LOD_{π} = f × m_{π}(k) / r, with m_{π}(k) = "
        f"k[(1{NB}−{NB}π)^{{−1/k}}{NB}−{NB}1].",
        "Calibrated profiles: the same model fitted to the raw counts.",
        "Built-in profiles: a detection curve with shape s, fitted to the published share of "
        "positive samples: "
        f"LOD_{{π}} = LOD50 × (−ln(1{NB}−{NB}π){NB}/{NB}ln{NB}2)^{{1/s}}."],
        [f"Built-in profile, fitted detection curve: LOD50 {d['lod50']:.0f} EPG, "
         f"LOD95 {d['lod95']:.0f} EPG"])
    return count, nominal, corrected, lod


def fig2(doc, wide):
    st = Style(wide)
    title, desc = title_desc(doc, 2, "Counting variants as a statistical model")
    variants, chamber = variant_model_data()
    count, nominal, corrected, lod = flow_data()
    p = profile_p()
    p_lines = ["p: share of the chamber's eggs on the two grids",
               f"p = (f_{{whole}} / f_{{grids}}) × (r_{{grids}} / r_{{whole}}) = {p:.4f} (E24)"]
    note = ("r and k: built-in profiles of *Toxocara canis* in dog faeces (E10a to E10d); "
            f"egg loss = 1 − r; volume read on the scale of the chamber ({par('chamber_ml')})")
    if wide:
        svg = Svg(1200, 10, "f2w", title, desc)
        m = st.m
        svg.text(m, 44, "A", st.fp, "fg-t", serif=True, weight=700)
        svg.text(m + 36, 44, "Counting variants as sampling fractions", st.fh, "fg-t", serif=True,
                 weight=600)
        # thumbnail of the two-cell chamber, pointing to P1
        tw_, th_ = chamber_thumb(svg, 1200 - m - 126, 18, 1.75)
        svg.text(1200 - m - 126 - 12, 40, "two-cell chamber:", st.fs, "fg-tm", anchor="end")
        svg.text(1200 - m - 126 - 12, 40 + st.fs * 1.3, "counting areas in P1, Fig. 2", st.fs, "fg-tm",
                 anchor="end")
        gap = 24
        cw = (1200 - 2 * m - 3 * gap) / 4
        top = 186
        area_n = max(len(wrap(v["area"], st.fs, cw - 2 * st.pad)) for v in variants)
        hmax = max(variant_card(None, st, 0, 0, cw, v, chamber, dry=True, area_n=area_n) for v in variants)
        xs = [m + i * (cw + gap) for i in range(4)]
        for x, v in zip(xs, variants):
            variant_card(svg, st, x, top, cw, v, chamber, area_n=area_n)
        c2 = xs[1] + cw / 2
        c3 = xs[2] + cw / 2
        svg.arrow([(c2, top - 4), (c2, top - 22), (c3, top - 22), (c3, top - 4)],
                  cls="fg-line", head="fg-mark-fill", size=8)
        svg.text((c2 + c3) / 2, top - 62, p_lines[0], st.fs, "fg-t", anchor="middle", weight=600)
        svg.text((c2 + c3) / 2, top - 36, p_lines[1], st.fs, "fg-t", anchor="middle", weight=600)
        y = svg.para(m, top + hmax + 34, note, st.fs, 1200 - 2 * m, "fg-tm")
        # panel B: from count to estimate
        yb = y + 64
        svg.text(m, yb, "B", st.fp, "fg-t", serif=True, weight=700)
        svg.text(m + 36, yb, "From count to estimate and interval", st.fh, "fg-t", serif=True, weight=600)
        top_b = yb + 34
        cw0 = 300
        g2 = 110
        bx = m + cw0 + g2
        bw = 1200 - m - bx
        h_nom = flow_box(None, st, 0, 0, bw, *nominal, dry=True)
        h_cor = flow_box(None, st, 0, 0, bw, *corrected, dry=True)
        vgap = 24
        h_cnt = flow_box(svg, st, m, top_b, cw0, *count)
        flow_box(svg, st, bx, top_b, bw, *nominal, cls="fg-box-acc")
        y_cor = top_b + h_nom + vgap
        flow_box(svg, st, bx, y_cor, bw, *corrected, cls="fg-box-acc")
        # both estimates start from the count: N × f and N × f_c
        y1 = top_b + 46
        y2 = min(top_b + h_cnt - 40, y1 + 60)
        xm = m + cw0 + 28
        svg.arrow([(m + cw0 + 4, y1), (bx - 4, y1)])
        svg.text((xm + bx) / 2, y1 - 12, "× f", st.f, "fg-ta", anchor="middle", weight=600)
        svg.arrow([(m + cw0 + 4, y2), (xm, y2), (xm, y_cor + 46), (bx - 4, y_cor + 46)])
        svg.text((xm + bx) / 2, y_cor + 46 - 12, "× f_{c}", st.f, "fg-ta", anchor="middle", weight=600)
        # limits of detection: a property of the method profile, not of the count
        ly = top_b + h_nom + vgap + h_cor + 32
        hl = flow_box(svg, st, m, ly, 1200 - 2 * m, *lod, cls="fg-box-soft")
        svg.h = ly + hl + m
        return svg
    # narrow
    svg = Svg(600, 10, "f2n", title, desc)
    m = st.m
    w = 600 - 2 * m
    svg.text(m, 46, "A", st.fp, "fg-t", serif=True, weight=700)
    y = svg.para(m + 44, 46, "Counting variants as sampling fractions", st.fh, w - 90, "fg-t", serif=True,
                 weight=600)
    tw_, th_ = chamber_thumb(svg, m, y + 24, 1.9)
    svg.text(m + tw_ + 16, y + 24 + th_ / 2 - 4, "two-cell chamber:", st.fs, "fg-tm")
    svg.text(m + tw_ + 16, y + 24 + th_ / 2 + st.fs * 1.1, "areas in P1, Fig. 2", st.fs, "fg-tm")
    y = y + 24 + th_ + 30
    for i, v in enumerate(variants):
        h = variant_card(svg, st, m, y, w, v, chamber)
        y += h + 16
        if i == 1:
            y = svg.para(m, y + st.fs, p_lines[0], st.fs, w, "fg-t", weight=600)
            y = svg.para(m, y + st.fs + 8, p_lines[1], st.fs, w, "fg-t", weight=600) + 24
    y = svg.para(m, y + st.fs, note, st.fs, w, "fg-tm") + 56
    svg.text(m, y, "B", st.fp, "fg-t", serif=True, weight=700)
    y = svg.para(m + 44, y, "From count to estimate and interval", st.fh, w - 90, "fg-t", serif=True,
                 weight=600) + 26
    # both estimates start from the count: a trunk on the left feeds the two boxes,
    # whose titles carry the factor (N × f, N × f_c)
    h = flow_box(svg, st, m, y, w, *count)
    y += h
    y_count = y
    x_line = m + 16
    ind = 44
    ends = []
    y += 30
    for b in (nominal, corrected):
        h = flow_box(svg, st, m + ind, y, w - ind, *b, cls="fg-box-acc")
        ends.append(y + 46)
        y += h + 24
    svg.arrow([(x_line, y_count + 2), (x_line, ends[0]), (m + ind - 4, ends[0])])
    svg.arrow([(x_line, ends[0]), (x_line, ends[1]), (m + ind - 4, ends[1])])
    y += 16
    h = flow_box(svg, st, m, y, w, *lod, cls="fg-box-soft")
    svg.h = y + h + m
    return svg


# ====================================================================== figure 3
def stage_box(svg, st, x, y, w, name, what, fac, dry=False, height=None):
    """Box of one reading stage; returns its height."""
    lines = wrap(what, st.f + 1, w - 32)
    h = height or 18 + st.fs + 10 + len(lines) * (st.f + 1) * 1.25 + 8 + st.fs + 16
    if dry:
        return h
    svg.rect(x, y, w, h, "fg-box-acc", rx=12)
    yy = y + 18 + st.fs * 0.85
    svg.text(x + 16, yy, name, st.fs, "fg-ta", weight=600)
    yy += 10
    for line in lines:
        yy += (st.f + 1) * 1.25
        svg.text(x + 16, yy, line, st.f + 1, "fg-t", weight=600)
    svg.text(x + 16, yy + 8 + st.fs, fac, st.fs, "fg-t2", mono=True)
    return h


def fig3(doc, wide):
    st = Style(wide)
    data = sequential_data()
    f1, f2, f3 = (fmt_n(v) for v in data["factors"])
    p = data["p"]
    title, desc = title_desc(doc, 3, "Sequential reading flow")
    stages = [("Stage 1", "Read the two grids", f"factor {f1}"),
              ("Stage 2", "Read the whole chamber", f"factor {f2}"),
              ("Stage 3", "Read a flotation slide", f"factor {f3}")]
    records = {}
    for call, rec in zip(data["calls"], data["records"]):
        records[call[:2]] = rec

    def rec_text(key):
        r = records[key]
        if len(r) == 4:
            est, lo, hi, stored = r
            return f"EPG {est} (95% CI {lo} to {hi}); stored as {fmt_n(stored)}"
        est, lo, hi = r
        return f"EPG {est} (95% CI {lo} to {hi})"

    examples = {0: [("3 eggs on the grids", rec_text((1, 3)))],
                1: [("grids empty, 5 eggs in the chamber", rec_text(("whole_chamber", 5))),
                    ("grids empty, 12 eggs in the chamber", rec_text((2, 12)))],
                3: [("no eggs at any stage", rec_text((0, 0)))]}
    side = (f"The interval uses the zeros of the earlier stages, so it is not biased by the "
            f"stopping rule. The grids see a share p of the eggs of the same chamber filling; "
            f"p = {p:.4f} for *A. suum* in pig faeces (built-in profiles).")
    if wide:
        gap = 32
        colw = (1200 - 2 * st.m - 3 * gap) / 4
        xs = [st.m + i * (colw + gap) for i in range(4)]
        svg = Svg(1200, 10, "f3w", title, desc)
        y_stage = st.m
        stage_h = max(stage_box(None, st, 0, 0, colw, *s, dry=True) for s in stages)
        dia_y = y_stage + stage_h + 78
        rec_y = dia_y + 96
        rec_texts = [f"Stop. Record stage {i + 1} and the count" for i in range(3)]
        rec_h = max(node(None, st, 0, 0, colw, t, dry=True) for t in rec_texts + ["Negative. Record stage 0"])
        for i, (name, what, fac) in enumerate(stages):
            x = xs[i]
            stage_box(svg, st, x, y_stage, colw, name, what, fac, height=stage_h)
            cx = x + colw / 2
            svg.arrow([(cx, y_stage + stage_h + 2), (cx, dia_y - 38)])
            d = f"M{fmt_n(cx)} {fmt_n(dia_y - 36)} L{fmt_n(cx + 92)} {fmt_n(dia_y)} L{fmt_n(cx)} {fmt_n(dia_y + 36)} L{fmt_n(cx - 92)} {fmt_n(dia_y)} Z"
            svg.path(d, "fg-box")
            svg.text(cx, dia_y + 7, "eggs seen?", st.fs, "fg-t", anchor="middle", weight=600)
            svg.arrow([(cx, dia_y + 38), (cx, rec_y - 2)])
            svg.text(cx + 10, dia_y + 66, "yes", st.fs, "fg-ta", weight=600)
            node(svg, st, x, rec_y, colw, rec_texts[i])
            nx = xs[i + 1]
            if i < 2:
                svg.arrow([(cx + 94, dia_y), (x + colw + gap / 2, dia_y),
                           (x + colw + gap / 2, y_stage + stage_h / 2), (nx - 2, y_stage + stage_h / 2)])
            else:
                svg.arrow([(cx + 94, dia_y), (nx + colw / 2, dia_y), (nx + colw / 2, rec_y - 2)])
            svg.text(cx + 100, dia_y - 12, "no", st.fs, "fg-ta", weight=600)
        node(svg, st, xs[3], rec_y, colw, "Negative. Record stage 0", cls="fg-box-dash")
        # examples
        ey = rec_y + rec_h + 70
        svg.text(st.m, ey - 20, "Examples: EPG and exact interval from the record "
                                "(*A. suum*, pig faeces)", st.f, "fg-t2", weight=600)
        bottom = ey
        for col, items in examples.items():
            y = ey
            svg.line(xs[col] + colw / 2, rec_y + rec_h, xs[col] + colw / 2, ey - 46, "fg-thin")
            for head, body in items:
                h = node(svg, st, xs[col], y, colw, head, body, cls="fg-box-ex", body_cls="fg-t")
                y += h + 14
            bottom = max(bottom, y)
        h = node(svg, st, xs[2], ey, colw, "Why the zeros count", side, cls="fg-box-soft")
        svg.h = max(bottom, ey + h) + st.m
        return svg
    # narrow
    svg = Svg(600, 10, "f3n", title, desc)
    w = 600 - 2 * st.m
    y = st.m
    pill_w = 176
    rec_x = st.m + pill_w + 56
    rec_w = 600 - st.m - rec_x
    for i, (name, what, fac) in enumerate(stages):
        y += stage_box(svg, st, st.m, y, w, name, what, fac)
        svg.arrow([(st.m + pill_w / 2, y + 2), (st.m + pill_w / 2, y + 36)])
        y += 38
        svg.rect(st.m, y, pill_w, 64, "fg-box", rx=32)
        svg.text(st.m + pill_w / 2, y + 41, "eggs seen?", st.fs, "fg-t", anchor="middle", weight=600)
        svg.arrow([(st.m + pill_w, y + 32), (rec_x - 2, y + 32)])
        svg.text(st.m + pill_w + 10, y + 20, "yes", st.fs, "fg-ta", weight=600)
        hrec = node(svg, st, rec_x, y, rec_w, f"Stop. Record stage {i + 1} and the count")
        yy = y + max(64, hrec) + 12
        for head, body in examples.get(i, []):
            h = node(svg, st, rec_x, yy, rec_w, head, body, cls="fg-box-ex", body_cls="fg-t")
            yy += h + 12
        svg.arrow([(st.m + pill_w / 2, y + 66), (st.m + pill_w / 2, yy + 30)])
        svg.text(st.m + pill_w / 2 + 14, yy + 6, "no", st.fs, "fg-ta", weight=600)
        y = yy + 34
    y += node(svg, st, st.m, y, w, "Negative. Record stage 0", cls="fg-box-dash") + 12
    for head, body in examples[3]:
        y += node(svg, st, st.m, y, w, head, body, cls="fg-box-ex", body_cls="fg-t") + 30
    h = node(svg, st, st.m, y, w, "Why the zeros count", side, cls="fg-box-soft")
    svg.h = y + h + st.m
    return svg


# ====================================================================== figure 4
def decision_rows(doc):
    guide = (doc or {}).get("decision_guide", {})
    rows = guide.get("rows", []) if isinstance(guide, dict) else guide
    if not rows:
        raise FigureError("protocol.toml has no [decision_guide] rows for figure 4")
    return rows


def section_titles(doc):
    return {str(s.get("id")): s.get("title", "") for s in (doc or {}).get("section", [])}


def wrap_mono(text, size, width):
    per = max(8, int(width / (size * 0.6)))
    lines = []
    cur = ""
    for word in text.split(" "):
        cand = word if not cur else cur + " " + word
        if cur and len(cand) > per:
            lines.append(cur)
            cur = word
        else:
            cur = cand
    if cur:
        lines.append(cur)
    out = []
    for line in lines:
        while len(line) > per:
            out.append(line[:per])
            line = line[per:]
        out.append(line)
    return out


def leaf_texts(r):
    cmd = plain(str(r.get("command", ""))).replace("`", "")
    anchor = str(r.get("anchor", ""))
    anchor = anchor.split("#")[-1] if "#" in anchor else anchor
    steps = str(r.get("steps", r.get("step", "")))
    label = "steps " if ("," in steps or " to " in steps) else "step "
    return (plain(str(r.get("question", ""))).replace("`", ""), plain(str(r.get("task", ""))),
            cmd, anchor, label + steps)


def task_box(svg, st, x, y, w, task, cmd, anchor, steps, dry=False):
    fs = st.fs
    ms = st.fs
    lines = wrap_mono(cmd, ms, w - 28)
    h = 14 + (st.f + 1) + 8 + len(lines) * ms * 1.42 + 8 + fs * 1.4 + 6
    if dry:
        return h
    svg.rect(x, y, w, h, "fg-box", rx=10)
    yy = y + 14 + st.f
    svg.text(x + 14, yy, task, st.f, "fg-t", weight=600)
    yy += 10
    for line in lines:
        yy += ms * 1.42
        svg.text(x + 14, yy, line, ms, "fg-t2", mono=True)
    yy += fs * 1.4 + 4
    if anchor:
        svg.text(x + 14, yy, "#" + anchor, fs, "fg-ta", mono=True)
    svg.text(x + w - 14, yy, steps, fs, "fg-tm", anchor="end")
    return h


def grouped_rows(doc):
    groups = {}
    for r in decision_rows(doc):
        steps = str(r.get("steps", r.get("step", "")))
        m = re.search(r"[A-G]", steps)
        groups.setdefault(m.group(0) if m else "?", []).append(r)
    return [(k, groups[k]) for k in sorted(groups)]


def fig4(doc, wide):
    st = Style(wide)
    groups = grouped_rows(doc)
    titles = section_titles(doc)
    title, desc = title_desc(doc, 4, "Decision tree from question to task")
    if wide:
        xr, root_w = st.m, 196
        xg, grp_w = xr + root_w + 40, 214
        xq, q_w = xg + grp_w + 40, 300
        xt = xq + q_w + 34
        t_w = 1200 - st.m - xt
        y = st.m
        layout = []
        for letter, items in groups:
            leaves = []
            for r in items:
                q, task, cmd, anchor, steps = leaf_texts(r)
                hq = len(wrap(q, st.f, q_w - 28)) * st.f * 1.32 + 28
                ht = task_box(None, st, 0, 0, t_w, task, cmd, anchor, steps, dry=True)
                h = max(hq, ht)
                leaves.append((y, h, q, task, cmd, anchor, steps))
                y += h + 12
            layout.append((letter, leaves))
            y += 18
        H = y - 18 + st.m
        svg = Svg(1200, H, "f4w", title, desc)
        mid_all = (layout[0][1][0][0] + layout[-1][1][-1][0] + layout[-1][1][-1][1]) / 2
        root_lines = wrap("What do you need to know?", st.fh, root_w - 36, serif=True)
        rh = len(root_lines) * st.fh * 1.25 + 34
        svg.rect(xr, mid_all - rh / 2, root_w, rh, "fg-box-acc", rx=12)
        for i, line in enumerate(root_lines):
            svg.text(xr + 18, mid_all - rh / 2 + 17 + st.fh * 0.9 + i * st.fh * 1.25, line, st.fh,
                     "fg-t", serif=True, weight=600)
        for letter, leaves in layout:
            top = leaves[0][0]
            bottom = leaves[-1][0] + leaves[-1][1]
            gmid = (top + bottom) / 2
            gname = plain(titles.get(letter, ""))
            glines = wrap(gname, st.f, grp_w - 76)
            gh = max(len(glines) * st.f * 1.3 + 26, 56)
            svg.rect(xg, gmid - gh / 2, grp_w, gh, "fg-box", rx=10)
            svg.circle(xg + 24, gmid, 15, "fg-fill-acc")
            svg.text(xg + 24, gmid + 6, letter, st.f, "fg-ton", anchor="middle", serif=True, weight=700)
            ty = gmid - (len(glines) - 1) * st.f * 1.3 / 2 + st.f * 0.35
            for i, line in enumerate(glines):
                svg.text(xg + 50, ty + i * st.f * 1.3, line, st.f, "fg-t", weight=600)
            svg.arrow([(xr + root_w, mid_all), (xr + root_w + 20, mid_all), (xr + root_w + 20, gmid),
                       (xg - 2, gmid)])
            for (y0, h, q, task, cmd, anchor, steps) in leaves:
                cy = y0 + h / 2
                svg.arrow([(xg + grp_w, gmid), (xg + grp_w + 20, gmid), (xg + grp_w + 20, cy),
                           (xq - 2, cy)])
                svg.rect(xq, y0, q_w, h, "fg-box-soft", rx=10)
                lines = wrap(q, st.f, q_w - 28)
                ty = cy - (len(lines) - 1) * st.f * 1.32 / 2 + st.f * 0.35
                for i, line in enumerate(lines):
                    svg.text(xq + 14, ty + i * st.f * 1.32, line, st.f, "fg-t")
                svg.arrow([(xq + q_w, cy), (xt - 2, cy)])
                hb = task_box(None, st, 0, 0, t_w, task, cmd, anchor, steps, dry=True)
                task_box(svg, st, xt, y0 + (h - hb) / 2, t_w, task, cmd, anchor, steps)
        return svg
    svg = Svg(600, 10, "f4n", title, desc)
    w = 600 - 2 * st.m
    y = st.m
    svg.rect(st.m, y, w, 72, "fg-box-acc", rx=12)
    svg.text(st.m + 20, y + 47, "What do you need to know?", st.fh, "fg-t", serif=True, weight=600)
    y += 72
    for letter, items in groups:
        svg.arrow([(st.m + 30, y + 2), (st.m + 30, y + 36)])
        y += 38
        gname = plain(titles.get(letter, ""))
        glines = wrap(gname, st.f, w - 80)
        gh = max(len(glines) * st.f * 1.3 + 30, 64)
        svg.rect(st.m, y, w, gh, "fg-box", rx=10)
        svg.circle(st.m + 30, y + gh / 2, 19, "fg-fill-acc")
        svg.text(st.m + 30, y + gh / 2 + 8, letter, st.f, "fg-ton", anchor="middle", serif=True, weight=700)
        ty = y + gh / 2 - (len(glines) - 1) * st.f * 1.3 / 2 + st.f * 0.35
        for i, line in enumerate(glines):
            svg.text(st.m + 62, ty + i * st.f * 1.3, line, st.f, "fg-t", weight=600)
        y += gh
        for r in items:
            q, task, cmd, anchor, steps = leaf_texts(r)
            qlines = wrap(q, st.fs, w - 88)
            hq = len(qlines) * st.fs * 1.35 + 18
            ht = task_box(None, st, 0, 0, w - 76, task, cmd, anchor, steps, dry=True)
            h = hq + ht + 16
            svg.arrow([(st.m + 30, y + 2), (st.m + 30, y + 30), (st.m + 48, y + 30)])
            svg.rect(st.m + 50, y + 12, w - 50, h, "fg-box-soft", rx=10)
            ty = y + 12 + st.fs + 10
            for line in qlines:
                svg.text(st.m + 64, ty, line, st.fs, "fg-t")
                ty += st.fs * 1.35
            task_box(svg, st, st.m + 62, y + 12 + hq + 2, w - 76, task, cmd, anchor, steps)
            y += h + 18
    svg.h = y + st.m
    return svg


# ====================================================================== axes
def log_ticks(lo, hi):
    ticks = []
    for d in range(int(math.floor(math.log10(lo))) - 1, int(math.ceil(math.log10(hi))) + 1):
        for s in (1, 2, 5):
            v = s * 10 ** d
            if lo <= v <= hi:
                ticks.append(v)
    return ticks


def log_bounds(values):
    lo = min(values)
    hi = max(values)
    b_lo = 10 ** math.floor(math.log10(lo))
    for s in (2, 5):
        if s * 10 ** math.floor(math.log10(lo)) <= lo:
            b_lo = s * 10 ** math.floor(math.log10(lo))
    b_hi = 10 ** math.ceil(math.log10(hi))
    for s in (5, 2, 1):
        c = s * 10 ** math.floor(math.log10(hi))
        if c >= hi:
            b_hi = c
    return b_lo, b_hi


def tick_label(v):
    return fmt_n(v) if v >= 1 else f"{v:g}"


def x_axis(svg, st, scale, plot_l, plot_r, top, axis_y, label, ticks, pct=False):
    for t in ticks:
        x = scale(t)
        svg.line(x, top, x, axis_y, "fg-grid")
        svg.text(x, axis_y + st.fs + 8, tick_label(t) + ("%" if pct else ""), st.fs, "fg-tm",
                 anchor="middle")
    svg.line(plot_l, axis_y, plot_r, axis_y, "fg-axis")
    if label:
        svg.text((plot_l + plot_r) / 2, axis_y + 2 * st.fs + 22, label, st.fs, "fg-t2", anchor="middle")


def interval(svg, x_lo, x_hi, y, x_est=None, emph=False, open_hi=False, plot_r=None):
    svg.line(x_lo, y, x_hi, y, "fg-ci")
    svg.line(x_lo, y - 7, x_lo, y + 7, "fg-cap")
    if open_hi:
        svg.path(f"M{fmt_n(plot_r + 1)} {fmt_n(y - 7)} L{fmt_n(plot_r + 10)} {fmt_n(y)} "
                 f"L{fmt_n(plot_r + 1)} {fmt_n(y + 7)} Z", "fg-open")
    else:
        svg.line(x_hi, y - 7, x_hi, y + 7, "fg-cap")
    if x_est is not None:
        svg.circle(x_est, y, 7 if emph else 6, "fg-pt")


# ====================================================================== figure 5
def fig5(doc, wide):
    st = Style(wide)
    d = read_json("E04.json")
    title, desc = title_desc(doc, 5, "Example result: interval plot")
    rows = [
        ("Nominal EPG", f"count {d['total_count']} × factor {fmt_n(d['factor_nominal'])}; "
                        "exact Poisson 95% CI",
         d["epg_nominal"], d["epg_nominal_ci"], 1),
        ("Corrected EPG", f"{d['correction_source']} {fmt_n(d['factor_corrected'])}; "
                          f"95% CI includes k = {d['dispersion_k']:.1f}",
         d["epg_corrected"], d["epg_corrected_ci"], 0),
    ]
    marks = [("LOD50", d["lod50"], "fg-ref1"), ("LOD95", d["lod95"], "fg-ref2")]
    values = [v for r in rows for v in (r[2], *r[3])] + [m[1] for m in marks]
    lo, hi = log_bounds(values)
    W = st.W
    label_w = 300 if wide else 0
    plot_l = st.m + label_w + (16 if wide else 8)
    plot_r = W - st.m - 14
    top = 70 if wide else 96
    row_h = 120 if wide else 200
    axis_y = top + len(rows) * row_h
    H = axis_y + 2 * st.fs + 60
    svg = Svg(W, H, "f5w" if wide else "f5n", title, desc)
    scale = lambda v: plot_l + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (plot_r - plot_l)  # noqa: E731
    x_axis(svg, st, scale, plot_l, plot_r, top - 8, axis_y, "EPG (log scale)", log_ticks(lo, hi))
    # reference lines and their labels
    for i, (name, v, cls) in enumerate(marks):
        x = scale(v)
        svg.line(x, top - 30, x, axis_y, cls)
        label = f"{name} {v:.0f} EPG"
        if wide:
            svg.text(x + (8 if i == 0 else -8), top - 36, label, st.fs, "fg-t2 fg-halo",
                     anchor="start" if i == 0 else "end", weight=600)
        else:
            svg.text(x + 8, top - 36, label, st.fs, "fg-t2 fg-halo", weight=600)
    for i, (name, sub, est, ci, dec) in enumerate(rows):
        y0 = top + i * row_h
        yb = y0 + (row_h / 2 + 8 if wide else row_h - 50)
        if wide:
            svg.text(st.m, yb - 14, name, st.f + 1, "fg-t", weight=600)
            svg.para(st.m, yb + 10, sub, st.fs, label_w, "fg-tm")
        else:
            band = 12 + st.f + 10 + len(wrap(sub, st.fs, W - 2 * st.m)) * st.fs * 1.32
            svg.rect(0, y0 + 2, W, band, "fg-bg")
            svg.text(st.m, y0 + 30, name, st.f, "fg-t", weight=600)
            svg.para(st.m, y0 + 64, sub, st.fs, W - 2 * st.m, "fg-tm")
        xl, xh, xe = scale(ci[0]), scale(ci[1]), scale(est)
        interval(svg, xl, xh, yb, xe, emph=(i == 1))
        svg.text(xe, yb - 16, f"{est:.0f}", st.f, "fg-t fg-halo", anchor="middle", weight=650)
        fmt = f"{{:.{dec}f}}"
        svg.text(xl, yb + st.fs + 14, fmt.format(ci[0]), st.fs, "fg-tm fg-halo", anchor="middle")
        svg.text(xh, yb + st.fs + 14, fmt.format(ci[1]), st.fs, "fg-tm fg-halo", anchor="middle")
    return svg


# ====================================================================== figure 6
VARIANT_NAMES = [("E08h", "one grid", "square"), ("E08i", "two grids", "triangle"),
                 ("E08j", "whole chamber", "circle"), ("E08k", "flotation slide", "diamond")]


def marker(svg, shape, x, y, r, filled=True):
    cls = "fg-mark-fill" if filled else "fg-mark"
    if shape == "circle":
        svg.circle(x, y, r, cls)
    elif shape == "square":
        svg.rect(x - r, y - r, 2 * r, 2 * r, cls)
    elif shape == "triangle":
        svg.path(f"M{fmt_n(x)} {fmt_n(y - r * 1.2)} L{fmt_n(x + r * 1.15)} {fmt_n(y + r * 0.8)} "
                 f"L{fmt_n(x - r * 1.15)} {fmt_n(y + r * 0.8)} Z", cls)
    else:
        svg.path(f"M{fmt_n(x)} {fmt_n(y - r * 1.3)} L{fmt_n(x + r * 1.1)} {fmt_n(y)} "
                 f"L{fmt_n(x)} {fmt_n(y + r * 1.3)} L{fmt_n(x - r * 1.1)} {fmt_n(y)} Z", cls)


def fig6(doc, wide):
    st = Style(wide)
    pts = [parse_lod(read_output(f"E08{c}.txt"))[0] for c in "abcdefg"]
    var = []
    for eid, name, shape in VARIANT_NAMES:
        two = parse_lod(read_output(f"{eid}.txt"))
        var.append((name, shape, two))
    title, desc = title_desc(doc, 6, "Example result: detection curve")
    values = [v for q in pts for v in (q["est"], q["lo"], q["hi"]) if v]
    values += [q["est"] for _, _, two in var for q in two]
    lo, hi = log_bounds(values)
    W = st.W
    plot_l = st.m + (74 if wide else 104)
    plot_r = W - st.m - 10
    # narrow: six legend lines of which one may wrap
    legend_h = 116 if wide else 7 * (st.fs * 1.32 + 14) + 40
    top = st.m + legend_h
    plot_h = 400 if wide else 520
    axis_y = top + plot_h
    H = axis_y + 2 * st.fs + 70
    svg = Svg(W, H, "f6w" if wide else "f6n", title, desc)
    X = lambda v: plot_l + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (plot_r - plot_l)  # noqa: E731
    Y = lambda p: axis_y - p * plot_h  # noqa: E731
    ticks = log_ticks(lo, hi)
    if not wide:
        ticks = [t for t in ticks if abs(math.log10(t) - round(math.log10(t))) < 1e-9]
    x_axis(svg, st, X, plot_l, plot_r, top, axis_y, "EPG (log scale)", ticks)
    for p in (0.25, 0.5, 0.75, 1.0):
        svg.line(plot_l, Y(p), plot_r, Y(p), "fg-grid")
    for p in ((0, 0.25, 0.5, 0.75, 1.0) if wide else (0.25, 0.5, 0.75, 1.0)):
        svg.text(plot_l - 10, Y(p) + 5, f"{p:g}", st.fs, "fg-tm", anchor="end")
    yl = (top + axis_y) / 2
    svg.add(f'<text x="{fmt_n(st.m + 4)}" y="{fmt_n(yl)}" font-size="{st.fs}" text-anchor="middle" '
            f'transform="rotate(-90 {fmt_n(st.m + 4)} {fmt_n(yl)})" class="fg-t2">'
            f'Probability of detection</text>')
    # curve: whole chamber, A. suum in pig faeces
    for q in pts:
        y = Y(q["p"])
        svg.line(X(q["lo"]), y, X(q["hi"]), y, "fg-ci")
        svg.line(X(q["lo"]), y - 5, X(q["lo"]), y + 5, "fg-cap")
        svg.line(X(q["hi"]), y - 5, X(q["hi"]), y + 5, "fg-cap")
    svg.path("M" + " L".join(f"{fmt_n(X(q['est']))} {fmt_n(Y(q['p']))}" for q in pts), "fg-curve")
    for q in pts:
        svg.circle(X(q["est"]), Y(q["p"]), 6, "fg-pt")
    # variant markers at 0.5 and 0.95
    for name, shape, two in var:
        for q in two:
            marker(svg, shape, X(q["est"]), Y(q["p"]), 7.5 if wide else 9, filled=not q["extrapolated"])
    # legend
    lx = st.m
    ly = st.m + 18
    items = [("curve", "whole chamber: estimate and 95% CI")]
    items += [(shape, f"LOD50 and LOD95, {name}") for name, shape, _ in var]
    items.append(("open", "open symbol: extrapolated value"))
    cols = 2 if wide else 1
    colw = (W - 2 * st.m) / cols
    for i, (kind, text) in enumerate(items):
        cx = lx + (i % cols) * colw if wide else lx
        cy = ly + (i // cols) * (st.fs + 12) if wide else ly
        if kind == "curve":
            svg.line(cx, cy - 5, cx + 34, cy - 5, "fg-curve")
            svg.circle(cx + 17, cy - 5, 5.5, "fg-pt")
        elif kind == "open":
            marker(svg, "circle", cx + 17, cy - 5, 6.5, filled=False)
        else:
            marker(svg, kind, cx + 17, cy - 5, 6.5)
        if wide:
            svg.text(cx + 46, cy, text, st.fs, "fg-t2")
        else:
            ly = svg.para(cx + 46, cy, text, st.fs, W - 2 * st.m - 46, "fg-t2") + st.fs + 12
    # label the two whole-chamber limits
    for q in pts:
        if q["p"] in (0.5, 0.95):
            name = "LOD50" if q["p"] == 0.5 else "LOD95"
            svg.text(X(q["est"]) - 14, Y(q["p"]) - 12, f"{name} {q['est_text']}", st.fs,
                     "fg-t fg-halo", anchor="end", weight=600)
    return svg


# ====================================================================== figure 7
def fig7(doc, wide):
    st = Style(wide)
    d = read_json("E16.json")
    text15 = read_output("E15.txt")
    m = re.search(r"infected \(any eggs\): at least ([\d.]+)%", text15)
    if not m:
        raise FigureError("E15.txt: no line 'infected (any eggs): at least'")
    least = float(m.group(1))
    agg = d["aggregation"]
    title, desc = title_desc(doc, 7, "Example result: herd")
    ap = d["apparent_prevalence"]
    apci = d["apparent_prevalence_ci"]
    rows = [("Positive animals", "apparent prevalence, exact 95% CI", "ci",
             (ap * 100, apci[0] * 100, apci[1] * 100), False)]
    rows.append(("Infected (any eggs)", "without assumptions: at least", "band",
                 (least, 100.0), True))
    rows.append(("", "gamma model", "ci", (agg["prevalence"] * 100, agg["prevalence_ci"][0] * 100,
                                          agg["prevalence_ci"][1] * 100), False))
    gamma = {a["threshold"]: a for a in agg["above"]}
    for a in d["above"]:
        t = a["threshold"]
        rows.append((f"True EPG ≥ {fmt_n(t)}", "without assumptions", "band",
                     (a["lower"] * 100, a["upper"] * 100), False))
        g = gamma[t]
        rows.append(("", "gamma model", "ci", (g["estimate"] * 100, g["ci"][0] * 100, g["ci"][1] * 100),
                     False))
    W = st.W
    label_w = 330 if wide else 0
    plot_l = st.m + label_w + (12 if wide else 6)
    plot_r = W - st.m - 22
    legend_h = 84 if wide else 260
    top = st.m + legend_h + 20
    row_h = 76 if wide else 156
    extra = [0 if wide or not r[0] else st.fs * 1.3 for r in rows]
    y0s = []
    acc = top
    for e in extra:
        y0s.append(acc)
        acc += row_h + e
    axis_y = acc + 26
    mean = d["mean"]
    panel_b = axis_y + 2 * st.fs + 70
    b_row = 96 if wide else 130
    b_axis = panel_b + 40 + b_row
    H = b_axis + 2 * st.fs + 60
    svg = Svg(W, H, "f7w" if wide else "f7n", title, desc)
    X = lambda v: plot_l + v / 100 * (plot_r - plot_l)  # noqa: E731

    def end_label(x, y, text, cls="fg-tm fg-halo", weight=None):
        """A label centred at x, kept inside the drawing."""
        w = tw(text, st.fs)
        if x - w / 2 < 4:
            svg.text(4, y, text, st.fs, cls, weight=weight)
        elif x + w / 2 > W - 4:
            svg.text(W - 4, y, text, st.fs, cls, anchor="end", weight=weight)
        else:
            svg.text(x, y, text, st.fs, cls, anchor="middle", weight=weight)
    svg.text(st.m, st.m + st.fp - 6, "A", st.fp, "fg-t", serif=True, weight=700)
    svg.text(st.m + (34 if wide else 42), st.m + st.fp - 6, "Share of animals" if wide else "Animals",
             st.fh, "fg-t", serif=True, weight=600)
    # legend
    ly = st.m + st.fp + (26 if wide else 44)
    fill = svg.hatch()
    legend = [("band", "range without assumptions about the EPG distribution (95%)"),
              ("ci", "estimate and 95% interval (exact binomial, or gamma aggregation model)")]
    y = ly
    for kind, text in legend:
        if kind == "band":
            svg.add(f'<rect x="{st.m}" y="{fmt_n(y - 14)}" width="38" height="16" fill="{fill}"/>')
            svg.rect(st.m, y - 14, 38, 16, "fg-band")
        else:
            svg.line(st.m, y - 6, st.m + 38, y - 6, "fg-ci")
            svg.circle(st.m + 19, y - 6, 6, "fg-pt")
        y = svg.para(st.m + 52, y, text, st.fs, W - 2 * st.m - 60, "fg-t2") + st.fs + 10
    x_axis(svg, st, X, plot_l, plot_r, top - 6, axis_y, "Animals (%)", [0, 25, 50, 75, 100], pct=True)
    for i, (name, sub, kind, vals, open_hi) in enumerate(rows):
        y0 = y0s[i]
        yb = y0 + (row_h / 2 + 4 if wide else 96 + extra[i])
        if wide:
            if name:
                svg.text(st.m, yb - 6, name, st.f, "fg-t", weight=600)
                svg.text(st.m, yb + 16, sub, st.fs, "fg-tm")
            else:
                svg.text(st.m, yb + 5, sub, st.fs, "fg-tm")
        else:
            if name:
                svg.text(st.m, y0 + 30, name, st.fs, "fg-t", weight=600)
                svg.text(st.m, y0 + 30 + st.fs * 1.3, sub, st.fs, "fg-tm")
            else:
                svg.text(st.m, y0 + 30, sub, st.fs, "fg-tm")
        if kind == "band":
            a, b = vals
            xa, xb = X(a), X(b)
            svg.add(f'<rect x="{fmt_n(xa)}" y="{fmt_n(yb - 8)}" width="{fmt_n(max(2, xb - xa))}" '
                    f'height="16" fill="{fill}"/>')
            if open_hi:
                svg.path(f"M{fmt_n(xb + 4)} {fmt_n(yb - 8)} H{fmt_n(xa)} V{fmt_n(yb + 8)} H{fmt_n(xb + 4)}",
                         "fg-band")
                svg.path(f"M{fmt_n(plot_r + 2)} {fmt_n(yb - 7)} L{fmt_n(plot_r + 11)} {fmt_n(yb)} "
                         f"L{fmt_n(plot_r + 2)} {fmt_n(yb + 7)} Z", "fg-open")
                end_label(xa, yb + st.fs + 14, f"{a:.1f}%")
                svg.text(xb - 4, yb - 14, "no upper limit", st.fs, "fg-tm fg-halo", anchor="end")
            else:
                svg.rect(xa, yb - 8, max(2, xb - xa), 16, "fg-band")
                end_label(xa, yb + st.fs + 14, f"{a:.1f}%")
                end_label(xb, yb + st.fs + 14, f"{b:.1f}%")
        else:
            est, a, b = vals
            interval(svg, X(a), X(b), yb, X(est))
            svg.text(X(est), yb - 14, f"{est:.1f}%", st.fs, "fg-t fg-halo", anchor="middle", weight=650)
            end_label(X(a), yb + st.fs + 14, f"{a:.1f}%")
            if X(b) - X(a) > 70:
                end_label(X(b), yb + st.fs + 14, f"{b:.1f}%")
    # panel B: mean EPG
    svg.text(st.m, panel_b, "B", st.fp, "fg-t", serif=True, weight=700)
    if wide:
        svg.text(st.m + 34, panel_b, "Mean EPG of the herd, corrected for egg loss", st.fh,
                 "fg-t", serif=True, weight=600)
    else:
        svg.text(st.m + 40, panel_b, "Mean EPG of the herd", st.fh, "fg-t", serif=True, weight=600)
    vals = [mean["mean_epg"], *mean["ci"]]
    lo, hi = log_bounds(vals)
    XB = lambda v: plot_l + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (plot_r - plot_l)  # noqa: E731
    x_axis(svg, st, XB, plot_l, plot_r, panel_b + 30, b_axis, "EPG (log scale)", log_ticks(lo, hi))
    yb = panel_b + 40 + b_row / 2 + (0 if wide else 16)
    if wide:
        svg.text(st.m, yb - 6, "Mean EPG", st.f, "fg-t", weight=600)
        svg.text(st.m, yb + 16, f"factor {mean['factor']:.1f}, 95% CI", st.fs, "fg-tm")
    interval(svg, XB(mean["ci"][0]), XB(mean["ci"][1]), yb, XB(mean["mean_epg"]), emph=True)
    svg.text(XB(mean["mean_epg"]), yb - 14, f"{mean['mean_epg']:.0f}", st.f, "fg-t fg-halo", anchor="middle",
             weight=650)
    end_label(XB(mean["ci"][0]), yb + st.fs + 14, f"{mean['ci'][0]:.0f}")
    end_label(XB(mean["ci"][1]), yb + st.fs + 14, f"{mean['ci'][1]:.0f}")
    return svg


# ====================================================================== figure 8
def fig8(doc, wide):
    st = Style(wide)
    d = read_json("E22.json")
    seq = sequential_data()
    rows = d["rows"]
    title, desc = title_desc(doc, 8, "Sequential protocol detection")
    W = st.W
    plot_l = st.m + (64 if wide else 112)
    plot_r = W - st.m - 6
    legend_h = 150 if wide else 340
    top = st.m + legend_h
    plot_h = 380 if wide else 520
    axis_y = top + plot_h
    H = axis_y + 2 * st.fs + (70 if wide else 150)
    svg = Svg(W, H, "f8w" if wide else "f8n", title, desc)
    Y = lambda v: axis_y - v * plot_h  # noqa: E731
    n = len(rows)
    slot = (plot_r - plot_l) / n
    bw = min(slot * 0.5, 34 if wide else 24)
    for p in (0.25, 0.5, 0.75, 1.0):
        svg.line(plot_l, Y(p), plot_r, Y(p), "fg-grid")
    for p in (0, 0.25, 0.5, 0.75, 1.0):
        svg.text(plot_l - 10, Y(p) + 5, f"{p * 100:g}%", st.fs, "fg-tm", anchor="end")
    yl = (top + axis_y) / 2
    svg.add(f'<text x="{fmt_n(st.m + 4)}" y="{fmt_n(yl)}" font-size="{st.fs}" text-anchor="middle" '
            f'transform="rotate(-90 {fmt_n(st.m + 4)} {fmt_n(yl)})" class="fg-t2">'
            f'Share of samples</text>')
    parts = [("stage_1", "fg-s1"), ("stage_2", "fg-s2"), ("stage_3", "fg-s3"), ("negative", "fg-neg")]
    line_pts = []
    for i, r in enumerate(rows):
        cx = plot_l + slot * (i + 0.5)
        acc = 0.0
        for key, cls in parts:
            v = r[key]
            y1, y2 = Y(acc), Y(acc + v)
            if y1 - y2 > 0.5:
                svg.rect(cx - bw / 2, y2, bw, y1 - y2, cls)
                svg.line(cx - bw / 2, y2, cx + bw / 2, y2, "fg-gap")
            acc += v
        line_pts.append((cx, Y(r["two_grids_alone"])))
        lab = fmt_n(r["epg"])
        if wide or i % 2 == 0 or True:
            dy = 0 if wide or i % 2 == 0 else st.fs + 6
            svg.text(cx, axis_y + st.fs + 8 + dy, lab, st.fs, "fg-tm", anchor="middle")
    svg.line(plot_l, axis_y, plot_r, axis_y, "fg-axis")
    if wide:
        svg.text((plot_l + plot_r) / 2, axis_y + 2 * st.fs + 22,
                 "True EPG (*A. suum*, pig faeces; categories, not to scale)", st.fs, "fg-t2", anchor="middle")
    else:
        svg.text((plot_l + plot_r) / 2, axis_y + 3 * st.fs + 30, "True EPG (*A. suum*, pig faeces)",
                 st.fs, "fg-t2", anchor="middle")
        svg.text((plot_l + plot_r) / 2, axis_y + 4 * st.fs + 38, "categories, not to scale",
                 st.fs, "fg-tm", anchor="middle")
    svg.path("M" + " L".join(f"{fmt_n(x)} {fmt_n(y)}" for x, y in line_pts), "fg-line")
    for x, y in line_pts:
        marker(svg, "diamond", x, y, 6 if wide else 7)
    # annotation at 25 EPG
    i25 = next((i for i, r in enumerate(rows) if r["epg"] == 25), None)
    if i25 is not None:
        whole, grids = seq["detect25"]
        cx = plot_l + slot * (i25 + 0.5)
        yt = Y(1.0) - 14
        svg.line(cx, yt + 4, cx, Y(1.0) - 2, "fg-thin")
        svg.text(cx, yt - (st.fs + 6), f"25 EPG: protocol {whole:.3f}", st.fs, "fg-t fg-halo",
                 anchor="middle", weight=600)
        svg.text(cx, yt, f"grids alone {grids:.3f}", st.fs, "fg-t2 fg-halo", anchor="middle")
    # legend
    items = [("fg-s1", "stage 1, two grids"), ("fg-s2", "stage 2, whole chamber"),
             ("fg-s3", "stage 3, flotation slide"), ("fg-neg", "negative at all stages"),
             ("line", "two grids alone")]
    cols = 3 if wide else 1
    colw = (W - 2 * st.m) / cols
    for i, (cls, text) in enumerate(items):
        cx = st.m + (i % cols) * colw
        cy = st.m + 20 + (i // cols) * (st.fs + 16) if wide else st.m + 20 + i * (st.fs + 16)
        if cls == "line":
            svg.line(cx, cy - 6, cx + 30, cy - 6, "fg-line")
            marker(svg, "diamond", cx + 15, cy - 6, 6)
        else:
            svg.rect(cx + 4, cy - 15, 22, 18, cls, rx=3)
        svg.text(cx + 42, cy, text, st.fs, "fg-t2")
    return svg


FIGURES = {1: ("workflow", fig1), 2: ("variant-model", fig2), 3: ("sequential-flow", fig3),
           4: ("decision-tree", fig4), 5: ("interval-plot", fig5), 6: ("detection-curve", fig6),
           7: ("herd", fig7), 8: ("sequential-detection", fig8)}


def slug(n):
    return FIGURES[n][0]


def draw(n, doc, wide=True):
    return FIGURES[n][1](doc, wide)


def standalone(n, doc):
    return draw(n, doc, True).render(standalone=True)


def inline(n, doc):
    """(wide, narrow) inline SVG fragments for the web page."""
    return draw(n, doc, True).render(False), draw(n, doc, False).render(False)


def file_name(n, display):
    """File of drawing n, named after its figure number in the protocol."""
    return f"fig{display:02d}-{slug(n)}.svg"


def all_files(doc, display):
    return {file_name(n, display[n]): standalone(n, doc) for n in FIGURES}


def figure_numbers(doc):
    """{drawing: figure number}, from the order of first mention in protocol.toml."""
    import build_protocol
    try:
        ctx, _ = build_protocol.build_model(doc)
    except build_protocol.BuildError as e:
        raise FigureError(str(e)) from None
    return ctx.display


def load_doc(path):
    import tomllib
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Draw the protocol figures (SVG).")
    parser.add_argument("--check", action="store_true", help="draw again and compare; write nothing")
    parser.add_argument("--source", default=str(SOURCE), help="protocol.toml (captions, alt texts)")
    parser.add_argument("--out", default=str(FIGDIR), help="output folder")
    args = parser.parse_args(argv)
    try:
        doc = load_doc(args.source)
        files = all_files(doc, figure_numbers(doc))
    except (FigureError, OSError, ValueError, KeyError) as e:
        print(f"figures: error: {e}", file=sys.stderr)
        return 1
    out = Path(args.out)
    if args.check:
        bad = [n for n, t in files.items()
               if not (out / n).is_file() or (out / n).read_bytes().decode("utf-8") != t]
        if bad:
            print("figures: differ: " + ", ".join(bad), file=sys.stderr)
            return 1
        print(f"figures: {len(files)} files identical")
        return 0
    out.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        with open(out / name, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    print(f"figures: wrote {len(files)} files to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
