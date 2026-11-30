"""Build the protocol from its single source, docs/protocol/protocol.toml.

Usage, from the repository root:

    python docs/protocol/tools/build_protocol.py                    write the files
    python docs/protocol/tools/build_protocol.py --check            compare, write nothing
    python docs/protocol/tools/build_protocol.py --deposit DIR      also the protocols.io package

Written (and compared by --check): docs/protocol/PROTOCOL.md, web/protocol.html,
docs/protocol/figures/fig01..fig08 (SVG) and the figure classes in
web/assets/protocol.css (between its two marker comments). The captured program
output in docs/protocol/outputs/ (capture_outputs.py) and the registers of stated
values (registers.py) are the only sources of numbers. The three targets are rendered
from one in-memory model, never from each other. The default mode needs only the
standard library (tomllib, Python 3.11 or later); --deposit also needs python-docx
and a headless Chromium (render_png.py).

protocol.toml, in outline (every text field takes the inline markup below):

    [meta]          title, short_title, subtitle?, version_protocol, tool_version, date,
                    licence_content, licence_software, doi_concept, protocols_io_doi?,
                    description?, keywords = [...], [meta.urls] pypi, github, app,
                    protocol_page, paper_doi
    [[authors]]     name, orcid, affiliation, role?
    [abstract]      text
    [guidelines]    text?, then one sub-table per subsection (a "block"), e.g.
                    [guidelines.scope] title, text; [[guidelines.definitions]] term, text
    [materials]     text?, lab = [{item, spec, source}], software = [{item, spec, link}], note?
    [safety]        block
    [before_start]  text?, items = ["..." or {id, title, text}]
    [decision_guide] text?, rows = [{question, task, command, anchor, steps}], figures?
    [[section]]     id, title, text?; [[section.step]] id, title, purpose, action,
                    commands = [{id, show?}], click_path?, expected, note?, warning?,
                    software_link = {label, url}?, figures = [n]?, source?
    [expected_results] text?, rows = [{step, artefact, result}]
    [troubleshooting] text? and [[troubleshooting.row]], or [[troubleshooting]]:
                    symptom, cause, fix, example_id?
    [[reference]]   key, text, doi? or url?, why?
    [keywords]      list = [...] (or meta.keywords)
    [[changelog]]   version, date?, tool_version?, text
    [[figure]]      number, title, caption, alt
    [parameters.KEY] value, source; [paper.KEY] text, locator   (additions to registers.py)

A block is a table with any of: title, text, definitions, items, table = {caption?,
columns, rows}, after, note, warning, important, figures, notes, paragraphs, and
examples = ["E10a", ..., "E10p"] (the table of built-in profiles).

Inline markup: `code`, *italic*, **bold**, [text](url), ^sup^, ~sub~, \\ escapes, and
{{out:ID}} (captured output, a block of its own), {{fig:NAME}} (figure with caption),
{{figref:NAME}} and {{figure:NAME}} ("Fig. N", "Figure N"), {{tabref:NAME}} ("Table N"),
{{paperfig:N}} and {{papertab:N}} (figure or table N of Kochanowski et al. 2013),
{{p1}} (citation of the laboratory protocol P1, linked), {{p1fig:N}} and {{p1tab:N}}
("Fig. N of P1", "Table N of P1", linked; P1 is defined in registers.P1),
{{ref:KEY}} (citation number), {{par:KEY}} and {{paper:KEY}} (registers). Anything
else, a missing output, an unused figure or reference, a figure that the text never
refers to, a figure number written by hand ("Fig. 2") or a broken anchor stops the build.
Figures and tables are numbered in the order of their first mention: a reference in the
text or the placement, whichever comes first. NAME is the name of a drawing in figures.py
(workflow, chamber, ...) or its [[figure]] number; tables are named after their part.
"""

import argparse
import hashlib
import html
import json
import re
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
PROTOCOL = TOOLS.parent
REPO = PROTOCOL.parent.parent
OUTPUTS = PROTOCOL / "outputs"
SOURCE = PROTOCOL / "protocol.toml"
MD_PATH = Path("docs/protocol/PROTOCOL.md")
HTML_PATH = Path("web/protocol.html")
CSS_PATH = Path("web/assets/protocol.css")
FIG_REL = Path("docs/protocol/figures")
CSS_BEGIN = "/* figure classes: begin (written by docs/protocol/tools/build_protocol.py) */"
CSS_END = "/* figure classes: end */"

sys.path.insert(0, str(TOOLS))
import figures as F  # noqa: E402
from registers import LABELS, P1, PAPER, PARAMETERS  # noqa: E402


class BuildError(Exception):
    pass


# ====================================================================== inline markup
HAND_FIG = re.compile(r"\b(?:Figs?|Figures?)\.?\s*\d", re.I)


def parse_inline(s, ctx, where):
    """Parse the inline markup of s into a list of nodes."""
    out = []
    buf = []
    i = 0
    n = len(s)

    def flush():
        if buf:
            text = "".join(buf)
            m = HAND_FIG.search(text)
            if m:
                raise BuildError(f"{where}: figure number written by hand ({m.group(0)!r}); use "
                                 "{{figref:NAME}}, {{figure:NAME}} or, for the paper, {{paperfig:N}}")
            out.append(("text", text))
            buf.clear()

    def close(marker, start):
        j = s.find(marker, start)
        while j != -1 and j > 0 and s[j - 1] == "\\":
            j = s.find(marker, j + 1)
        if j == -1:
            raise BuildError(f"{where}: unclosed {marker!r} in: {s[:80]!r}")
        return j

    while i < n:
        c = s[i]
        if c == "\\" and i + 1 < n:
            buf.append(s[i + 1])
            i += 2
            continue
        if s.startswith("{{", i):
            j = s.find("}}", i)
            if j == -1:
                raise BuildError(f"{where}: unclosed placeholder in {s[:80]!r}")
            flush()
            out.append(ctx.placeholder(s[i + 2:j].strip(), where, inline=True))
            i = j + 2
            continue
        if c == "`":
            j = s.find("`", i + 1)
            if j == -1:
                raise BuildError(f"{where}: unclosed ` in {s[:80]!r}")
            flush()
            out.append(("code", s[i + 1:j]))
            i = j + 1
            continue
        if s.startswith("**", i):
            j = close("**", i + 2)
            flush()
            out.append(("strong", parse_inline(s[i + 2:j], ctx, where)))
            i = j + 2
            continue
        if c == "*":
            j = i + 1
            while True:
                j = close("*", j)
                if s.startswith("**", j):
                    j += 2
                    continue
                break
            flush()
            out.append(("em", parse_inline(s[i + 1:j], ctx, where)))
            i = j + 1
            continue
        if c == "[":
            m = re.match(r"\[([^\]]+)\]\(([^)\s]+)\)", s[i:])
            if not m:
                if re.match(r"\[[^\]]*\]\(", s[i:]):
                    raise BuildError(f"{where}: malformed link in {s[:80]!r}")
                buf.append(c)  # a literal bracket, e.g. [to be assigned on publication]
                i += 1
                continue
            flush()
            out.append(("link", m.group(2), parse_inline(m.group(1), ctx, where)))
            i += m.end()
            continue
        if c in "^~":
            j = close(c, i + 1)
            flush()
            out.append(("sup" if c == "^" else "sub", parse_inline(s[i + 1:j], ctx, where)))
            i = j + 1
            continue
        buf.append(c)
        i += 1
    flush()
    return out


def plain_inline(nodes):
    """Plain text of inline nodes (for titles, alt texts, anchors)."""
    out = []
    for nd in nodes:
        k = nd[0]
        if k in ("text", "code"):
            out.append(nd[1])
        elif k == "link":
            out.append(plain_inline(nd[2]))
        elif k == "ref":
            out.append(f"[{nd[1]}]")
        elif k == "range":
            out.append(f" ({nd[1]})")
        elif k == "xref":
            out.append(nd[2])
        elif k == "par":
            out.append(plain_inline(nd[2]))
        else:
            out.append(plain_inline(nd[1]))
    return "".join(out)


# ====================================================================== the model
BLOCK_KEYS = {"id", "title", "text", "definitions", "items", "table", "after", "note", "warning",
              "important", "figures", "intro", "rows", "columns", "caption",
              "notes", "examples", "paragraphs"}
STEP_KEYS = {"id", "title", "purpose", "action", "commands", "click_path", "expected", "note",
             "warning", "important", "software_link", "figures", "source", "kind"}
STEP_RE = re.compile(r"\b([A-G][1-9][0-9]?)\b")


class Ctx:
    def __init__(self, doc):
        self.doc = doc
        self.manifest = self._manifest()
        self.params = dict(PARAMETERS)
        self.paper = dict(PAPER)
        self.labels = dict(LABELS)
        for key, v in (doc.get("parameters") or {}).items():
            val = (v.get("value"), v.get("source")) if isinstance(v, dict) else (str(v), "protocol.toml")
            if key in self.params and self.params[key][0] != val[0]:
                raise BuildError(f"parameter {key}: protocol.toml and registers.py differ")
            self.params[key] = val
            if isinstance(v, dict) and v.get("label"):
                self.labels[key] = v["label"]
        for key, v in (doc.get("paper") or {}).items():
            val = (v.get("text"), v.get("locator", "")) if isinstance(v, dict) else (str(v), "")
            if key in self.paper and self.paper[key][0] != val[0]:
                raise BuildError(f"paper statement {key}: protocol.toml and registers.py differ")
            self.paper[key] = val
            if isinstance(v, dict) and v.get("label"):
                self.labels[key] = v["label"]
        self.refs = {}
        for r in doc.get("reference", []):
            key = r.get("key")
            if not key:
                raise BuildError("a [[reference]] has no key")
            if key in self.refs:
                raise BuildError(f"reference {key} is defined twice")
            self.refs[key] = r
        self.ref_order = []
        self.figs = {}
        for f in doc.get("figure", []):
            num = int(f.get("number", 0))
            if num not in F.FIGURES:
                raise BuildError(f"[[figure]] number {num} has no drawing (1 to {len(F.FIGURES)})")
            self.figs[num] = f
        self.fig_seen = []
        self.fig_names = {F.slug(n): n for n in F.FIGURES}
        self.fig_mentions = []
        self.fig_cited = set()
        self.tab_mentions = []
        self.tab_names = set()
        self.tab_referenced = set()
        self.p1 = dict(P1)
        self.p1_where = []
        self.used_pars = []
        self.used_papers = []
        self.tables = 0
        self.outputs_used = []
        self.out_blocks = []
        self.step_ids = {str(s.get("id")) for sec in doc.get("section", []) for s in sec.get("step", [])}

    @staticmethod
    def _manifest():
        path = OUTPUTS / "MANIFEST.json"
        if not path.is_file():
            raise BuildError("docs/protocol/outputs/MANIFEST.json is missing; "
                             "run docs/protocol/tools/capture_outputs.py")
        return json.loads(path.read_text(encoding="utf-8"))

    def example(self, eid, where):
        ex = self.manifest["examples"].get(eid)
        if ex is None:
            raise BuildError(f"{where}: unknown example {eid} (not in outputs/MANIFEST.json)")
        path = OUTPUTS / ex["file"]
        if not path.is_file():
            raise BuildError(f"{where}: missing output file outputs/{ex['file']}")
        text = path.read_bytes().decode("utf-8").replace("\r\n", "\n")
        return ex, text

    def placeholder(self, body, where, inline):
        kind, _, arg = body.partition(":")
        kind = kind.strip()
        arg = arg.strip()
        if kind == "ref":
            if arg not in self.refs:
                raise BuildError(f"{where}: unknown reference {arg}")
            if arg not in self.ref_order:
                self.ref_order.append(arg)
            return ("ref", self.ref_order.index(arg) + 1, arg)
        if kind == "par":
            if arg not in self.params:
                raise BuildError(f"{where}: unknown parameter {arg}")
            if arg not in self.used_pars:
                self.used_pars.append(arg)
            return ("par", arg, parse_inline(self.params[arg][0], self, f"parameter {arg}"))
        if kind == "paper":
            if arg not in self.paper:
                raise BuildError(f"{where}: unknown paper statement {arg}")
            if arg not in self.used_papers:
                self.used_papers.append(arg)
            return ("par", "paper:" + arg, parse_inline(self.paper[arg][0], self, f"paper {arg}"))
        if kind in ("figref", "figure"):
            n = self.fig_number(arg, where)
            self.mention_fig(n)
            if not where.startswith(f"figure {n} "):
                self.fig_cited.add(n)
            return ("figref", n, "Fig." if kind == "figref" else "Figure")
        if kind == "tabref":
            if arg not in self.tab_mentions:
                self.tab_mentions.append(arg)
            self.tab_referenced.add(arg)
            return ("tabref", arg)
        if kind in ("p1", "p1fig", "p1tab"):
            if where not in self.p1_where:
                self.p1_where.append(where)
            if kind == "p1":
                text = p1_citation(self.p1)
            else:
                text = f"{'Fig.' if kind == 'p1fig' else 'Table'} {arg} of P1"
            return ("link", self.p1["url"], [("text", text)])
        if kind == "paperfig":
            return ("text", f"Fig. {arg} of Kochanowski et al. (2013)")
        if kind == "papertab":
            return ("text", f"Table {arg} of Kochanowski et al. (2013)")
        if kind in ("out", "fig"):
            raise BuildError(f"{where}: {{{{{body}}}}} must stand in a paragraph of its own")
        raise BuildError(f"{where}: unknown placeholder {{{{{body}}}}}")

    def fig_number(self, arg, where):
        """The drawing named by arg: its name in figures.py or its [[figure]] number."""
        arg = str(arg).strip()
        if arg in self.fig_names:
            num = self.fig_names[arg]
        else:
            try:
                num = int(arg)
            except ValueError:
                raise BuildError(f"{where}: unknown figure {arg!r}; names: "
                                 + ", ".join(self.fig_names)) from None
        if num not in self.figs:
            raise BuildError(f"{where}: figure {arg} has no [[figure]] entry")
        return num

    def mention_fig(self, num):
        if num not in self.fig_mentions:
            self.fig_mentions.append(num)

    def mention_table(self, name, where):
        if name in self.tab_names:
            raise BuildError(f"{where}: two tables are named {name}")
        self.tab_names.add(name)
        if name not in self.tab_mentions:
            self.tab_mentions.append(name)

    def figure_block(self, num, where):
        num = self.fig_number(num, where)
        if num in self.fig_seen:
            return {"t": "p", "c": [("text", "See "), ("figref", num, "Figure"), ("text", ".")]}
        self.mention_fig(num)
        self.fig_seen.append(num)
        meta = self.figs[num]
        title = meta.get("title", "")
        if title and title[-1] not in ".?!":
            title += "."
        return {"t": "fig", "n": num,
                "title": parse_inline(title, self, f"figure {num} title"),
                "caption": parse_inline(meta.get("caption", ""), self, f"figure {num} caption"),
                "alt": meta.get("alt", "")}

    def output_block(self, eid, where):
        ex, text = self.example(eid, where)
        if eid not in self.outputs_used:
            self.outputs_used.append(eid)
        first = eid not in self.out_blocks
        if first:
            self.out_blocks.append(eid)
        cmds = [c["display"] for c in ex["commands"]]
        return {"t": "out", "id": eid, "commands": cmds, "text": text, "file": ex["file"],
                "exit": ex["commands"][0]["exit"], "first": first}


def blocks_from_text(text, ctx, where):
    """Paragraphs, lists and block placeholders of a text field."""
    if text is None:
        return []
    if not isinstance(text, str):
        raise BuildError(f"{where}: expected text, found {type(text).__name__}")
    blocks = []
    chunks = re.split(r"\n\s*\n", text.strip())
    for chunk in chunks:
        chunk = chunk.strip()
        if not chunk:
            continue
        # split out block placeholders
        parts = re.split(r"(\{\{\s*(?:out|fig)\s*:[^}]*\}\})", chunk)
        for part in parts:
            part = part.strip()
            if not part:
                continue
            m = re.fullmatch(r"\{\{\s*(out|fig)\s*:\s*([^}]*?)\s*\}\}", part)
            if m:
                if m.group(1) == "out":
                    blocks.append(ctx.output_block(m.group(2), where))
                else:
                    blocks.append(ctx.figure_block(m.group(2), where))
                continue
            lines = part.split("\n")
            if all(re.match(r"\s*- ", ln) or (ln.startswith("  ") and k) for k, ln in enumerate(lines)):
                blocks.append({"t": "ul", "items": list_items(lines, r"\s*- ", ctx, where)})
            elif re.match(r"\d+\. ", lines[0]) and all(
                    re.match(r"\d+\. ", ln) or ln.startswith("  ") for ln in lines):
                blocks.append({"t": "ol", "items": list_items(lines, r"\d+\. ", ctx, where)})
            else:
                joined = " ".join(ln.strip() for ln in lines)
                blocks.append({"t": "p", "c": parse_inline(joined, ctx, where)})
    return blocks


def list_items(lines, pattern, ctx, where):
    items = []
    for ln in lines:
        m = re.match(pattern, ln)
        if m:
            items.append(ln[m.end():].strip())
        else:
            items[-1] += " " + ln.strip()
    return [parse_inline(t, ctx, where) for t in items]


def inl(text, ctx, where):
    if text is None:
        return []
    return parse_inline(str(text), ctx, where)


TABLE_NAMES = {"lab": "materials", "decision_guide": "decision-guide",
               "expected_results": "expected-results"}


def table_name(where):
    key = where.rsplit(".", 1)[-1]
    return TABLE_NAMES.get(key, key.replace("_", "-"))


def table_block(ctx, columns, rows, caption=None, where="table", cls=None, link_steps=None,
                link_examples=None):
    ctx.tables += 1
    name = table_name(where)
    ctx.mention_table(name, where)
    head = [inl(c, ctx, where) for c in columns]
    body = []
    for r in rows:
        if len(r) != len(columns):
            raise BuildError(f"{where}: a row has {len(r)} cells, the table {len(columns)} columns")
        body.append([c if isinstance(c, list) else inl(c, ctx, where) for c in r])
    return {"t": "table", "name": name, "num": None,
            "caption": inl(caption, ctx, where) if caption else None,
            "head": head, "rows": body, "cls": cls, "link_steps": link_steps or [],
            "link_examples": link_examples or []}


def generic_block(ctx, block, where):
    """Blocks of a generic content table."""
    if isinstance(block, str):
        return blocks_from_text(block, ctx, where)
    unknown = set(block) - BLOCK_KEYS
    if unknown:
        raise BuildError(f"{where}: unknown keys {', '.join(sorted(unknown))}")
    out = []
    for key in ("intro", "text"):
        out += blocks_from_text(block.get(key), ctx, f"{where}.{key}")
    for para in block.get("paragraphs", []):
        head = [("strong", inl(para.get("title", ""), ctx, where) + [("text", ".")])] if para.get("title") else []
        body = blocks_from_text(para.get("text"), ctx, where)
        if body and body[0]["t"] == "p" and head:
            body[0] = {"t": "p", "c": head + [("text", " ")] + body[0]["c"]}
        elif head:
            body.insert(0, {"t": "p", "c": head})
        out += body
    if "definitions" in block:
        out.append(definitions(ctx, block["definitions"], where))
    items = block.get("items")
    if items:
        if all(isinstance(t, str) for t in items):
            out.append({"t": "ul", "items": [inl(t, ctx, where) for t in items]})
        elif all(isinstance(t, dict) and "term" in t for t in items):
            out.append(definitions(ctx, items, where))
        else:
            rows = []
            for t in items:
                if isinstance(t, str):
                    rows.append(inl(t, ctx, where))
                else:
                    c = inl(t.get("text"), ctx, where)
                    if t.get("source"):
                        c = c + [("text", " ")] + [("src", inl(t["source"], ctx, where))]
                    rows.append(c)
            out.append({"t": "ul", "items": rows, "cls": "sourced"})
    tab = block.get("table")
    if tab is None and "rows" in block and "columns" in block:
        tab = {"columns": block["columns"], "rows": block["rows"], "caption": block.get("caption")}
    if tab is not None:
        cap = tab.get("caption") or (block.get("title", "") + "." if block.get("title") else None)
        out.append(table_block(ctx, tab["columns"], tab["rows"], cap, where, cls="wide"))
    if block.get("examples"):
        expected = [f"E10{c}" for c in "abcdefghijklmnop"]
        if list(block["examples"]) != expected:
            raise BuildError(f"{where}: examples must be E10a to E10p in order")
        out.append(profiles_block(ctx))
    if block.get("notes"):
        out.append({"t": "notes", "items": [inl(t, ctx, where) for t in block["notes"]]})
    out += blocks_from_text(block.get("after"), ctx, f"{where}.after")
    out += alerts(ctx, block, where)
    for num in block.get("figures", []):
        out.append(ctx.figure_block(num, where))
    return out


def alerts(ctx, block, where):
    out = []
    for kind in ("note", "important", "warning"):
        if block.get(kind):
            out.append({"t": "alert", "kind": kind,
                        "blocks": blocks_from_text(block[kind], ctx, f"{where}.{kind}")})
    return out


def definitions(ctx, items, where):
    out = []
    for d in items:
        out.append((inl(d.get("term"), ctx, where), blocks_from_text(d.get("text"), ctx, where)))
    return {"t": "dl", "items": out}


def profiles_block(ctx):
    rows = []
    for r in F.profiles_table():
        rows.append([inl(r["species_name"], ctx, "profiles"), [("text", r["matrix"])],
                     [("text", r["variant"])], [("text", r["factor"])],
                     [("text", r["recovery"]), ("range", r["recovery_range"])],
                     [("text", r["k"]), ("range", r["k_range"].replace("inf", "∞"))],
                     [("text", r["lod50"]), ("range", r["lod50_ci"])],
                     [("text", r["lod95"]), ("range", r["lod95_ci"])]])
        if r["example"] not in ctx.outputs_used:
            ctx.outputs_used.append(r["example"])
    cols = ["Parasite", "Faeces", "Variant", "Factor", "Recovery (95% range)",
            "Dispersion k (95% range)", "LOD50, EPG (95% CI)", "LOD95, EPG (95% CI)"]
    return table_block(ctx, cols, rows, "Built-in method profiles, as printed by "
                                        "`mcmaster-epg profile` (examples E10a to E10p).",
                       "profiles", cls="wide")


def build_model(doc):
    """The document as a list of parts: {id, num, title, blocks, children, kind}."""
    ctx = Ctx(doc)
    meta = doc.get("meta") or {}
    for key in ("title", "short_title", "version_protocol", "tool_version", "date"):
        if not meta.get(key):
            raise BuildError(f"[meta] needs {key}")
    parts = []

    def part(pid, num, title, blocks, children=(), kind="part"):
        parts.append({"id": pid, "num": num, "title": inl(title, ctx, pid), "blocks": blocks,
                      "children": list(children), "kind": kind})

    if "abstract" in doc:
        part("abstract", None, "Abstract", generic_block(ctx, doc["abstract"], "abstract"))
    number = 0

    def next_num():
        nonlocal number
        number += 1
        return str(number)

    if "guidelines" in doc:
        g = doc["guidelines"]
        num = next_num()
        intro = []
        children = []
        sub = 0
        for key, val in g.items():
            if key in ("intro", "text"):
                intro += blocks_from_text(val, ctx, f"guidelines.{key}")
                continue
            if key == "title":
                continue
            sub += 1
            where = f"guidelines.{key}"
            if isinstance(val, list):
                title = key.replace("_", " ").capitalize()
                blocks = [definitions(ctx, val, where)]
            elif isinstance(val, dict):
                title = val.get("title") or key.replace("_", " ").capitalize()
                blocks = generic_block(ctx, val, where)
            else:
                title = key.replace("_", " ").capitalize()
                blocks = blocks_from_text(val, ctx, where)
            label = val.get("id") if isinstance(val, dict) and val.get("id") else f"{num}.{sub}"
            children.append({"id": f"g-{key.replace('_', '-')}", "num": str(label),
                             "title": inl(title, ctx, where), "blocks": blocks, "kind": "sub"})
        part("guidelines", num, g.get("title", "Guidelines"), intro, children)
    if "materials" in doc:
        m = doc["materials"]
        blocks = blocks_from_text(m.get("text") or m.get("intro"), ctx, "materials")
        blocks += blocks_from_text(m.get("lab_text"), ctx, "materials.lab_text")
        if m.get("lab"):
            rows = [[r.get("item", ""), r.get("spec", ""), r.get("source", "")] for r in m["lab"]]
            blocks.append(table_block(ctx, ["Item", "Specification", "Source"], rows,
                                      m.get("lab_caption", "Laboratory materials."), "materials.lab"))
        blocks += blocks_from_text(m.get("lab_note"), ctx, "materials.lab_note")
        blocks += blocks_from_text(m.get("software_text"), ctx, "materials.software_text")
        if m.get("software"):
            rows = []
            for r in m["software"]:
                link = r.get("link", "")
                cell = inl(f"[{link}]({link})", ctx, "materials") if link.startswith("http") else inl(link, ctx, "materials")
                rows.append([inl(r.get("item", ""), ctx, "materials"), inl(r.get("spec", ""), ctx, "materials"), cell])
            blocks.append(table_block(ctx, ["Item", "Specification", "Link"], rows,
                                      m.get("software_caption", "Software."), "materials.software"))
        blocks += blocks_from_text(m.get("after"), ctx, "materials.after")
        blocks += alerts(ctx, m, "materials")
        part("materials", next_num(), m.get("title", "Materials"), blocks)
    if "safety" in doc:
        s = doc["safety"]
        blocks = generic_block(ctx, {k: v for k, v in s.items() if k != "title"}, "safety") \
            if isinstance(s, dict) else blocks_from_text(s, ctx, "safety")
        part("safety", next_num(), (s.get("title") if isinstance(s, dict) else None) or "Safety warnings",
             blocks)
    if "before_start" in doc:
        b = doc["before_start"]
        blocks = blocks_from_text(b.get("text") or b.get("intro"), ctx, "before_start")
        items = []
        for it in b.get("items", []):
            if isinstance(it, str):
                items.append({"label": None, "title": None, "blocks": blocks_from_text(it, ctx, "before_start")})
            else:
                items.append({"label": it.get("id"), "title": inl(it.get("title"), ctx, "before_start"),
                              "blocks": blocks_from_text(it.get("text"), ctx, "before_start")})
        if items:
            blocks.append({"t": "checklist", "items": items})
        blocks += alerts(ctx, b, "before_start")
        part("before-start", next_num(), b.get("title", "Before start"), blocks)
    if "decision_guide" in doc:
        d = doc["decision_guide"]
        blocks = blocks_from_text(d.get("text") or d.get("intro"), ctx, "decision_guide")
        rows = []
        app = (meta.get("urls") or {}).get("app", "")
        for r in d.get("rows", []):
            anchor = str(r.get("anchor", ""))
            frag = anchor.split("#")[-1] if "#" in anchor else anchor
            link = [("link", app + "#" + frag if frag else app, [("code", "#" + frag)])] if frag else []
            rows.append([inl(r.get("question"), ctx, "decision_guide"), inl(r.get("task"), ctx, "decision_guide"),
                         inl(r.get("command"), ctx, "decision_guide"), link,
                         [("text", str(r.get("steps", r.get("step", ""))))]])
        cols = d.get("columns") or ["Question", "Task", "Command or function", "Web app", "Steps"]
        blocks.append(table_block(ctx, cols,
                                  rows, d.get("caption", "Decision guide: from the question to the task."),
                                  "decision_guide", cls="wide", link_steps=[4]))
        for num in d.get("figures", []):
            blocks.append(ctx.figure_block(num, "decision_guide"))
        blocks += blocks_from_text(d.get("after"), ctx, "decision_guide.after")
        part("decision-guide", next_num(), d.get("title", "Decision guide"), blocks)
    for sec in doc.get("section", []):
        sid = str(sec.get("id", ""))
        if not re.fullmatch(r"[A-Z]", sid):
            raise BuildError(f"[[section]] id must be one capital letter, found {sid!r}")
        blocks = blocks_from_text(sec.get("text") or sec.get("intro"), ctx, f"section {sid}")
        steps = [build_step(ctx, sid, st) for st in sec.get("step", [])]
        parts.append({"id": f"section-{sid.lower()}", "num": sid, "title": inl(sec.get("title", ""), ctx, sid),
                      "blocks": blocks, "children": steps, "kind": "section"})
    if "expected_results" in doc:
        e = doc["expected_results"]
        blocks = blocks_from_text(e.get("text") or e.get("intro"), ctx, "expected_results")
        if e.get("rows"):
            rows = []
            for r in e["rows"]:
                row = [[("text", str(r.get("step", "")))], inl(r.get("artefact"), ctx, "expected_results"),
                       inl(r.get("criterion", r.get("result")), ctx, "expected_results")]
                if "examples" in r:
                    row.append([("text", str(r.get("examples", "")))])
                rows.append(row)
            cols = e.get("columns") or (["Step", "Artefact", "A correct result", "Examples"]
                                        if any("examples" in r for r in e["rows"])
                                        else ["Step", "Artefact", "A correct result"])
            blocks.append(table_block(ctx, cols, rows, e.get("caption", e.get("title", "Expected results") + "."),
                                      "expected_results", cls="wide", link_steps=[0],
                                      link_examples=[3]))
        blocks += blocks_from_text(e.get("after"), ctx, "expected_results.after")
        blocks += alerts(ctx, e, "expected_results")
        part("expected-results", next_num(), e.get("title", "Expected results"), blocks)
    if "troubleshooting" in doc:
        t = doc["troubleshooting"]
        if isinstance(t, dict):
            intro = blocks_from_text(t.get("text") or t.get("intro"), ctx, "troubleshooting")
            rows_src = t.get("row", t.get("rows", []))
            title = t.get("title", "Troubleshooting")
        else:
            intro, rows_src, title = [], t, "Troubleshooting"
        rows = []
        examples = []
        for r in rows_src:
            ex = r.get("example_id") or r.get("example")
            rows.append([inl(r.get("symptom"), ctx, "troubleshooting"), inl(r.get("cause"), ctx, "troubleshooting"),
                         inl(r.get("fix"), ctx, "troubleshooting"),
                         [("text", ex)] if ex else []])
            if ex:
                for e in ([ex] if isinstance(ex, str) else ex):
                    if e not in examples:
                        examples.append(e)
        blocks = intro + [table_block(ctx, ["Symptom", "Cause", "Fix", "Example"], rows,
                                      "Troubleshooting: messages and their causes.", "troubleshooting",
                                      cls="wide", link_examples=[3])]
        new = [e for e in examples if e not in ctx.outputs_used]
        if new:
            blocks.append({"t": "p", "c": [("text", "The messages of these examples, as printed:")]})
            for e in new:
                blocks.append(ctx.output_block(e, "troubleshooting"))
        part("troubleshooting", next_num(), title, blocks)
    # references: numbered in the order of first citation (all text is parsed by now)
    unused = [k for k in ctx.refs if k not in ctx.ref_order]
    if unused:
        raise BuildError("references never cited with {{ref:KEY}}: " + ", ".join(unused))
    if ctx.refs:
        items = []
        for key in ctx.ref_order:
            r = ctx.refs[key]
            link = None
            if r.get("doi"):
                link = "https://doi.org/" + str(r["doi"]).removeprefix("https://doi.org/")
            elif r.get("url"):
                link = r["url"]
            items.append({"key": key, "text": inl(r.get("text"), ctx, f"reference {key}"), "link": link,
                          "why": inl(r.get("why"), ctx, f"reference {key}") if r.get("why") else None})
        part("references", next_num(), "References", [{"t": "refs", "items": items}])
    kw = keywords(doc)
    if kw:
        part("keywords", next_num(), "Keywords", [{"t": "p", "c": [("text", "; ".join(kw))]}])
    if doc.get("changelog"):
        cl = doc["changelog"]
        blocks = []
        if isinstance(cl, list):
            items = []
            for c in cl:
                head = f"Version {c.get('version')}"
                if c.get("date"):
                    head += f" ({c['date']})"
                if c.get("tool_version"):
                    head += f", for mcmaster-epg {c['tool_version']}"
                items.append((inl(head, ctx, "changelog"), blocks_from_text(c.get("text"), ctx, "changelog")))
            blocks.append({"t": "dl", "items": items})
        else:
            blocks = generic_block(ctx, cl, "changelog")
        part("changelog", next_num(), "Changelog of the protocol", blocks)
    # sources of stated values
    unlabelled = [k for k in ctx.used_pars + ctx.used_papers if k not in ctx.labels]
    if unlabelled:
        raise BuildError("stated values without a label (registers.LABELS or label = in "
                         "protocol.toml): " + ", ".join(unlabelled))
    rows = [[inl(ctx.labels[k], ctx, k), parse_inline(ctx.params[k][0], ctx, k), inl(ctx.params[k][1], ctx, k)]
            for k in ctx.used_pars]
    rows += [[inl(ctx.labels[k], ctx, k), parse_inline(ctx.paper[k][0], ctx, k),
              [("text", f"Kochanowski et al. 2013, {ctx.paper[k][1]}" if ctx.paper[k][1] else "Kochanowski et al. 2013")]]
             for k in ctx.used_papers]
    if rows:
        part("sources", "Appendix", "Sources of the stated values",
             [{"t": "p", "c": [("text", "Every laboratory or numeric value stated in the text, with the "
                                        "file or publication it is taken from. Program output is "
                                        "captured, not typed: docs/protocol/outputs/MANIFEST.json.")]},
              table_block(ctx, ["Value stated", "Value", "Source"], rows, "Register of stated values.",
                          "sources", cls="wide")])
    missing = [n for n in ctx.figs if n not in ctx.fig_seen]
    if missing:
        raise BuildError("figures never placed with {{fig:N}} or figures = [N]: "
                         + ", ".join(str(n) for n in missing))
    undefined = [n for n in F.FIGURES if n not in ctx.figs]
    if undefined:
        raise BuildError("figures without a [[figure]] entry: " + ", ".join(str(n) for n in undefined))
    unplaced = [F.slug(n) for n in ctx.fig_mentions if n not in ctx.fig_seen]
    if unplaced:
        raise BuildError("the text refers to figures that are never placed: " + ", ".join(unplaced))
    uncited = [F.slug(n) for n in ctx.fig_seen if n not in ctx.fig_cited]
    if uncited:
        raise BuildError("figures placed but never referred to with {{figref:NAME}} in the text: "
                         + ", ".join(uncited))
    unknown = [t for t in ctx.tab_mentions if t not in ctx.tab_names]
    if unknown:
        raise BuildError("{{tabref:NAME}} names no table: " + ", ".join(unknown)
                         + "; tables: " + ", ".join(sorted(ctx.tab_names)))
    # Figures and tables are numbered in the order of their first mention (a reference in
    # the text or the placement, whichever comes first).
    ctx.display = {n: i + 1 for i, n in enumerate(ctx.fig_mentions)}
    ctx.tab_display = {t: i + 1 for i, t in enumerate(ctx.tab_mentions)}
    parts = resolve_numbers(parts, ctx)
    return ctx, parts


def resolve_numbers(obj, ctx):
    """Replace figure and table references by their numbers (inline node "xref")."""
    if isinstance(obj, tuple):
        if obj and obj[0] == "figref":
            d = ctx.display[obj[1]]
            return ("xref", f"figure-{d}", f"{obj[2]} {d}")
        if obj and obj[0] == "tabref":
            d = ctx.tab_display[obj[1]]
            return ("xref", f"table-{d}", f"Table {d}")
        return tuple(resolve_numbers(x, ctx) for x in obj)
    if isinstance(obj, list):
        return [resolve_numbers(x, ctx) for x in obj]
    if isinstance(obj, dict):
        out = {k: resolve_numbers(v, ctx) for k, v in obj.items()}
        if out.get("t") == "fig":
            out["display"] = ctx.display[out["n"]]
        elif out.get("t") == "table":
            out["num"] = ctx.tab_display[out["name"]]
        return out
    return obj


def p1_citation(p1):
    return f"{p1['authors']}. {p1['title']}. {p1['venue']}. DOI: {p1['doi']}"


def keywords(doc):
    kw = doc.get("keywords")
    if isinstance(kw, dict):
        kw = kw.get("list") or kw.get("keywords")
    if not kw:
        kw = (doc.get("meta") or {}).get("keywords") or []
    return [str(k) for k in kw]


def build_step(ctx, sid, st):
    stid = str(st.get("id", ""))
    where = f"step {stid}"
    if not stid.startswith(sid):
        raise BuildError(f"{where}: id does not start with the section letter {sid}")
    unknown = set(st) - STEP_KEYS
    if unknown:
        raise BuildError(f"{where}: unknown keys {', '.join(sorted(unknown))}")
    for key in ("title", "purpose", "action", "expected"):
        if not st.get(key):
            raise BuildError(f"{where}: {key} is missing")
    commands = []
    for c in st.get("commands", []):
        eid = c.get("id") if isinstance(c, dict) else str(c)
        ex, _ = ctx.example(eid, where)
        shown = [x["display"] for x in ex["commands"]]
        show = c.get("show") if isinstance(c, dict) else None
        if show:
            show = show.strip()
            if show not in shown and show != "\n".join(shown):
                raise BuildError(f"{where}: command for {eid} differs from the captured command:\n"
                                 f"  given:    {show}\n  captured: {' | '.join(shown)}")
            lines = show.split("\n")
        else:
            lines = shown
        commands.append({"id": eid, "lines": lines})
    lab = not commands and (sid == "A" or not st.get("click_path"))
    fields = []
    fields.append(("Purpose", blocks_from_text(st["purpose"], ctx, where)))
    fields.append(("Action", blocks_from_text(st["action"], ctx, where)))
    if commands:
        fields.append(("Command", [{"t": "cmd", "commands": commands, "step": stid}]))
    if st.get("click_path"):
        fields.append(("In the web app", blocks_from_text(st["click_path"], ctx, where)))
    fields.append(("Expected result", blocks_from_text(st["expected"], ctx, where)))
    for key, label in (("note", "Note"), ("important", "Important"), ("warning", "Warning")):
        if st.get(key):
            fields.append((label, blocks_from_text(st[key], ctx, where)))
    if st.get("source"):
        fields.append(("Source", blocks_from_text(st["source"], ctx, where)))
    figs = [ctx.figure_block(n, where) for n in st.get("figures", [])]
    link = st.get("software_link")
    if link:
        link = {"label": inl(link.get("label"), ctx, where), "url": link.get("url", "")}
    return {"id": stid, "num": stid, "title": inl(st["title"], ctx, where), "fields": fields,
            "figures": figs, "link": link, "kind": "step", "lab": lab}


# ====================================================================== shared texts
def authors(doc):
    return doc.get("authors") or []


def short_author(name):
    parts = name.split()
    return f"{parts[-1]} {''.join(p[0] for p in parts[:-1])}" if len(parts) > 1 else name


def year(meta):
    return str(meta.get("date", ""))[:4]


def protocol_citation(doc):
    meta = doc["meta"]
    names = ", ".join(short_author(a["name"]) for a in authors(doc))
    doi = meta.get("protocols_io_doi") or meta.get("doi_protocol") or "[to be assigned on publication]"
    return (f"{names} ({year(meta)}). {meta['title']}. Version {meta['version_protocol']}, "
            f"for mcmaster-epg {meta['tool_version']}. protocols.io. DOI: {doi}")


def software_citation(doc):
    meta = doc["meta"]
    names = ", ".join(short_author(a["name"]) for a in authors(doc))
    doi = meta.get("doi_concept", "10.5281/zenodo.24662026")
    return (f"{names}. mcmaster-epg, version {meta['tool_version']}. Zenodo; {year(meta)}. "
            f"https://doi.org/{doi} (concept DOI, resolves to the latest version)")


def tested_with(ctx):
    v = ctx.manifest["versions"]
    return (f"Tested with Python {v['python']}, NumPy {v['numpy']}, SciPy {v['scipy']} "
            f"and mcmaster-epg {v['mcmaster_epg']}")


def licence_line(doc):
    meta = doc["meta"]
    return (f"Protocol text and figures: {meta.get('licence_content', 'CC BY 4.0')}. "
            f"Software: {meta.get('licence_software', 'MIT')} licence.")


def urls(doc):
    return (doc.get("meta") or {}).get("urls") or {}


SUB = str.maketrans("0123456789+-()", "₀₁₂₃₄₅₆₇₈₉₊₋₍₎")
SUP = str.maketrans("0123456789+-()", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁽⁾")


def unicode_script(text, table):
    return text.translate(table) if all(ch in "0123456789+-()" for ch in text) else text


# ====================================================================== Markdown
def gh_slug(text, seen):
    s = text.strip().lower()
    s = re.sub(r"[^\w\- ]", "", s)
    s = s.replace(" ", "-")
    base = s
    k = seen.get(base, 0)
    seen[base] = k + 1
    return base if k == 0 else f"{base}-{k}"


MD_ESC = re.compile(r"([\\`*_\[\]<>|])")
GL_RE = re.compile(r"\bGL(?:10|[1-9])\b")


def md_esc(text):
    return MD_ESC.sub(r"\\\1", text)


def md_inline(nodes, table=False):
    out = []
    for nd in nodes:
        k = nd[0]
        if k == "text":
            t = MD_ESC.sub(r"\\\1", nd[1])
            if not table:
                t = GL_RE.sub(lambda m: (f"[{m.group(0)}](#{MD_ANCHORS['label:' + m.group(0)]})"
                                         if "label:" + m.group(0) in MD_ANCHORS else m.group(0)), t)
            out.append(t)
        elif k == "code":
            t = nd[1]
            fence = "``" if "`" in t else "`"
            pad = " " if t.startswith("`") or t.endswith("`") else ""
            out.append(f"{fence}{pad}{t.replace('|', '&#124;') if table else t}{pad}{fence}")
        elif k == "em":
            out.append(f"*{md_inline(nd[1], table)}*")
        elif k == "strong":
            out.append(f"**{md_inline(nd[1], table)}**")
        elif k == "link":
            url = nd[1]
            out.append(f"[{md_inline(nd[2], table)}]({url})")
        elif k == "sup":
            out.append(f"<sup>{md_inline(nd[1], table)}</sup>")
        elif k == "sub":
            out.append(f"<sub>{md_inline(nd[1], table)}</sub>")
        elif k == "ref":
            out.append(f"[\\[{nd[1]}\\]](#{MD_ANCHORS.get('references', 'references')})")
        elif k == "par":
            out.append(md_inline(nd[2], table))
        elif k == "src":
            out.append("(source: " + md_inline(nd[1], table) + ")")
        elif k == "range":
            out.append(f" ({nd[1]})")
        elif k == "xref":
            out.append(f"[{md_esc(nd[2])}](#{nd[1]})")
    return "".join(out)


# Anchors of the Markdown target that inline rendering needs (set by MdWriter).
MD_ANCHORS = {}


class MdWriter:
    def __init__(self, ctx, doc, parts):
        self.ctx = ctx
        self.doc = doc
        self.parts = parts
        # GitHub's heading anchors, in document order (title, contents, parts, children)
        seen = {}
        gh_slug(plain_inline(inl(doc["meta"]["title"], ctx, "meta")), seen)
        gh_slug("Contents", seen)
        self.slugs = {}
        for p in parts:
            self.slugs[p["id"]] = gh_slug(self.heading_plain(p), seen)
            for c in p["children"]:
                self.slugs[c["id"]] = gh_slug(self.heading_plain(c), seen)
        MD_ANCHORS.clear()
        MD_ANCHORS["references"] = self.slugs.get("references", "references")
        for p in parts:
            if p["id"] == "guidelines":
                for c in p["children"]:
                    MD_ANCHORS["label:" + str(c["num"])] = self.slugs[c["id"]]

    def heading_text(self, item):
        title = md_inline(item["title"])
        num = item.get("num")
        if item.get("kind") == "step":
            return f"{num}. {title}"
        if num:
            sep = ". " if num and "." not in num and num != "Appendix" else " "
            if num == "Appendix":
                return f"Appendix. {title}"
            return f"{num}{sep}{title}"
        return title

    def slug_for(self, item):
        return self.slugs[item["id"]]

    def heading_plain(self, item):
        title = plain_inline(item["title"])
        num = item.get("num")
        if item.get("kind") == "step":
            return f"{num}. {title}"
        if num == "Appendix":
            return f"Appendix. {title}"
        if num:
            sep = ". " if "." not in num else " "
            return f"{num}{sep}{title}"
        return title

    def render(self):
        meta = self.doc["meta"]
        u = urls(self.doc)
        L = []
        L.append(f"# {md_inline(inl(meta['title'], self.ctx, 'meta'))}")
        L.append("")
        badges = []
        if meta.get("doi_concept"):
            badges.append(f"[Software DOI {meta['doi_concept']}](https://doi.org/{meta['doi_concept']})")
        if u.get("pypi"):
            badges.append(f"[PyPI: mcmaster-epg {meta['tool_version']}]({u['pypi']})")
        badges.append(f"Protocol version {meta['version_protocol']}")
        badges.append(f"Licence of the text: {meta.get('licence_content', 'CC BY 4.0')}")
        if u.get("protocol_page"):
            badges.append(f"[Web version]({u['protocol_page']})")
        L.append(" | ".join(badges))
        L.append("")
        if meta.get("subtitle"):
            L.append(f"*{md_inline(inl(meta['subtitle'], self.ctx, 'meta'))}*")
            L.append("")
        for a in authors(self.doc):
            line = f"**{a['name']}**"
            if a.get("orcid"):
                line += f" ([ORCID {a['orcid']}](https://orcid.org/{a['orcid']}))"
            if a.get("affiliation"):
                line += ", " + md_esc(a["affiliation"])
            if "corresponding" in str(a.get("role", "")):
                line += f"; {a['role']}"
            L.append(f"- {line}")
        L.append("")
        L.append(f"{tested_with(self.ctx)}. {licence_line(self.doc)}")
        L.append("")
        L.append("> [!NOTE]")
        L.append("> **Cite this protocol:** " + md_esc(protocol_citation(self.doc)))
        L.append(">")
        L.append("> **Cite the software:** " + md_esc(software_citation(self.doc)))
        L.append("")
        # table of contents
        toc = ["## Contents", ""]
        body = []
        for p in self.parts:
            slug = self.slug_for(p)
            toc.append(f"- [{self.heading_text(p)}](#{slug})")
            body.append(f"## {self.heading_text(p)}")
            body.append("")
            for b in p["blocks"]:
                body += self.block(b)
            for c in p["children"]:
                cslug = self.slug_for(c)
                toc.append(f"  - [{self.heading_text(c)}](#{cslug})")
                body += self.child(c)
        L += toc + [""] + body
        text = "\n".join(L)
        text = re.sub(r"\n{3,}", "\n\n", text).strip() + "\n"
        return "\n".join(line.rstrip() for line in text.split("\n"))

    def child(self, c):
        out = [f"### {self.heading_text(c)}", ""]
        if c.get("kind") != "step":
            for b in c["blocks"]:
                out += self.block(b)
            return out
        for label, blocks in c["fields"]:
            out += self.field(label, blocks)
        for f in c["figures"]:
            out += self.block(f)
        if c.get("link"):
            out.append(f"Open in the web app: [{md_inline(c['link']['label'])}]({c['link']['url']})")
            out.append("")
        return out

    def field(self, label, blocks):
        out = []
        if label in ("Note", "Warning", "Important"):
            kind = label.upper()
            out.append(f"> [!{kind}]")
            inner = []
            for b in blocks:
                inner += self.block(b)
            while inner and inner[-1] == "":
                inner.pop()
            out += [("> " + ln) if ln else ">" for ln in inner]
            out.append("")
            return out
        first = blocks[0] if blocks else None
        if first and first["t"] == "p":
            out.append(f"**{label}.** {md_inline(first['c'])}")
            out.append("")
            rest = blocks[1:]
        else:
            out.append(f"**{label}.**")
            out.append("")
            rest = blocks
        for b in rest:
            out += self.block(b)
        return out

    def block(self, b):
        t = b["t"]
        if t == "p":
            return [md_inline(b["c"]), ""]
        if t in ("ul", "ol"):
            out = []
            for i, it in enumerate(b["items"], 1):
                out.append(("- " if t == "ul" else f"{i}. ") + md_inline(it))
            return out + [""]
        if t == "notes":
            out = ["*Notes to the table:*", ""]
            for i, it in enumerate(b["items"], 1):
                out.append(f"{i}. {md_inline(it)}")
            return out + [""]
        if t == "dl":
            out = []
            for term, blocks in b["items"]:
                first = blocks[0] if blocks else None
                if first and first["t"] == "p":
                    out.append(f"- **{md_inline(term)}**: {md_inline(first['c'])}")
                    for bb in blocks[1:]:
                        out += ["  " + ln if ln else "" for ln in self.block(bb)]
                else:
                    out.append(f"- **{md_inline(term)}**")
            return out + [""]
        if t == "checklist":
            out = []
            for i, it in enumerate(b["items"], 1):
                head = ""
                if it["label"]:
                    head += f"**{it['label']}** "
                if it["title"]:
                    head += f"**{md_inline(it['title'])}.** "
                first = it["blocks"][0] if it["blocks"] else None
                text = md_inline(first["c"]) if first and first["t"] == "p" else ""
                out.append(f"{i}. {head}{text}".rstrip())
            return out + [""]
        if t == "table":
            out = []
            if b["name"] in self.ctx.tab_referenced:
                out += [f'<a id="table-{b["num"]}"></a>', ""]
            cap = f"**Table {b['num']}.**"
            if b["caption"]:
                cap += " " + md_inline(b["caption"])
            out.append(cap)
            out.append("")
            out.append("| " + " | ".join(md_inline(h, True) for h in b["head"]) + " |")
            out.append("|" + "|".join("---" for _ in b["head"]) + "|")
            for r in b["rows"]:
                cells = []
                for i, c in enumerate(r):
                    s = md_inline(c, True)
                    if i in b["link_steps"]:
                        s = self.link_steps(plain_inline(c))
                    cells.append(s.replace("\n", " "))
                out.append("| " + " | ".join(cells) + " |")
            return out + [""]
        if t == "alert":
            out = [f"> [!{b['kind'].upper()}]"]
            inner = []
            for bb in b["blocks"]:
                inner += self.block(bb)
            while inner and inner[-1] == "":
                inner.pop()
            out += [("> " + ln) if ln else ">" for ln in inner]
            return out + [""]
        if t == "cmd":
            out = ["```bash"]
            for c in b["commands"]:
                out += c["lines"]
            return out + ["```", ""]
        if t == "out":
            text = out_text(b)
            lines = text.rstrip("\n").split("\n")
            fence = "```"
            body = [fence + ("json" if b["file"].endswith(".json") else "text")] + lines + [fence]
            if len(lines) > 30:
                return ([f"<details><summary>Output of example {b['id']} ({len(lines)} lines)</summary>", ""]
                        + body + ["", "</details>", ""])
            return [f"*Output of example {b['id']}:*", ""] + body + [""]
        if t == "fig":
            n = b["n"]
            alt = b["alt"] or plain_inline(b["title"])
            cap = f"**Figure {b['display']}.** *{md_inline(b['title'])}*"
            if b["caption"]:
                cap += " " + md_inline(b["caption"])
            return [f'<a id="figure-{b["display"]}"></a>', "",
                    f"![{md_esc(alt)}](figures/{F.file_name(n, b['display'])})", "", cap, ""]
        if t == "refs":
            out = []
            for i, it in enumerate(b["items"], 1):
                line = f"{i}. {md_inline(it['text'])}"
                if it["link"]:
                    line += f" [{it['link']}]({it['link']})"
                if it["why"]:
                    line += f" *{md_inline(it['why'])}*"
                out.append(line)
            return out + [""]
        raise BuildError(f"Markdown: unknown block {t}")

    def link_steps(self, text):
        def rep(m):
            sid = m.group(1)
            if sid in self.ctx.step_ids:
                return f"[{sid}](#{self.step_slug(sid)})"
            return sid
        return STEP_RE.sub(rep, MD_ESC.sub(r"\\\1", text))

    def step_slug(self, sid):
        for p in self.parts:
            for c in p["children"]:
                if c.get("kind") == "step" and c["id"] == sid:
                    seen = {}
                    return gh_slug(self.heading_plain(c), seen)
        return sid.lower()


def out_text(b):
    """The captured output as shown in a code block: the command, then the output."""
    if len(b["commands"]) == 1:
        return f"$ {b['commands'][0]}\n{b['text']}"
    return b["text"]


# ====================================================================== HTML
def h(text):
    return html.escape(str(text), quote=True)


class HtmlWriter:
    def __init__(self, ctx, doc, parts):
        self.ctx = ctx
        self.doc = doc
        self.parts = parts
        self.ids = set()
        self.copy_n = 0
        self.app = urls(doc).get("app", "")
        self.gl_ids = {str(c["num"]): c["id"] for p in parts if p["id"] == "guidelines"
                       for c in p["children"]}

    def uid(self, i):
        if i in self.ids:
            raise BuildError(f"HTML: duplicate id {i}")
        self.ids.add(i)
        return i

    def url(self, u):
        """Links into the web app become relative (index.html#...)."""
        if self.app and u.startswith(self.app):
            rest = u[len(self.app):]
            return "index.html" + rest if rest.startswith("#") or not rest else rest
        return u

    def crossrefs(self, text):
        """Escaped text with references to steps, sections and figures as links."""
        s = h(text)

        def steps(m):
            ids = re.sub(r"\b([A-G][1-9]\d?)\b",
                         lambda k: f'<a href="#{k.group(1)}">{k.group(1)}</a>'
                         if k.group(1) in self.ctx.step_ids else k.group(1), m.group(2))
            return m.group(1) + ids
        s = re.sub(r"\b(steps? )([A-G][1-9]\d?(?:(?:, | to | and | or )[A-G][1-9]\d?)*)", steps, s)
        s = GL_RE.sub(lambda m: f'<a href="#{self.gl_ids[m.group(0)]}">{m.group(0)}</a>'
                      if m.group(0) in self.gl_ids else m.group(0), s)
        s = re.sub(r"\b(Section) ([A-G])\b",
                   lambda m: f'{m.group(1)} <a href="#section-{m.group(2).lower()}">{m.group(2)}</a>', s)
        return s

    def inline(self, nodes, links=True):
        out = []
        for nd in nodes:
            k = nd[0]
            if k == "text":
                out.append(self.crossrefs(nd[1]) if links else h(nd[1]))
            elif k == "code":
                out.append(f"<code>{h(nd[1])}</code>")
            elif k == "em":
                out.append(f"<em>{self.inline(nd[1], links)}</em>")
            elif k == "strong":
                out.append(f"<strong>{self.inline(nd[1], links)}</strong>")
            elif k == "link":
                u = self.url(nd[1])
                ext = u.startswith("http")
                rel = ' rel="noopener"' if ext else ""
                cls = ' class="u"' if plain_inline(nd[2]).strip() == u else ""
                out.append(f'<a href="{h(u)}"{cls}{rel}>{self.inline(nd[2], False)}</a>')
            elif k == "sup":
                out.append(f"<sup>{self.inline(nd[1], links)}</sup>")
            elif k == "sub":
                out.append(f"<sub>{self.inline(nd[1], links)}</sub>")
            elif k == "ref":
                out.append(f'<a class="cite" href="#ref-{h(nd[2])}">[{nd[1]}]</a>')
            elif k == "par":
                key = nd[1]
                if key.startswith("paper:"):
                    src = "Kochanowski et al. 2013, " + self.ctx.paper[key[6:]][1]
                else:
                    src = self.ctx.params[key][1]
                out.append(f'<span class="par" title="Source: {h(src)}">{self.inline(nd[2], links)}</span>')
            elif k == "src":
                out.append(f'<span class="src">Source: {self.inline(nd[1], links)}</span>')
            elif k == "range":
                out.append(f'<span class="cell-range">{h(nd[1])}</span>')
            elif k == "xref":
                out.append(f'<a href="#{h(nd[1])}">{h(nd[2])}</a>' if links else h(nd[2]))
        return "".join(out)

    def render(self):
        doc = self.doc
        meta = doc["meta"]
        u = urls(doc)
        title_nodes = inl(meta["title"], self.ctx, "meta")
        desc = meta.get("description") or plain_inline(inl(meta.get("subtitle") or meta["title"], self.ctx, "meta"))
        kw = ", ".join(keywords(doc))
        canonical = u.get("protocol_page", "https://maciejkochanowski.github.io/mcmaster-epg/protocol.html")
        page_title = plain_inline(inl(meta["short_title"], self.ctx, "meta"))
        L = []
        L.append("<!DOCTYPE html>")
        L.append('<html lang="en">')
        L.append("<head>")
        L.append('<meta charset="utf-8">')
        L.append('<meta name="viewport" content="width=device-width, initial-scale=1">')
        L.append('<meta name="referrer" content="no-referrer">')
        L.append('<meta http-equiv="Content-Security-Policy" content="default-src \'self\'; '
                 "script-src 'self'; connect-src 'self'; style-src 'self'; "
                 "font-src 'self' https://cdn.jsdelivr.net; img-src 'self' data:; "
                 "base-uri 'none'; form-action 'none'\">")
        L.append(f'<meta name="description" content="{h(desc)}">')
        L.append(f'<meta name="keywords" content="{h(kw)}">')
        L.append(f'<meta name="author" content="{h(", ".join(a["name"] for a in authors(doc)))}">')
        L.append('<meta name="color-scheme" content="light dark">')
        L.append(f"<title>{h(page_title)}</title>")
        L.append(f'<link rel="canonical" href="{h(canonical)}">')
        L.append(FAVICON)
        L.append('<link rel="stylesheet" href="assets/style.css">')
        L.append('<link rel="stylesheet" href="assets/protocol.css">')
        L.append('<script src="assets/protocol.js" defer></script>')
        L.append("</head>")
        L.append('<body class="protocol-page">')
        L.append('<a class="skip-link" href="#main">Skip to the protocol</a>')
        L.append(self.topbar())
        L.append(self.hero(title_nodes))
        L.append('<div class="wrap p-layout">')
        L.append(self.toc())
        L.append('<main id="main" class="p-main" tabindex="-1">')
        for p in self.parts:
            L.append(self.part(p))
        L.append("</main>")
        L.append("</div>")
        L.append(self.footer())
        L.append("</body>")
        L.append("</html>")
        text = "\n".join(L) + "\n"
        self.check_anchors(text)
        return text

    def check_anchors(self, text):
        for m in re.finditer(r'href="#([^"]+)"', text):
            if m.group(1) not in self.ids and m.group(1) != "main":
                raise BuildError(f"HTML: broken internal link #{m.group(1)}")

    def topbar(self):
        u = urls(self.doc)
        gh = u.get("github", "https://github.com/maciejkochanowski/mcmaster-epg")
        return f"""<div class="topbar">
  <div class="wrap topbar-inner">
    <p class="brand"><a class="brand-link" href="index.html">{BRAND_SVG}<span>mcmaster-epg</span></a><span class="brand-sub">Protocol</span></p>
    <ul class="topbar-links">
      <li><a href="index.html">Open the app</a></li>
      <li><a href="{h(gh)}" rel="noopener">GitHub</a></li>
      <li class="tb-print"><button type="button" id="print-button" class="tb-button" hidden>Print or PDF</button></li>
      <li><button type="button" id="theme-toggle" class="theme-toggle" aria-label="Colour theme: automatic" hidden><svg viewBox="0 0 20 20" aria-hidden="true" focusable="false"><circle cx="10" cy="10" r="6.5" class="tt-ring"/><path d="M10 3.5a6.5 6.5 0 0 1 0 13z" class="tt-half"/></svg><span id="theme-toggle-text">Automatic</span></button></li>
    </ul>
  </div>
</div>"""

    def hero(self, title_nodes):
        doc = self.doc
        meta = doc["meta"]
        u = urls(doc)
        L = ['<header class="p-hero">', '  <div class="wrap p-hero-grid">', '    <div class="p-hero-text">']
        L.append(f"      <h1>{self.inline(title_nodes)}</h1>")
        if meta.get("subtitle"):
            L.append(f'      <p class="lead">{self.inline(inl(meta["subtitle"], self.ctx, "meta"))}</p>')
        # authors
        affs = []
        for a in authors(doc):
            if a.get("affiliation") and a["affiliation"] not in affs:
                affs.append(a["affiliation"])
        L.append('      <ul class="p-authors">')
        for a in authors(doc):
            sup = ""
            if a.get("affiliation"):
                sup = f"<sup>{affs.index(a['affiliation']) + 1}</sup>"
            orcid = ""
            if a.get("orcid"):
                orcid = (f' <a class="orcid" href="https://orcid.org/{h(a["orcid"])}" rel="noopener" '
                         f'aria-label="ORCID of {h(a["name"])}: {h(a["orcid"])}">{ORCID_SVG}</a>')
            role = (f' <span class="p-role">{h(a["role"])}</span>'
                    if "corresponding" in str(a.get("role", "")) else "")
            L.append(f'        <li><span class="p-author">{h(a["name"])}</span>{sup}{orcid}{role}</li>')
        L.append("      </ul>")
        L.append('      <ol class="p-affils">')
        for i, aff in enumerate(affs, 1):
            L.append(f'        <li value="{i}">{h(aff)}</li>')
        L.append("      </ol>")
        chips = [f'<span class="badge badge-strong">Protocol version {h(meta["version_protocol"])}</span>',
                 f'<a class="badge badge-link" href="{h(u.get("pypi", "https://pypi.org/project/mcmaster-epg/"))}" rel="noopener">mcmaster-epg {h(meta["tool_version"])}</a>']
        if meta.get("doi_concept"):
            chips.append(f'<a class="badge badge-link" href="https://doi.org/{h(meta["doi_concept"])}" rel="noopener">DOI {h(meta["doi_concept"])}</a>')
        chips.append(f'<a class="badge badge-link" href="https://creativecommons.org/licenses/by/4.0/" rel="noopener">Text and figures {h(meta.get("licence_content", "CC BY 4.0"))}</a>')
        chips.append(f'<span class="badge">{h(tested_with(self.ctx))}</span>')
        L.append('      <ul class="badges p-badges">')
        for c in chips:
            L.append(f"        <li>{c}</li>")
        L.append("      </ul>")
        L.append("    </div>")
        L.append(self.cite_box())
        L.append("  </div>")
        L.append(self.glance())
        L.append("</header>")
        return "\n".join(L)

    def cite_box(self):
        pc = protocol_citation(self.doc)
        sc = software_citation(self.doc)
        return f"""    <aside class="p-cite" aria-labelledby="cite-title">
      <h2 id="cite-title" class="p-cite-title">Cite this protocol</h2>
      <p class="p-cite-text" id="cite-protocol">{h(pc)}</p>
      <p class="p-cite-label">Software</p>
      <p class="p-cite-text p-cite-small" id="cite-software">{h(sc)}</p>
      <p class="p-cite-actions"><button type="button" class="copy secondary" data-copy="cite-protocol" hidden>Copy the protocol citation</button></p>
    </aside>"""

    def glance(self):
        secs = [p for p in self.parts if p["kind"] == "section"]
        if not secs:
            return ""
        L = ['  <nav class="wrap p-glance" aria-label="Procedure at a glance">', '    <ol class="glance">']
        for p in secs:
            n = len(p["children"])
            L.append(f'      <li><a href="#{p["id"]}"><span class="glance-letter" aria-hidden="true">{h(p["num"])}</span>'
                     f'<span class="glance-title">{self.inline(p["title"], False)}</span>'
                     f'<span class="glance-count">{n} step{"s" if n != 1 else ""}</span></a></li>')
        L.append("    </ol>")
        L.append("  </nav>")
        return "\n".join(L)

    def num_label(self, p):
        if p["num"] is None:
            return ""
        return f'<span class="sec-num">{h(p["num"])}</span>'

    def toc(self):
        L = ['<nav class="p-toc" aria-label="Contents">', '  <details class="toc-box" open>',
             '    <summary class="toc-summary">Contents</summary>', '    <ol class="toc">']
        for p in self.parts:
            num = f'<span class="toc-num">{h(p["num"])}</span>' if p["num"] else '<span class="toc-num"></span>'
            L.append(f'      <li><a href="#{p["id"]}">{num}<span class="toc-text">{self.inline(p["title"], False)}</span></a>')
            if p["children"]:
                L.append('        <ol class="toc-sub">')
                for c in p["children"]:
                    L.append(f'          <li><a href="#{c["id"]}"><span class="toc-num">{h(c["num"])}</span>'
                             f'<span class="toc-text">{self.inline(c["title"], False)}</span></a></li>')
                L.append("        </ol>")
            L.append("      </li>")
        L.append("    </ol>")
        L.append("  </details>")
        L.append("</nav>")
        return "\n".join(L)

    def part(self, p):
        pid = self.uid(p["id"])
        cls = "p-section" + (" p-procedure" if p["kind"] == "section" else "")
        L = [f'<section class="{cls}" id="{pid}" aria-labelledby="{pid}-h">',
             f'<h2 id="{self.uid(pid + "-h")}">{self.num_label(p)}<span class="sec-title">{self.inline(p["title"], False)}</span></h2>']
        for b in p["blocks"]:
            L.append(self.block(b))
        for c in p["children"]:
            L.append(self.step(c) if c.get("kind") == "step" else self.sub(c))
        L.append("</section>")
        return "\n".join(L)

    def sub(self, c):
        cid = self.uid(c["id"])
        L = [f'<section class="p-sub" id="{cid}" aria-labelledby="{cid}-h">',
             f'<h3 id="{self.uid(cid + "-h")}"><span class="sub-num">{h(c["num"])}</span>{self.inline(c["title"], False)}</h3>']
        for b in c["blocks"]:
            L.append(self.block(b))
        L.append("</section>")
        return "\n".join(L)

    def step(self, c):
        sid = self.uid(c["id"])
        kind = "Bench" if c["lab"] else "Software"
        L = [f'<article class="step{" step-lab" if c["lab"] else ""}" id="{sid}" aria-labelledby="{sid}-h">',
             '<header class="step-head">',
             f'<span class="step-id" aria-hidden="true">{h(c["num"])}</span>',
             f'<h3 id="{self.uid(sid + "-h")}"><span class="visually-hidden">Step {h(c["num"])}: </span>{self.inline(c["title"], False)}</h3>',
             f'<span class="step-kind">{kind}</span>',
             "</header>",
             '<dl class="step-fields">']
        for label, blocks in c["fields"]:
            cls = {"Note": " sf-note", "Warning": " sf-warning", "Important": " sf-important",
                   "Command": " sf-command", "Expected result": " sf-expected", "Source": " sf-source"}.get(label, "")
            inner = "\n".join(self.block(b) for b in blocks)
            L.append(f'<div class="sf{cls}"><dt>{h(label)}</dt><dd>{inner}</dd></div>')
        L.append("</dl>")
        for f in c["figures"]:
            L.append(self.block(f))
        if c.get("link"):
            L.append(f'<p class="step-app"><a class="app-link" href="{h(self.url(c["link"]["url"]))}">'
                     f'Open in the app: {self.inline(c["link"]["label"])}</a></p>')
        L.append("</article>")
        return "\n".join(L)

    def block(self, b):
        t = b["t"]
        if t == "p":
            return f"<p>{self.inline(b['c'])}</p>"
        if t in ("ul", "ol"):
            items = "".join(f"<li>{self.inline(it)}</li>" for it in b["items"])
            cls = f' class="{b["cls"]}"' if b.get("cls") else ""
            return f"<{t}{cls}>{items}</{t}>"
        if t == "notes":
            items = "".join(f"<li>{self.inline(it)}</li>" for it in b["items"])
            return f'<div class="table-notes"><p class="notes-label">Notes to the table</p><ol>{items}</ol></div>'
        if t == "dl":
            rows = []
            for term, blocks in b["items"]:
                inner = "".join(self.block(bb) for bb in blocks)
                rows.append(f"<div><dt>{self.inline(term)}</dt><dd>{inner}</dd></div>")
            return f'<dl class="defs">{"".join(rows)}</dl>'
        if t == "checklist":
            items = []
            for it in b["items"]:
                head = ""
                if it["label"]:
                    head += f'<span class="check-id">{h(it["label"])}</span>'
                if it["title"]:
                    head += f'<strong class="check-title">{self.inline(it["title"])}</strong>'
                inner = "".join(self.block(bb) for bb in it["blocks"])
                items.append(f'<li><div class="check-head">{head}</div>{inner}</li>')
            return f'<ol class="checklist">{"".join(items)}</ol>'
        if t == "table":
            tid = self.uid(f"table-{b['num']}")
            cap = f'<span class="tbl-num">Table {b["num"]}.</span> ' + (self.inline(b["caption"]) if b["caption"] else "")
            head = "".join(f'<th scope="col">{self.inline(x)}</th>' for x in b["head"])
            rows = []
            for r in b["rows"]:
                cells = []
                for i, c in enumerate(r):
                    s = self.inline(c)
                    if i in b["link_steps"]:
                        s = self.link_steps(plain_inline(c))
                    elif i in b["link_examples"]:
                        s = self.link_examples(plain_inline(c))
                    cells.append(f'<th scope="row">{s}</th>' if i == 0 else f"<td>{s}</td>")
                rows.append("<tr>" + "".join(cells) + "</tr>")
            cls = " table-wide" if b.get("cls") == "wide" else ""
            return (f'<div class="table-wrap{cls}" tabindex="0" role="region" aria-labelledby="{tid}-cap">'
                    f'<table id="{tid}"><caption id="{self.uid(tid + "-cap")}">{cap}</caption>'
                    f'<thead><tr>{head}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>')
        if t == "alert":
            label = {"note": "Note", "warning": "Warning", "important": "Important"}[b["kind"]]
            inner = "".join(self.block(bb) for bb in b["blocks"])
            return (f'<div class="alert alert-{b["kind"]}" role="note"><p class="alert-label">{label}</p>'
                    f"{inner}</div>")
        if t == "cmd":
            out = []
            for c in b["commands"]:
                self.copy_n += 1
                cid = self.uid(f"cmd-{b['step']}-{self.copy_n}")
                # each argument is one unit for line breaking, so a narrow screen wraps a
                # command between arguments, not inside "--threshold"
                text = "\n".join(" ".join(f'<span class="tok">{h(t)}</span>' for t in line.split(" "))
                                 for line in c["lines"])
                out.append(f'<div class="cmd"><pre tabindex="0"><code id="{cid}">{text}</code></pre>'
                           f'<button type="button" class="copy copy-cmd" data-copy="{cid}" hidden>Copy</button></div>')
            return "".join(out)
        if t == "out":
            text = out_text(b)
            lines = text.rstrip("\n").split("\n")
            label = f"Output of example {h(b['id'])}"
            if b["exit"]:
                label += f", exit code {b['exit']}"
            pre = f'<pre tabindex="0"><code>{h(text.rstrip(chr(10)))}</code></pre>'
            oid = f' id="{self.uid("out-" + b["id"])}"' if b.get("first") else ""
            if len(lines) > 30:
                return (f'<details class="output output-long"{oid}><summary>{label} '
                        f'<span class="out-lines">{len(lines)} lines</span></summary>{pre}</details>')
            return f'<figure class="output"{oid}><figcaption>{label}</figcaption>{pre}</figure>'
        if t == "fig":
            n = b["n"]
            wide, narrow = F.inline(n, self.ctx.doc)
            fid = self.uid(f"figure-{b['display']}")
            return (f'<figure class="plate" id="{fid}">'
                    f'<div class="plate-art">\n{wide}{narrow}</div>'
                    f'<figcaption><span class="plate-num">Figure {b["display"]}.</span> '
                    f'<span class="plate-title">{self.inline(b["title"])}</span> {self.inline(b["caption"])} '
                    f'<a class="plate-file" href="https://github.com/maciejkochanowski/mcmaster-epg/blob/main/docs/protocol/figures/{F.file_name(n, b["display"])}" rel="noopener">SVG file</a></figcaption></figure>')
        if t == "refs":
            items = []
            for it in b["items"]:
                rid = self.uid(f"ref-{it['key']}")
                link = f' <a href="{h(it["link"])}" rel="noopener">{h(it["link"])}</a>' if it["link"] else ""
                why = f'<span class="ref-why">{self.inline(it["why"])}</span>' if it["why"] else ""
                items.append(f'<li id="{rid}"><span class="ref-text">{self.inline(it["text"])}</span>{link}{why}</li>')
            return f'<ol class="refs">{"".join(items)}</ol>'
        raise BuildError(f"HTML: unknown block {t}")

    def link_steps(self, text):
        def rep(m):
            sid = m.group(1)
            return f'<a href="#{sid}">{sid}</a>' if sid in self.ctx.step_ids else sid
        return STEP_RE.sub(rep, h(text))

    def link_examples(self, text):
        def rep(m):
            eid = m.group(0)
            return f'<a href="#out-{eid}">{eid}</a>' if eid in self.ctx.out_blocks else eid
        return re.sub(r"\b[ET]\d\d[a-z]?\b", rep, h(text))

    def footer(self):
        doc = self.doc
        u = urls(doc)
        gh = u.get("github", "https://github.com/maciejkochanowski/mcmaster-epg")
        return f"""<footer class="site-footer">
  <div class="wrap footer-grid">
    <div class="footer-cite">
      <h2 class="footer-title">How to cite</h2>
      <p class="citation">{h(protocol_citation(doc))}</p>
      <p class="citation p-cite-small">{h(software_citation(doc))}</p>
      <p class="footer-version">{h(tested_with(self.ctx))}.</p>
    </div>
    <div class="footer-links-wrap">
      <h2 class="footer-title">Links</h2>
      <ul class="footer-links">
        <li><a href="index.html">The web app</a></li>
        <li><a href="{h(gh)}" rel="noopener">GitHub repository</a></li>
        <li><a href="{h(u.get('pypi', 'https://pypi.org/project/mcmaster-epg/'))}" rel="noopener">PyPI</a></li>
        <li><a href="{h(gh)}/blob/main/docs/protocol/PROTOCOL.md" rel="noopener">Protocol on GitHub</a></li>
        <li><a href="{h(gh)}/blob/main/CHANGELOG.md" rel="noopener">Changelog</a></li>
        <li><a href="{h(gh)}/tree/main/validation" rel="noopener">Validation reports</a></li>
      </ul>
    </div>
    <p class="footer-privacy">{h(licence_line(doc))} No cookies, no analytics, no storage.</p>
  </div>
</footer>"""


FAVICON = ('<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns=\'http://www.w3.org/2000/svg\' '
           'viewBox=\'0 0 32 32\'%3E%3Crect x=\'2\' y=\'2\' width=\'28\' height=\'28\' rx=\'6\' '
           'fill=\'%230B5D5B\'/%3E%3Cpath d=\'M11.3 6v20M20.7 6v20M6 16h20\' stroke=\'%23DCEBE8\' '
           'stroke-width=\'1.4\'/%3E%3Cellipse cx=\'16\' cy=\'16\' rx=\'3.6\' ry=\'2.4\' '
           'fill=\'%23F3E4C8\' stroke=\'%23A9670F\' stroke-width=\'1\'/%3E%3C/svg%3E">')
BRAND_SVG = ('<svg class="brand-mark" viewBox="0 0 24 24" aria-hidden="true" focusable="false">'
             '<rect x="1.5" y="1.5" width="21" height="21" rx="4.5" class="bm-frame"/>'
             '<path d="M8.5 4.5v15M15.5 4.5v15" class="bm-lane"/>'
             '<ellipse cx="12" cy="12.5" rx="2.6" ry="1.8" class="bm-egg"/></svg>')
ORCID_SVG = ('<svg class="orcid-mark" viewBox="0 0 24 24" aria-hidden="true" focusable="false">'
             '<circle cx="12" cy="12" r="11" class="orcid-bg"/>'
             '<path class="orcid-fg" d="M7.4 9.6h1.5v7.6H7.4zM8.15 6.6a.95.95 0 1 1 0 1.9.95.95 0 0 1 0-1.9z'
             'M10.6 9.6h3.1c2.6 0 3.9 1.8 3.9 3.8 0 2.2-1.6 3.8-3.9 3.8h-3.1zm1.5 1.35v4.9h1.5'
             'c1.8 0 2.5-1.2 2.5-2.45 0-1.4-.9-2.45-2.5-2.45z"/></svg>')


# ====================================================================== plain text (steps)
def txt_inline(nodes):
    out = []
    for nd in nodes:
        k = nd[0]
        if k in ("text", "code"):
            out.append(nd[1])
        elif k == "link":
            label = txt_inline(nd[2])
            out.append(label if label == nd[1] else f"{label} ({nd[1]})")
        elif k == "sup":
            out.append(unicode_script(txt_inline(nd[1]), SUP))
        elif k == "sub":
            out.append(unicode_script(txt_inline(nd[1]), SUB))
        elif k == "ref":
            out.append(f"[{nd[1]}]")
        elif k == "par":
            out.append(txt_inline(nd[2]))
        elif k == "src":
            out.append("(source: " + txt_inline(nd[1]) + ")")
        elif k == "range":
            out.append(f" ({nd[1]})")
        elif k == "xref":
            out.append(nd[2])
        else:
            out.append(txt_inline(nd[1]))
    return "".join(out)


def txt_blocks(blocks, indent=""):
    out = []
    for b in blocks:
        t = b["t"]
        if t == "p":
            out.append(indent + txt_inline(b["c"]))
        elif t in ("ul", "ol"):
            for i, it in enumerate(b["items"], 1):
                out.append(indent + ("- " if t == "ul" else f"{i}. ") + txt_inline(it))
        elif t == "notes":
            out.append(indent + "Notes to the table:")
            for i, it in enumerate(b["items"], 1):
                out.append(indent + f"{i}. " + txt_inline(it))
        elif t == "dl":
            for term, bb in b["items"]:
                out.append(indent + txt_inline(term) + ":")
                out += txt_blocks(bb, indent + "  ")
        elif t == "checklist":
            for i, it in enumerate(b["items"], 1):
                head = " ".join(x for x in (it["label"] or "", txt_inline(it["title"]) if it["title"] else "") if x)
                body = " ".join(txt_blocks(it["blocks"]))
                out.append(f"{indent}{i}. {head + '. ' if head else ''}{body}".rstrip())
        elif t == "table":
            out.append(indent + f"Table {b['num']}. " + (txt_inline(b["caption"]) if b["caption"] else ""))
            out.append(indent + " | ".join(txt_inline(x) for x in b["head"]))
            for r in b["rows"]:
                out.append(indent + " | ".join(txt_inline(c) for c in r))
        elif t == "alert":
            out.append(indent + b["kind"].capitalize() + ":")
            out += txt_blocks(b["blocks"], indent + "  ")
        elif t == "cmd":
            for c in b["commands"]:
                out += [indent + "    " + ln for ln in c["lines"]]
        elif t == "out":
            out.append(indent + f"Output of example {b['id']}:")
            out += [indent + "    " + ln for ln in out_text(b).rstrip("\n").split("\n")]
        elif t == "fig":
            out.append(indent + f"Figure {b['display']}. {txt_inline(b['title'])} {txt_inline(b['caption'])}".rstrip()
                       + f" (file figures/{png_name(b['display'], b['n'])})")
        elif t == "refs":
            for i, it in enumerate(b["items"], 1):
                line = f"{indent}{i}. {txt_inline(it['text'])}"
                if it["link"]:
                    line += " " + it["link"]
                out.append(line)
        out.append("")
    return out


def png_name(display, n):
    """PNG of the deposit: the displayed number and the name of the drawing."""
    return f"fig{display:02d}-{F.slug(n)}.png"


def step_texts(ctx, doc, parts):
    """{file name: text} of the per-step files of the deposit package."""
    files = {}
    meta = doc["meta"]
    by_id = {p["id"]: p for p in parts}

    def part_text(pid, heading):
        p = by_id.get(pid)
        if not p:
            return None
        lines = [heading, ""] + txt_blocks(p["blocks"])
        for c in p["children"]:
            lines += [f"{c['num']} {txt_inline(c['title'])}", ""] + txt_blocks(c["blocks"])
        return clean_txt(lines)

    overview = [plain_inline(inl(meta["title"], ctx, "meta")), ""]
    overview += [", ".join(a["name"] for a in authors(doc)), ""]
    if "abstract" in by_id:
        overview += txt_blocks(by_id["abstract"]["blocks"])
    overview += [tested_with(ctx) + ".", "", licence_line(doc), "", "Cite this protocol: " + protocol_citation(doc)]
    files["00-overview.txt"] = clean_txt(overview)
    for name, pid, head in (("01-guidelines.txt", "guidelines", "Guidelines"),
                            ("02-materials.txt", "materials", "Materials"),
                            ("03-safety.txt", "safety", "Safety warnings"),
                            ("04-before-start.txt", "before-start", "Before start"),
                            ("05-decision-guide.txt", "decision-guide", "Decision guide")):
        t = part_text(pid, head)
        if t:
            files[name] = t
    k = 10
    for p in parts:
        if p["kind"] != "section":
            continue
        for c in p["children"]:
            slug = re.sub(r"[^a-z0-9]+", "-", txt_inline(c["title"]).lower()).strip("-")
            if len(slug) > 40:
                slug = slug[:41].rsplit("-", 1)[0]
            lines = [f"{c['num']}. {txt_inline(c['title'])}", f"Section {p['num']}. {txt_inline(p['title'])}", ""]
            for label, blocks in c["fields"]:
                lines.append(label + ":")
                lines += txt_blocks(blocks, "  ")
            for f in c["figures"]:
                lines += txt_blocks([f])
            if c.get("link"):
                lines += [f"Open in the web app: {txt_inline(c['link']['label'])} ({c['link']['url']})", ""]
            if f"step {c['id']}" in ctx.p1_where:
                lines += ["protocols.io: add the component 'Protocol link' to P1 here: "
                          f"{ctx.p1['url']}", ""]
            files[f"{k:02d}-{c['id']}-{slug}.txt"] = clean_txt(lines)
            k += 1
    for name, pid, head in (("90-expected-results.txt", "expected-results", "Expected results"),
                            ("91-troubleshooting.txt", "troubleshooting", "Troubleshooting"),
                            ("92-references.txt", "references", "References"),
                            ("93-keywords.txt", "keywords", "Keywords"),
                            ("94-changelog.txt", "changelog", "Changelog of the protocol"),
                            ("95-sources.txt", "sources", "Sources of the stated values")):
        t = part_text(pid, head)
        if t:
            files[name] = t
    return files


def clean_txt(lines):
    text = "\n".join(ln.rstrip() for ln in lines)
    text = re.sub(r"\n{3,}", "\n\n", text).strip() + "\n"
    return text


# ====================================================================== deposit package
DOCX_TEAL = "0B5D5B"


def deposit_name(doc):
    return f"mcmaster-epg-protocol-v{doc['meta']['version_protocol']}"


def build_deposit(out_dir, doc, ctx, parts):
    """The protocols.io package: protocol.docx, steps/*.txt, figures/*.png, metadata.json,
    README.txt, and a zip of the folder. Returns the path of the zip."""
    import shutil
    import tempfile
    import zipfile

    import render_png

    out_dir = Path(out_dir).resolve()
    if out_dir in (REPO, PROTOCOL) or REPO.is_relative_to(out_dir):
        raise BuildError(f"refusing to write the deposit package into {out_dir}")
    name = deposit_name(doc)
    folder = out_dir / name
    if folder.exists():
        shutil.rmtree(folder)
    (folder / "steps").mkdir(parents=True)
    (folder / "figures").mkdir()
    # figures: standalone SVG rendered to PNG (light, white, 2x)
    with tempfile.TemporaryDirectory() as tmp:
        svgs = []
        for n in sorted(ctx.display, key=ctx.display.get):
            p = Path(tmp) / (png_name(ctx.display[n], n)[:-4] + ".svg")
            p.write_text(F.standalone(n, doc), encoding="utf-8")
            svgs.append(p)
        try:
            pngs = render_png.render(svgs, folder / "figures")
        except (render_png.RenderError, OSError) as e:
            raise BuildError(f"PNG rendering failed: {e}") from None
    for png in pngs:
        if png.stat().st_size > 1_500_000:
            raise BuildError(f"{png.name} is larger than 1.5 MB")
    # step files
    steps = step_texts(ctx, doc, parts)
    for fname, text in steps.items():
        with open(folder / "steps" / fname, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    # Word document
    build_docx(folder / "protocol.docx", doc, ctx, parts, folder / "figures")
    # README and metadata
    with open(folder / "README.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(deposit_readme(doc, ctx, parts, steps))
    meta = deposit_metadata(doc, ctx, parts, steps, folder)
    with open(folder / "metadata.json", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    zpath = out_dir / (name + ".zip")
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(folder.rglob("*")):
            if p.is_file():
                info = zipfile.ZipInfo((Path(name) / p.relative_to(folder)).as_posix(),
                                       date_time=(int(doc["meta"]["date"][:4]), int(doc["meta"]["date"][5:7]),
                                                  int(doc["meta"]["date"][8:10]), 0, 0, 0))
                info.compress_type = zipfile.ZIP_DEFLATED
                zf.writestr(info, p.read_bytes())
    return zpath


def figure_steps(parts):
    """{figure number: [step or part ids where it is placed]}."""
    where = {}

    def scan(blocks, label):
        for b in blocks:
            if b["t"] == "fig":
                where.setdefault(b["n"], []).append(label)
    for p in parts:
        scan(p["blocks"], plain_inline(p["title"]))
        for c in p["children"]:
            if c.get("kind") == "step":
                for _, blocks in c["fields"]:
                    scan(blocks, f"step {c['id']}")
                scan(c["figures"], f"step {c['id']}")
            else:
                scan(c["blocks"], f"{plain_inline(p['title'])} {c['num']}")
    return where


def deposit_metadata(doc, ctx, parts, steps, folder):
    meta = doc["meta"]
    abstract = ""
    for p in parts:
        if p["id"] == "abstract":
            abstract = "\n\n".join(txt_blocks(p["blocks"])).strip()
    figs = []
    where = figure_steps(parts)
    for n in sorted(ctx.figs, key=ctx.display.get):
        f = ctx.figs[n]
        figs.append({"number": ctx.display[n], "file": "figures/" + png_name(ctx.display[n], n),
                     "svg": f"docs/protocol/figures/{F.file_name(n, ctx.display[n])}",
                     "title": plain_inline(inl(f.get("title", ""), ctx, "figure")),
                     "caption": txt_inline(inl(f.get("caption", ""), ctx, "figure")),
                     "alt": f.get("alt", ""), "placed_in": where.get(n, [])})
    files = {}
    for p in sorted(folder.rglob("*")):
        if p.is_file() and p.name != "metadata.json":
            files[p.relative_to(folder).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    u = urls(doc)
    return {
        "title": meta["title"], "short_title": meta["short_title"],
        "type": meta.get("type", "Protocol"), "domain": meta.get("domain", ""),
        "version": meta["version_protocol"], "tool": "mcmaster-epg", "tool_version": meta["tool_version"],
        "date": meta["date"], "abstract": abstract, "keywords": keywords(doc),
        "authors": [{k: a[k] for k in ("name", "orcid", "affiliation", "role") if a.get(k)}
                    for a in authors(doc)],
        "corresponding_author": meta.get("corresponding_author", ""),
        "licence": {"text_and_figures": meta.get("licence_content", "CC BY 4.0"),
                    "software": meta.get("licence_software", "MIT")},
        "links": {"software_doi": f"https://doi.org/{meta.get('doi_concept', '')}",
                  "pypi": u.get("pypi", ""), "github": u.get("github", ""), "web_app": u.get("app", ""),
                  "protocol_page": u.get("protocol_page", ""), "method_paper": u.get("paper_doi", "")},
        "protocols_io_doi": meta.get("protocols_io_doi") or meta.get("doi_protocol")
        or "[to be assigned on publication]",
        "tested_with": ctx.manifest["versions"],
        "citation": protocol_citation(doc),
        "linked_protocols": [{"role": "laboratory protocol (P1)", "citation": p1_citation(ctx.p1),
                              "url": ctx.p1["url"], "steps": p1_steps(ctx)}],
        "steps": list(steps), "figures": figs, "sha256": files,
    }


def p1_steps(ctx):
    """Steps whose text cites P1 (where the protocols.io component 'Protocol link' goes)."""
    return [w.split()[1] for w in ctx.p1_where if w.startswith("step ")]


def deposit_readme(doc, ctx, parts, steps):
    meta = doc["meta"]
    where = figure_steps(parts)
    lines = [
        f"{meta['short_title']}: package for protocols.io",
        "",
        f"Protocol version {meta['version_protocol']} for mcmaster-epg {meta['tool_version']}. "
        "Built from docs/protocol/protocol.toml by docs/protocol/tools/build_protocol.py --deposit.",
        "",
        "Contents",
        "  protocol.docx   the whole protocol (title, authors, abstract, guidelines, materials, safety,",
        "                  before start, steps, figures, expected results, troubleshooting, references)",
        "  steps/          one plain-text file per part and per step, to paste into the step editor",
        "  figures/        the figures as PNG (2400 px wide, light theme, white background)",
        "  metadata.json   title, abstract, keywords, authors, licence, links, order of the files, SHA-256",
        "",
        "Import on protocols.io",
        "  1. Create a new protocol; either import protocol.docx, or paste the texts below.",
        "  2. Title, abstract, keywords, authors (with ORCID), licence CC BY 4.0: metadata.json and",
        "     steps/00-overview.txt.",
        "  3. Guidelines, Materials, Safety warnings, Before start: steps/01 to 05.",
        "  4. Steps: one protocols.io step per file steps/10-... onwards, in file order; use the",
        "     section named in the second line of each file.",
        "  5. Upload each figure into the step or part named below.",
        "  6. Expected results, troubleshooting, references and keywords: steps/90 to 95.",
        "",
        "Protocol link to P1",
        f"  The bench procedure is the companion protocol P1: {p1_citation(ctx.p1)}",
        f"  {ctx.p1['url']}",
        ("  In the protocols.io editor add the component 'Protocol link' pointing to P1 to step"
         + ("s " if len(p1_steps(ctx)) > 1 else " ") + ", ".join(p1_steps(ctx))
         + " (the step files end with the same note), and add P1 to the references."
         if p1_steps(ctx) else
         "  In the protocols.io editor add the component 'Protocol link' pointing to P1 to step A1, "
         "the first step that uses the counts from the bench, and add P1 to the references."),
        "",
        "Figures and where they belong",
    ]
    for n in sorted(ctx.figs, key=ctx.display.get):
        lines.append(f"  figures/{png_name(ctx.display[n], n)}  ->  {', '.join(where.get(n, []))}")
    lines += ["",
              "Publication and the protocols.io DOI only after the authors have checked the draft and",
              "confirmed it. The DOI then replaces [to be assigned on publication] in protocol.toml.",
              ""]
    return "\n".join(lines)


def build_docx(path, doc, ctx, parts, figdir):
    try:
        import docx
        from docx.enum.text import WD_BREAK
        from docx.opc.constants import RELATIONSHIP_TYPE as RT
        from docx.oxml import OxmlElement
        from docx.oxml.ns import qn
        from docx.shared import Cm, Pt, RGBColor
    except ImportError:
        raise BuildError("the deposit package needs python-docx (pip install python-docx)") from None
    import datetime

    meta = doc["meta"]
    d = docx.Document()
    sec = d.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, side, Cm(2.2))
    teal = RGBColor.from_string(DOCX_TEAL)

    def set_font(style_or_run, name):
        style_or_run.font.name = name
        el = style_or_run.element
        rpr = el.get_or_add_rPr()
        fonts = rpr.find(qn("w:rFonts"))
        if fonts is None:
            fonts = OxmlElement("w:rFonts")
            rpr.append(fonts)
        for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            fonts.set(qn(attr), name)

    styles = d.styles
    normal = styles["Normal"]
    set_font(normal, "Cambria")
    normal.font.size = Pt(10.5)
    normal.paragraph_format.space_after = Pt(5)
    normal.paragraph_format.line_spacing = 1.15
    for sname, size in (("Title", 20), ("Heading 1", 15), ("Heading 2", 12.5), ("Heading 3", 11)):
        st = styles[sname]
        set_font(st, "Calibri")
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = teal
    code = styles.add_style("Protocol Code", 1)
    code.base_style = normal
    set_font(code, "Consolas")
    code.font.size = Pt(8.5)
    code.paragraph_format.space_after = Pt(6)
    code.paragraph_format.line_spacing = 1.0
    small = styles.add_style("Protocol Small", 1)
    small.base_style = normal
    small.font.size = Pt(9)
    small.font.color.rgb = RGBColor(0x55, 0x62, 0x5E)

    def shade(paragraph, fill="EEF2F1"):
        ppr = paragraph._p.get_or_add_pPr()
        shd = OxmlElement("w:shd")
        shd.set(qn("w:val"), "clear")
        shd.set(qn("w:color"), "auto")
        shd.set(qn("w:fill"), fill)
        ppr.append(shd)

    def hyperlink(paragraph, url, text):
        r_id = paragraph.part.relate_to(url, RT.HYPERLINK, is_external=True)
        link = OxmlElement("w:hyperlink")
        link.set(qn("r:id"), r_id)
        run = OxmlElement("w:r")
        rpr = OxmlElement("w:rPr")
        color = OxmlElement("w:color")
        color.set(qn("w:val"), DOCX_TEAL)
        under = OxmlElement("w:u")
        under.set(qn("w:val"), "single")
        rpr.append(color)
        rpr.append(under)
        run.append(rpr)
        t = OxmlElement("w:t")
        t.text = text
        t.set(qn("xml:space"), "preserve")
        run.append(t)
        link.append(run)
        paragraph._p.append(link)

    def runs(paragraph, nodes, fmt=None):
        fmt = fmt or {}
        for nd in nodes:
            k = nd[0]
            if k == "text":
                r = paragraph.add_run(nd[1])
                r.italic = fmt.get("em")
                r.bold = fmt.get("strong")
                r.font.superscript = fmt.get("sup")
                r.font.subscript = fmt.get("sub")
            elif k == "code":
                r = paragraph.add_run(nd[1])
                set_font(r, "Consolas")
                r.font.size = Pt(9)
            elif k in ("em", "strong", "sup", "sub"):
                runs(paragraph, nd[1], {**fmt, k: True})
            elif k == "link":
                hyperlink(paragraph, nd[1], txt_inline(nd[2]))
            elif k == "ref":
                paragraph.add_run(f"[{nd[1]}]")
            elif k == "par":
                runs(paragraph, nd[2], fmt)
            elif k == "range":
                r = paragraph.add_run(f" ({nd[1]})")
            elif k == "xref":
                paragraph.add_run(nd[2])
            elif k == "src":
                r = paragraph.add_run("(source: " + txt_inline(nd[1]) + ")")
                r.italic = True
                r.font.size = Pt(9)

    def para(nodes, style=None, label=None):
        p = d.add_paragraph(style=style)
        if label:
            r = p.add_run(label + " ")
            r.bold = True
        runs(p, nodes)
        return p

    def code_block(text):
        p = d.add_paragraph(style="Protocol Code")
        lines = text.rstrip("\n").split("\n")
        for i, line in enumerate(lines):
            r = p.add_run(line)
            if i < len(lines) - 1:
                r.add_break(WD_BREAK.LINE)
        shade(p)
        return p

    def blocks(bl, label=None):
        first = True
        for b in bl:
            t = b["t"]
            lab = label if first else None
            first = False
            if t == "p":
                para(b["c"], label=lab)
            elif t == "ul":
                if lab:
                    para([], label=lab)
                for it in b["items"]:
                    para(it, style="List Bullet")
            elif t in ("ol", "checklist"):
                if lab:
                    para([], label=lab)
                for i, it in enumerate(b["items"], 1):
                    if t == "ol":
                        p = para([("text", f"{i}.\t")] + it)
                    else:
                        head = [("text", f"{i}.\t" + ((it["label"] + " ") if it["label"] else ""))]
                        if it["title"]:
                            head.append(("strong", it["title"] + [("text", ". ")]))
                        body = [n for bb in it["blocks"] if bb["t"] == "p" for n in bb["c"]]
                        p = para(head + body)
                    p.paragraph_format.left_indent = Cm(0.6)
                    p.paragraph_format.first_line_indent = Cm(-0.6)
            elif t == "notes":
                para([("text", "Notes to the table:")], style="Protocol Small")
                for i, it in enumerate(b["items"], 1):
                    para([("text", f"{i}. ")] + it, style="Protocol Small")
            elif t == "dl":
                for term, bb in b["items"]:
                    p = d.add_paragraph()
                    r = p.add_run(txt_inline(term) + ". ")
                    r.bold = True
                    first_p = bb[0] if bb and bb[0]["t"] == "p" else None
                    if first_p:
                        runs(p, first_p["c"])
                        blocks(bb[1:])
                    else:
                        blocks(bb)
            elif t == "table":
                cap = d.add_paragraph()
                r = cap.add_run(f"Table {b['num']}. ")
                r.bold = True
                if b["caption"]:
                    runs(cap, b["caption"])
                table = d.add_table(rows=1, cols=len(b["head"]))
                table.style = "Table Grid"
                for i, hcell in enumerate(b["head"]):
                    cell = table.rows[0].cells[i]
                    cell.paragraphs[0].text = ""
                    rr = cell.paragraphs[0].add_run(txt_inline(hcell))
                    rr.bold = True
                    rr.font.size = Pt(9)
                for row in b["rows"]:
                    cells = table.add_row().cells
                    for i, c in enumerate(row):
                        cp = cells[i].paragraphs[0]
                        runs(cp, c)
                        for rr in cp.runs:
                            rr.font.size = Pt(9)
                d.add_paragraph()
            elif t == "alert":
                p = para([], label=b["kind"].capitalize() + ".")
                inner = [n for bb in b["blocks"] if bb["t"] == "p" for n in bb["c"]]
                runs(p, inner)
                shade(p, "E3EFEC" if b["kind"] != "warning" else "F8E4E1")
            elif t == "cmd":
                if lab:
                    para([], label=lab)
                for c in b["commands"]:
                    code_block("\n".join(c["lines"]))
            elif t == "out":
                if lab:
                    para([], label=lab)
                para([("text", f"Output of example {b['id']}:")], style="Protocol Small")
                code_block(out_text(b))
            elif t == "fig":
                png = figdir / png_name(b["display"], b["n"])
                d.add_picture(str(png), width=Cm(16))
                cap = d.add_paragraph()
                r = cap.add_run(f"Figure {b['display']}. ")
                r.bold = True
                runs(cap, b["title"], {"strong": True})
                cap.add_run(" ")
                runs(cap, b["caption"])
            elif t == "refs":
                for i, it in enumerate(b["items"], 1):
                    p = para([("text", f"{i}. ")] + it["text"])
                    if it["link"]:
                        p.add_run(" ")
                        hyperlink(p, it["link"], it["link"])
                    if it["why"]:
                        p.add_run(" ")
                        runs(p, it["why"], {"em": True})

    # front matter
    d.add_paragraph(meta["title"], style="Title")
    sub = d.add_paragraph()
    sub.add_run(f"{meta['short_title']}. Protocol version {meta['version_protocol']} for "
                f"mcmaster-epg {meta['tool_version']}.").italic = True
    affs = []
    for a in authors(doc):
        if a.get("affiliation") and a["affiliation"] not in affs:
            affs.append(a["affiliation"])
    p = d.add_paragraph()
    for i, a in enumerate(authors(doc)):
        if i:
            p.add_run(", ")
        r = p.add_run(a["name"])
        r.bold = True
        if a.get("affiliation"):
            s = p.add_run(str(affs.index(a["affiliation"]) + 1))
            s.font.superscript = True
        if a.get("orcid"):
            p.add_run(" (ORCID ")
            hyperlink(p, f"https://orcid.org/{a['orcid']}", a["orcid"])
            p.add_run(")")
    for i, aff in enumerate(affs, 1):
        q = d.add_paragraph(style="Protocol Small")
        s = q.add_run(str(i))
        s.font.superscript = True
        q.add_run(" " + aff)
    if meta.get("corresponding_author"):
        d.add_paragraph(f"Corresponding author: {meta['corresponding_author']}.", style="Protocol Small")
    d.add_paragraph(tested_with(ctx) + ". " + licence_line(doc), style="Protocol Small")
    para([("text", protocol_citation(doc))], label="Cite this protocol:")
    for part in parts:
        num = part["num"]
        head = plain_inline(part["title"])
        if num == "Appendix":
            head = "Appendix. " + head
        elif num:
            head = f"{num}. {head}"
        d.add_heading(head, level=1)
        blocks(part["blocks"])
        for c in part["children"]:
            if c.get("kind") == "step":
                d.add_heading(f"{c['num']}. {plain_inline(c['title'])}", level=2)
                for label, bl in c["fields"]:
                    blocks(bl, label=label + ".")
                blocks(c["figures"])
                if c.get("link"):
                    p = d.add_paragraph()
                    p.add_run("Open in the web app: ")
                    hyperlink(p, c["link"]["url"], txt_inline(c["link"]["label"]))
            else:
                d.add_heading(f"{c['num']} {plain_inline(c['title'])}", level=2)
                blocks(c["blocks"])
    # footer with page numbers
    fp = sec.footer.paragraphs[0]
    fp.text = f"{meta['short_title']}, version {meta['version_protocol']}. Page "
    run = fp.add_run()
    for kind, text in (("begin", None), (None, "PAGE"), ("end", None)):
        if kind:
            fc = OxmlElement("w:fldChar")
            fc.set(qn("w:fldCharType"), kind)
            run._r.append(fc)
        else:
            instr = OxmlElement("w:instrText")
            instr.set(qn("xml:space"), "preserve")
            instr.text = text
            run._r.append(instr)
    cp = d.core_properties
    cp.title = meta["title"]
    cp.subject = meta["short_title"]
    cp.author = "; ".join(a["name"] for a in authors(doc))
    cp.keywords = "; ".join(keywords(doc))
    cp.comments = licence_line(doc)
    stamp = datetime.datetime.fromisoformat(meta["date"] + "T00:00:00")
    cp.created = stamp
    cp.modified = stamp
    cp.last_modified_by = cp.author
    cp.revision = 1
    d.save(str(path))


# ====================================================================== files
def css_with_figures(css_text):
    block = F.page_css()
    if CSS_BEGIN not in css_text or CSS_END not in css_text:
        raise BuildError(f"{CSS_PATH.as_posix()}: the figure-class markers are missing")
    head, rest = css_text.split(CSS_BEGIN, 1)
    _, tail = rest.split(CSS_END, 1)
    return head + CSS_BEGIN + "\n" + block + CSS_END + tail


def build_all(source):
    import tomllib
    try:
        with open(source, "rb") as fh:
            doc = tomllib.load(fh)
    except tomllib.TOMLDecodeError as e:
        raise BuildError(f"{source}: {e}") from None
    try:
        ctx, parts = build_model(doc)
        md = MdWriter(ctx, doc, parts).render()
        page = HtmlWriter(ctx, doc, parts).render()
        figs = {(FIG_REL / name).as_posix(): text
                for name, text in F.all_files(doc, ctx.display).items()}
    except F.FigureError as e:
        raise BuildError(str(e)) from None
    css_file = REPO / CSS_PATH
    css = css_with_figures(css_file.read_bytes().decode("utf-8").replace("\r\n", "\n"))
    files = {MD_PATH.as_posix(): md, HTML_PATH.as_posix(): page, CSS_PATH.as_posix(): css}
    files.update(figs)
    for name, text in files.items():
        if any(line != line.rstrip() for line in text.split("\n")) and not name.endswith(".svg"):
            raise BuildError(f"{name}: trailing spaces")
    return doc, ctx, parts, files


def write_files(files, root):
    figdir = Path(root) / FIG_REL
    if figdir.is_dir():
        keep = {Path(r).name for r in files if r.startswith(FIG_REL.as_posix())}
        for p in figdir.glob("fig*.svg"):
            if p.name not in keep:
                p.unlink()
    for rel, text in files.items():
        path = Path(root) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)


def check_files(files, root):
    bad = []
    for rel, text in files.items():
        path = Path(root) / rel
        if not path.is_file() or path.read_bytes().decode("utf-8").replace("\r\n", "\n") != text:
            bad.append(rel)
    figdir = Path(root) / FIG_REL
    if figdir.is_dir():
        known = {Path(r).name for r in files if r.startswith(FIG_REL.as_posix())}
        bad += [(FIG_REL / p.name).as_posix() + " (left over)" for p in figdir.glob("*.svg")
                if p.name not in known]
    return bad


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build PROTOCOL.md, web/protocol.html and the figures "
                                                 "from docs/protocol/protocol.toml.")
    parser.add_argument("--check", action="store_true", help="compare with the files on disk; write nothing")
    parser.add_argument("--deposit", metavar="DIR", help="also write the protocols.io package to DIR")
    parser.add_argument("--source", default=str(SOURCE), help="protocol source (default docs/protocol/protocol.toml)")
    parser.add_argument("--out", default=str(REPO), help="root folder of the written files (default: the repository)")
    args = parser.parse_args(argv)
    try:
        doc, ctx, parts, files = build_all(args.source)
        if args.check:
            bad = check_files(files, args.out)
            if bad:
                print("build_protocol: not up to date: " + ", ".join(bad), file=sys.stderr)
                return 1
            print(f"build_protocol: {len(files)} files up to date")
            return 0
        write_files(files, args.out)
        for rel in files:
            print(rel)
        if args.deposit:
            target = build_deposit(Path(args.deposit), doc, ctx, parts)
            print(f"deposit package: {target}")
    except BuildError as e:
        print(f"build_protocol: error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
