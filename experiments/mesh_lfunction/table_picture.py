"""The table so far as one page: docs/table.html.

Every tile is read from the stored results of the scans; nothing is typed in by hand except the plain names of
the cells.

  low_dimension_scan.json   the special values of the cells of two and three variables
  node_rule.json            the special values of the cells of four variables, with twisted cards and ranks
  slope_formula.json        the 14 hypergeometric families
  slope_cells.json          the slopes of the twisted cards on the cells

The tiles of three variables are sorted by the field of each card (the field Q(sqrt(D)) by whose characters the
card is built), read from the LMFDB. The list of fields that can carry a card of this kind with whole-number
coefficients is computed here with PARI: the imaginary quadratic fields in which every class squares to 1. The
search runs to |D| = 20000 and finds 65, the number in Schuett, "CM newforms with rational coefficients"
(arXiv:math/0511228), where the list is complete if the Riemann hypothesis for these fields holds.

Run:  python3 table_picture.py        (about 10 seconds, needs the LMFDB mirror)
"""
import html
import json
import os
import sys
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

NAMES = {
    "K^2": "square net", "F3": "triangular net", "K^3": "simple cubic net", "F4": "body-centred cubic net",
    "R4": "face-centred cubic and diamond nets", "K F3": "stacked triangular net", "K^4": "4D mesh",
    "S33": "gluon surface, three faces of SU(3)", "R5": "four-loop Feynman diagram",
    "F3^2": "two triangular nets", "F5": "one face of SU(5)",
}


def load(name):
    data = json.load(open(os.path.join(HERE, name)))
    if isinstance(data, dict):
        for key in ("points", "rows"):
            if key in data:
                return data[key]
    return data


def system(cell):
    pretty = cell.replace("^2", "²").replace("^3", "³").replace("^4", "⁴")
    return NAMES[cell] if cell in NAMES else "cell " + pretty


def values(ms):
    """-6, 6 is written ±6; an entry that is text is kept as it is."""
    text = [m for m in ms if isinstance(m, str)]
    ms, out = sorted(set(m for m in ms if not isinstance(m, str))), []
    for m in ms:
        if m < 0 and -m in ms:
            continue
        out.append(("±%d" % m) if m > 0 and -m in ms else str(m).replace("-", "−"))
    return ", ".join(out + text)


RCSR = {"ild": "net ild, 12 neighbours", "bcu-x": "body-centred net with 14 neighbours", "bct": "net bct, 10 neighbours",
        "nbo": "NbO net", "flu": "fluorite net", "srs": "SrSi2 net", "sqp": "net sqp, 5 neighbours"}
SKIP = ("pcu", "bcu", "fcu", "dia", "hex")                   # in low_dimension_scan.json already


def rcsr_rows():
    """(net, card, kind, value of M, every part has a formula) for the new nets of rcsr_scan.json with a card"""
    from math import isqrt
    path = os.path.join(HERE, "rcsr_scan.json")
    if not os.path.exists(path):
        return []
    out = []
    for info in json.load(open(path)):
        if info["net"] in SKIP:
            continue
        for r in info.get("rows", []):
            if not r["card"]:
                continue
            v = r["value"]
            if r["variable"] == "M":
                ms = [v]
            elif isqrt(v) ** 2 == v:
                ms = sorted({isqrt(v), -isqrt(v)})
            else:
                k = max(j for j in range(1, isqrt(v) + 1) if v % (j * j) == 0)
                ms = ["±%s√%d" % ("" if k == 1 else k, v // (k * k))]
            named = r["digits"] >= 20 and all(r["names"].values())
            out.append((RCSR.get(info["net"], "net " + info["net"]), r["card"], r["kind"], ms, named))
    return out


def fields():
    """The fundamental discriminants D < 0 whose class group has every element of order 1 or 2."""
    import cypari
    pari = cypari.pari
    return [int(d) for d in pari("select(D -> isfundamental(D) && "
                                 "vecmax(concat([1], quadclassunit(D).cyc)) <= 2, vector(20000, k, -k))")]


def card_fields(labels):
    import psycopg2
    from route.identify import MIRROR
    cur = psycopg2.connect(**MIRROR).cursor()
    cur.execute("select label, cm_discs from mf_newforms where label = any(%s)", (list(labels),))
    return {label: (discs[0] if discs else None) for label, discs in cur.fetchall()}


def gather():
    low = load("low_dimension_scan.json")
    plane = [(system(r["cell"]), r["M"], r["names"].get("c0 re") or r["names"].get("c0 im")) for r in low
             if r["weight"] == 2]

    space, unmatched, flat = OrderedDict(), [], 0
    for r in low:
        if r["weight"] != 3:
            continue
        if r["kind"] == "flat":
            flat += 1
        elif r["card"] is None:
            unmatched.append((system(r["cell"]), r["M"]))
        else:
            space.setdefault(r["card"], {}).setdefault(system(r["cell"]), []).append(r["M"])

    formulas = low_count = sum(len(ms) for sy in space.values() for ms in sy.values())
    for net, card, kind, ms, named in rcsr_rows():
        space.setdefault(card, {}).setdefault(net, []).extend(ms)
        formulas += named

    # four variables: one entry per twisted card; Q R4 has the walk numbers of K^4 and is the same system
    four = {0: OrderedDict(), 1: OrderedDict(), 2: OrderedDict()}
    two_characters = []
    for r in load("node_rule.json"):
        if r["cell"] == "Q R4":
            continue
        if len(r["twisted"]) == 2:
            two_characters.append((system(r["cell"]), r["M"], list(zip(r["twisted"], r["ranks"]))))
            continue
        card = r["twisted"][0] if r["twisted"] else r["card"]
        rank = r["ranks"][0] if r["ranks"] else 0
        four[rank].setdefault(card, {}).setdefault(system(r["cell"]), []).append(r["M"])
    for r in load("slope_formula.json"):
        four[r["rank"]].setdefault(r["twisted"], {}).setdefault("hypergeometric family " + r["family"], [])

    slope = {r["twisted"]: r["slope"] for r in load("slope_formula.json") if r["rank"] == 1}
    slope.update({r["twisted"]: r["slope"] for r in load("slope_cells.json") if r["rank"] == 1})
    return plane, space, unmatched, flat, four, two_characters, slope, formulas, low_count


def systems_html(systems):
    rows = []
    for name, ms in systems.items():
        at = (" <span class='at'>M = %s</span>" % values(ms)) if ms else ""
        rows.append("<li>%s%s</li>" % (html.escape(name), at))
    return "<ul>%s</ul>" % "".join(rows)


def tile(kind, label, systems, note=""):
    shared = len(systems)
    tag = "<span class='shared'>shared by %d systems</span>" % shared if shared > 1 else ""
    note = "<div class='note'>%s</div>" % note if note else ""
    return "<article class='tile %s'><h4>%s</h4>%s%s%s</article>" % (kind, html.escape(label), note,
                                                                     systems_html(systems), tag)


def page():
    plane, space, unmatched, flat, four, two_characters, slope, formulas, low_count = gather()
    disc = card_fields(space)
    allowed = fields()
    used = sorted({d for d in disc.values() if d}, reverse=True)

    out = []
    # two variables
    out.append("<section><header><h2>Two Variables: Plane Nets</h2><p>Every constant is a logarithm of whole "
               "numbers over π. %d of %d special values.</p></header><div class='grid'>" % (len(plane), len(plane)))
    for name, m, const in plane:
        const = (const or "").replace("(1/4) π / π", "1/4").replace("π / π", "1").replace(" / π", "/π")
        out.append("<article class='tile log'><h4 class='plain'>%s</h4><div class='note'>M = %s</div>"
                   "<div class='const'>%s</div></article>" % (html.escape(name), str(m).replace("-", "−"),
                                                               html.escape(const)))
    out.append("</div></section>")

    # three variables
    count = low_count + len(rcsr_rows())
    out.append("<section><header><h2>Three Variables: Crystal Nets</h2><p>The constant at a special value is a "
               "multiple of the value L(1)/π of its L-function at %d of the %d special values with an L-function, "
               "and at every one whose net has an equation of order 3. Each L-function belongs to one number "
               "field, and only %d fields can carry one of this kind. The scan has reached %d of them.</p></header>"
               % (formulas, count, len(allowed), len(used)))
    out.append("<h3>The %d Fields</h3><div class='slots' role='list'>" % len(allowed))
    for d in allowed:
        cards = [c for c in space if disc.get(c) == d]
        if cards:
            tip = "D = %d: %s" % (d, ", ".join(cards))
            out.append("<span role='listitem' class='slot on' title='%s'>%s</span>" % (tip, str(d).replace("-", "−")))
        else:
            out.append("<span role='listitem' class='slot' title='D = %d: no net yet'>%s</span>"
                       % (d, str(d).replace("-", "−")))
    out.append("</div><p class='key'>A filled slot has a net. The number is the discriminant D of the field "
               "Q(√D).</p>")
    out.append("<h3>The L-Functions Inside the %d Fields</h3><div class='grid'>" % len(allowed))
    for d in used:
        for c in [c for c in space if disc.get(c) == d]:
            out.append(tile("value", c, space[c], "field Q(√%s)" % str(d).replace("-", "−")))
    out.append("</div>")
    other = [c for c in space if not disc.get(c)]
    out.append("<h3>Outside the %d Fields</h3><div class='grid'>" % len(allowed))
    for c in other:
        out.append(tile("value", c, space[c], "the square of a card of two numbers per prime"))
    for name, m in unmatched:
        out.append("<article class='tile none'><h4 class='plain'>no match</h4><div class='note'>M = %s</div>"
                   "<ul><li>%s</li></ul></article>" % (str(m).replace("-", "−"), html.escape(name)))
    out.append("</div></section>")

    # four variables
    n0 = sum(max(1, len(ms)) for s in four[0].values() for ms in s.values())
    n1 = sum(max(1, len(ms)) for s in four[1].values() for ms in s.values())
    out.append("<section><header><h2>Four Variables: 4D Meshes, Gluon Surfaces, Feynman Diagrams</h2>"
               "<p>The zeros of the L-function at its centre sort the systems, and each zero brings a new constant."
               "</p></header>")
    out.append("<h3>No Zero: Every Constant Is a Value of the L-Function</h3><div class='grid'>")
    for c, s in four[0].items():
        out.append(tile("value", c, s))
    out.append("</div><h3>One Zero: One New Constant, Given by the Slope</h3><div class='grid'>")
    for c, s in sorted(four[1].items(), key=lambda kv: -len(kv[1])):
        note = "slope %s" % str(slope[c])[:12] if c in slope else ""
        out.append(tile("new", c, s, note))
    out.append("</div><h3>Two Characters: One New Constant</h3><div class='grid'>")
    for name, m, pairs in two_characters:
        label = " + ".join(p[0] for p in pairs)
        note = "zeros: " + " and ".join(str(p[1]) for p in pairs)
        out.append(tile("new", label, {name: [m]}, note))
    out.append("</div><h3>Two Zeros: Open</h3><div class='grid'>")
    for c, s in four[2].items():
        out.append(tile("open", c, s, "one derivative does not give its constants"))
    out.append("</div></section>")

    stats = (len(plane), count, len(unmatched), len(four[0]), len(four[1]) + len(two_characters), len(four[2]))
    return TEMPLATE.replace("{{BODY}}", "\n".join(out)).replace("{{STATS}}", STATS % stats)


STATS = """<div class='stats'>
<div><b>%d</b><span>plane constants, all logarithms</span></div>
<div><b>%d</b><span>special values of crystal nets with an L-function</span></div>
<div><b>%d</b><span>special values of the stacked triangular net without a match</span></div>
<div><b>%d</b><span>L-functions of four variables with no zero</span></div>
<div><b>%d</b><span>entries with a new constant</span></div>
<div><b>%d</b><span>entry with two zeros</span></div>
</div>"""

TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Extended table so far</title>
<meta name="claude:search" content="A table of L-functions of physical systems, drawn as tiles in the manner of a periodic table. Rows are the number of variables of the system (plane nets, crystal nets, four-dimensional meshes, gluon surfaces and Feynman diagrams) and each tile is one L-function label with the systems that carry it. A strip of 65 number fields shows which slots for crystal nets are filled.">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@400;500;600&display=swap" rel="stylesheet">
<style>
/* layout: three bands by number of variables; inside a band, groups of tiles; one tile per L-function */
:root {
  color-scheme: light;
  --page: #f3f4f6; --surface: #ffffff; --ink: #191919; --ink-2: #5f6368; --line: #d9dce1;
  --value: #257de0; --new: #f47230; --log: #00b894;
  --body: "IBM Plex Sans", system-ui, -apple-system, "Segoe UI", sans-serif;
  --mono: "IBM Plex Mono", ui-monospace, "SF Mono", Menlo, monospace;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    color-scheme: dark;
    --page: #121315; --surface: #1c1d20; --ink: #efefef; --ink-2: #a2a5ab; --line: #34363b;
    --value: #338ced; --new: #e76624; --log: #00a888;
  }
}
:root[data-theme="dark"] {
  color-scheme: dark;
  --page: #121315; --surface: #1c1d20; --ink: #efefef; --ink-2: #a2a5ab; --line: #34363b;
  --value: #338ced; --new: #e76624; --log: #00a888;
}
* { box-sizing: border-box; }
html, body { margin: 0; }
body { background: var(--page); color: var(--ink); font: 400 15px/1.5 var(--body); }
main { max-width: 1180px; margin: 0 auto; padding: 32px 20px 64px; display: flex; flex-direction: column; gap: 36px; }
h1 { font: 600 30px/1.2 var(--body); margin: 0 0 8px; text-wrap: balance; }
h2 { font: 600 20px/1.3 var(--body); margin: 0 0 4px; text-wrap: balance; }
h3 { font: 600 12px/1.4 var(--body); letter-spacing: .06em; text-transform: uppercase; color: var(--ink-2); margin: 22px 0 10px; }
p { margin: 0; max-width: 70ch; color: var(--ink-2); }
.lede { color: var(--ink); }
.legend { display: flex; flex-wrap: wrap; gap: 8px 20px; margin-top: 14px; font-size: 13px; color: var(--ink-2); }
.legend span { display: inline-flex; align-items: center; gap: 8px; }
.legend i { width: 14px; height: 14px; border-radius: 3px; display: inline-block; }
.stats { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; }
.stats div { background: var(--surface); border: 1px solid var(--line); border-radius: 8px; padding: 12px 14px; display: flex; flex-direction: column; gap: 2px; }
.stats b { font: 600 26px/1.1 var(--mono); font-variant-numeric: tabular-nums; }
.stats span { font-size: 12.5px; color: var(--ink-2); line-height: 1.35; }
section { border-top: 2px solid var(--ink); padding-top: 14px; }
section > header { margin-bottom: 14px; }
.grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(200px, 1fr)); gap: 10px; }
.tile { background: var(--surface); border: 1px solid var(--line); border-left: 5px solid var(--ink-2); border-radius: 6px; padding: 10px 12px 12px; display: flex; flex-direction: column; gap: 4px; min-width: 0; }
.tile.value { border-left-color: var(--value); }
.tile.new { border-left-color: var(--new); }
.tile.log { border-left-color: var(--log); }
.tile.open { border-left-color: var(--ink); border-left-style: double; border-left-width: 7px; }
.tile.none { border: 1.5px dashed var(--ink-2); background: transparent; }
.tile h4 { margin: 0; font: 600 17px/1.25 var(--mono); overflow-wrap: anywhere; }
.tile h4.plain { font: 600 15px/1.3 var(--body); }
.tile .note, .tile .const { font: 400 12.5px/1.4 var(--mono); color: var(--ink-2); overflow-wrap: anywhere; }
.tile .const { color: var(--ink); }
.tile ul { list-style: none; margin: 4px 0 0; padding: 0; font-size: 13px; line-height: 1.4; display: flex; flex-direction: column; gap: 2px; }
.tile .at { color: var(--ink-2); font-family: var(--mono); font-size: 12px; white-space: nowrap; }
.shared { align-self: flex-start; margin-top: 6px; font-size: 11.5px; font-weight: 600; border: 1px solid var(--ink); border-radius: 999px; padding: 1px 8px; }
.slots { display: flex; flex-wrap: wrap; gap: 4px; }
.slot { font: 400 11px/1 var(--mono); font-variant-numeric: tabular-nums; min-width: 46px; text-align: center; padding: 7px 4px; border: 1px dashed var(--line); border-radius: 4px; color: var(--ink-2); cursor: default; }
.slot.on { background: var(--value); border: 1px solid var(--value); color: #fff; font-weight: 600; }
.slot:hover { border-color: var(--ink); }
.key { margin-top: 10px; font-size: 13px; }
.key .slot { display: inline-block; margin: 0 6px 0 0; }
.key .slot + .slot, .key .slot:nth-of-type(2) { margin-left: 14px; }
footer { font-size: 13px; color: var(--ink-2); border-top: 1px solid var(--line); padding-top: 14px; }
</style>
</head>
<body>
<main>
<div>
<h1>The Extended Table So Far</h1>
<p class="lede">Each tile is one L-function, named by its label in the LMFDB, with the physical systems that carry it. The bands are the number of variables of the system. M is the value of the parameter (an energy or a mass) at which the L-function was read.</p>
<div class="legend">
<span><i style="background:var(--log)"></i>logarithm over π</span>
<span><i style="background:var(--value)"></i>constant is a value of the L-function</span>
<span><i style="background:var(--new)"></i>one new constant, given by the slope</span>
<span><i style="background:var(--ink)"></i>two zeros, open</span>
<span><i style="border:1.5px dashed var(--ink-2)"></i>no L-function matched yet</span>
</div>
</div>
{{STATS}}
{{BODY}}
<footer>Drawn by experiments/mesh_lfunction/table_picture.py from the stored scans of 20 December 2026. Flat special values of three variables are left out, and so are the special values of the RCSR scan without an L-function. The count of 65 fields is computed up to discriminant −20000 and is the complete list if the Riemann hypothesis for these fields holds.</footer>
</main>
</body>
</html>
"""

if __name__ == "__main__":
    text = page()
    path = os.path.join(ROOT, "docs", "table.html")
    open(path, "w").write(text)
    print("wrote", path, len(text), "characters")
