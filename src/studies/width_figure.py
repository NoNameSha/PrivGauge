"""Plot the Retail crossings and simultaneous intervals in Figure 1c."""

from pathlib import Path
from csv import DictReader
from html import escape
from math import ceil, isfinite

key = "Retail_product"


def read(file):
    with Path(file).open(newline="") as f:
        return [r for r in DictReader(f) if r["key"] == key]


one, many = (
    {r["method"]: r for r in read("public_crossings.csv")}[a] for a in ("Nested1", "Nested128")
)
(saving,) = read("public_savings.csv")
if not all(
    r[k] and isfinite(float(r[k])) for r in (one, many) for k in ("first", "earliest", "latest")
):
    print("A crossing is censored. Inspect public_crossings.csv before plotting.")
    raise SystemExit
assert one["G"] == many["G"]
limit = max(10, 10 * ceil(max(float(r["latest"]) for r in (one, many)) / 10))
ink, pale, blue, brown = "#132D3F", "#D5E0E6", "#145782", "#963F12"
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 630 576" width="630" height="576" role="img" aria-labelledby="title">',
    '<title id="title">First observed 80% power crossings for Nested, with simultaneous 95% limits</title>',
    '<rect width="630" height="576" fill="white"/>',
]


def txt(x, y, t, sz=32, color=ink, weight=400, align="middle"):
    svg.append(
        f'<text x="{x}" y="{y}" text-anchor="{align}" font-family="Arial, Helvetica, sans-serif" font-weight="{weight}" font-size="{sz}" fill="{color}">{escape(t)}</text>'
    )


def line(x, y, x2, y2, c=ink, w=3):
    svg.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"/>')


def pos(b):
    return 23 + 580 * float(b) / limit


txt(315, 39, "(c)  Calls to reach 80% power", 36, ink, 700)
line(8, 60, 622, 60)
txt(315, 101, f"Nested on the same {one['G']} products")
for i in range(0, limit + 1, 10):
    line(pos(i), 180, pos(i), 364, pale, 2)
    txt(pos(i), 408, str(i), 29)
line(23, 364, 603, 364, pale, 2)


def fmt(r, k):
    return f"{float(r[k]):.0f}"


for name, r, y, c in [
    ("1 row per product", one, 204, brown),
    ("128 rows per product", many, 328, blue),
]:
    svg.append(f'<rect x="5" y="{y - 74}" width="620" height="43" fill="white"/>')
    txt(15, y - 43, name, 31, c, 700, "start")
    txt(
        615,
        y - 43,
        f"{fmt(r, 'first')}  [{fmt(r, 'earliest')}–{fmt(r, 'latest')}]",
        31,
        c,
        700,
        "end",
    )
    x = pos(r["first"])
    lo, hi = pos(r["earliest"]), pos(r["latest"])
    line(23, y, x, y, c, 24)
    line(lo, y, hi, y, ink, 4)
    for u in (lo, hi):
        line(u, y - 16, u, y + 16, ink, 3)
    svg.append(f'<circle cx="{x}" cy="{y}" r="8" fill="{c}" stroke="white" stroke-width="2"/>')
line(8, 448, 622, 448)
txt(
    315,
    497,
    f"{fmt(saving, 'saving')} fewer calls  [{fmt(saving, 'min_saved')}–{fmt(saving, 'max_saved')}]",
    33,
    ink,
    700,
)
txt(315, 548, f"Power at six calls    {float(one['at6']):.2f}% → {float(many['at6']):.2f}%", 30)
Path("figure1c.svg").write_text("\n".join(svg + ["</svg>"]) + "\n", encoding="utf-8")
