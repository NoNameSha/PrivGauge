"""Appendix B.5. Public aggregate screening with exact binomial weights."""

import csv, json, os, sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from decimal import Decimal as D, localcontext, ROUND_CEILING
from math import comb
from screen import inputs, fit


def isotonic_error(c, A):
    k = len(c) - 1
    blocks = []
    for j, v in enumerate(c):
        n = comb(k, j)
        blocks.append([1, n * (v - A * j), n])
        while len(blocks) > 1 and blocks[-2][1] * blocks[-1][2] < blocks[-1][1] * blocks[-2][2]:
            last = blocks.pop()
            blocks[-1] = [i + j for i, j in zip(last, blocks[-1])]
    offset = [(2 * t + n) // (2 * n) for length, t, n in blocks for _ in range(length)]
    b = [j * A + u for j, u in enumerate(offset)]
    assert all(0 <= r - l <= A for l, r in zip(b, b[1:]))
    err = [y - x for y, x in zip(c, b)]
    assert all(v - u - A <= r - l <= A for u, v, l, r in zip(c, c[1:], err, err[1:]))
    return F(sum(comb(k, j) * d * d for j, d in enumerate(err)), 2**k)


def envelope(L, R, marked, A):
    w = sorted(marked)
    prefix = [0]
    for t in w:
        prefix.append(prefix[-1] + t)
    best = F(0)
    for k in range(len(w) + 1):
        c = [0]
        for j in range(k):
            u = k - j - 1
            d = L - prefix[u] + (R - u - 1) * w[-1]
            assert 0 <= d <= 2 * A
            c.append(c[-1] + d)
        best = max(best, isotonic_error(c, A))
    return best


def selected(plan):
    total = F(0)
    for group in plan["groups"]:
        z, edge = inputs(group)
        freq = fit(z, edge, plan["A"])
        total += F(sum(d * d * n for d, n in freq.items()), sum(freq.values()))
    return total


def invert(info):
    if not info:
        return ["0", "open", "5"]
    with localcontext() as ctx:
        ctx.prec = 88
        pad = D("1e-80")
        v = D(info.numerator) / D(info.denominator) + pad

        def kl(t):
            if t == 1:
                return D(20).ln()
            return t * (20 * t).ln() + (1 - t) * ((1 - t) * 20 / 19).ln()

        b = ((kl(D(".8")) - pad) / v).to_integral_value(rounding=ROUND_CEILING)
        l, h = D(".05"), D(1)
        for _ in range(224):
            m = (l + h) / 2
            if kl(m) - pad > 16 * v:
                h = m
            else:
                l = m
        return [
            str(v.quantize(D("1e-12"), rounding=ROUND_CEILING)),
            b,
            (100 * h).quantize(D(".000001"), rounding=ROUND_CEILING),
        ]


def main(file):
    factors = json.loads((Path(os.environ["OUT"]) / "input/catalogues.json").read_text())
    raw = defaultdict(list)
    with file.open() as f:
        for row in csv.DictReader(f):
            raw[row["check_date"], row["vendor_name"]].append(max(0, int(100 * D(row["amount"]))))
    if sum(map(len, raw.values())) != 116144:
        raise ValueError("B.5 requires the earlier Chicago snapshot with amounts.")
    with open("bounds.csv", "x") as f:
        out = csv.writer(f)
        out.writerow(
            "query plan marked_keys candidate_widths information_upper necessary_B upper16_pct".split()
        )
        for mode in "CD":
            plan = factors["Chicago" + mode]
            active = []
            for (day, _), amts in raw.items():
                w = [x if mode == "D" else int(x > 0) for x in amts]
                rows = list(zip(w, [int(z >= 1000000) for z in amts]))
                L = sum(w)
                R = sum(v for u, v in rows)
                if L and R:
                    active.append((day, L, R, rows))
            A = max(max(L, max(u for u, _ in rows) * R) for day, L, R, rows in active)
            if A != plan["A"]:
                raise ValueError("Prepare from the same early snapshot before B.5.")
            dates = set()
            widths = 0
            total = F(0)
            for day, L, R, rows in active:
                marked = [(u, v) for u, v in rows if v * L + u * (R - v) > A]
                if not marked:
                    continue
                assert day not in dates and all(u > 0 and v == 1 for u, v in marked)
                dates.add(day)
                widths += len(marked) + 1
                total += envelope(L, R, [u for u, v in marked], A)
            for label, val in [("selected", selected(plan)), ("all_subsets", total)]:
                out.writerow([mode, label, len(dates), widths, *invert(val / (8 * A * A))])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
