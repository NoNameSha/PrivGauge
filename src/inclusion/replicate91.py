import os

"""Verify the one-row and many-row Retail certificates independently."""
from pathlib import Path
from decimal import Decimal as X, getcontext, ROUND_HALF_EVEN, ROUND_CEILING
from math import comb
import json, time, multiprocessing as mp

getcontext().prec = 90
D = 10**12
a1 = json.loads(Path("one-certificate.json").read_text())
a2 = json.loads(Path("many-certificate.json").read_text())
m = sorted(
    json.loads(Path("catalog.json").read_text())["Retail_product"]["capacities"], reverse=True
)
assert len(m) == 25
s = 2 * m[0]
r = (-X(1) / s).exp()
rho = [X(1)]
for h in range(128 * (s - 128) + 1):
    rho.append(rho[-1] * r)
q = 1 / (X(1) + (-X(".5")).exp())
base = X(129) / 128


def pack(a):
    return int.from_bytes(b"".join(v.to_bytes(12, "little") for v in a), "little")


def convolve(x, y, up):
    u = pack(x)
    v = pack(y)
    # Bound on every coefficient, independent of support length.
    assert sum(x) * sum(y) < 2**96
    z = (u * v).to_bytes(12 * (len(x) + len(y) - 1), "little")
    return [
        (int.from_bytes(z[j : j + 12], "little") + (D - 1 if up else 0)) // D
        for j in range(0, len(z), 12)
    ]


def one():
    ref = [D]
    start = 0

    def ceil(x):
        return int(x.to_integral_value(rounding=ROUND_CEILING))

    for i, v in enumerate(m):
        hist = {}
        d = 2 * v - 1
        for y in range(d + 1):
            P1 = rho[d - y] / (1 + r)
            if y not in (0, d):
                P1 *= 1 - r
            if abs(2 * y - d) <= m[0]:
                hist[0] = hist.get(0, 0) + ceil(D * P1)
                continue
            ratio = (q if y * 2 > d else 1 - q) * (1 + rho[y] / rho[d - y])
            j = 0
            if ratio < 1:
                while base**j > ratio:
                    j -= 1
            else:
                while base ** (j + 1) <= ratio:
                    j += 1
            a = (ratio / base**j - 1) * 128
            for pos, mass in ((j, 1 - a), (j + 1, a)):
                hist[pos] = hist.get(pos, 0) + ceil(D * P1 * mass)
        left = min(hist)
        p = [hist.get(j, 0) for j in range(left, max(hist) + 1)]
        assert [v, left, p] == a1["groups"][i]
        start += left
        ref = convolve(ref, p, 1)
    out = [D]
    for b in range(1, 45):
        out = convolve(out, ref, 1)
        if b in [6, 44]:
            t = X(3) if b == 6 else X(11) / 4
            result = t / 20
            u = base ** (start * b)
            for p in out:
                if u * t >= 1:
                    break
                result += X(p) / D * (1 - u * t)
                u *= base
            print("one", b, "independent bound", str(result)[:20], flush=True)
            assert result < (X(".22523") if b == 6 else X(".79782"))


def intervals():
    from fractions import Fraction as frac

    up = {}
    decay = frac(60653, 100000)
    for v in range(129):
        wt = [frac(1)]
        for j in range(128):
            wt.append(wt[-1] * (128 - j) / (j + 1) * (decay if j >= v else 1 / decay))
        z = sum(wt)
        # For each report interval it suffices to consider modes within it.
        # Cumulative sums with common integer scale, from independent ratio recursion.
        c = [0]
        den = 1
        from math import lcm

        den = lcm(*(w.denominator for w in wt))
        for w in wt:
            c.append(c[-1] + int(w * den))
        for i in range(v + 1):
            for j in range(v, 129):
                h = (D * (c[j + 1] - c[i]) + c[129] - 1) // c[129]
                up[i, j] = max(up.get((i, j), 0), h)
    return up


C = intervals()
grid = list(range(0, D, D // 8)) + [D - D // n for n in (16, 32, 64, 128, 256)] + [D]
length = [b - a for a, b in zip(grid, grid[1:])]
den = 1 + r


def cdf(x):
    return (1 - rho[x] / den) if x > 0 else rho[1 - x] / den


def multi(i):
    v = m[i]
    p = [X(D * comb(128, j)) / (1 << 128) for j in range(129)]
    center = [(v - 128 + j) ** 2 for j in range(129)]
    points = [(a * (4 - w) + b * w) // 4 for a, b in zip(center, center[1:]) for w in range(4)] + [
        v * v
    ]
    left = [X(0)] * 129
    T = [0] * len(length)
    for t in points + [None]:
        right = [cdf(t - x) for x in center] if t != None else [X(1)] * 129
        prefix = [0]
        for l, h, a in zip(left, right, p):
            prefix.append(prefix[-1] + int(a * (h - l)))
        left = right
        if prefix[-1] == 0:
            continue
        chain = [(None, None, 0, 0), (0, 128, D, prefix[-1])]
        # Immutable chain endpoints, seek largest positive deviation in preorder.
        j = 0
        while j + 1 < len(chain):
            a, b, u, p0 = chain[j]
            g, h, w, p1 = chain[j + 1]
            best = 0
            entry = None
            if p1 > p0 and u + 1 < w:
                for l in range(g, (h if a == None else a) + 1):
                    for x in range(l if b == None else b, h + 1):
                        cap = C[l, x]
                        if u < cap < w:
                            measure = prefix[x + 1] - prefix[l]
                            value = (w - u) * (measure - p0) - (p1 - p0) * (cap - u)
                            if value > best:
                                entry = (l, x, cap, measure)
                                best = value
            if entry:
                chain.insert(j + 1, entry)
            else:
                j += 1
        for a, b in zip(chain, chain[1:]):
            for pos, (l, h) in enumerate(zip(grid, grid[1:])):
                length_here = max(0, min(b[2], h) - max(a[2], l))
                T[pos] += length_here * (b[3] - a[3]) // (b[2] - a[2])
    W = []
    for p, w in zip(T, length):
        score = int(
            ((X(p) / w).ln() / (X(17) / 16).ln()).to_integral_value(rounding=ROUND_HALF_EVEN)
        )
        W.append(min(W[-1], score) if W else score)
    W = [z - W[-1] for z in W]
    assert a2["profiles"][i] == dict(cap=v, prob=T, weight=W), (i, v)
    ref = [0] * (max(W) + 1)
    alt = [0] * len(ref)
    for val, x, y in zip(W, T, length):
        ref[val] += y
        alt[val] += x
    return ref, alt


if __name__ == "__main__":
    t0 = time.monotonic()
    with mp.get_context("fork").Pool(min(6, int(os.environ.get("JOBS", "1")))) as pool:
        ret = pool.map_async(multi, range(len(m)))
        one()
        v = ret.get()
    print("verified all 25 group laws, both widths", round(time.monotonic() - t0, 2))
    for a in [0, 1]:
        single = combined = [D]
        for pair in v:
            single = convolve(single, pair[a], 1 - a)
        for _ in range(6):
            combined = convolve(combined, single, 1 - a)
        z = sum(combined[1921:])
        print("uniform upper" if a == 0 else "power lower", z, flush=True)
        assert z == a2["size_upper" if a == 0 else "power_lower"]
    print("independent verification passed", flush=True)
