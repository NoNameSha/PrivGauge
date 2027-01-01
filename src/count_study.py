"""Fresh OpenDP count draws, held-out width curves and the all-row comparison."""

from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import ceil
import csv, os, sys
import numpy as np
from scipy.special import gammaln
from grid_study import noise, first
from statistics_check import rates

root = Path(os.environ["OUT"])
widths = (128, 64, 32, 8, 256)


def profiles():
    data = {}
    for line in (root / "input/profiles.cfg").read_text().splitlines():
        key, n, *sizes = line.split()
        data[key] = list(map(int, sizes))
        assert len(sizes) == int(n)
    return data


def plans(policy):
    with (root / "planner/planning.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["policy"] == policy]
    assert len(rows) == 32
    return sorted(rows, key=lambda v: int(v["seed"]))


def tasks():
    groups = profiles()
    with Path("tasks.txt").open("x") as out:
        for r in plans("Fixed"):
            sizes = groups[r["key"]]
            quota = int(r["quota"])
            cap = [m for m in sizes if m >= 128][: quota // 128]
            b = int(r["B"])
            if b > 32:
                raise RuntimeError(
                    "The fixed pilot has an open budget. Report it separately before running the fixed-budget ablation."
                )
            assert len(cap) == int(r["G"])
            print(r["seed"], r["key"], quota, r["eps"], b, len(cap), *cap, file=out)


def exp_upper(x):
    subtotal = term = F(1)
    for i in range(1, 49):
        term *= x / i
        subtotal += term
    return 1 / subtotal


def all_rows(ms, eps):
    M = max(ms)
    limit = F(0)
    for m in ms:
        if 2 * m - 1 > M:
            limit += min(F(3 * m * m - 2 * m, 32), F(m * m, 2) * exp_upper(F((M - m) ** 2, 2 * m)))
    mean = F(M - M % 2, 8)
    a = int(mean + F(1, 2))
    info = (limit - 2 * a * mean + a * a) * F(eps) ** 2 / (2 * M * M)
    if info <= 0:
        return "open"
    with localcontext() as c:
        c.prec = 80
        kl = (Decimal(16).ln() * 4 + (Decimal(4) / 19).ln()) / 5
        # Subtract a safety margin before taking a ceiling of the lower bound.
        v = (kl - Decimal("1e-70")) * Decimal(info.denominator) / Decimal(info.numerator)
        return int(v.to_integral_value(rounding=ROUND_CEILING))


@lru_cache(None)
def hit_cap(m, eps):
    j = np.arange(m + 1, dtype=float)
    lp = gammaln(m + 1) - gammaln(j + 1) - gammaln(m + 1 - j)
    left = np.logaddexp.accumulate(lp + eps * j) - eps * j
    right = np.logaddexp.accumulate((lp - eps * j)[::-1])[::-1] + eps * j
    # The central atom occurs in both prefix sums.
    net = np.exp(np.minimum(lp - np.logaddexp(left, right), 0.0))
    return min(1.0, float((net / (1 - net)).max()) + 2e-10)


def replay(m, eps, z, rng):
    truth = rng.binomial(m, 0.5, size=z.shape)
    y = truth**2 + z
    low = np.minimum(np.sqrt(np.maximum(y, 0)).astype(np.int64), m)
    guess = low + ((low < m) & (y - low**2 > low))
    hits = (guess == truth).sum(axis=-1).cumsum(axis=1)
    null = np.array([1.0])
    for size in m:
        p = hit_cap(int(size), eps)
        null = np.convolve(null, [1 - p, p])
    law = np.array([1.0])
    v = []
    for b in range(z.shape[1]):
        law = np.convolve(law, null)
        tail = np.cumsum(law[::-1])[::-1] - law
        i = int(np.flatnonzero(tail <= 0.05)[0])
        tie = np.clip((0.05 - tail[i]) / law[i], 0.0, 1.0)
        reject = (hits[:, b] > i) + tie * (hits[:, b] == i)
        v.append(rates(reject, 512))
    return v


def evaluate():
    import ctypes as ct
    from statistics_check import gain

    kernel = ct.CDLL(str(Path(os.environ["BUILD"]) / "general.so")).two_scores
    kernel.argtypes = [ct.c_int] * 4 + [ct.c_double] * 2 + [ct.c_void_p] * 4
    kernel.restype = None
    groups = profiles()
    fits = plans("Nested")
    seen = {}
    curves = {}
    budgets = {}
    family = 8192
    paired = {}
    chosen = {}
    for pilot in ("Nested", "Fixed"):
        for rec in plans(pilot):
            q = rec["key"], int(rec["quota"]), float(rec["eps"]), int(rec["k"])
            if int(rec["B"]) <= 32:
                chosen.setdefault(q, []).append((pilot, int(rec["B"])))
    unique = {
        (r["key"], k, tuple(v for v in groups[r["key"]] if v >= k)[: int(r["quota"]) // k])
        for r in fits
        for k in widths
    }
    family = max(family, len(unique) * 32 * 2 * 2)
    with open("curves.csv", "x") as f, open("all_rows.csv", "x") as zfile:
        w, z = csv.writer(f), csv.writer(zfile)
        w.writerow(
            "key quota epsilon width groups arm score budget rate_pct lower_pct upper_pct".split()
        )
        z.writerow("key epsilon bound_calls budget hit_pct lower_pct upper_pct".split())
        for r in fits:
            key = r["key"]
            R = int(r["quota"])
            eps = float(r["eps"])
            ms = groups[key]
            for k in widths:
                m = np.array([i for i in ms if i >= k][: R // k], np.int64)
                if not len(m):
                    continue
                c = (m[:, None] - k + np.arange(k + 1)) ** 2
                for ctrl in (0, 1):
                    ident = key, eps, k, tuple(m), ctrl
                    tag = key, R, eps, k, ctrl
                    if ident not in seen:
                        n = (128 if eps == 0.5 else 256) if ctrl else 1024
                        rng = np.random.default_rng(
                            np.random.SeedSequence([int(r["seed"]), k, ctrl, 102])
                        )
                        x = rng.binomial(k, 0.5, (n, 32, len(m)))
                        s = ms[0] / eps
                        err = noise((2 * ms[0] - 1) / eps if ctrl else s, x.shape)
                        y = (m - k + x) ** 2 + err
                        y = np.ascontiguousarray(y, np.int64)
                        x = np.ascontiguousarray(x, np.int32)
                        c = np.ascontiguousarray(c, np.int64)
                        p = np.zeros((n, 32, 2))
                        kernel(
                            k,
                            len(m),
                            n,
                            32,
                            eps,
                            s,
                            c.ctypes.data,
                            y.ctypes.data,
                            x.ctypes.data,
                            p.ctypes.data,
                        )
                        if not np.isfinite(p).all() or p.min() < 0 or p.max() > 1:
                            raise ValueError("Invalid score contribution.")
                        traces = np.array(
                            [[rates(p[:, j, a], family) for j in range(32)] for a in (0, 1)]
                        )
                        seen[ident] = p, traces
                        if k == 128 and not ctrl and len(m) == min(32, sum(t >= 128 for t in ms)):
                            bound = all_rows(ms, eps)
                            for b, v in enumerate(replay(m, eps, err, rng), 1):
                                z.writerow([key, eps, bound, b, *v])
                            zfile.flush()
                    p, traces = seen[ident]
                    curves[tag] = traces[0]
                    if not ctrl:
                        budgets[tag] = first(traces[0, :, 0])
                    for a, label in enumerate(("Nested", "Binary")):
                        for b, row in enumerate(traces[a], 1):
                            w.writerow([key, R, eps, k, len(m), ctrl, label, b, *row])
                    for pilot, b in chosen.get(tag[:4], []):
                        u = p[:, b - 1, :]
                        paired[
                            tag
                            + (
                                pilot,
                                b,
                            )
                        ] = [*rates(u[:, 0], 64), *rates(u[:, 1], 64), *gain(u[:, 0] - u[:, 1], 96)]
            f.flush()
    with open("paired.csv", "x") as output:
        pairwriter = csv.writer(output)
        pairwriter.writerow(
            "key quota eps k arm pilot B nested lo_n hi_n binary lo_b hi_b difference lo_d hi_d".split()
        )
        for tag, values in paired.items():
            pairwriter.writerow([*tag, *values])
    with open("holdout.csv", "x") as f:
        w = csv.writer(f)
        w.writerow(
            "key quota eps k groups pilot_B oracle_B heldout_B power_pct power_lo power_hi control_pct control_lo control_hi".split()
        )
        for r in fits:
            key, R, e, k = r["key"], int(r["quota"]), float(r["eps"]), int(r["k"])
            b = int(r["B"])
            tag = key, R, e, k
            ok = [d for u, d in budgets.items() if u[:3] == tag[:3] and d != "open"]
            v = [
                *tag,
                r["G"],
                b if b <= 32 else "open",
                min(ok) if ok else "open",
                budgets.get(tag + (0,), "open"),
            ]
            for arm in (0, 1):
                v.extend(paired[tag + (arm, "Nested", b)][:3] if b <= 32 else [""] * 3)
            w.writerow(v)


if __name__ == "__main__":
    {"tasks": tasks, "evaluate": evaluate}[sys.argv[1]]()
