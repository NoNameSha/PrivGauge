"""Run all fixed-pair audits, including the independent SUM check."""
import csv
import multiprocessing as mp
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import binom

from adapters import Streams
from endpoint import (
    BUDGETS, JOBS, SCORERS, SMOKE, TASKS, TOOLS, Service, check_tails,
    run, setup, timing,
)
from score import nested


N = 8 if SMOKE else 2048
N_EXT = 8 if SMOKE else 256
N_RECHECK = 8 if SMOKE else 8192
N_SHARDS = 8
PREFIX = 256
CLAIM, ALPHA = 0.5, 0.05
n = np.arange(PREFIX + 1)
q = expit(CLAIM)
cutoff = binom.isf(ALPHA, n, q)
tie = np.clip((ALPHA - binom.sf(cutoff, n, q)) / binom.pmf(cutoff, n, q), 0, 1)


def score(service, reports, masks):
    """Each returned column t makes one decision at a prespecified budget t+1."""
    _, lo, hi, eta, level, scale = service.profile
    assert reports.shape == masks.shape and reports.shape[1] == PREFIX
    randomized, fixed = nested([[lo, hi]], reports[:, :, None],
                               masks[:, :, None], scale, eta, level)
    keep = (reports <= lo) | (reports >= hi)
    retained = keep.cumsum(axis=1)
    hits = (keep & ((reports > (lo+hi)/2) == masks)).cumsum(axis=1)
    abstain = (hits > cutoff[retained]).astype(float)
    randomized_abstain = abstain + (hits == cutoff[retained]) * tie[retained]
    if service.delta == 1:
        assert np.allclose(randomized, randomized_abstain, atol=1e-8)
        assert np.array_equal(fixed, abstain)
    return np.stack([randomized, fixed, randomized_abstain, abstain], axis=1)


def shard(args):
    task, index = args
    service = Service(task)
    tests = {(b, m): setup(m, service.profile, b) for m in TOOLS for b in BUDGETS
             if m != "DP-Sniper.01" or b in (6, 256, 1024)}
    tools = {key: np.zeros(2) for key in tests}
    scores = np.zeros((2, len(SCORERS), PREFIX))
    for i in range(index, N, N_SHARDS):
        seed = 281930 + TASKS.index(task) * 100000 + i
        x = np.random.default_rng(seed).integers(0, 2, PREFIX, dtype=np.int8)
        # Cover the largest allocation on either input, including unbalanced masks.
        n_sql = max(162, int(x.sum()), PREFIX - int(x.sum()))
        for arm in (i % 2, 1 - i % 2):
            service.arm = arm
            pools = [np.asarray(service.draw(z, n_sql)) for z in (0, 1)]
            if i < N_EXT:
                pools = [np.r_[p, service.batch(z, 642 - n_sql)]
                         for z, p in enumerate(pools)]
            masked = Streams(pools)
            y = masked.masked(x)
            assert sum(masked.used) == PREFIX
            scores[arm] += score(service, y[None, :], x[None, :])[0]
            for (b, m), test in tests.items():
                if i >= N_EXT and b not in (6, 256):
                    continue
                tools[b, m][arm] += run(test, service.profile, b, Streams(pools),
                                        seed + 3000 * b)
    return task, scores, tools


def recheck(i):
    """Independent SUM release noise on the coordinate used by every score."""
    service = Service("sum")
    size = N_RECHECK // (1 if SMOKE else 32)
    rng = np.random.default_rng(965010 + i)
    x = rng.integers(0, 2, (size, PREFIX), dtype=np.int8)
    values = service.mu[0][0] + x.astype(np.int64) * service.delta
    y = np.asarray(service.noise[i % 2](values.ravel().tolist())).reshape(values.shape)
    return score(service, y, x)


def model():
    """Exact binomial mixture for the abstention rule on a fixed pair."""
    for delta in (1, 1000):
        for scale in (delta, 2*delta):
            keep = (1 + np.exp(-delta/scale)) / (1 + np.exp(-1/scale))
            law = binom.pmf(n[None, :], n[:, None], keep)
            fixed = binom.sf(cutoff, n, expit(delta/scale))
            randomized = fixed + tie * binom.pmf(cutoff, n, expit(delta/scale))
            for mode, prob in (("fixed", fixed), ("randomized", randomized)):
                rates = law @ prob
                if scale == 2*delta:
                    assert rates.max() <= ALPHA + 1e-8
                for b in n[1:]:
                    yield delta, scale, mode, int(b), rates[b]


def write(name, columns, rows):
    with Path(name).open("x", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(columns.split())
        w.writerows(rows)


def summarize(rows):
    """Use only tested budgets. Keep sparse and common-grid crossings separate."""
    out = []
    for task in TASKS:
        for method in TOOLS + SCORERS:
            obs = sorted((b, p) for t, m, b, _, p, _ in rows if (t, m) == (task, method))
            first = next((b for b, p in obs if p >= .8), None)
            grid = [(b, p) for b, p in obs if b in BUDGETS]
            common = next((b for b, p in grid if p >= .8), None)
            out.append((task, method, first, common, obs[-1][0]))
    return out


def main():
    print("Mode", "smoke" if SMOKE else "full", "workers", JOBS)
    check_tails()
    for task in TASKS:
        print(task, Service(task).profile)
    ctx = mp.get_context("fork")
    with ctx.Pool(JOBS) as pool:
        raw = pool.map(shard, [(t, i) for i in range(N_SHARDS) for t in TASKS],
                       chunksize=1)
        extra = pool.map(recheck, range(2 if SMOKE else 64), chunksize=1)
    rows = []
    for task in TASKS:
        subs = [(s, u) for t, s, u in raw if t == task]
        assert len(subs) == N_SHARDS
        scores = sum(s for s, u in subs) / N
        for j, method in enumerate(SCORERS):
            for k in range(PREFIX):
                rows.append((task, method, k+1, N, *scores[:, j, k]))
        for b, m in subs[0][1]:
            count = N if b in (6, 256) else N_EXT
            rates = sum(u[b, m] for _, u in subs) / count
            rows.append((task, m, b, count, *rates))
    assert all(0 <= p <= 1 and 0 <= fp <= 1 for *_, p, fp in rows)
    write("rates.csv", "task method calls per_arm power control_rate", rows)
    write("budgets.csv", "task method first80 grid_first80 last_tested", summarize(rows))
    z = np.array([np.concatenate(extra[i::2]) for i in (0, 1)])
    assert z.shape == (2, N_RECHECK, len(SCORERS), PREFIX)
    mean = z.mean(axis=1)
    se = z.std(axis=1, ddof=1) / np.sqrt(N_RECHECK)
    write("sum_check.csv", "method calls per_arm power control_rate power_se control_se",
          ((m, b+1, N_RECHECK, *mean[:, j, b], *se[:, j, b])
           for j, m in enumerate(SCORERS) for b in range(PREFIX)))
    delta = z[:, :, 0, -1] - z[:, :, 2, -1]
    write("sum_gain.csv", "calls per_arm power_gain control_change power_se control_se",
          [(PREFIX, N_RECHECK, *delta.mean(axis=1),
            *(delta.std(axis=1, ddof=1) / np.sqrt(N_RECHECK)))])
    write("abstention_model.csv", "sensitivity scale cutoff calls rejection_rate", model())
    write("timings.csv", "task method repeats median_setup_us median_online_ms",
          [row for t in TASKS for row in timing(t)])
    print("Checks complete.")


if __name__ == "__main__":
    main()
