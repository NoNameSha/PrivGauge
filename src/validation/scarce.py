"""A separate public profile with scarce repeated amounts. Prepare, freeze, then evaluate."""

import argparse, csv, hashlib, json, subprocess, sys, time
from collections import defaultdict
from decimal import Decimal
from itertools import product
from math import ceil, comb
from pathlib import Path
import numpy as np
import pandas as pd
import opendp.prelude as dp
from statistics_check import rates, gain

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "prices"))
from regions import regions

dp.enable_features("contrib")
B = 256
methods = ["WN", "Count-LP", "Nested", "Adaptive"]


def rebuild(path):
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "f6f89505ab2855732285e82e81bdb07f1032fdd891947e33e0c09fd5760e0dae"
    )
    groups = defaultdict(list)
    with path.open(newline="") as f:
        it = csv.reader(f)
        assert next(it) == ["check_date", "vendor_name", "amount"]
        for day, key, amt in it:
            groups[day, key].append(max(0, int(100 * Decimal(amt))))

    def count(x):
        return sum(i >= 1000000 for i in x)

    charge = max(max(sum(x), max(x) * count(x)) for x in groups.values() if count(x))
    delta = 0
    selected = []
    for v in groups.values():
        L = sum(v)
        R = count(v)
        if not R:
            continue
        effect = lambda w: L * int(w >= 1000000) + w * (R - int(w >= 1000000))
        delta = max(delta, max(map(effect, v)))
        chosen = sorted(w for w in v if effect(w) > charge)
        if len(chosen) >= 2 and len(chosen) == len(set(chosen)):
            assert min(chosen) >= 1000000
            selected.append((L, R, chosen))
    assert len(selected) == 1
    l, r, prices = selected[0]
    check = dict(
        rows=sum(map(len, groups.values())),
        charge=charge,
        sensitivity=delta,
        L=l,
        R=r,
        amounts=prices,
    )
    return check


def answer(z):
    left = profile["L"] - sum(p for i, p in enumerate(P) if not z & (1 << i))
    right = profile["R"] - len(P) + (z & full).bit_count()
    return left * right


def buildups(work):
    values = np.array([answer(int(i)) for i in mask], dtype=np.int64)
    assert all(A < values[full] - values[full ^ (1 << i)] <= D for i in range(len(P)))
    np.savetxt(work / "centers.txt", values, fmt="%d")
    costs = []
    # Make a tiny independent solver call before accounting for the two full menus.
    list(regions(np.ones(2, dtype=int), [(0,), (1,)], np.array([0.3, 0.7])))
    for method in methods[:2]:
        for selected in range(1, full + 1):
            t = time.process_time()
            pick = [i for i in range(4) if selected & (1 << i)]
            k = len(pick)
            val = values[mask | (full ^ selected)]
            active = mask[(mask & selected) == mask]
            steps = ceil(16 * int(val.max() - val.min()) / S)
            if method == "Count-LP":
                states = [(j,) for j in range(k + 1)]
                index = np.array([(int(i) & selected).bit_count() for i in mask])
                count = np.array([comb(k, i) for i in range(k + 1)])
            else:
                states = list(product(range(2), repeat=k))
                index = np.array(
                    [sum(((i >> j) & 1) << a for a, j in enumerate(pick)) for i in mask]
                )
                count = np.ones(1 << k, dtype=np.int64)
            assert np.array_equal(count, np.bincount(index[active]))
            with (work / f"{method}-{selected}.grid").open("w") as out:
                print(steps, *val, file=out)
                for y in np.linspace(val.min(), val.max(), steps + 1):
                    p = np.exp(-abs(y - val[active]) / S)
                    mass = np.bincount(index[active], weights=p) / p.sum()
                    layers = list(regions(count, states, mass))
                    print(len(layers), file=out)
                    for w, m, diff in layers:
                        print(w, m, *diff[index], file=out)
            costs.append([method, selected, time.process_time() - t])
    pd.DataFrame(costs, columns=["method", "mask", "grid_cpu"]).to_csv(
        work / "tables.csv", index=False
    )


def draws(work, part, n, scale, seed):
    # A common discrete noise draw per trial and call is added to each policy's own
    # affected coordinate. Others have constant means and independent noise.
    rng = np.random.default_rng(seed)
    x = rng.integers(0, 16, (n, B), dtype=np.int64)
    if part == "pilot":
        p = -np.expm1(-1 / scale)
        z = rng.geometric(p, size=x.shape) - rng.geometric(p, size=x.shape)
    else:
        mech = dp.m.make_laplace(
            dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(scale)
        )
        z = np.empty((n, B), dtype=np.int64)
        for i in range(0, n, 128):
            z[i : i + 128] = np.array(mech([0] * (128 * B)), dtype=np.int64).reshape(128, B)
    assert np.abs(z).max() < 2**60
    np.stack((x, z), axis=-1).tofile(work / (part + ".bin"))


def analyze(work):
    pick = {
        s.split()[0]: int(s.split()[1]) for s in (work / "selected.txt").read_text().splitlines()
    }
    assert set(pick) == set(methods)
    cost = pd.read_csv(work / "pilot.csv").merge(
        pd.read_csv(work / "tables.csv"), on=["method", "mask"], how="left", validate="one_to_one"
    )
    cost["grid_cpu"] = cost["grid_cpu"].fillna(0)
    assert len(cost) == 60 and all(
        pick[k] == int(g.loc[g.pilot_mean.idxmax()].loc["mask"]) for k, g in cost.groupby("method")
    )
    print("Grid build, scorer setup, and selection across 15 options in CPU seconds")
    cost["search"] = cost.grid_cpu + cost.load_cpu + cost.pilot_cpu
    print(cost.groupby("method")[["grid_cpu", "load_cpu", "pilot_cpu", "search"]].sum().to_string())
    print(pd.read_csv(work / "scoring.csv").to_string(index=False))
    # A fixed 26-statistic family even when selected rows coincide with all four.
    family = 26
    values = []
    fault = {}
    for label, design in [("all", {k: full for k in methods}), ("pilot", pick)]:
        for k in methods:
            for arm, n in [("fault", 4096), ("control", 2048)]:
                x = np.fromfile(work / f"{k}-{design[k]}-{arm}.out", dtype=np.float64)
                assert len(x) == n and ((x >= 0) & (x <= 1)).all()
                if arm == "fault":
                    fault[label, k] = x
                values.append([arm, label, k, design[k], *rates(x, family)])
        for k in methods[1:]:
            values.append(
                [
                    "gain",
                    label,
                    "WN minus " + k,
                    design[k],
                    *gain(fault[label, "WN"] - fault[label, k], family),
                ]
            )
    for k in methods:
        values.append(
            [
                "change",
                "pilot vs all",
                k,
                pick[k],
                *gain(fault["pilot", k] - fault["all", k], family),
            ]
        )
    assert len(values) == family
    table = pd.DataFrame(
        values, columns=["quantity", "design", "method", "mask", "percent", "lower", "upper"]
    )
    print(table.to_string(index=False))
    table.to_csv(work / "joint.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("program", type=Path)
    p.add_argument("--snapshot", type=Path, required=True)
    args = p.parse_args()
    profile = rebuild(args.snapshot)
    A = profile["charge"]
    S = 2 * A
    D = profile["sensitivity"]
    P = profile["amounts"]
    mask = np.arange(64)
    full = (1 << len(P)) - 1
    assert full == 15 and S > 0 and P == sorted(set(P))
    w = args.work.resolve()
    w.mkdir(parents=True, exist_ok=False)
    buildups(w)
    draws(w, "pilot", 512, S, 8523101)
    subprocess.run([str(args.program.resolve()), "select"], cwd=w, check=True)
    freeze = hashlib.sha256((w / "selected.txt").read_bytes()).digest()
    draws(w, "fault", 4096, S, 8523102)
    draws(w, "control", 2048, 2 * D, 8523103)
    subprocess.run([str(args.program.resolve()), "evaluate"], cwd=w, check=True)
    assert freeze == hashlib.sha256((w / "selected.txt").read_bytes()).digest()
    analyze(w)
