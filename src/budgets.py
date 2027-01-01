"""Separate weighted cost experiment. Set PYTHONPATH to include the generated build directory."""

from pathlib import Path
import sys, json, time
import ctypes as C
import numpy as np
import pandas as pd
import varsel as select
from varsel import Score, Data, SCORES, SETS, lib, ptr
from summarize import mean_kl

lib.set_budget.argtypes = [C.c_int]
lib.set_budget.restype = None
lib.evaluate_prefix.argtypes = [ptr, C.c_int, ptr, C.c_uint64, C.c_int, C.c_int, C.c_int, ptr]
lib.evaluate_prefix.restype = None

GRIDS = dict(
    Beijing=list(range(8, 21)), Click=list(range(20, 49, 2)), Retail=list(range(40, 145, 8))
)


def variants(folder):
    frozen = json.loads((folder / "frozen.json").read_text())
    return {name: {"Chosen": frozen[name], "S2": {m: "S2" for m in SCORES}} for name in SETS}


def prior_check(path):
    # Exact cross-check of the dynamically compiled score library on all 16-call pilots.
    lib.set_budget(16)
    for j, name in enumerate(SETS):
        for tag in json.loads((path / (name + "-menu.json")).read_text()):
            f = path / (name + "-" + tag)
            with np.load(str(f) + ".0.npz") as block:
                v = np.stack([block["reports"], block["masks"]], axis=-1)
                for i, method in enumerate(SCORES):
                    score = Score(f, i)
                    r = score.run(v, 830000 + 10000 * j + 300)
                    score.close()
                    assert np.array_equal(r, block["decisions"][:, i])
    print("Every 16-call pilot rejection probability agrees.")


def evaluate(folder, name, plan, stage):
    choices = variants(folder)[name]
    methods = sorted(set(m for policy in choices.values() for m in SCORES if policy[m] == plan))
    assert methods
    horizon = GRIDS[name]
    select.HORIZON = max(horizon)
    lib.set_budget(select.HORIZON)
    d = Data(folder, name, plan)
    n = 4096 if stage == 1 else 1024
    obs = d.blocks(n, stage)
    t = time.process_time()
    arrays = {}
    for test in methods:
        i = SCORES.index(test)
        lib.set_budget(select.HORIZON)
        obj = Score(d.stem, i)
        res = []
        for b in horizon:
            out = np.empty(n)
            lib.evaluate_prefix(
                obj.p,
                i,
                obs.ctypes.data,
                d.seed + 4000 + stage + b,
                n,
                b,
                select.HORIZON,
                out.ctypes.data,
            )
            res.append(out)
            print(name, plan, test, stage, b, time.process_time() - t, flush=True)
        obj.close()
        arrays[test] = np.stack(res, axis=1)
    np.savez(
        folder / f"validation-{name}-{plan}-{stage}.npz",
        masks=obs[:, :, :, 1],
        reports=obs[:, :, :, 0],
        **arrays,
    )


def all_results(folder):
    total = 2 * 2 * len(SCORES) * sum(map(len, GRIDS.values()))
    rates = []
    cost = []
    for name, v in variants(folder).items():
        for allocation, scores in v.items():
            for test, plan in scores.items():
                rec = dict(dataset=name, allocation=allocation, method=test, plan=plan)
                hs = GRIDS[name]
                endpoints = []
                for stage in (1, 2):
                    with np.load(folder / f"validation-{name}-{plan}-{stage}.npz") as saved:
                        z = saved[test]
                    assert z.shape == ((4096 if stage == 1 else 1024), len(hs))
                    for b, g in zip(hs, z.T):
                        w, L, U = mean_kl(g, total)
                        rates.append(dict(**rec, stage=stage, B=b, mean=w, lo=L, hi=U))
                        if stage == 1:
                            endpoints.append([w, L, U])

                def first(j):
                    return next((b for b, r in zip(hs, endpoints) if r[j] >= 0.8), None)

                observed, lower, upper = first(0), first(2), first(1)
                b = upper or hs[-1]
                lib.set_budget(b)
                select.HORIZON = b
                t = np.median(Data(folder, name, plan).live(SCORES.index(test)), axis=0)
                cost.append(
                    dict(
                        **rec, observed=observed, lower=lower, upper=upper, timed=b, online_ms=t[-1]
                    )
                )
    assert len(rates) == total
    results = pd.DataFrame(rates)
    results.to_csv(folder / "validation-rates.csv", index=False)
    tab = pd.DataFrame(cost)
    tab.to_csv(folder / "validation-costs.csv", index=False)
    print(tab.round(3).to_string(index=False))
    ctrl = results[results.stage == 2]
    print("largest control estimate and lower endpoint", ctrl["mean"].max(), ctrl.lo.max())


if __name__ == "__main__":
    p = Path(sys.argv[1])
    arg = sys.argv[2]
    if arg == "check":
        prior_check(p)
    elif arg == "list":
        for name, v in variants(p).items():
            for plan in sorted(set().union(*(s.values() for s in v.values()))):
                for a in (1, 2):
                    print(name, plan, a)
    elif arg == "summary":
        all_results(p)
    else:
        evaluate(p, arg, sys.argv[3], int(sys.argv[4]))
