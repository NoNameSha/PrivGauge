"""Report planned and post hoc budgets separately. All inputs are aggregate records."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from sales import MENUS, NAMES, lower
from supply import KEYS


def read(path, count):
    with open(path) as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == count, path
    return rows


def row(*values):
    print("| " + " | ".join(map(str, values)) + " |")


def header(*cells):
    row(*cells)
    row(*(["---"] * len(cells)))


def pct(x):
    return f"{100 * float(x):.2f}"


def num(x):
    return f"{float(x):.5f}"


def crossing(values):
    return next((j + 1 for j, p in enumerate(values) if p >= .8), ">16")


def reservations():
    print("## Price study and reserved call budgets\n")
    header("Menu", "Policy", "Counts", "Score", "Budget", "Pilot lower (%)", "Power (%)",
           "Power lower (%)", "Observed B80", "Power at six (%)", "FPR at six (%)",
           "Mean bound", "Shortfall", "Coverage (%)")
    reserved = json.loads(Path("reserve.json").read_text())
    assert len(reserved) == 10
    for key, v in reserved.items():
        mode, policy = key.split("-")
        if v is None:
            row(mode, policy, *["n/a"] * 12)
            continue
        menu = v["menu"]
        i = int(v["B"])
        assert 1 <= i <= 16 and float(v["selectedLCB"]) >= .8
        assert mode == "free" or menu != "006"
        entry = next(r for r in read(f"sum-eval-{menu}.csv", 4) if r["method"] == v["m"])
        power = float(entry[f"p{i}"])
        row(mode, policy, menu, v["m"], i, pct(v["selectedLCB"]), pct(power),
            pct(lower(power, int(entry["n"]), 10)), crossing(float(entry[f"p{i}"]) for i in range(1, 17)),
            pct(entry["p6"]), pct(entry["fp6"]), num(entry["lower"]), num(entry["short"]), pct(entry["cov"]))


def effect(entry, metric, n, family, units):
    diff = float(entry["diff" + metric])
    radius = float(entry["se" + metric]) * t.isf(.025 / family, n - 1)
    return f"{diff * units:.4f} [{(diff - radius) * units:.4f}, {(diff + radius) * units:.4f}]"


def designs(prefix, cases, methods, tests):
    print(f"\n## Matched reports for {prefix}\n")
    print(f"Paired t intervals cover a family of {tests} contrasts. "
          "Differences use WN minus the named score.\n")
    header("Input", "Score", "Power at six (%)", "FPR at six (%)", "B80", "B80 limits",
           "Mean bound", "Shortfall", "Coverage (%)", "Power difference (pp)", "Bound difference")
    sides = len(cases) * len(methods) * 16 * 2
    for key in cases:
        entries = read(f"{prefix}-{key}.csv", len(methods))
        assert [r["method"] for r in entries] == methods
        for entry in entries:
            n, m = int(entry["n"]), int(entry["m"])
            curve = np.asarray([float(entry[f"p{i}"]) for i in range(1, 17)])
            assert np.all((curve >= 0) & (curve <= 1))
            assert str(crossing(curve)) == entry["b80"].replace("99", ">16")
            low = crossing(1 - lower(1 - x, n, sides) for x in curve)
            high = crossing(lower(x, n, sides) for x in curve)
            row(key, entry["method"], pct(entry["p6"]), pct(entry["fp6"]), crossing(curve),
                f"{low} to {high}", num(entry["lower"]), num(entry["short"]), pct(entry["cov"]),
                effect(entry, "power", n, tests, 100), effect(entry, "L", m, tests, 1))


def checks():
    print("\n## Lower limits for the repeated-identifier comparison\n")
    header("Dataset", "Power at six (%)", "Power at eleven (%)", "Power at twelve (%)", "Clipped mean at six")
    for ds in KEYS:
        wn = read(f"pairs-{ds}.csv", 5)[0]
        power = [lower(float(wn[f"p{i}"]), int(wn["n"]), 36) for i in (6, 11, 12)]
        clipped = lower(1 - float(wn["short"]), int(wn["m"]), 36)
        row(ds, *map(pct, power), num(clipped))
    print("\n## Independent compliant controls at six calls\n")
    header("Dataset", "Rows", "Score", "Trials", "FPR (%)", "Lower (%)", "Upper (%)")
    for ds in KEYS:
        for k in (2, 3, 6):
            entry = read(f"control-{ds}-{k}.csv", 1)[0]
            row(ds, k, entry["method"], entry["n"], pct(entry["fp6"]),
                pct(entry["lower"]), pct(entry["upper"]))


if __name__ == "__main__":
    reservations()
    designs("pairs", KEYS, [*NAMES, "U-LP"], 24)
    designs("sum-eval", MENUS, NAMES, 63)
    checks()
