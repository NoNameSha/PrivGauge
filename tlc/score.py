"""Score the TLC reports and write the results behind Table 9(a) and Appendix D.7."""

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, binom

HERE = Path(__file__).resolve().parent
BINS = 128
CALLS = 5
LEVEL = 0.01
RATES = 48  # rates that share the simultaneous 95% limits
GAINS = 24  # paired gains that share the simultaneous 95% limits
ERROR = 0.01 / 12  # error of each one-sided limit in the epsilon test
P = math.e / (1 + math.e)


def read(folder, table, task, width):
    mask = np.fromfile(folder / f"{table}_{task}.bin", dtype=np.uint8).reshape(-1, width)
    report = np.fromfile(folder / f"{table}_{task}.out", dtype="<f8").reshape(-1, BINS)
    assert len(mask) == len(report), f"{table} {task}: {len(report)} of {len(mask)} calls"
    assert np.isin(mask, [0, 1]).all() and np.isfinite(report).all()
    return mask, report


def abstention(low, high, report, bit):
    """Rejection probability of the binomial test on reports outside (low, high)."""
    keep = (report <= low) | (report >= high)
    hits = (report >= (low + high) / 2) == bit
    n = keep.sum(-1).cumsum(-1)
    h = (keep & hits).sum(-1).cumsum(-1)
    return np.clip((LEVEL - binom.sf(h, n, P)) / np.maximum(binom.pmf(h, n, P), 1e-240), 0, 1)


def audits(folder, table, task, design):
    """Rejection probabilities of both scores after each call, by audit."""
    mask, report = read(folder, table, task, design["W"])
    centers = np.array(design["centers"])
    report = report[:, design["groups"]]
    if task.startswith("one"):
        star = [design["star"]]
        mask, report, centers = mask[:, star], report[:, star], centers[star]
    scale = 2.0 if task.endswith("control") else 1.0
    noise = np.abs(report - np.where(mask == 1, centers[:, 1], centers[:, 0])).mean() / scale
    bit = mask.reshape(-1, CALLS, mask.shape[1]).astype(np.int32)
    report = report.reshape(bit.shape)
    nested, strict = common.nested(centers, report, bit)
    return nested, strict, abstention(centers[:, 0], centers[:, 1], report, bit == 1), noise


def epsilon(folder, table, arm, design):
    """Lower confidence limit on the privacy loss from one neighboring pair."""
    mask, report = read(folder, table, f"pair-{arm}", design["W"])
    star = design["star"]
    value, bit = report[:, design["groups"][star]], mask[:, star]
    event = value >= design["centers"][star][1]
    n = int((bit == 0).sum())
    assert n == (bit == 1).sum()
    low, high = int(event[bit == 0].sum()), int(event[bit == 1].sum())
    lower = beta.ppf(ERROR, high, n - high + 1) if high else 0.0
    upper = beta.isf(ERROR, low + 1, n - low) if low < n else 1.0
    ratio = lower / upper
    exact = design["star_shift"] / (1 if arm == "study" else 2)
    return dict(
        table=table, arm=arm, per_side=n, low=low, high=high, lower=math.log(ratio) if ratio else -math.inf, exact=exact
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="directory with the masks and the reports")
    parser.add_argument("out", type=Path, help="directory for the CSV files")
    parser.add_argument("--build", type=Path, required=True, help="directory with score.so")
    parser.add_argument("--src", type=Path, default=HERE.parent / "src")
    parser.add_argument("--design", type=Path, default=None)
    args = parser.parse_args()
    if (args.run / "SMOKE").exists():
        parser.error("Smoke fixtures cannot be used for paper estimates")
    args.out.mkdir(parents=True, exist_ok=True)

    # The scores and confidence limits are the ones used for the other experiments.
    global common
    sys.path[:0] = [str((args.src / part).resolve()) for part in ("studies", "validation")]
    here = Path.cwd()
    os.chdir(args.build)
    import common
    from statistics_check import gain, rates

    os.chdir(here)

    designs = json.loads((args.design or (args.run / "design.json")).read_text())
    tests, power, curves = [], [], []
    for table in ("structured", "sample"):
        design = designs[table]
        for arm in ("study", "control"):
            tests.append(epsilon(args.run, table, arm, design))
        for task in ("many-study", "many-control", "one-study", "one-control"):
            nested, strict, abstain, noise = audits(args.run, table, task, design)
            kind, arm = task.split("-")
            for calls in range(1, CALLS + 1):
                a, b = rates(nested[:, calls - 1], RATES), rates(abstain[:, calls - 1], RATES)
                row = dict(table=table, design=kind, arm=arm, calls=calls)
                row |= dict(zip(("nested", "n_lo", "n_hi", "abstention", "a_lo", "a_hi"), [*a, *b]))
                curves.append(row)
            row = dict(table=table, design=task, audits=len(nested))
            row |= dict(variable=design["W"] if kind == "many" else 1)
            row |= dict(nested=a[0], lo=a[1], hi=a[2], strict=100 * strict[:, -1].mean())
            row |= dict(abstention=b[0], ab_lo=b[1], ab_hi=b[2], gain=a[0] - b[0], noise_abs=noise)
            power.append(row)
            if task == "many-study":
                limits = gain(nested[:, -1] - abstain[:, -1], GAINS)
                print(table, "Nested minus abstention: %.2f [%.2f, %.2f] points" % tuple(limits))
    for name, data, digits in (
        ("epsilon_test", tests, 5),
        ("five_calls", power, 4),
        ("power_by_calls", curves, 4),
    ):
        frame = pd.DataFrame(data)
        frame.to_csv(args.out / f"{name}.csv", index=False, float_format=f"%.{digits}f")
        print(frame.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
