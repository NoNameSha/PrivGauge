"""Evaluate the four fixed C.3 policies on an independent sample."""

from pathlib import Path
import csv, subprocess, shutil, sys
import numpy as np
from statistics_check import gain, rates


def main(grid, work, exe):
    work.mkdir(exist_ok=False, parents=True)
    for name in ["wn.grid", "62.grid", "63.grid"]:
        shutil.copyfile(grid / name, work / name)
    subprocess.run([str(exe.resolve())], check=True, cwd=work)
    a, b = [
        np.fromfile(work / (arm + ".vld"), np.float64).reshape(n, 7)
        for arm, n in (("fault", 8192), ("control", 2048))
    ]
    for arm in [a, b]:
        assert ((0 <= arm) & (arm <= 1)).all()
        diff = abs(arm[:, :3] - arm[:, 4:])
        print("directed-vs-floating max absolute differences (probability)", diff.max(0))
    labels = ["WN six", "Count-LP six", "Count-LP five", "Adaptive five ascending"]
    with (work / "joint.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["measure", "policy", "reference", "estimate", "lower", "upper"])
        for i, label in enumerate(labels):
            diff = gain(a[:, 0] - a[:, i], 11) if i else None
            print(
                label,
                "power",
                rates(a[:, i], 11),
                "corrected",
                rates(b[:, i], 11),
                "WN difference",
                diff if i else "--",
            )
            out.writerow(["fault", label, "-", *rates(a[:, i], 11)])
            out.writerow(["control", label, "-", *rates(b[:, i], 11)])
            if i:
                out.writerow(["difference", labels[0], label, *diff])


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
