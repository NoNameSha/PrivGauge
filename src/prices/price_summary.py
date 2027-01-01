"""Summarize the 128 price policies with simultaneous coverage at 16 calls."""

import csv
import sys
from pathlib import Path

import numpy as np

from summary import diff, rates

arms = ["WN", "Count-LP"] + [f"Nested-{i:06b}" for i in range(1, 64)]
arms += [f"Adaptive-{i:06b}" for i in range(1, 64)]
n = len(arms)


def summarize():
    power = np.fromfile("fault.bin", dtype=np.float64).reshape(8192, n)
    control = np.fromfile("control.bin", dtype=np.float64).reshape(2048, n)
    for values in (power, control):
        assert np.isfinite(values).all() and values.min() >= 0 and values.max() <= 1
    # One family for both sets of rates and WN minus each competitor.
    family = 3 * n - 1
    estimates = rates(power, family)[0]
    corrected = rates(control, family)[0]
    lowest = 1.0
    with open("price_results.csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "score",
                "power",
                "lower",
                "upper",
                "control",
                "control_lo",
                "control_hi",
                "gain_wn",
                "gain_lo",
                "gain_hi",
            ]
        )
        for i, name in enumerate(arms):
            gain = diff(power[:, 0] - power[:, i], family) if i else (0.0, 0.0, 0.0)
            if i:
                lowest = min(lowest, gain[1])
            values = [*estimates[i], *corrected[i], *gain]
            row = [name] + [f"{100 * v:.6f}" for v in values]
            writer.writerow(row)
            if i in (
                0,
                1,
                64,
                127,
                np.argmax(estimates[2:65, 0]) + 2,
                np.argmax(estimates[65:, 0]) + 65,
            ):
                print(*row)
    print("Smallest paired lower bound (points):", 100 * lowest)
    print("Largest corrected lower bound (percent):", 100 * max(corrected[:, 1]))


if __name__ == "__main__":
    summarize()
