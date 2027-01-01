"""Prepare the two score tables for the six-price stress test."""

from itertools import product
from math import ceil, comb
from pathlib import Path
import sys
import time

import numpy as np

from regions import regions

PRICES = (50, 60, 70, 80, 90, 100)
SCALE = 20000


def centers():
    values = []
    for mask in range(64):
        present = [p for i, p in enumerate(PRICES) if mask & (1 << i)]
        values.append((9400 + sum(present)) * (94 + len(present)))
    return np.array(values, dtype=np.int64)


def build(output, pooled):
    values = centers()
    steps = ceil(16 * (max(values) - min(values)) / SCALE)
    if pooled:
        states = [(j,) for j in range(7)]
        index = np.array([mask.bit_count() for mask in range(64)])
        multiplicity = np.array([comb(6, i) for i in range(7)])
    else:
        states = list(product(range(2), repeat=6))
        index = np.arange(64)
        multiplicity = np.ones(64, dtype=np.int64)
    with open(output, "w") as stream:
        print(steps, *values, file=stream)
        for y in np.linspace(min(values), max(values), steps + 1):
            weights = np.exp(-np.abs(values - y) / SCALE)
            probs = np.bincount(index, weights=weights) / weights.sum()
            layers = list(regions(multiplicity, states, probs))
            print(len(layers), file=stream)
            for score, mass, increments in layers:
                print(score, mass, *increments[index], file=stream)


if __name__ == "__main__":
    for name, pooled in [("wn", False), ("pooled", True)]:
        start = time.process_time()
        build(name + ".grid", pooled)
        print(name, "setup CPU seconds", time.process_time() - start, flush=True)
