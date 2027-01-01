"""Tabulate the repeated detection pilots without treating them as service trials."""
import csv
from collections import Counter
from pathlib import Path

import numpy as np

from pilot import menu, tasks

rows = []
comparison = Counter()
for key in tasks:
    path = Path(f"reps-{key}.txt")
    runs = np.loadtxt(path, dtype=int)
    assert runs.shape == (24, 4)
    for b, k in runs.reshape(-1, 2):
        assert (b == k == 100) or (1 <= b <= 16 and k in menu(key))
    for (b0, k0, b1, k1), count in sorted(Counter(map(tuple, runs)).items()):
        rows.append((key, b0, k0, b1, k1, count))
    for b0, _, b1, _ in runs:
        label = ("no decision" if 100 in (b0, b1) else
                 "PrivGauge" if b0 < b1 else "Adaptive" if b1 < b0 else "tie")
        comparison[label] += 1
with open("stability.csv", "x", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["task", "PrivGauge_B", "PrivGauge_k", "Adaptive_B", "Adaptive_k", "frequency"])
    writer.writerows(rows)
print("Smaller reserved budget by method:", dict(comparison))
