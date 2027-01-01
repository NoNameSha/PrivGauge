"""Measure the effect of grid resolution on WN for a fixed input."""

from pathlib import Path
import csv, sys, os, json, shutil
from weighted import publish
import numpy as np

path = Path(sys.argv[1])
os.environ.setdefault("WEIGHTED_EVAL", str(path / "weighted_eval.so"))
from selection import Score

dest = path / "precision"
dest.mkdir()
name, tag = "Beijing", "S2"
for f in ["caps.txt", name + ".json", name + "-menu.json", name + "-" + tag + ".cfg"]:
    shutil.copyfile(path / f, dest / f)
stem = dest / (name + "-" + tag)
with (dest / "sweep.csv").open("x") as f:
    out = csv.writer(f)
    out.writerow(
        ["h", "depth", "arm", "trials", "power_or_size", "change_from_default", "cpu_s", "lps"]
    )
    for h, depth in [(4, 4), (2, 4), (8, 4), (4, 3), (4, 5)]:
        publish(dest, name, tag, h, depth)
        meta = json.loads(stem.with_suffix(".grid.json").read_text())
        scorer = Score(stem, 2)
        for stage in [1, 2]:
            with np.load(str(path / (name + "-" + tag)) + f".{stage}.npz") as record:
                data = np.stack([record["reports"], record["masks"]], axis=-1)
                default = record["decisions"][:, 2]
                probs = scorer.run(data, 830000 + 300 + stage)
                if (h, depth) == (4, 4):
                    assert np.array_equal(probs, default)
                out.writerow(
                    [
                        h,
                        depth,
                        stage,
                        len(data),
                        probs.mean(),
                        (probs - default).mean(),
                        meta["cpu_s"],
                        sum(i["lps"] for i in meta["parts"]),
                    ]
                )
        f.flush()
        scorer.close()
