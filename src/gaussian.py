"""Optional discrete Gaussian check. The two verdicts address different advertised claims."""

import csv, sys, subprocess, io
from pathlib import Path
from math import ceil, sqrt
import numpy as np
import opendp.prelude as dp

dp.enable_features("contrib")
dest, n = Path(sys.argv[1]), int(sys.argv[2])
assert n > 0
with (dest / "gaussian.csv").open("x") as output:
    writer = csv.writer(output)
    writer.writerow(["key", "rho", "corrected", "trial", "budget", "converted", "direct"])
    for di, line in enumerate(Path("profiles.cfg").read_text().splitlines()):
        name, _, *caps = line.split()
        if not name.startswith("Click_"):
            continue
        m = int(caps[0])
        h = np.asarray([int(k) for k in caps if 2 * int(k) - 128 >= 1.5 * m], dtype=np.int64)
        for ri, rho in enumerate((0.00444, 0.05)):
            x = np.random.default_rng(83453000 + di * 100 + ri).binomial(128, 0.5, (n, 16, len(h)))
            clean = (h - 128 + x) ** 2
            for arm, c in enumerate((m, 2 * m - 1)):
                scale = ceil(c / sqrt(2 * rho))
                predict = ceil(m / sqrt(2 * rho))
                mech = dp.m.make_gaussian(
                    dp.vector_domain(dp.atom_domain(T="i64")),
                    dp.l2_distance(T="f64"),
                    scale=float(scale),
                )
                y = np.asarray(
                    [mech(row) for row in clean.reshape(-1, len(h)).tolist()], dtype=np.int64
                ).reshape(clean.shape)
                inp = io.StringIO()
                print(rho, predict, n, len(h), *h, file=inp)
                np.savetxt(inp, np.stack([x, y], axis=-1).reshape(-1, 2), fmt="%d")
                result = subprocess.run(
                    [str(dest / "build" / "gaussian")],
                    text=True,
                    input=inp.getvalue(),
                    capture_output=True,
                    check=True,
                )
                records = list(csv.reader(result.stdout.splitlines()))
                assert len(records) == 2 * n
                for row in records:
                    assert len(row) == 4 and all(0 <= float(v) <= 1 for v in row[2:])
                    writer.writerow([name, rho, arm] + row)
                output.flush()
