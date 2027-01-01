"""Search all pooled price subsets and both Adaptive orders on the matched C.3 streams."""

import argparse, csv, sys, time, shutil, subprocess
from pathlib import Path
from math import ceil, comb
import numpy as np
from statistics_check import rates, gain

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "prices"))


def grid(directory):
    from price_grid import regions, centers, SCALE

    values = centers()
    masks = np.arange(64)
    times = []
    for selected in range(1, 64):
        start = time.process_time()
        k = selected.bit_count()
        masked = values[masks | (63 ^ selected)]
        n = ceil(16 * int(masked.max() - masked.min()) / SCALE)
        states = [(j,) for j in range(k + 1)]
        totals = np.array([(i & selected).bit_count() for i in masks])
        count = np.array([comb(k, i) for i in range(k + 1)])
        # Sum over the 2^k possible masks, once per actual mask.
        active = (masks & selected) == masks
        with (directory / (str(selected) + ".grid")).open("w") as stream:
            print(n, *masked, file=stream)
            for y in np.linspace(masked.min(), masked.max(), n + 1):
                p = np.exp(-abs(y - masked[active]) / SCALE)
                weights = np.bincount(totals[active], weights=p) / p.sum()
                layers = list(regions(count, states, weights))
                print(len(layers), file=stream)
                for w, m, diff in layers:
                    print(w, m, *diff[totals], file=stream)
        times.append([selected, time.process_time() - start])
        if selected % 10 == 0:
            print("prepared pooled grids", selected, flush=True)

    with (directory / "setup.csv").open("w", newline="") as f:
        stamp = csv.writer(f)
        stamp.writerow(["subset", "cpu_seconds"])
        stamp.writerows(times)
    print(
        "Pooled setup seconds for masks 62, 63, all 63",
        times[-2][1],
        times[-1][1],
        sum(x[1] for x in times),
        flush=True,
    )


def analyze(archive, directory):
    def arrays(label, n):
        x = np.fromfile(archive / (label + ".bin"), dtype=np.float64).reshape(n, 128)
        z = np.fromfile(directory / (label + ".rev"), dtype=np.float64).reshape(n, 127)
        # A matched replay requires identical outcomes for the two sentinel designs.
        print(
            "replay error WN, pooled 63",
            label,
            np.max(abs(x[:, 0] - z[:, 0])),
            np.max(abs(x[:, 1] - z[:, 63])),
        )
        assert np.array_equal(x[:, 0], z[:, 0])
        assert np.max(abs(x[:, 1] - z[:, 63])) < 1e-10
        assert (z >= 0).all() and (z <= 1).all()
        return np.column_stack((x, z[:, 1:63], z[:, 64:]))

    power = arrays("fault", 8192)
    control = arrays("control", 2048)
    # 253 policies. Cover both rates, WN minus every other policy,
    # the two comparisons of each proper subset vs six for the original
    # baselines, plus 63 order contrasts. This is an exploratory extension.
    family = 253 * 2 + 252 + 124 + 63
    print("expanded family", family)
    assert power.shape == (8192, 253)
    labels = ["WN/63", "Count-LP/63"]
    labels += [
        f"{tag}/{mask}"
        for tag, width in [("Nested", 63), ("Ascending", 63), ("Count-LP", 62), ("Descending", 63)]
        for mask in range(1, width + 1)
    ]
    assert len(labels) == len(set(labels)) == 253
    values = []
    for arm, x in [("fault", power), ("control", control)]:
        for j, label in enumerate(labels):
            values.append([arm, label, "-", *rates(x[:, j], family)])
    edges = [(0, j) for j in range(1, 253)]
    edges += [(j, last) for last in (64, 127) for j in range(last - 62, last)]
    edges += [(190 + i, 65 + i) for i in range(63)]
    for j, k in edges:
        values.append(
            ["difference", labels[j], labels[k], *gain(power[:, j] - power[:, k], family)]
        )
    assert len(values) == family
    with (directory / "joint.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["measure", "policy", "reference", "estimate", "lower", "upper"])
        writer.writerows(values)
    for tag, idx in (
        ("WN", [0]),
        ("Count-LP", list(range(128, 190)) + [1]),
        ("Nested", range(2, 65)),
        ("Ascending", range(65, 128)),
        ("Descending", range(190, 253)),
    ):
        j = int(np.argmax(power[:, idx].mean(0)))
        print(tag, "best variable subset", format(63 if tag == "WN" else j + 1, "06b"))
        for i in sorted(set([idx[j], idx[-1]])):
            print(
                i,
                "power",
                rates(power[:, i], family),
                "corrected",
                rates(control[:, i], family),
                "gain WN",
                gain(power[:, 0] - power[:, i], family) if i else "n/a",
            )
    print(
        "five minus six, Nested and Adaptive",
        gain(power[:, 63] - power[:, 64], family),
        gain(power[:, 126] - power[:, 127], family),
    )
    print(
        "order descending minus ascending, best five",
        gain(power[:, 251] - power[:, 126], family),
        "all six",
        gain(power[:, 252] - power[:, 127], family),
    )
    print(
        "worst simultaneous lower gain WN",
        min(gain(power[:, 0] - power[:, i], family)[1] for i in range(1, 253)),
    )
    print("max corrected lower", max(rates(control[:, i], family)[1] for i in range(253)))


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("archive", type=Path)
    a.add_argument("work", type=Path)
    a.add_argument("executable", type=Path)
    arg = a.parse_args()
    arg.work.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(arg.archive / "wn.grid", arg.work / "wn.grid")
    grid(arg.work)
    subprocess.run([str(arg.executable.resolve())], check=True, cwd=arg.work)
    analyze(arg.archive, arg.work)
