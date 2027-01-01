"""Compare scores on fixed plans, independent repeats and three count profiles."""

import csv, sys, json, os, time
from pathlib import Path
from contextlib import ExitStack
from grid_study import tables, blocks, summaries

root = Path(os.environ["OUT"])
names = ["WN", "Count-LP", "Nested", "Adaptive"]
repeats = ("BeijingC", "RetailC", "BeijingS2", "BeijingS3")


def matrix(mode):
    if mode == "transfer":
        # Use the same integer-noise sampler for all three count profiles.
        from count_study import profiles

        capacities = profiles()
        for label in ("Retail_product", "Click_date", "Click_date-category"):
            m = capacities[label]
            plan = dict(
                A=max(m),
                Delta=2 * max(m) - 1,
                groups=[dict(L=t, R=t, rows=[(1, 1)] * 128) for t in m],
            )
            n = 2048 if label == "Retail_product" else 1024
            yield label, plan, 0.5, 8, n, n // 4, 480, 200
        return
    profiles = json.loads((root / "input/catalogues.json").read_text())
    for label, plan in profiles.items():
        if mode == "fixed":
            n = 1024 if label.startswith("Chicago") else 4096
            yield label, plan, 0.5, 32, n, n // 4, 1792, 1344
        elif label in repeats and mode == "repeat":
            yield label, plan, 0.5, 32, 12288, 0, 512, 384
        elif label in repeats and mode == "epsilon-one":
            yield label, plan, 1.0, 16, 1024, 256, 256, 64


def main(mode):
    assert mode in ("fixed", "repeat", "epsilon-one", "transfer")
    lp = mode != "transfer"
    methods = names if lp else ["Nested", "Binary", "Adaptive"]
    # At epsilon = 1, compare WN with Count-LP.
    seed = {"fixed": 1020000, "repeat": 1024000, "epsilon-one": 1028000, "transfer": 1032000}[mode]
    with ExitStack() as stack:

        def writer(path, fields):
            w = csv.writer(stack.enter_context(open(path + ".csv", "x")))
            w.writerow(("plan eps groups width arm trials " + fields).split())
            return w

        writers = (
            writer("rates", "method B percent lo hi"),
            writer("gains", "primary baseline B points lo hi"),
            writer("crossings", "method estimate earliest latest"),
        )
        costs = csv.writer(stack.enter_context(open("walltime.csv", "x")))
        costs.writerow(["plan", "phase", "seconds"])
        for i, (key, plan, eps, B, n, ctrl, family, paired) in enumerate(matrix(mode)):
            print("Preparing", mode, key, flush=True)
            path = Path(key + ".grid")
            begin = time.monotonic()
            rows = tables(path, plan["groups"], plan["A"] / eps, eps, lp)
            costs.writerow([key, "setup", time.monotonic() - begin])
            for arm, num in enumerate((n, ctrl)):
                if not num:
                    continue
                begin = time.monotonic()
                v = blocks(path, rows, plan, eps, arm, num, B, seed + 40000 * i + 17000 * arm, lp)
                meta = [key, eps, *rows.shape[:2], ["fault", "control"][arm], num]
                contrasts = 0 if arm else paired
                summaries(
                    writers, v, methods, family, contrasts, meta, only_first=(mode == "epsilon-one")
                )
                costs.writerow([key, meta[-2], time.monotonic() - begin])
            print("Finished", key, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
