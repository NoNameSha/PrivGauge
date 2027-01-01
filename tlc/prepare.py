"""Rebuild the fixed Table 9(a) inputs from the published TLC file."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

BINS = 128
TRIPS = 2964624
SEED = 20261225
# Task name, number of calls, and whether every selected bin varies.
TASKS = [
    ("pair-study", 8192, False),
    ("pair-control", 4096, False),
    ("one-study", 20480, False),
    ("one-control", 20480, False),
    ("many-study", 20480, True),
    ("many-control", 20480, True),
]


def load(path):
    """Return pickup zone, drop-off zone and time bin of every trip."""
    names = ["PULocationID", "DOLocationID", "tpep_pickup_datetime"]
    trips = pq.read_table(path, columns=names)
    assert len(trips) == TRIPS, "expected the January 2024 yellow taxi file"
    pickup, dropoff = (trips.column(i).to_numpy().astype(np.int64) for i in (0, 1))
    seconds = trips.column(2).to_numpy().astype("datetime64[s]").astype(np.int64) % 86400
    return pickup, dropoff, seconds * BINS // 86400


def rows(trips, slots, ids):
    """Rows (slot, pickup key, drop-off key, bin). A key combines the bin and the zone."""
    pickup, dropoff, bins = (column[ids] for column in trips)
    offset = 1000 * (bins + 1)
    return np.column_stack((slots, pickup + offset, dropoff + offset, bins))


def wpinq(table):
    """Exact wPINQ count of the join a.dropoff_key = b.pickup_key."""
    left = Counter(table[:, 2].tolist())
    right = Counter(table[:, 1].tolist())
    return sum(
        (Fraction(n * right[key], n + right[key]) for key, n in left.items() if key in right),
        Fraction(0),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("parquet", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--design", type=Path, default=Path(__file__).resolve().parents[1] / "chorus/positions.json")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    trips = load(args.parquet)
    designs = json.loads(args.design.read_text())
    for index, name in enumerate(("sample", "structured")):
        design = designs[name]
        slot = {trip: i for i, trip in enumerate(design["table"])}
        slots = np.array([slot[trip] for trip in design["high"]])
        table = rows(trips, np.arange(len(slot)), np.array(design["table"]))
        high = rows(trips, slots, np.array(design["high"]))
        low = rows(trips, slots, np.array(design["low"]))
        assert (table[slots] == high).all()

        width = len(design["groups"])
        assert width == len(set(design["groups"])) == len(slots) == len(low)
        assert len(table) == len(design["table"]) == 6912
        assert len(set(slots.tolist())) == width
        assert 0 <= design["star"] < width
        design.update(W=width, centers=[])
        for g, h, l in zip(design["groups"], high, low):
            block = table[table[:, 3] == g]
            assert h[3] == l[3] == g and h[0] == l[0]
            changed = np.where((block[:, 0] == h[0])[:, None], l, block)
            pair = [wpinq(changed), wpinq(block)]
            assert pair[0] < pair[1]
            design["centers"].append(list(map(float, pair)))
        a, b = design["centers"][design["star"]]
        design["star_shift"] = b - a
        print(name, len(table), "trips,", width, "supplied bins")

        for part, values in (("table", table), ("high", high), ("low", low)):
            np.savetxt(args.out / f"{name}_{part}.csv", values, fmt="%d", delimiter=",")
        streams = np.random.SeedSequence([SEED, 13, index]).spawn(len(TASKS))
        for (task, calls, vary_all), stream in zip(TASKS, streams):
            if args.smoke:
                calls = 5
            rng = np.random.default_rng(stream)
            width = len(slots)
            if vary_all:
                mask = rng.integers(2, size=(calls, width), dtype=np.uint8)
            else:
                bit = rng.integers(2, size=(calls, 1), dtype=np.uint8)
                if task.startswith("pair"):
                    # Release both tables of the pair equally often, in random order.
                    bit = (np.array([[0, 1]], np.uint8) ^ bit).reshape(-1, 1)
                mask = np.ones((len(bit), width), np.uint8)
                mask[:, design["star"]] = bit[:, 0]
            mask.tofile(args.out / f"{name}_{task}.bin")

    (args.out / "design.json").write_text(json.dumps(designs))


if __name__ == "__main__":
    main()
