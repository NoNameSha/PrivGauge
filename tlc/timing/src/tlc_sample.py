"""Draw the TLC sample for one round of the latency benchmark.

Each row holds the pickup zone, the drop-off zone and the pickup time bin.
"""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq


def initial_table(source: Path, round_number: int, rows: int = 6912) -> np.ndarray:
    """Return the first `rows` trips of a round, with coarser time bins for smaller tables."""
    if not 1 <= round_number <= 10:
        raise ValueError("round_number must be in 1..10")
    if rows not in (864, 3456, 6912):
        raise ValueError("rows must be 864, 3456 or 6912")
    # Each round draws 6,912 trips and 88 replacements at once. The draw length fixes the sample.
    rd, n, num = round_number, 6912, 88
    t = pq.read_table(
        source, columns=["PULocationID", "DOLocationID", "tpep_pickup_datetime"], use_threads=False
    )
    assert len(t) == 2964624 and all(c.null_count == 0 for c in t.columns)
    rng = np.random.default_rng(np.random.SeedSequence([20261225, 869, rd]))
    ix = rng.choice(len(t), size=n + num, replace=False)
    sub = t.take(ix)
    start = sub.column("PULocationID").to_numpy()
    end = sub.column("DOLocationID").to_numpy()
    time = (
        sub.column("tpep_pickup_datetime").to_numpy().astype("datetime64[s]").astype(np.int64)
        % 86400
    )
    bins = time * 128 // 86400
    tlc = np.stack((start, end, bins), axis=1)
    assert len(np.unique(ix)) == len(ix)
    assert tlc.min() >= 0 and tlc[:, 2].max() < 128
    initial = tlc[:rows].copy()
    if rows < n:
        groups = rows // 864
        initial[:, 2] = initial[:, 2] * groups // 128
    return initial


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parquet", type=Path, help="January 2024 yellow taxi file")
    parser.add_argument("--round", type=int, choices=range(1, 11), default=1)
    parser.add_argument("--rows", type=int, choices=(864, 3456, 6912), default=6912)
    args = parser.parse_args()
    table = initial_table(args.parquet, args.round, args.rows)
    print("rows", len(table))
    print("columns", "pickup_zone", "dropoff_zone", "time_bin")
    print("nonempty_bins", len(np.unique(table[:, 2])))


if __name__ == "__main__":
    main()
