"""Prepare public inputs for the non-join SQL comparisons."""

import argparse
import csv
import hashlib
import io
import json
import os
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from zipfile import ZipFile

import duckdb
import openpyxl
import pandas as pd


ARCHIVES = {
    "352.zip": "f5385cbb54bbebf7196389109c6b0621faab0c304e3702548165e71c84aede8b",
    "553.zip": "de43f67460aeb49fd879cb7db3d7d654a5f83e8d6ec466820573ef8a6255a7c6",
}


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=os.getenv("DATA"),
                        help="Directory with 352.zip and 553.zip (default: DATA)")
    parser.add_argument("--output", type=Path, default=os.getenv("CATALOGUES"),
                        help="Output directory (default: CATALOGUES)")
    args = parser.parse_args()
    if not args.data or not args.output:
        parser.error("pass --data and --output or set DATA and CATALOGUES")
    return args


def verify(directory):
    for name, expected in ARCHIVES.items():
        path = directory / name
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if digest != expected:
            raise ValueError(f"{path} has SHA-256 {digest}, expected {expected}")


def retail_rows(path):
    """Keep original line positions, including gaps left by discarded rows."""
    with ZipFile(path) as archive:
        book = openpyxl.load_workbook(io.BytesIO(archive.read("Online Retail.xlsx")),
                                     read_only=True, data_only=True)
    identities, prices = [], []
    try:
        for i, row in enumerate(book.active.iter_rows(min_row=2, values_only=True)):
            if str(row[0]).startswith("C") or int(row[3]) <= 0 or row[5] <= 0:
                continue
            if row[6] is not None:
                identities.append((i, str(row[1]), int(row[6])))
            # SUM includes eligible lines with no customer ID.
            pence = (Decimal(str(row[5])) * 100).to_integral_value(rounding=ROUND_HALF_UP)
            if pence > 0:
                prices.append((i, str(row[4].hour), int(pence)))
    finally:
        book.close()
    return identities, prices


def click_rows(path):
    with ZipFile(path) as archive, archive.open("e-shop clothing 2008.csv") as source:
        rows = csv.reader(io.TextIOWrapper(source, encoding="utf-8"), delimiter=";")
        next(rows)
        for i, row in enumerate(rows):
            yield i, "-".join(row[:3]), int(row[5])


def id_catalogue(db, rows):
    db.register("events", pd.DataFrame.from_records(rows, columns=["id", "grp", "uid"]))
    groups = db.execute("""
        WITH frequencies AS (
            SELECT grp, uid, COUNT(*) AS n FROM events GROUP BY grp, uid
        )
        SELECT grp FROM frequencies GROUP BY grp
        HAVING COUNT(*) >= 35 AND COUNT(*) FILTER (WHERE n >= 2) >= 5
        ORDER BY SUM(n) DESC, grp LIMIT 8
    """).fetchall()
    output = []
    for (group,) in groups:
        events = db.execute("""
            SELECT id, uid FROM events WHERE grp = ? ORDER BY hash(id), id
        """, [group]).fetchall()
        by_id = defaultdict(list)
        for row in events:
            by_id[row[1]].append(row)
        # The insertion order is the order of each identifier's first hashed row.
        repeated = [uid for uid, items in by_id.items() if len(items) >= 2][:3]
        paired = [row for uid in repeated for row in by_id[uid][:2]]
        pool = [items[0] for uid, items in by_id.items() if uid not in repeated]
        if len(paired) != 6 or len(pool) < 22:
            raise ValueError(f"Insufficient candidates in group {group}")
        output.append(dict(key=group, anchors=pool[:10], paired=paired,
                           new=pool[10:16], many=pool[10:22]))
    db.unregister("events")
    return output


def sum_catalogue(db, prices):
    db.register("prices", pd.DataFrame.from_records(prices, columns=["id", "hour", "pence"]))
    # Keep the eligibility rule of the hourly mean study that supplied these keys.
    hours = db.execute("""
        SELECT hour FROM prices GROUP BY hour
        HAVING COUNT(*) >= 112 AND COUNT(*) FILTER (WHERE pence >= 1000) >= 12
        ORDER BY COUNT(*) DESC, hour LIMIT 8
    """).fetchall()
    groups = []
    for (hour,) in hours:
        fixed = db.execute("""
            SELECT id, pence FROM prices WHERE hour = ? AND pence < 1000
            ORDER BY hash(id), id LIMIT 20
        """, [hour]).fetchall()
        varied = db.execute("""
            SELECT id, LEAST(pence, 1000) FROM prices WHERE hour = ? AND pence >= 1000
            ORDER BY hash(id), id LIMIT 12
        """, [hour]).fetchall()
        if len(fixed) != 20 or len(varied) != 12:
            raise ValueError(f"Insufficient eligible purchases at hour {hour}")
        groups.append(dict(key=hour, anchors=fixed, candidates=varied))
    db.unregister("prices")
    return dict(groups=groups)


def main():
    args = arguments()
    verify(args.data)
    if duckdb.__version__ != "2.0.1":
        raise RuntimeError("Install duckdb==2.0.1 to reproduce the hash ordering")
    args.output.mkdir(parents=True, exist_ok=True)
    names = ("retail_ids.json", "click_ids.json", "retail_sum.json")
    for name in names:
        if (args.output / name).exists():
            raise FileExistsError(args.output / name)
    retail, prices = retail_rows(args.data / "352.zip")
    with duckdb.connect(config={"threads": 1}) as db:
        purchase = id_catalogue(db, retail)
        click = id_catalogue(db, click_rows(args.data / "553.zip"))
        sales = sum_catalogue(db, prices)
    if any(len(groups) != 8 for groups in (purchase, click, sales["groups"])):
        raise ValueError("Expected eight public groups per catalogue")
    for name, data in zip(names, (purchase, click, sales), strict=True):
        with (args.output / name).open("x", encoding="utf-8") as handle:
            json.dump(data, handle)
        print(args.output / name)


if __name__ == "__main__":
    main()
