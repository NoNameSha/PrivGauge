"""Recover candidate prices without consulting any private reports."""
import hashlib
import json
import os
from pathlib import Path

import duckdb
import pandas as pd

from build import ARCHIVES, retail_rows


def build_menu():
    archive = Path(os.environ["DATA"]) / "352.zip"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVES["352.zip"]:
        raise ValueError("Unexpected Online Retail archive")
    if duckdb.__version__ != "2.0.1":
        raise RuntimeError("Use DuckDB 2.0.1 for reproducible hash ordering")
    source = Path(os.environ["CATALOGUES"]) / "retail_sum.json"
    groups = json.loads(source.read_text())["groups"]
    assert len(groups) == 8 and all(len(g["anchors"]) == 20 for g in groups)
    _, prices = retail_rows(archive)
    old = [v[0] for g in groups for v in g["anchors"]]
    keys = [g["key"] for g in groups]
    with duckdb.connect(config={"threads": 1, "temp_directory": os.environ["TMPDIR"]}) as db:
        db.register("raw", pd.DataFrame(prices, columns=["id", "hr", "pence"]))
        db.register("old", pd.DataFrame({"id": old}))
        db.register("hours", pd.DataFrame({"hr": keys}))
        db.execute("""
            CREATE TEMP TABLE available AS
            SELECT id, hr, pence FROM raw
            SEMI JOIN hours USING(hr) ANTI JOIN old USING(id)
        """)
        common = db.execute("""
            WITH c AS (SELECT hr, pence, count(*) n FROM available GROUP BY 1, 2)
            SELECT pence FROM c GROUP BY pence HAVING count(*) = 8 AND min(n) >= 6
            ORDER BY sum(n) DESC, pence LIMIT 3
        """).fetchall()
        weights = sorted(int(z[0]) for z in common)
        assert weights == [85, 125, 165]
        out = []
        for group in groups:
            candidates = [db.execute("""
                SELECT id, pence FROM available WHERE hr = ? AND pence = ?
                ORDER BY hash(id), id LIMIT 6
            """, [group["key"], p]).fetchall() for p in weights]
            assert all(len(rows) == 6 for rows in candidates)
            out.append(dict(key=group["key"], anchors=group["anchors"], candidates=candidates))
    Path("sum-menu.json").write_text(json.dumps(dict(weights=weights, groups=out)))
    print("Verified eight groups, twenty anchors and three price classes per group.")


if __name__ == "__main__":
    build_menu()
