import collections
import hashlib
import json
import os
import sys
from pathlib import Path

import duckdb
from build import ARCHIVES, id_catalogue, retail_rows
from native_service import md

arc = Path(os.environ["RETAIL_ZIP"])
assert hashlib.sha256(arc.read_bytes()).hexdigest() == ARCHIVES[arc.name]
print(
    "Runtime",
    sys.executable,
    {k: md.version(k) for k in ("duckdb", "opendp", "numpy", "scipy")},
    flush=True,
)
ids, _ = retail_rows(arc)
with duckdb.connect(
    config={"threads": 1, "temp_directory": os.environ["TMPDIR"]}
) as db:
    cat = id_catalogue(db, ids)
assert len(cat) == 8
Path("retail_ids.json").write_text(json.dumps(cat))
pool = []
used = set()
for g in cat:
    fixed = {v for r, v in g["anchors"]}
    assert len(fixed) == 10
    new = collections.defaultdict(list)
    for r, key, v in ids:
        if key == g["key"] and v not in fixed:
            if len(new[v]) < 2:
                new[v].append(r)
    assert len(new) >= 128 and sum(len(rows) == 2 for rows in new.values()) >= 64
    pairs = sorted(v for v in new if len(new[v]) >= 2)
    print(g["key"], len(new), len(pairs))
    rows = [(r, v) for v in sorted(new) for r in new[v]]
    for r, v in rows + g["anchors"]:
        assert r not in used
        used.add(r)
    pool.append(dict(key=g["key"], fixed=g["anchors"], rows=rows))
Path("pool.json").write_text(json.dumps(pool))
print("Archive verified and 8 product groups rebuilt")
