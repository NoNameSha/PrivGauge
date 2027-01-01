"""Rebuild the hourly and product groups from the same Retail archive."""

import json
import os
from pathlib import Path
import duckdb
from build import retail_rows, id_catalogue
from retail import publicdata

source = Path(os.environ["RETAIL_ZIP"])
out = Path(os.environ["CATALOGUES"])
publicdata(source)
hours = json.loads(Path("retail/pools.json").read_text())
pools = {"retail": [[str(hr), [r[0] for r in rows]] for hr, _, rows, *_ in hours]}
(out / "hours.json").write_text(json.dumps(pools))
identities, _ = retail_rows(source)
with duckdb.connect(
    config={"threads": 1, "temp_directory": os.environ["TMPDIR"]}
) as db:
    products = id_catalogue(db, identities)
assert len(products) == len(hours) == 8
(out / "retail_ids.json").write_text(json.dumps(products))
