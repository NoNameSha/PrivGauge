# Public inputs for SQL aggregates

Run this step once before the non-join experiments in Table 1(b) and
Appendices D.3, D.4, D.6 and D.8 (Tables 4, 31–33, 35–36, 39–40, 45 and 49). The script uses Python 3.11,
DuckDB 2.0.1, pandas 3.1.2 and openpyxl 3.1.5. DuckDB's hash order
can change between versions.

Download both original ZIP files from the UCI Machine Learning Repository.
Save them under the names below without unpacking or recompressing them.
The script verifies both SHA-256 digests before selecting rows.

| Archive | Dataset | SHA-256 |
| --- | --- | --- |
| `352.zip` | [Online Retail](https://archive.ics.uci.edu/dataset/352/online+retail) | `f5385cbb54bbebf7196389109c6b0621faab0c304e3702548165e71c84aede8b` |
| `553.zip` | [Clickstream Data for Online Shopping](https://archive.ics.uci.edu/dataset/553/clickstream+data+for+online+shopping) | `de43f67460aeb49fd879cb7db3d7d654a5f83e8d6ec466820573ef8a6255a7c6` |

Run from the repository root on the computation server. Use a fresh
output directory and keep `CATALOGUES` set for the later steps.

```bash
python -m pip install duckdb==2.0.1 pandas==3.1.2 openpyxl==3.1.5
export DATA=/absolute/path/to/public/archives
export CATALOGUES=/absolute/path/to/public/catalogues
python nonjoin-catalogues/build.py --data "$DATA" --output "$CATALOGUES"
```

The two flags default to the environment variables shown above. The script
does not overwrite an existing catalogue. Row IDs start at zero after each
header and retain their original positions after filtering.

- `retail_ids.json` and `click_ids.json` each contain eight groups, by product
  and date respectively. Each group has ten fixed identifiers. Use `many`
  for grouped counts and HAVING, `paired` for three identifiers represented
  twice each, and `new` for six distinct identifiers. Each pair stores a row ID
  and a buyer or session ID. The candidate lists are alternative inputs.
- `retail_sum.json` stores eight invoice hours under `groups`. Each hour has
  20 purchases below the cap and 12 candidates clipped to 1,000 pence.
  Each entry records a row ID and an amount in pence. The hourly catalogue
  admits eligible purchases even when the customer ID is missing.
