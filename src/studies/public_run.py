import json, sys, subprocess
from pathlib import Path

for key in ["Retail_product", "Click_date", "Click_date-category"]:
    for arm in (0, 1):
        path = Path("public") / (key + "-" + str(arm))
        info = json.loads(path.with_suffix(".json").read_text())
        subprocess.run(
            ["./score", str(path)]
            + list(map(str, [info["N"], info["B"], 16, 0, *info["capacities"]])),
            check=True,
        )
