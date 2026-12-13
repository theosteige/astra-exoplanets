"""Export the phase controls for all 31 possible nonempty sector subsets."""
from pathlib import Path
import json
import sys
import pandas as pd

D = Path("release/TOI-2215")
sys.path.insert(0, str(D.resolve()))
from subsets import results, describe, S
days = json.loads((D / "inputs/clocks.json").read_text())[0]["days"]
phase = Path("results/tic425561347/phase")
tables = []
for src in ("pdc", "sap"):
    data = pd.concat([pd.read_parquet(phase / f"{src}_{s}_rot_free_6_4096.parquet") for s in S])
    out = results(src, data, days)
    describe(out)
    print(out[(out["count"] == 1) | (((out.deeper + out.brighter) > 0) & (out["count"] >= 3))].to_string(index=False))
    tables.append(out)
pd.concat(tables).to_csv(D / "checks/phase/subsets.csv", index=False)
