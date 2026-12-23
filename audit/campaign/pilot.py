"""Integration probe using development data only. No reserved host fits."""
import validate as v
import json
from train import plan
import pandas as pd
v.timing=json.loads((v.out/"calibration.json").read_text())
v.ctx=pd.read_csv(v.ref/"search_results_ranked.csv",usecols=lambda k:k in ("pid","ecc_cat","ttv_flag")).set_index("pid")
v.dest=v.out/"pilot"
v.dest.mkdir(exist_ok=True)
for p in plan:
    f=v.search.OUT/v.search.safe_name(p["pid"])/"summary.json"
    if f.exists() and json.loads(f.read_text())["row"]["status"]=="ok":
        print(p,flush=True)
        v.bundle(p)
        for path in v.dest.glob("*.json"):
            a=json.loads(path.read_text())["result"]
            print(path.name,a.get("stage"),a.get("why"),list(a.get("diagnostic",{})),flush=True)
        break
else:
    raise RuntimeError("No development products ready")
