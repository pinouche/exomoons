"""Fingerprint actual light curves, plans and inherited inputs, without fitting."""
from run import BASE,out,search,ref
import json
from pathlib import Path
import pandas as pd
from exomoons.provenance import photometry_identity,run_identity,digest

manifest=search.lcmod.load_manifest()
planets=pd.read_csv(out/"planets.csv",low_memory=False).set_index("pid")
ids=set()
plans={}
for name in ("prospective","development","targets"):
    plan=json.loads((out/(name+".json")).read_text())
    stars=set(planets.loc[list(plan),"tic"]) if name=="targets" else {r["tic"] for r in plan}
    assert not ids.intersection(stars)
    ids.update(stars)
    plans[name]=digest(plan)
assert ids<=set(manifest.tic)
seal=dict(plans=plans,code=run_identity(*sorted(p.name for p in Path("scripts").glob("*.py"))),
          context=digest((ref/"search_results_ranked.csv").read_text()),
          raw=photometry_identity(manifest.loc[manifest.tic.isin(ids),"path"]),stars=len(ids))
path=out/"seal.json"
if path.exists():
    if json.loads(path.read_text())!=seal:
        raise ValueError("Inputs changed")
else:
    with path.open("x") as f:
        json.dump(seal,f,indent=2)
print("verified",out,len(ids))
