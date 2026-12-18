"""Reevaluate only the depth veto on the seven sole-flag reference targets.

Retain the archived epoch coverage, ephemeris and beta. Recompute the first
pass from local photometry. Never write into a reference results directory.
"""
import json
import pandas as pd
from exomoons import search, vet

search._init()
table = pd.read_csv(search.RESULTS/"candidates.csv",low_memory=False)
reason = "transits missing or shallower than a moon allows at some covered epochs"
for r in table[table["flags"]==reason].itertuples():
    row = json.loads((search.OUT/search.safe_name(r.pid)/"summary.json").read_text())["row"]
    st = search.star_setup(int(row["tic"]))
    if st is None:
        print(r.pid,"photometry unavailable")
        continue
    keep, _ = search.planet_keep(r.pid,st)
    g = {k[2:]:v for k,v in row.items() if k.startswith("g_")}
    c = dict(row=row,st=st,lcd=st["lcd"],keep=keep,g=g,trans=vet._transits(r.pid))
    d = vet.depth_check(c)
    print(r.pid,"old",r.depth_missing_sigma,"new",d["depth_missing_sigma"],
          "epochs",r.n_depth_epochs,d["n_depth_epochs"],flush=True)
