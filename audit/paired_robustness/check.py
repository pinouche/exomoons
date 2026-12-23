from compare import timed, summarize, records, pd
from replay import v, jobs, build, ready, vet
assert len(jobs)==900 and "timing" in vet.ROBUSTNESS_PARTS
assert timed(dict(trigger=True,status="pass"),{})=="untestable"
assert timed(dict(trigger=False,status="pass"),{})=="pass"
for x in [2.99,3.0]:
    assert (timed(dict(trigger=True,status="pass"),dict(timing_status="ok",dlnz_timing=x))=="pass")== (x>=3)
d=pd.DataFrame([dict(**p,rule="v1",mode="moon",baseline="pass",guard="pass",guard_with_timing="pass",
                     other_changes="") for p in v.plan])
d.loc[0,"guard"]="rejected"
d.loc[1,"guard"]="untestable"
q=list(summarize(d))
assert q[0]["lost"]==1 and q[0]["pending_after"]==1 and abs(q[0]["delta"]+2/300)<1e-10
assert q[1]["gained"]==1 and q[2]["delta"]==0
print(v.mission,build,ready(),"checks passed")
