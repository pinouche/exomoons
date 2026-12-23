from synthetic import root,simulate,search
import json
for case in ("planet_ttv","spots","dilution","moon","locked","near_locked","duration"):
    dest=root/(case+".aligned.json")
    if not dest.exists():
        r=simulate(case,align=True)
        print(case,r.get("dlnz"),r.get("dlnz_aligned_s"),r.get("dlnz_aligned"),flush=True)
        tmp=dest.with_suffix(".tmp")
        tmp.write_text(json.dumps(search._jsonable(r),default=str))
        tmp.replace(dest)
