"""Read progress without opening prospective results."""
from pathlib import Path
import json

base=Path("validation_387a0b8")
for m in ("tess","kepler"):
    path=base/m
    targets=json.loads((path/"targets.json").read_text())
    plan=json.loads((path/"development.json").read_text())
    paired=json.loads((path/"amendment_300.json").read_text())["placements"]
    expected={f'{p["seed"]}-{mode}.json' for p in paired for mode in ("moon","constant","transit")}
    pids={p["pid"] for p in plan}
    done={json.loads(f.read_text())["row"]["pid"] for f in path.glob("search/*/summary.json")}
    print(m,"searches",len(done&targets.keys()),"/",len(targets),"follow-up records",
          len(list(path.glob("exploratory/*/done.json"))),"error logs",len(list(path.glob("exploratory/*/error.json"))))
    print("development stars",len(done&pids),"/",len(pids),"placements",
          len(list(path.glob("training/[0-9]*.json"))),"of",len(plan),"paired files",
          sum((path/"paired"/f).is_file() for f in expected),"of",len(expected))
    for p,t in targets.items():
        if "priority" not in t:
            continue
        folder=path/"exploratory"/p
        if not (folder/"base.json").exists():
            print(p,"no quick checks yet")
            continue
        r=json.loads((folder/"base.json").read_text())
        print(p,"ln B",r["row"].get("dlnz"),"depth",r["quick"].get("depth_missing_sigma"),
              "saved",sorted(f.stem for f in folder.glob("*.json")))
log=(base/"multi/start.log").read_text()
print("replication progress",log.count(") done"),"saved",(base/"multi/replication.csv").exists())
