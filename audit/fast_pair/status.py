"""Count filenames only."""
import json
from pathlib import Path
base=Path("validation_387a0b8")
for mission in ("kepler","tess"):
    path=base/mission
    names={f'{p["seed"]}-{mode}.json' for p in json.loads((path/"amendment_300.json").read_text())["placements"]
           for mode in ("moon","constant","transit")}
    print(mission,"training",len(list((path/"training").glob("[0-9]*.json"))),"/1000")
    for label,folder in (("baseline",path/"paired"),("guard",base/"robustness"/mission/"results")):
        print(label,len(names.intersection(p.name for p in folder.glob("*.json"))),"/",len(names))
