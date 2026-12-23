"""Follow existing training jobs. No production rerun or automatic rule adoption."""
import json
from pathlib import Path
import subprocess
import sys
import time

base=Path("validation_387a0b8")
m=sys.argv[1]
folder=base/m


def wait_for(predicate,log):
    while not predicate():
        if log.exists() and "Traceback (most recent call last)" in log.read_text():
            raise RuntimeError(f"Check {log}")
        time.sleep(120)


def invoke(name,*args):
    subprocess.run([sys.executable,"-Bu","audit/campaign/"+name+".py",*args],check=True)


if m=="multi":
    wait_for(lambda:(folder/"replication.csv").exists() and "replication " in (folder/"start.log").read_text(),
             folder/"start.log")
    invoke("compare")
else:
    wait_for(lambda:(folder/"training/fit.json").exists(),folder/"train.log")
    pilot=base/"tess/pilot"
    wait_for(lambda:len(list(pilot.glob("*.json")))==3,pilot.parent/"pilot.log")
    for path in pilot.glob("*.json"):
        if not json.loads(path.read_text())["result"].get("diagnostic",{}).get("scores"):
            raise RuntimeError(f"Pilot incomplete {path}")
    invoke("check",m)
    invoke("validate",m,"2")
    invoke("score",m)
