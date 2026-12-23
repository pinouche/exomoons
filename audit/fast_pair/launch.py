"""Orchestrate the original and guarded processes without importing either science package."""
from pathlib import Path
import subprocess
import sys
import time

mission,arm,workers=sys.argv[1:]
if mission not in ("tess","kepler") or arm not in ("baseline","guard"):
    raise SystemExit("Expected mission, arm, worker count")
base=Path("validation_387a0b8")
folder=base/mission

def wait_for(predicate,log):
    while not predicate():
        if log.exists() and "Traceback (most recent call last)" in log.read_text():
            raise RuntimeError(f"Check {log}")
        time.sleep(60)

def invoke(script,*args):
    subprocess.run([sys.executable,"-Bu","audit/"+script+".py",mission,*args],check=True)

if arm=="baseline":
    import json
    wait_for(lambda:(folder/"training/fit.json").exists(),folder/"train.log")
    pilot=base/"tess/pilot"
    wait_for(lambda:len(list(pilot.glob("*.json")))==3,pilot.parent/"pilot.log")
    for path in pilot.glob("*.json"):
        if not json.loads(path.read_text())["result"].get("diagnostic",{}).get("scores"):
            raise RuntimeError(f"Pilot incomplete {path}")
    invoke("campaign/check")
    invoke("fast_pair/engine",arm,workers)
    invoke("campaign/score")
else:
    wait_for(lambda:(base/"shared"/mission/"baseline.json").exists(),base/"shared"/f"{mission}-baseline.log")
    invoke("fast_pair/engine",arm,workers)
    invoke("paired_robustness/compare")
