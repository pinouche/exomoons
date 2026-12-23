"""Fresh paired refits. Keep all companion outputs outside the frozen study."""
import fcntl
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys
import time

patch = Path("research_notes/transit_robustness/pipeline.patch")
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

build = Path("build", "transit-" + sha(patch)[:12]).resolve()
sys.path[:0] = [str(build/"src"), str(Path("audit/campaign").resolve())]
import validate as v
from exomoons import robustness, search, vet
from train import write

if Path(search.__file__).resolve().parents[2] != build or not hasattr(search, "guard_cosine"):
    raise RuntimeError("The isolated build is required")
if sha(Path(robustness.__file__)) != sha(patch.with_name("robustness.py")):
    raise RuntimeError("Incorrect robustness implementation")

root = v.BASE/"robustness"/v.mission
original = v.dest/"protocol_300.json"
jobs = [(p, mode) for p in v.plan for mode in v.modes]


def key(p, mode):
    return f'{p["seed"]}-{mode}.json'


def label(p, mode):
    return f'moon:{p["radius"]}:{p["frac"]}' if mode=="moon" else mode


def host_files():
    for pid in v.hosts:
        folder = search.OUT/search.safe_name(pid)
        yield folder/"summary.json"
        if (folder/"transits.csv").exists():
            yield folder/"transits.csv"


def freeze():
    if not original.exists():
        raise RuntimeError("Wait for the mission's 300-placement baseline protocol")
    protocol = json.loads(original.read_text())
    for name, digest in protocol["inputs"].items():
        if sha(Path(name)) != digest:
            raise RuntimeError(f"Changed input {name}")
    if protocol["mission"] != v.mission or protocol["on"] != v.switches or protocol["placements"] != 300:
        raise RuntimeError("Baseline mismatch")
    files = [patch, original, *sorted((build/"src/exomoons").glob("*.py")),
             *sorted(Path("audit/paired_robustness").glob("*.py")), *host_files()]
    info = dict(inputs={str(f):sha(f) for f in files}, mission=v.mission, trials=len(jobs),
                comparison=["baseline", "guard", "guard_with_timing"],
                timing="Pandora triggers, +/- 0.1 T14, seed 1, diagnostic ln B >= 3",
                resampling="10000 paired host bootstrap draws with seed 20261220")
    path = root/"protocol.json"
    if path.exists():
        if json.loads(path.read_text()) != info:
            raise RuntimeError("Companion protocol mismatch")
    elif any((root/"results").iterdir()):
        raise RuntimeError("Unbound results")
    else:
        write(path,info)


def trial(args):
    p, mode = args
    path = root/"results"/key(p,mode)
    if path.exists():
        return
    def diagnostic(c):
        d = v.evaluate(c)
        if any(s.get("trigger") for s in d["scores"].values()):
            d["timing"] = vet.vet_pandora_part(p["pid"], "timing", c)
        return d
    a = v.job((p["pid"],p["shift"],p["seed"],label(p,mode),v.ctx.loc[p["pid"]].to_dict()),
              diagnostic=diagnostic)
    for k in list(a):
        if k.startswith("sig_"):
            del a[k]
    write(path,dict(design=p,result=a))


def ready():
    return original.exists() and all((search.OUT/search.safe_name(pid)/"summary.json").exists()
                                     for pid in v.hosts)


def run(workers):
    print("Waiting for frozen baseline protocol and all host products",flush=True)
    while not ready():
        time.sleep(120)
    subprocess.run([sys.executable,"-B","audit/campaign/seal.py",v.mission],check=True)
    freeze()
    todo = [task for task in jobs if not (root/"results"/key(*task)).exists()]
    print("Starting",len(todo),"trials in",build,flush=True)
    with ProcessPoolExecutor(max_workers=workers,initializer=v.configure) as pool:
        futures = [pool.submit(trial,args) for args in todo]
        for i,future in enumerate(as_completed(futures), len(jobs)-len(todo)+1):
            future.result()
            print("Trials complete",i,flush=True)
    print("Waiting for complete baseline",flush=True)
    while not all((v.dest/key(*task)).exists() for task in jobs):
        time.sleep(120)
    freeze()
    subprocess.run([sys.executable,"-B","audit/paired_robustness/compare.py",v.mission],check=True)


if __name__=="__main__":
    (root/"results").mkdir(parents=True,exist_ok=True)
    with (root/"worker.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(int(sys.argv[2]))
