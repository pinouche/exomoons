"""Reevaluate the historical C3 decision with complete stage A and mission constraints.

Run in a separate process. Load the frozen scoring implementation read-only.
No recalibrated decisions are installed.
"""
import os
import sys
from pathlib import Path
import pandas as pd

root = Path("results_corrected").resolve()
os.environ.update(EXOMOONS_ROOT=str(root.parent), EXOMOONS_RUN="all2_rerun",
                  EXOMOONS_RULES=str(root/"rules_frozen.json"), EXOMOONS_GAUNTLET="v1")
sys.path[:0] = [str(root/"code/src"), str(root/"code/scripts")]
import c3_rule_decision as historical
import gauntlet_v2_calibrate as calibration
from exomoons import screen3, gauntlet2
from exomoons.config import MISSION

for mission in ("kepler","tess"):
    det, controls = historical.mission_inputs(mission)
    split = historical.host_split(det.tic)
    # Derive the fit exclusively from original stage A columns, before
    # completion. Follow-up may have overwritten stage in mission_inputs.
    original = pd.read_csv(root/"inputs"/mission/"v2/e2e_v2_detect.csv")
    keys = historical.INJECTION_KEY
    labels = det[keys+["tic","mass_prior_affected"]]
    stage_a = labels.merge(original,on=keys,validate="one_to_one")
    assert len(stage_a) == len(det)
    eligible = stage_a[stage_a.tic.map(split).eq("CAL") & ~stage_a.mass_prior_affected & stage_a.stage.ne("error")]
    fit = calibration.fit_calibration(eligible)
    params = {k:fit[k] for k in calibration.CALIBRATION_KEYS}
    print(mission, "calibration",len(eligible),fit["n_lnB3"],params["P_EPOCH_MIN"])
    moons = det[det.tic.map(split).eq("CAL") & ~det.mass_prior_affected].copy()
    controls = controls[~controls.mass_prior_affected].copy()
    gauntlet2.load_calibration(params)
    for name in historical.CONFIGS:
        rules = screen3.preset(name, calibration={MISSION:params})
        for frame in (moons,controls):
            verdicts = historical.evaluate(frame.to_dict("records"),rules)
            for column,values in zip(("v","pend","untestable"),zip(*verdicts)):
                frame[column+"_"+name] = list(values)
    for name in historical.CONFIGS:
        if name == "v1":
            continue
        m = historical.paired(moons,"v1",name)[:2]
        c = historical.paired(controls,"v1",name)[:2]
        print(name,"moon delta",m,"control delta",c,"meets both at worst bounds",
              m[0] >= -historical.MOON_LOSS_TOL*len(moons) and c[1] <= 0)
