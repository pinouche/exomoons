"""Measure v2 injection retention by stellar light curve (KIC or TIC).

replay: refit on four development folds and score the fifth, with recorded switches.
holdout: score a prospectively frozen plan from gauntlet_v2_e2e.py select-holdout.
"""
import argparse
import hashlib
import json
from functools import cache
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

from exomoons import gauntlet2 as g2
from exomoons.config import RESULTS, RUN
from gauntlet_v2_calibrate import CALIBRATION_KEYS, fit_calibration, statistic_values, strong_moons
from gauntlet_v2_score import reference_channels, score_screen, verdict_status
from kepler_end_to_end import INJECTION_KEY

ALIGNED_FLAG = "no moon transit once timing variations beyond noise are aligned out"
FOLD_SEED = 20261203
SIGNALS = ["sig_ttv", "sig_tdv", "sig_ose"]
# The scripts that produce or score holdout outcomes; with src/exomoons/*.py they form the code version.
CODE_SCRIPTS = ("gauntlet_v2_e2e.py", "gauntlet_v2_validate.py", "gauntlet_v2_calibrate.py",
                "gauntlet_v2_score.py", "kepler_end_to_end.py")


@cache
def code_version():
    """Fingerprint of the search, screening and scoring code that runs in this process.

    The protocol version covers rules and settings only. Both holdout stages must also share one code version.
    """
    h = hashlib.sha256(f"pandoramoon {version('pandoramoon')}".encode())
    scripts = Path(__file__).resolve().parent
    for path in [scripts.parent / "uv.lock", *sorted(Path(g2.__file__).resolve().parent.glob("*.py")), *(scripts / s for s in CODE_SCRIPTS)]:
        h.update(f"\0{path.parent.name}/{path.name}\0".encode())
        h.update(path.read_bytes())
    return f"code:{h.hexdigest()[:16]}"


def single_code_version(rows, what):
    codes = rows.get("code_version", pd.Series(np.nan, index=rows.index))
    if codes.isna().any() or codes.nunique() != 1:
        raise ValueError(f"{what} must come from one recorded code version.")
    return codes.iloc[0]


def host_ids(rows, ranked):
    mapping = ranked[["pid", "tic"]].drop_duplicates().set_index("pid", verify_integrity=True).tic
    hosts = rows.pid.map(mapping)
    if hosts.isna().any():
        raise ValueError(f"Unknown stellar light curve for {rows.pid[hosts.isna()].unique().tolist()}")
    return hosts.astype("int64")


def switch_snapshot():
    on = json.loads(g2.V2_DECISIONS.read_text())["on"]
    check_switches(on)
    return on


def check_switches(on):
    if not isinstance(on, dict) or on.keys() != g2.ON.keys() or any(type(v) is not bool for v in on.values()):
        raise ValueError("Decisions must explicitly set every v2 switch to true or false.")


def development_hosts(ranked):
    out = g2.V2_CALIBRATION.parent
    paths = (out / "e2e_v2_detect.csv", *out.glob("e2e_plan*.csv"), *out.glob("e2e_v2*.csv"),
             *out.glob("controls_*.csv"), *out.glob("real_*.csv"), *RESULTS.glob("e2e_targets*.csv"),
             *RESULTS.glob("e2e_injections*.csv"))
    pids = pd.concat([pd.read_csv(p, usecols=["pid"]) for p in dict.fromkeys(paths)]).drop_duplicates()
    excluded = set(host_ids(pids, ranked).unique().tolist())
    # New output directories must not make previously opened validation
    # targets eligible again. TIC and KIC are separate namespaces.
    from exomoons.config import ROOT, MISSION
    reference = {"kepler": "results_kepler2_rerun", "tess": "results_all2_rerun"}.get(MISSION)
    roots = {out}
    if reference:
        roots.add(ROOT / reference / "v2")
    for folder in roots:
        for path in folder.glob("holdout*/protocol.json"):
            prior = json.loads(path.read_text())
            excluded.update(map(int, prior["development_hosts"]))
            excluded.update(int(row["tic"]) for row in prior["plan"])
    return sorted(excluded)


def frozen_inputs(plan):
    from exomoons import search, lc
    from exomoons.provenance import run_identity, digest, photometry_identity
    manifest = lc.load_manifest()
    raw = photometry_identity(manifest.loc[manifest.tic.isin(plan.tic), "path"])
    summaries = [(search.OUT / search.safe_name(pid) / "summary.json").read_text() for pid in sorted(set(plan.pid))]
    return digest(run_identity(), raw, summaries, (RESULTS / "search_results_ranked.csv").read_text())


def write_protocol(out, plan, excluded):
    calibration = json.loads(g2.V2_CALIBRATION.read_text())
    protocol = dict(run=RUN, on=switch_snapshot(), selection_code=code_version(),
                    inputs=frozen_inputs(plan),
                    calibration={k: calibration[k] for k in CALIBRATION_KEYS},
                    channel_calibration=json.loads((RESULTS / "calibration.json").read_text()),
                    development_hosts=excluded, plan=plan.to_dict("records"), parts_mode="full")
    out.mkdir(exist_ok=True)
    with (out / "protocol.json").open("x") as f:
        json.dump(protocol, f, indent=1, allow_nan=False)
        f.write("\n")


def read_protocol(out, ranked):
    protocol = json.loads((out / "protocol.json").read_text())
    plan = pd.DataFrame(protocol["plan"])
    if protocol["run"] != RUN or plan.empty or plan.duplicated(INJECTION_KEY).any():
        raise ValueError("The frozen holdout plan has no trials, duplicate trials, or a different run.")
    hosts = host_ids(plan, ranked)
    if hosts.isin(protocol["development_hosts"]).any():
        raise ValueError("The holdout overlaps development hosts.")
    if not hosts.eq(plan.tic).all():
        raise ValueError("The frozen holdout plan's stellar light-curve IDs have changed.")
    if protocol.get("selection_code",code_version()) != code_version():
        raise ValueError("Frozen protocol code changed. Use the selection version.")
    if "inputs" in protocol and protocol["inputs"] != frozen_inputs(plan):
        raise ValueError("Frozen search inputs have changed. Start a new holdout.")
    return protocol, plan


def apply_protocol(protocol):
    calibration = protocol["calibration"]
    check_switches(protocol["on"])
    if any(calibration[k] != getattr(g2, k) for k in ("EXP_MIN_TERM", "E_MIN")):
        raise ValueError("The frozen testability limits differ from the current code.")
    g2.load_calibration(calibration)
    g2.set_decisions(protocol["on"])


def protocol_version(protocol):
    payload = json.dumps(protocol, sort_keys=True).encode()
    return f"{g2.rule_version()}-holdout-{hashlib.sha256(payload).hexdigest()[:16]}"


def fold_ids(hosts):
    stars = np.unique(hosts)
    if len(stars) < 2:
        raise ValueError("Host-level replay needs at least two stars.")
    groups = np.array_split(np.random.default_rng(FOLD_SEED).permutation(stars), min(5, len(stars)))
    return hosts.map({star: i for i, group in enumerate(groups) for star in group})


def binomial_ci95(k, n):
    """Clopper-Pearson interval; it treats trials as independent, which injections on one star are not."""
    if not n:
        return None
    return [float(beta.ppf(.025, k, n - k + 1)) if k else 0.0, float(beta.ppf(.975, k + 1, n - k)) if k < n else 1.0]


def retention(kept, hosts):
    if hosts.reindex(kept.index).isna().any():
        raise ValueError("Missing host identity")
    by_host = kept.groupby(hosts).mean()
    # Independent host fractions lie in [0,1]. Hoeffding gives a
    # conservative interval even for observed all-success/all-failure strata.
    interval = None
    if len(by_host):
        width = np.sqrt(np.log(40)/(2*len(by_host)))
        interval = np.clip(by_host.mean()+np.array([-width, width]), 0, 1).tolist()
    return dict(ci95_equal_host_hoeffding=interval, ci95_trials_assumes_iid=True,
                kept=int(kept.sum()), total=len(kept), hosts=len(by_host),
                fraction=float(kept.mean()) if len(kept) else None,
                ci95_trials=binomial_ci95(int(kept.sum()), len(kept)),
                mean_host_fraction=float(by_host.mean()) if len(by_host) else None)


def screen_rows(d, scr):
    if scr.empty:
        return d.assign(attempt=None)
    scr = scr.assign(attempt=scr.to_dict("records"))
    return d.merge(scr[INJECTION_KEY + ["attempt"]], on=INJECTION_KEY, how="left", validate="one_to_one")


def possible_signals(d):
    fields = d.reindex(columns=["dlnz", "signal_old", *SIGNALS])
    return fields.dlnz.ge(3) | fields[["signal_old", *SIGNALS]].eq(True).any(axis=1)


def stage_a(d, protocol):
    apply_protocol(protocol)
    m = strong_moons(d).copy()
    values = statistic_values(m, protocol["calibration"])
    m["z"] = values.z.ge(g2.Z_REST_MIN).where(values.z.notna())
    m["group"] = values.group.ge(g2.P_GROUP_MIN).where(values.group.notna())
    m["epoch"] = values.epoch.ge(g2.P_EPOCH_MIN).where(values.epoch.notna())
    m["bump"] = values.bump.lt(g2.BUMP_MAX).where(values.bump.notna())
    m["gate"] = [g2.consistency_verdict(r) for r in m.to_dict("records")]
    return m


def stage_b(d, scr, protocol, *, differential=True):
    apply_protocol(protocol)
    rows = []
    for r in screen_rows(d[possible_signals(d)], scr).itertuples():
        row = dict(tic=r.tic, status="pending", kept=False, aligned_any=False, aligned_alone=False)
        if isinstance(r.attempt, dict):
            state, _, flags = score_screen(r.attempt, diff=differential)
            row["status"] = state
        if row["status"] == "screened":
            rec = json.loads(r.attempt["record"])
            new = g2.sig_pandora_v2(rec)
            old, other = reference_channels(rec)
            needs_rerun = new or (old and other)
            missing = needs_rerun and any(
                g2.part_enabled(p) and not np.isfinite(g2._num(rec.get(f"dlnz_{p}"))) for p in ("aligned_s", "cap")
            )
            if verdict_status(flags) == "errored":
                row["status"] = "errored"
            elif missing or verdict_status(flags) == "untestable":
                row["status"] = "incomplete_reruns"
            else:
                row.update(kept=not flags, aligned_any=ALIGNED_FLAG in flags,
                           aligned_alone=flags == [ALIGNED_FLAG])
        rows.append(row)
    return pd.DataFrame(rows, columns=["tic", "status", "kept", "aligned_any", "aligned_alone"])


def summarize(d, a, b):
    stats = {k: retention(a[k].dropna().astype(bool), a.tic) for k in ("z", "group", "epoch", "bump")}
    known = b.loc[b.status.isin(["screened", "no_signal"])]
    # The first-look gate allows untestable injections through to screening.
    return dict(n_trials=len(d), n_hosts=d.tic.nunique(), n_search_errors=int(d.stage.eq("error").sum()),
                n_planet_fit_failures=int(d.stage.eq("planet fit").sum()),
                per_statistic=stats, gate=retention(a.gate.ne("reject"), a.tic),
                gate_untestable=int(a.gate.eq("untestable").sum()),
                jackknife=retention(a.get("det_candidate", pd.Series(False, index=a.index)).eq(True), a.tic),
                differential_screen=dict(possible_signals=len(b), n_unscored=len(b) - len(known),
                                         coverage=b.status.value_counts().to_dict(),
                                         retention=retention(known.kept, known.tic),
                                         aligned_s_any=int(known.aligned_any.sum()),
                                         aligned_s_alone=int(known.aligned_alone.sum())))


def replay(out, ranked):
    on = switch_snapshot()  # fixed across each fold, never selected with its scores
    d = pd.read_csv(out / "e2e_v2_detect.csv")
    d = d[d.pid.isin(g2.confirmed_pids())].copy()
    d["tic"] = host_ids(d, ranked)
    ids = fold_ids(d.tic)
    scr_path = out / "e2e_v2.csv"
    scr = pd.read_csv(scr_path) if scr_path.exists() else pd.DataFrame()
    results_a, results_b, folds = [], [], []
    for fold in sorted(ids.unique()):
        train, test = d[ids.ne(fold)], d[ids.eq(fold)]
        calibration = fit_calibration(train[train.stage.ne("error")])
        protocol = dict(on=on, calibration=calibration)
        results_a.append(stage_a(test, protocol))
        results_b.append(stage_b(test, scr, protocol))
        folds.append(dict(calibration=calibration, evaluated_hosts=sorted(test.tic.unique().tolist()),
                          training_hosts=sorted(train.tic.unique().tolist())))
    return dict(design="Retrospective host-grouped cross-validation; switches were selected on development data.",
                on=on, split_seed=FOLD_SEED, folds=folds,
                **summarize(d, pd.concat(results_a, ignore_index=True), pd.concat(results_b, ignore_index=True)))


def holdout(out, ranked):
    protocol, plan = read_protocol(out, ranked)
    apply_protocol(protocol)
    version = protocol_version(protocol)
    det = pd.read_csv(out / "e2e_v2_detect.csv")
    if len(det) != len(plan) or not det.rule_version.eq(version).all():
        raise ValueError("Finish the frozen holdout's detection run before evaluating it.")
    d = plan[INJECTION_KEY + ["tic"]].merge(det, on=INJECTION_KEY, validate="one_to_one")
    if len(d) != len(plan):
        raise ValueError("Detection outcomes do not cover the frozen holdout plan.")
    code = single_code_version(det, "Detection outcomes")
    scr_path = out / "e2e_v2.csv"
    scr = pd.read_csv(scr_path) if scr_path.exists() else pd.DataFrame()
    if not scr.empty and not scr.rule_version.eq(version).all():
        raise ValueError("Screening outcomes were generated with different rules.")
    if not scr.empty and single_code_version(scr, "Screening outcomes") != code:
        raise ValueError("Screening and detection outcomes came from different code.")
    if not scr.empty and len(plan.merge(scr, on=INJECTION_KEY, validate="one_to_one")) != len(scr):
        raise ValueError("Screening outcomes include trials outside the frozen holdout plan.")
    full = {}
    if protocol.get("parts_mode") == "full":
        fitted = scr[scr.stage.eq("screening")] if len(scr) else scr
        if len(fitted) and ("parts_mode" not in fitted or not fitted.parts_mode.eq("full").all()):
            raise ValueError("Full holdout requires complete screening attempts")
        attempts = stage_b(d, scr, protocol, differential=False)
        known = attempts.status.isin(["screened","no_signal"])
        unresolved = int((~known).sum() + (~possible_signals(d) & d.stage.ne("detection")).sum())
        passed = int(attempts.kept.sum())
        full["full_screen"] = dict(placements=len(d), passed=passed, unresolved=unresolved,
                                   coverage=attempts.status.value_counts().to_dict(),
                                   trigger_fraction_bounds=[passed/len(d), (passed+unresolved)/len(d)])
    return dict(design="Prospective holdout on new stellar light curves.", on=protocol["on"], **full,
                evaluator_code=code_version(), inputs_bound="inputs" in protocol,
                evaluation_matches_generation=code == code_version(),
                calibration=protocol["calibration"], protocol_version=version, code_version=code,
                evaluated_hosts=sorted(d.tic.unique().tolist()),
                **summarize(d, stage_a(d, protocol), stage_b(d, scr, protocol)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", choices=["replay", "holdout"])
    args = parser.parse_args()
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", usecols=["pid", "tic"])
    out = RESULTS / "v2"
    if args.design == "holdout":
        out /= "holdout"
        result = holdout(out, ranked)
    else:
        result = replay(out, ranked)
    path = out / ("retention.json" if args.design == "holdout" else "retention_replay.json")
    path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "folds"}, indent=1))
    print(path)


if __name__ == "__main__":
    main()
