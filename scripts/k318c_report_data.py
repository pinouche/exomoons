"""Kepler-318 c deep-dive: collect every result into results_kepler/k318c/report_data.json (the write-up's numbers and
chart data) and print the headline numbers."""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K = os.path.join(ROOT, "results_kepler", "k318c")


def load_kind(kind):
    rows = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(K, kind, "*.json")))]
    return pd.DataFrame(rows)


def q(s, p):
    s = pd.Series(s).dropna()
    return float(s.quantile(p)) if len(s) else None


def summary(s, real=None):
    s = pd.Series(s).dropna().astype(float)
    out = dict(n=int(len(s)), median=q(s, .5), p90=q(s, .9), p99=q(s, .99), max=float(s.max()) if len(s) else None,
               frac_gt3=float((s > 3).mean()) if len(s) else None)
    if real is not None and len(s):
        out.update(real=float(real), n_ge_real=int((s >= real).sum()),
                   p_value=float(((s >= real).sum() + 1) / (len(s) + 1)))
    return out


def corr_length(shift, val, maxlag=0.6, step=0.01):
    """Correlation of ln B between placements as a function of their shift difference [d] (binned)."""
    o = np.argsort(shift)
    x, y = np.asarray(shift)[o], np.log10(np.clip(np.asarray(val)[o], 1, None))
    y = (y - y.mean()) / y.std()
    lags = np.arange(0, maxlag + 1e-9, step)
    out = []
    for i in range(len(lags) - 1):
        a, b = [], []
        for j in range(len(x)):
            k = np.where((x - x[j] >= lags[i]) & (x - x[j] < lags[i + 1]))[0]
            k = k[k != j]
            a += [y[j]] * len(k)
            b += list(y[k])
        out.append(dict(lag_d=float(0.5 * (lags[i] + lags[i + 1])), r=float(np.corrcoef(a, b)[0, 1]) if len(a) > 5 else None,
                        n=len(a)))
    return out


if __name__ == "__main__":
    data = {}
    real = load_kind("real").set_index("jid") if os.path.isdir(os.path.join(K, "real")) else pd.DataFrame()
    fpr = load_kind("fpr")
    inj = load_kind("inj") if os.path.isdir(os.path.join(K, "inj")) else pd.DataFrame()
    cand = pd.read_csv(os.path.join(ROOT, "results_kepler", "candidates.csv"), low_memory=False)
    orig = cand[cand.pid == "KOI-1779.02"].iloc[0]
    data["orig"] = {k: (float(orig[k]) if pd.notna(orig[k]) else None) for k in
                    ["dlnz", "dlnz_aligned", "dlnz_wing", "dlnz_gp", "dlnz_cosine", "dlnz_sap", "gp_amp_ppm",
                     "gp_tau_d", "g_P", "g_T14", "g_depth", "rp_re", "tmag", "var_amp_ppm", "fit_halfwidth_d",
                     "moon_reach_d", "g_b"]}
    # the real light curve; interim: the default test alone (k318c_real_quick.py) while the full jobs still run
    real_d = {j: dict(r) for j, r in real.iterrows()} if len(real) else {}
    for mode in ("fix", "fixclean"):
        jid, quick = f"{mode}_r0.00", os.path.join(K, f"real_quick_{mode}.json")
        if jid not in real_d and os.path.exists(quick):
            real_d[jid] = dict(json.load(open(quick)), interim=True)
    rf, rfix = real_d.get("fixclean_r0.00"), real_d.get("fix_r0.00")

    def clean(v):
        return None if isinstance(v, float) and not np.isfinite(v) else v
    data["real"] = {j: {k: clean(v) for k, v in r.items() if not str(k).startswith("jk_") and k != "traceback"
                        and not isinstance(v, list)} for j, r in real_d.items()}
    data["n_inj_done"] = int(len(inj))
    # false alarms
    data["fpr"] = dict(
        fixclean=summary(fpr.dlnz, (rf or {}).get("dlnz")),
        fixclean_cand=float(fpr.det_candidate.astype(bool).mean()),
        gp=summary(fpr.get("dlnz_gp"), (rf or {}).get("dlnz_gp")),
        gp2=summary(fpr.get("dlnz_gp2"), (rf or {}).get("dlnz_gp2")),
        fix=summary(fpr.get("dlnz_fix"), (rfix or {}).get("dlnz")),
        origfair=summary(fpr.get("dlnz_origfair"), data["orig"]["dlnz"]),
        aligned=summary(fpr.get("dlnz_aligned")), wing=summary(fpr.get("dlnz_wing")),
        ratio_fixclean_fix=float((fpr.dlnz / fpr.get("dlnz_fix")).median()) if "dlnz_fix" in fpr else None,
        n=int(len(fpr)), n_errors=int(fpr.get("error", pd.Series(dtype=str)).notna().sum()),
        corr=corr_length(fpr.shift_d.values, fpr.dlnz.values))
    # previous 170 planet-only placements (original pipeline, real cadence rejection reused)
    old = pd.concat([pd.read_csv(os.path.join(ROOT, "results_kepler", f)) for f in
                     ("fpr_survivors.csv", "fpr_koi1779_more.csv")])
    old = old[old.pid == "KOI-1779.02"]
    data["fpr"]["previous"] = summary(old.dlnz, data["orig"]["dlnz"])
    data["hist"] = dict(fixclean=fpr.dlnz.dropna().round(2).tolist(),
                        gp=fpr.get("dlnz_gp", pd.Series(dtype=float)).dropna().round(3).tolist(),
                        gp2=fpr.get("dlnz_gp2", pd.Series(dtype=float)).dropna().round(3).tolist(),
                        fix=fpr.get("dlnz_fix", pd.Series(dtype=float)).dropna().round(2).tolist(),
                        origfair=fpr.get("dlnz_origfair", pd.Series(dtype=float)).dropna().round(2).tolist(),
                        previous=old.dlnz.dropna().round(2).tolist(),
                        shift=fpr.shift_d.round(4).tolist(), shift_dlnz=fpr.dlnz.round(2).tolist())
    # injections: the claimed moon at other phases (paired with the planet-only placement at the same shift)
    if len(inj):
        inj = inj.copy()
        inj["i"] = inj.jid.str.slice(0, 4).astype(int)
        base = fpr.assign(i=fpr.jid.astype(int)).set_index("i")
        inj["ctrl_dlnz"] = inj.i.map(base.dlnz)
        inj["ctrl_gp"] = inj.i.map(base.get("dlnz_gp"))
        inj["ctrl_gp2"] = inj.i.map(base.get("dlnz_gp2"))
        data["inj"] = []
        for rs, s in inj.groupby("r_scale"):
            data["inj"].append(dict(r_scale=float(rs), n=int(len(s)), inj_min_ppm=float(s.inj_min_ppm.median()),
                                    default=summary(s.dlnz), gp=summary(s.dlnz_gp), gp2=summary(s.dlnz_gp2),
                                    gp_rec=float((s.cand_gp.astype(bool)).mean()),
                                    gp2_rec=float((s.cand_gp2.astype(bool)).mean()),
                                    default_rec=float(s.det_candidate.astype(bool).mean())))
        data["inj_points"] = inj[["i", "r_scale", "dlnz", "dlnz_gp", "dlnz_gp2", "ctrl_dlnz", "ctrl_gp", "ctrl_gp2"]] \
            .round(3).replace({np.nan: None}).to_dict("records")
    # GP audit
    a = pd.read_csv(os.path.join(K, "gp_audit.csv"))
    data["gp_audit"] = a.replace({np.nan: None}).to_dict("records")
    # transit census and profiles
    E = pd.read_csv(os.path.join(K, "epoch_census.csv"))
    data["census"] = E.round(3).replace({np.nan: None}).to_dict("records")
    data["fold"] = pd.read_csv(os.path.join(K, "fold.csv")).round(7).to_dict("records")
    data["raw_stack"] = pd.read_csv(os.path.join(K, "raw_stack.csv")).round(7).to_dict("records")
    L = pd.read_csv(os.path.join(K, "raw_stack_levels.csv"))
    data["raw_levels"] = L.round(7).to_dict("records")
    data["ok0"] = pd.read_csv(os.path.join(K, "ok0_examples.csv")).round(2).to_dict("records")
    data["window_resid"] = pd.read_csv(os.path.join(K, "window_resid.csv")).round(7).to_dict("records")
    json.dump(data, open(os.path.join(K, "report_data.json"), "w"), default=lambda x: x.item() if hasattr(x, "item") else str(x))
    print(json.dumps({k: data[k] for k in ("orig", "fpr")}, indent=1, default=str)[:4000])
    if "inj" in data:
        print(json.dumps(data["inj"], indent=1)[:3000])
