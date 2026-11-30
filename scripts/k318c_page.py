"""Kepler-318 c deep-dive: the write-up page (HTML, charts drawn in the browser from the embedded data).
Reads results_kepler/k318c/report_data.json (k318c_report_data.py); writes results_kepler/k318c/report.html.
Usage: k318c_page.py [OUT.html]"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K = os.path.join(ROOT, "results_kepler", "k318c")


def f0(x):
    return "n/a" if x is None else f"{x:,.0f}"


def f1(x):
    return "n/a" if x is None else f"{x:,.1f}"


def pct(x):
    return "n/a" if x is None else f"{100 * x:.0f}%"


def main(out):
    D = json.load(open(os.path.join(K, "report_data.json")))
    o, F, R = D["orig"], D["fpr"], D["real"]
    rf, rx = R.get("fixclean_r0.00", {}), R.get("fix_r0.00", {})
    census = D["census"]
    tot = sum(c["dchi2"] for c in census if c["dchi2"] is not None)
    rej = [c for c in census if c["n_rejected"] > 0 and c["dchi2"] is not None]
    norej = [c for c in census if c["n_rejected"] == 0 and c["dchi2"] is not None]
    raw_gap = [c for c in census if c["hole_raw_h"] > 2 and c["dchi2"] is not None]
    share_rej = sum(c["dchi2"] for c in rej) / tot
    share_raw = sum(c["dchi2"] for c in raw_gap) / tot
    lv = {(r["deg"], r["offset_d"]): r for r in D["raw_levels"]}
    real2 = lv[(2, 0.0)]
    null2 = [r["wing"] for k, r in lv.items() if k[0] == 2 and k[1] > 0]
    null_sd = float(np.std(null2))
    audit = {a["variant"]: a for a in D["gp_audit"]}
    ll0 = audit["sho"]["loglike_oot"]
    inj = {round(x["r_scale"], 2): x for x in D.get("inj", [])}
    fc, ofair, prev, gpf = F["fixclean"], F["origfair"], F["previous"], F["gp"]
    n_fc = fc["n"]

    def real_val(d, key):
        v = d.get(key)
        return None if v is None else float(v)
    r_fc, r_fx = real_val(rf, "dlnz"), real_val(rx, "dlnz")
    r_gp, r_gp2, r_rot = real_val(rf, "dlnz_gp"), real_val(rf, "dlnz_gp2"), real_val(rf, "dlnz_gp_rot")
    r_al, r_wi = real_val(rf, "dlnz_aligned"), real_val(rf, "dlnz_wing")
    r_gpl, r_gp2l = real_val(rf, "dlnz_gp_light"), real_val(rf, "dlnz_gp2_light")
    n_kept, n_drop = rf.get("n_kept"), rf.get("n_dropped")

    # ----------------------------------------------------------------------------------------- GP audit table
    names = {"sho": ("One SHO term, Q = 1/√2", "the screening's GP rerun"),
             "sho_clip": ("… with outliers clipped", ""),
             "sho_seg": ("… independent segments across gaps", "an offset per segment"),
             "sho_steps": ("… plus a flux-step search", "no steps found"),
             "sho_q": ("One SHO term, Q fitted", "quasi-periodic, Q ≈ 3.4"),
             "sho_q_full": ("… with segments, steps, clipping", ""),
             "sho2": ("Two SHO terms", "slow + fast"),
             "sho2_full": ("Two SHO terms, segments, steps, clipping", ""),
             "rotation": ("Rotation term + SHO", "rotation period ≈ 7.2 d"),
             "rotation_full": ("… with segments, steps, clipping", "")}
    order = ["sho", "sho_clip", "sho_seg", "sho_steps", "sho_q", "sho_q_full", "sho2", "sho2_full", "rotation",
             "rotation_full"]
    real_corr = {"sho": r_gp, "sho_q": r_gp2, "rotation": r_rot}
    trs = []
    for v in order:
        if v not in audit:
            continue
        a = audit[v]
        rc = real_corr.get(v)
        trs.append(f"<tr><td><span class='mname'>{names[v][0]}</span><span class='mnote'>{names[v][1]}</span></td>"
                   f"<td class='num'>{a['loglike_oot'] - ll0:+,.0f}</td><td class='num'>{a['pctr_sd_z']:.2f}</td>"
                   f"<td class='num'>{a['pcwin_sd_z']:.2f}</td><td class='num'>{a['det_dlnz']:.1f}</td>"
                   f"<td class='num'>{'pending' if rc is None else f'{rc:.1f}'}</td></tr>")
    audit_rows = "\n".join(trs)
    bw = audit["sho"]
    best_ll = max(audit.values(), key=lambda a: a["loglike_oot"])
    gp_range = [a["det_dlnz"] for a in audit.values() if a.get("det_dlnz") is not None]

    # ----------------------------------------------------------------------------------------- numbers for the text
    interim = bool(rf.get("interim")) or n_fc < 1000
    beats = fc.get("n_ge_real")
    rank_txt = (f"{beats} of {n_fc} fakes reach it or more (p ≈ {fc['p_value']:.2f})" if beats is not None
                else "the comparison is pending")
    jkf = None
    for path in (os.path.join(K, "real", "fixclean_r0.00.json"), os.path.join(K, "real_quick_fixclean.json")):
        if os.path.exists(path):
            jkf = json.load(open(path)).get("jk_dchi2_epochs")
            break
    top5 = pct(sum(sorted(jkf)[-5:]) / sum(jkf)) if jkf else "n/a"
    r10, r075 = R.get("fixclean_r1.00", {}), R.get("fixclean_r0.75", {})
    gp_real = r_gp if r_gp is not None else audit["sho"]["det_dlnz"]
    gp_real_lab = "real" if r_gp is not None else "real (search's cadences)"
    real_inj = [dict(v=real_val(r10, "dlnz_gp"), lab="claimed moon on real ×1"),
                dict(v=real_val(r075, "dlnz_gp"), lab="×0.75")]
    n_inj = D.get("n_inj_done", 0)
    pts = D.get("inj_points", [])

    def lst(scale):
        v = sorted((p["dlnz_gp"] for p in pts if abs(p["r_scale"] - scale) < 1e-6 and p["dlnz_gp"] is not None),
                   reverse=True)
        return ", ".join(f"{x:.0f}" if x >= 10 else f"{x:.1f}" for x in v) or "pending"
    inj_line = (f"GP ln B {lst(1.0)} at full size, {lst(0.75)} at 0.75 and {lst(0.5)} at 0.5 of its radius, "
                f"against at most {f1(gpf['max'])} for planet-only fakes")
    running = []
    if n_fc < 1000:
        running.append(f"the false-alarm placements ({n_fc} of 1000 done)")
    if n_inj < 45:
        running.append(f"the moon injections ({n_inj} of 45 done)")
    if rf.get("interim"):
        running.append("the GP tests on the corrected real transits")
    if len(audit) < 10:
        running.append(f"the last {10 - len(audit)} GP noise models")
    status = ("Interim results. Still running: " + "; ".join(running) + ". Every number below is computed from the "
              "runs finished so far, and the page will be updated when the rest are in.") if running else "Final results."
    if os.environ.get("K318_STOPPED"):   # the runs were stopped before completion
        done = [f"{n_fc} of 1000 false-alarm placements", f"{n_inj} of 45 moon injections",
                f"{len(audit)} of 10 GP noise models"]
        status = (f"Partial results: the runs were stopped on {os.environ['K318_STOPPED']} with " + ", ".join(done) +
                  " complete, and without the GP tests on the corrected real transits. Every number below is computed "
                  "from those runs; the scripts resume where they stopped.")
    tiles = [
        ("Original ln B", f0(o["dlnz"]), "default test, search's cadences"),
        ("Original, made fair", f"{ofair.get('n_ge_real', '…')} / {ofair['n']}", "fakes at least as strong"),
        ("Corrected, hole transits dropped", f0(r_fc), f"{beats} of {n_fc} fakes at least as strong"),
        (f"GP ln B, {len(gp_range)} noise models", f"{min(gp_range):.1f}–{max(gp_range):.1f}", "evidence threshold: 3"),
    ]
    tiles_html = "".join(f'<div class="tile"><div class="tile-label">{a}</div><div class="tile-value">{b}</div>'
                         f'<div class="tile-note">{c}</div></div>' for a, b, c in tiles)
    subs = dict(
        DATA=json.dumps(dict(census=census, ok0=D["ok0"], fold=D["fold"], raw=D["raw_stack"], hist=D["hist"],
                             inj=D.get("inj_points", []),
                             real=dict(orig=o["dlnz"], fixclean=r_fc, fix=r_fx, gp=gp_real),
                             realInj=real_inj, gpRealLab=gp_real_lab), separators=(",", ":")),
        STATUS_SHORT="interim, 29 Nov 2026" if interim else "29 Nov 2026", STATUS=status, TILES=tiles_html,
        ORIG=f0(o["dlnz"]), AMP=f0(o["gp_amp_ppm"]), TAU=f1(o["gp_tau_d"]),
        N_REJ=str(len(rej)), SHARE_REJ=pct(share_rej), N_NOREJ=str(len(norej)),
        NOREJ_SUM=f0(sum(c["dchi2"] for c in norej)), N_RAWGAP=str(len(raw_gap)), SHARE_RAW=pct(share_raw),
        WING=f"{1e6 * real2['wing']:+.0f}", WING_SD=f"{1e6 * null_sd:.0f}", CORE=f"{-1e6 * real2['core']:.0f}",
        CORE_PL_ABS=f"{abs(1e6 * real2['core_minus_planet']):.0f}",
        BW_TR=f0(bw.get("bwtr_rms_resid_ppm")), GP_TR=f0(bw.get("pctr_rms_resid_ppm")),
        OF_MED=f0(ofair["median"]), OF_GE=str(ofair.get("n_ge_real", "n/a")), OF_N=str(ofair["n"]),
        R_FX=f0(r_fx), FX_MED=f0(F["fix"]["median"]), FX_GE=str(F["fix"].get("n_ge_real", "n/a")),
        FX_N=str(F["fix"]["n"]), N_DROP=str(n_drop), R_FC=f0(r_fc), RANK_TXT=rank_txt,
        FC_CAND=pct(F["fixclean_cand"]), FC_MED=f0(fc["median"]), TOP5=top5,
        FAKE_RATIO=f"{F['ratio_fixclean_fix']:.2f}" if F.get("ratio_fixclean_fix") else "n/a", N_FC=str(n_fc),
        GP_MIN=f1(min(gp_range)), GP_MAX=f1(max(gp_range)), BEST_LL=f"{best_ll['loglike_oot'] - ll0:+,.0f}",
        ROT_ORIG=f1(audit["rotation"]["det_dlnz"]), AUDIT_ROWS=audit_rows,
        GPF_N=str(gpf["n"]), GPF_MED=f1(gpf["median"]), GPF_P90=f1(gpf["p90"]), GPF_MAX=f1(gpf["max"]),
        GPF_GT3=pct(gpf["frac_gt3"]),
        REAL_R10_GP=f1(real_val(r10, "dlnz_gp")), REAL_R075_GP=f1(real_val(r075, "dlnz_gp")),
        REAL_R10_DEF=f0(real_val(r10, "dlnz")), MOON_DEPTH=f0(real_val(r10, "moon_only_min_ppm")),
        INJ_N=str(n_inj), N_MODELS=str(len(audit)), INJ_LINE=inj_line,
    )
    page = TEMPLATE
    for k, v in subs.items():
        page = page.replace("{{" + k + "}}", v)
    assert "{{" not in page, page[page.index("{{"):page.index("{{") + 40]
    open(out, "w").write(page)
    print("wrote", out, len(page) // 1024, "kB")


TEMPLATE = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "k318c_page_template.html")).read() \
    if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "k318c_page_template.html")) else ""

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(K, "report.html"))
