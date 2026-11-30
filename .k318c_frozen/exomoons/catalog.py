"""Build the planet list (TOIs + confirmed transiting planets) and the target star list."""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

from .config import BTJD0, CATALOGS, RESULTS, T_MID_BTJD
from .physics import mass_from_radius

KEEP_TFOPWG = {"PC", "CP", "KP", "APC"}


def _ephem_sigma(t0, t0_err, period, period_err):
    """1-sigma uncertainty of the predicted transit time near T_MID_BTJD [days]."""
    t0_err = np.where(np.isfinite(t0_err) & (t0_err > 0), t0_err, 0.01)
    period_err = np.where(np.isfinite(period_err) & (period_err > 0), period_err, 1e-4 * period)
    n = np.round((T_MID_BTJD - t0) / period)
    return np.sqrt(t0_err**2 + (n * period_err) ** 2)


def load_toi():
    t = pd.read_csv(CATALOGS / "exofop_toi.csv")
    tfop = t["TFOPWG Disposition"]
    keep = tfop.isin(KEEP_TFOPWG) | (tfop.isna() & t["TESS Disposition"].isin({"PC", "KP", "CP"}))
    t = t[keep & (t["Period (days)"] > 0) & t["Epoch (BJD)"].notna()].copy()
    c = SkyCoord(t["RA"].values, t["Dec"].values, unit=(u.hourangle, u.deg))
    out = pd.DataFrame({
        "pid": "TOI-" + t["TOI"].map(lambda x: f"{x:.2f}"),
        "tic": t["TIC ID"].astype(np.int64),
        "toi": t["TOI"],
        "pl_name": t["Planet Name"].fillna(""),
        "disp": t["TFOPWG Disposition"].fillna(t["TESS Disposition"]),
        "period": t["Period (days)"],
        "period_err": t["Period (days) err"],
        "t0": t["Epoch (BJD)"] - BTJD0,
        "t0_err": t["Epoch (BJD) err"],
        "dur_hr": t["Duration (hours)"],
        "depth_ppm": t["Depth (ppm)"],
        "rp_re": t["Planet Radius (R_Earth)"],
        "mp_me": t["Predicted Mass (M_Earth)"],
        "rs": t["Stellar Radius (R_Sun)"],
        "ms": t["Stellar Mass (M_Sun)"],
        "teff": t["Stellar Eff Temp (K)"],
        "logg": t["Stellar log(g) (cm/s^2)"],
        "tmag": t["TESS Mag"],
        "ra": c.ra.deg,
        "dec": c.dec.deg,
        "toi_sectors": t["Sectors"].fillna("").astype(str),
    })
    out["mp_source"] = np.where(out["mp_me"].notna(), "predicted(ExoFOP)", "")
    return out.reset_index(drop=True)


def load_nea():
    n = pd.read_csv(CATALOGS / "nea_pscomppars_transiting.csv")
    n = n[n["tic_id"].notna() & n["pl_tranmid"].notna() & (n["pl_orbper"] > 0)].copy()
    out = pd.DataFrame({
        "pid": n["pl_name"],
        "tic": n["tic_id"].str.replace("TIC", "").str.strip().astype(np.int64),
        "toi": np.nan,
        "pl_name": n["pl_name"],
        "disp": "CONFIRMED",
        "period": n["pl_orbper"],
        "period_err": n["pl_orbpererr1"],
        "t0": n["pl_tranmid"] - BTJD0,
        "t0_err": n["pl_tranmiderr1"],
        "dur_hr": n["pl_trandur"],
        "depth_ppm": n["pl_trandep"] * 1e4,
        "rp_re": n["pl_rade"],
        "mp_me": n["pl_bmasse"],
        "rs": n["st_rad"],
        "ms": n["st_mass"],
        "teff": n["st_teff"],
        "logg": n["st_logg"],
        "tmag": n["sy_tmag"],
        "ra": n["ra"],
        "dec": n["dec"],
        "toi_sectors": "",
        "controversial": n["pl_controv_flag"].fillna(0).astype(int),
    })
    out["mp_source"] = np.where(out["mp_me"].notna(), "catalog(NEA)", "")
    return out.reset_index(drop=True)


def merge(toi, nea):
    """One row per planet. TOIs matching a confirmed planet (same TIC, period within 1%) are merged:
    physical parameters come from the confirmed-planet table when available, and the ephemeris
    from whichever source predicts transit times in the window more precisely."""
    toi = toi.copy()
    toi["source"] = "TOI"
    toi["controversial"] = 0
    used_nea = set()
    by_tic = nea.groupby("tic").groups
    for i, row in toi.iterrows():
        if row.tic not in by_tic:
            continue
        cand = nea.loc[by_tic[row.tic]]
        rel = np.abs(cand["period"] / row.period - 1)
        same_name = cand["pl_name"] == row.pid  # e.g. "TOI-216.02", whose TTVs shift the mean period
        if rel.min() > 0.01 and not same_name.any():
            continue
        j = same_name.idxmax() if same_name.any() else rel.idxmin()
        c = nea.loc[j]
        used_nea.add(j)
        toi.at[i, "source"] = "TOI+NEA"
        toi.at[i, "pl_name"] = c.pl_name
        toi.at[i, "disp"] = f"{row.disp}/CONFIRMED"
        toi.at[i, "controversial"] = c.controversial
        for col in ["rp_re", "rs", "ms", "teff", "logg", "dur_hr", "depth_ppm"]:
            if np.isfinite(c[col]):
                toi.at[i, col] = c[col]
        if np.isfinite(c.mp_me):
            toi.at[i, "mp_me"], toi.at[i, "mp_source"] = c.mp_me, c.mp_source
        s_toi = _ephem_sigma(row.t0, row.t0_err, row.period, row.period_err)
        s_nea = _ephem_sigma(c.t0, c.t0_err, c.period, c.period_err)
        if s_nea < s_toi:
            for col in ["period", "period_err", "t0", "t0_err"]:
                toi.at[i, col] = c[col]
    rest = nea.drop(index=list(used_nea)).copy()
    rest["source"] = "NEA"
    clash = rest["pid"].isin(set(toi["pid"]))
    rest.loc[clash, "pid"] = rest.loc[clash, "pid"] + " (NEA)"
    return pd.concat([toi, rest], ignore_index=True)


def fill_physical(p):
    p = p.copy()
    p["rs"] = p["rs"].where(p["rs"] > 0, 1.0)
    # Main-sequence mass from radius where the catalog has none (M ~ R^1.25 is adequate here).
    p["ms"] = p["ms"].where(p["ms"] > 0, np.clip(p["rs"], 0.1, 3) ** 1.25)
    # Radius from depth where missing: Rp = sqrt(depth) * R_star.
    from_depth = np.sqrt(p["depth_ppm"].clip(lower=0) * 1e-6) * p["rs"] * 109.2
    p["rp_re"] = p["rp_re"].where(p["rp_re"] > 0, from_depth)
    pred = mass_from_radius(p["rp_re"])
    missing = ~(p["mp_me"] > 0)
    p.loc[missing, "mp_me"] = pred[missing.values]
    p.loc[missing, "mp_source"] = "Chen&Kipping2017"
    p["sigma_t_pred_hr"] = 24 * _ephem_sigma(p.t0.values, p.t0_err.values, p.period.values, p.period_err.values)
    ecl = SkyCoord(p["ra"].values * u.deg, p["dec"].values * u.deg).barycentrictrueecliptic
    p["ecl_lat"] = ecl.lat.deg
    p["n_planets_star"] = p.groupby("tic")["pid"].transform("count")
    return p


def build():
    RESULTS.mkdir(parents=True, exist_ok=True)
    planets = fill_physical(merge(load_toi(), load_nea()))
    planets = planets.sort_values(["tic", "period"]).reset_index(drop=True)
    planets.to_csv(RESULTS / "planets.csv", index=False)
    stars = planets.groupby("tic").agg(
        tmag=("tmag", "first"), n_planets=("pid", "count"), ra=("ra", "first"), dec=("dec", "first"),
        ecl_lat=("ecl_lat", "first"), pids=("pid", lambda s: ";".join(s))).reset_index()
    stars.to_csv(RESULTS / "targets.csv", index=False)
    print(f"planets: {len(planets)}  ({planets.source.value_counts().to_dict()})")
    print(f"target stars: {len(stars)}")
    return planets, stars


if __name__ == "__main__":
    build()
