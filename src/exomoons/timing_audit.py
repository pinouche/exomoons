"""Sector/quarter-matched timing reliability audit, independent of discovery labels."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from . import transit as tr
from .config import BKJD0, BTJD0
from .physics import M_EARTH


def targets(root, mission, kepler_list):
    folder = root / mission
    if mission == "tess":
        d = pd.read_csv(folder / "candidates_confirmed_primary.csv", low_memory=False)
        return d[d.survives & (d.sig_ttv | d.sig_tdv) & ~d.sig_pandora]
    prior = pd.read_csv(kepler_list, low_memory=False)
    ids = prior.loc[prior.survives & (prior.sig_ttv | prior.sig_tdv), "pid"]
    return (
        pd.read_csv(folder / "search_results_ranked.csv", low_memory=False)
        .set_index("pid")
        .loc[ids]
        .reset_index()
    )


def centers(time, t0, period, half):
    """Tile the light curve with disjoint windows, excluding all expected planet windows."""
    grid = np.arange(time.min() + half, time.max() - half, 2 * half + 1e-5)
    distance = abs((grid - t0 + period / 2) % period - period / 2)
    return grid[distance > 2 * half]


def window(time, flux, center, half, noise, depth):
    take = abs(time - center) < half
    x, y = time[take] - center, flux[take]
    if not len(y):
        return x, y
    y = y / np.median(y)
    keep = abs(y - 1) < max(6 * noise, 2 * depth)
    return x[keep], y[keep]


def extract(r, folder, manifest, data, dest, seed, ncontrol, radii):
    from .inject import moon_factor

    g = {k[2:]: v for k, v in r.items() if k.startswith("g_")}
    t = pd.read_csv(folder / "search" / r.pid / "transits.csv").query("good")
    half = min(r.fit_halfwidth_d, 0.5 * g["T14"] + max(0.2, g["T14"]))
    noise = r.sigma_ppm * 1e-6 * r.beta
    rng = np.random.default_rng(seed + int(r.tic))
    moons = [
        moon_factor(g, r.rs, r.ms, r.mp_used_me * M_EARTH, rad, 0.35, rng)
        for rad in radii
    ]
    rows, seen = [], set()
    for f in manifest.query("tic==@r.tic and status=='ok'").itertuples():
        with fits.open(data / f.path, memmap=False) as h:
            a = h[1].data
            time = a["TIME"].astype(float)
            if f.product.startswith("KEPLER"):
                time += BKJD0 - BTJD0
            flux = a[
                "PDCSAP_FLUX"
                if f.product != "QLP"
                else ("DET_FLUX" if "DET_FLUX" in a.names else "KSPSAP_FLUX")
            ].astype(float)
            quality = a["QUALITY" if "QUALITY" in a.names else "SAP_QUALITY"]
            keep = np.isfinite(time + flux) & (quality == 0)
            # Some entire TESS windows carry bit 8192, accepted by the survey.
            # Use its mask for that file only if strict quality removes an event.
            if f.product.startswith("SPOC"):
                from .lc import SPOC_BITMASK

                allowed = np.isfinite(time + flux) & ((quality & SPOC_BITMASK) == 0)
                for tc in t.Tc_pred:
                    local = abs(time - tc) < half
                    if (
                        (local & keep).sum()
                        < tr.MIN_PTS_TRANSIT
                        <= (local & allowed).sum()
                    ):
                        keep = allowed
                        break
            time, flux = time[keep], flux[keep]
        if not len(time):
            continue
        ev = t[
            t.Tc_pred.between(time.min() - half, time.max() + half)
            & ~t.epoch.isin(seen)
        ]
        ev = (
            ev[[np.sum(abs(time - v) < half) >= tr.MIN_PTS_TRANSIT for v in ev.Tc_pred]]
            if len(ev)
            else ev
        )
        if ev.empty:
            continue
        cad = ev.cadence_s.iloc[0]
        assert ev.cadence_s.eq(cad).all()
        tmpl = tr.Template(g, [cad])

        def measure(x, y, kind, epoch, center, cad=cad, block=f.filename):
            fit = tr.fit_all_transits(
                x,
                y,
                np.full(len(x), noise),
                np.full(len(x), cad),
                dict(g, T0=0.0),
                [0],
                half,
            )
            row = fit[0] if fit else {"good": False}
            row.update(epoch=epoch, kind=kind, block=block, center=center)
            if "Tc" in row:
                row.update(dt=row["Tc"] * 1440, dur=(row["s"] - 1) * g["T14"] * 1440)
            rows.append(row)

        for event in ev.itertuples():
            x, y = window(time, flux, event.Tc_pred, half, noise, g["depth"])
            measure(x, y, "real", event.epoch, event.Tc_pred)
            seen.add(event.epoch)
        count = 0
        for center in rng.permutation(centers(time, g["T0"], g["P"], half)):
            x, y = window(time, flux, center, half, noise, g["depth"])
            if len(x) < max(tr.MIN_PTS_TRANSIT, 0.70 * 2 * half * 86400 / cad):
                continue
            c = np.full(len(x), cad)
            planet = 1 - g["depth"] * tmpl(x, c)
            # One held-out window per epoch. Pair alternative moon sizes on identical noise.
            if count < len(ev):
                e = ev.iloc[count]
                measure(x, y * planet, "held", e.epoch, center)
                for j, (factor, _) in enumerate(moons):
                    measure(
                        x,
                        y * planet * factor(x + e.Tc_pred, c),
                        f"moon{j}",
                        e.epoch,
                        center,
                    )
            else:
                measure(x, y * planet, "null", np.nan, center)
            count += 1
            if count >= len(ev) + max(ncontrol, 3 * len(ev)):
                break
    df = pd.DataFrame(rows)
    if set(t.epoch) != seen:
        raise ValueError(f"{r.pid}: missing epochs {set(t.epoch) - seen}")
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "moons.json").write_text(json.dumps([m[1] for m in moons], indent=2))
    df.to_csv(dest / "fits.csv", index=False)
    print(r.pid, df.groupby("kind").good.agg(["sum", "size"]).T.to_dict(), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path("build/validation-worktree/results_archive")
    )
    parser.add_argument(
        "--kepler-list", type=Path, default=Path("results_kepler2_rerun/candidates.csv")
    )
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument(
        "--output", type=Path, default=Path("research_notes/timing_audit")
    )
    parser.add_argument("--mission", choices=["tess", "kepler"], default="tess")
    parser.add_argument("--pid", nargs="+")
    parser.add_argument("--seed", type=int, default=731)
    parser.add_argument("--controls", type=int, default=12)
    parser.add_argument("--radii", type=float, nargs="+", default=[1.0, 2.0])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--summary", action="store_true")
    mode.add_argument("--followup", action="store_true")
    mode.add_argument(
        "--score", action="store_true", help="Score previously extracted fits"
    )
    parser.add_argument("--draws", type=int, default=999)
    parser.add_argument(
        "--archive-draws",
        type=int,
        help="Override control draws for the archived measurements only",
    )
    args = parser.parse_args()
    folder = args.root / args.mission
    manifest = pd.read_csv(folder / "manifest.csv")
    d = targets(args.root, args.mission, args.kepler_list)
    if args.summary:
        if args.pid:
            parser.error("Summary requires the full mission sample")
        from .timing_score import summarize

        summarize(d, args.output, args.mission)
        return
    if args.pid:
        d = d.set_index("pid").loc[args.pid].reset_index()
    for _, r in d.iterrows():
        if args.followup:
            from .timing_followup import followup

            followup(r, folder, manifest, args.data, args.output / r.pid)
        elif args.score:
            from .timing_score import score

            score(
                r,
                folder,
                args.output / r.pid,
                args.draws,
                args.seed,
                args.archive_draws,
            )
        else:
            extract(
                r,
                folder,
                manifest,
                args.data,
                args.output / r.pid,
                args.seed,
                args.controls,
                args.radii,
            )


if __name__ == "__main__":
    main()
