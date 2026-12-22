"""Validate the Phase 0 group finder (src/phase0_groups.py) on synthetic skies, before any real grading.

Synthetic field calibrated ONLY on the Per OB1 field (already seen, flagged 'seen before rules'):
  * parallaxes drawn from that field's corrected parallaxes (parallax_over_error > 10, RUWE < 1.4), each multiplied by a
    log-normal factor (sigma 0.15) to smear out real clumps;
  * heliocentric tangential velocities per parallax bin, from that field's medians and robust spreads (measured
    2026-12-21: plx 0.3-0.5: v_l -3.0/10.8, v_b -10.9/7.6; 0.5-0.8: 1.0/18.1, -9.6/11.2; 0.8-1.5: 7.6/18.3, -8.0/9.3;
    >1.5: 10.4/27.6, -8.8/10.2 km/s);
  * parallax errors log-normal around 0.008 mas (field median 0.0073, 90th pct 0.0138); pm errors 0.003 mas/yr.
Planted group: Gaussian, 25 pc per axis, internal dispersion 2.5 km/s, bulk velocity = field median at its distance
(hardest case), expansion v = p * offset on both sky axes.

Usage: .venv/bin/python src/phase0_simulate.py [n_trials] [n_boot]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
from expansion import fit_association  # noqa: E402
from phase0_groups import K, find_groups  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PLX_SAMPLE = None
BINS = [(0.0, 0.5, -3.0, 10.8, -10.9, 7.6), (0.5, 0.8, 1.0, 18.1, -9.6, 11.2),
        (0.8, 1.5, 7.6, 18.3, -8.0, 9.3), (1.5, 99, 10.4, 27.6, -8.8, 10.2)]
BOX = dict(lc=134.9, half_w=5.0, b0=-8.0, b1=2.0)  # Per I search box size (10 x 10 deg)
SCEN = [  # name, N members, distance pc, p km/s/kpc, field density per deg2
    ("null, 100/deg2", 0, 0, 0, 100), ("null, 200/deg2", 0, 0, 0, 200),
    ("N=100, 2.3 kpc, expanding", 100, 2300, 30, 100), ("N=40, 2.3 kpc, expanding", 40, 2300, 30, 100),
    ("N=40, 1.0 kpc, expanding", 40, 1000, 30, 100), ("N=40, 3.5 kpc, expanding", 40, 3500, 30, 100),
    ("N=100, 2.3 kpc, NOT expanding", 100, 2300, 0, 100), ("N=25, 2.3 kpc, expanding", 25, 2300, 30, 100),
    ("N=100, 2.3 kpc, expanding, 200/deg2", 100, 2300, 30, 200),
]


def vel_for(plx, rng):
    vl, vb = np.empty(len(plx)), np.empty(len(plx))
    for lo, hi, ml, sl, mb, sb in BINS:
        m = (plx >= lo) & (plx < hi)
        vl[m], vb[m] = rng.normal(ml, sl, m.sum()), rng.normal(mb, sb, m.sum())
    return vl, vb


def bulk_for(plx):
    for lo, hi, ml, sl, mb, sb in BINS:
        if lo <= plx < hi:
            return ml, mb


def make_field(n_grp, dist, p, dens, rng, plx_sample):
    n_f = int(dens * (2 * BOX["half_w"]) * (BOX["b1"] - BOX["b0"]) * np.cos(np.radians(3)))
    l = BOX["lc"] + rng.uniform(-BOX["half_w"], BOX["half_w"], n_f)
    b = rng.uniform(BOX["b0"], BOX["b1"], n_f)
    plx_t = rng.choice(plx_sample, n_f) * np.exp(rng.normal(0, 0.15, n_f))
    vl, vb = vel_for(plx_t, rng)
    grp = np.zeros(n_f, bool)
    if n_grp:
        bc = (BOX["b0"] + BOX["b1"]) / 2 + 1.0
        x, y, z = rng.normal(0, 25, (3, n_grp))  # pc: sky-l, sky-b, line of sight
        d = dist + z
        gl, gb = BOX["lc"] + np.degrees(x / dist), bc + np.degrees(y / dist)
        ml, mb = bulk_for(1000 / dist)
        gvl = ml + p * x / 1000 + rng.normal(0, 2.5, n_grp)
        gvb = mb + p * y / 1000 + rng.normal(0, 2.5, n_grp)
        l, b = np.r_[l, gl], np.r_[b, gb]
        plx_t = np.r_[plx_t, 1000 / d]
        vl, vb = np.r_[vl, gvl], np.r_[vb, gvb]
        grp = np.r_[grp, np.ones(n_grp, bool)]
    n = len(l)
    pe = 0.008 * np.exp(rng.normal(0, 0.35, n))
    me = np.full(n, 0.003)
    mul_t, mub_t = vl / (K * 1 / plx_t), vb / (K * 1 / plx_t)
    df = pd.DataFrame(dict(l=l % 360, b=b, plx=plx_t + rng.normal(0, pe), plx_e=pe,
                           mul=mul_t + rng.normal(0, me), mub=mub_t + rng.normal(0, me), mul_e=me, mub_e=me, grp=grp))
    return df[(df.plx / df.plx_e > 10)].reset_index(drop=True)


def trial(sc, seed, n_boot, plx_sample):
    name, n_grp, dist, p, dens = sc
    rng = np.random.default_rng(seed)
    df = make_field(n_grp, dist, p, dens, rng, plx_sample)
    lab, groups = find_groups(df.l.values, df.b.values, df.plx.values, df.plx_e.values, df["mul"].values,
                              df["mub"].values, df.mul_e.values, df.mub_e.values, n_boot=n_boot, seed=seed)
    n_planted = int(df.grp.sum())
    out = dict(scenario=name, seed=seed, n_stars=len(df), n_planted=n_planted, n_groups=len(groups),
               n_accepted=sum(g["accepted"] for g in groups), recovered=False, false_pos=0)
    for g in groups:
        if not g["accepted"]:
            continue
        m = lab == g["label"]
        pur = df.grp[m].mean()
        comp = (df.grp & m).sum() / max(n_planted, 1)
        if n_planted and pur >= 0.5 and comp >= 0.5:
            out.update(recovered=True, purity=pur, completeness=comp, prob=g["prob"], n_mem=int(m.sum()))
            s = df[m]
            w = 1 / s.plx_e ** 2
            r = 1 / np.average(s.plx, weights=w)  # kpc
            l0, b0 = np.median(s.l), np.median(s.b)
            a = np.sqrt(np.mean(np.radians((s.l - l0 + 180) % 360 - 180) ** 2 + np.radians(s.b - b0) ** 2)) * r
            res = fit_association(s.l.values, s.b.values, s["mul"].values, s["mub"].values, l0, b0, r, a, 0.0)
            out.update(d_rec=r * 1000, p_l=res.fit_l.slope, p_l_e=res.fit_l.slope_err, p_b=res.fit_b.slope,
                       p_b_e=res.fit_b.slope_err,
                       expanding=max(res.ut_l / res.u_l_err, res.ut_b / res.u_b_err) >= 3)
        else:
            out["false_pos"] += 1
    return out


def main():
    n_tr = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    n_boot = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    plx_sample = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
    jobs = [(sc, 1000 * i + k) for i, sc in enumerate(SCEN) for k in range(n_tr)]
    rows = Parallel(n_jobs=10, verbose=0)(delayed(trial)(sc, sd, n_boot, plx_sample) for sc, sd in jobs)
    res = pd.DataFrame(rows)
    res.to_csv(ROOT / "data/derived/phase0_method_validation_trials.csv", index=False)
    summ = []
    for name, g in res.groupby("scenario", sort=False):
        rec = g[g.recovered]
        summ.append(dict(scenario=name, trials=len(g), stars=int(g.n_stars.median()),
                         recovered=f"{len(rec)}/{len(g)}",
                         fields_with_false_group=f"{(g.false_pos > 0).sum()}/{len(g)}",
                         purity=round(rec.purity.median(), 2) if len(rec) else np.nan,
                         completeness=round(rec.completeness.median(), 2) if len(rec) else np.nan,
                         d_rec_pc=round(rec.d_rec.median()) if len(rec) else np.nan,
                         p_l=round(rec.p_l.median(), 1) if len(rec) else np.nan,
                         p_b=round(rec.p_b.median(), 1) if len(rec) else np.nan,
                         graded_expanding=f"{int(rec["expanding"].sum())}/{len(rec)}" if len(rec) else "-"))
    s = pd.DataFrame(summ)
    print(s.to_string(index=False))
    s.to_csv(ROOT / "data/derived/phase0_method_validation_summary.csv", index=False)


if __name__ == "__main__":
    main()
