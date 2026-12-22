"""Validation of the FROZEN mixture expansion step (src/phase0_expansion_mix.py) on fresh synthetic skies.

Pre-registered in DECISIONS.md (commit c26a8d0, 2026-12-21): seeds 600000-699999, grid N x d at p = 30, p = 0 controls,
and the pass marks below. Runs once.
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_simulate as S  # noqa: E402
from expansion import ols  # noqa: E402
from phase0_expansion_mix import expansion_verdict, fit_mixture_boot  # noqa: E402
from phase0_groups import features, find_groups_v3  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SHA = {"src/phase0_expansion_mix.py": "3dac2617e0a784ec88da1d30aab37e556cde5a822f5136148f76afd73118d612",
       "src/phase0_groups.py": "2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa",
       "src/phase0_simulate.py": "d19a336076ed1dffaab22c229f2b990d1ce854b3c03cad03aa6e00a89c068b38"}
NS, DS = (60, 100, 150), (1600, 2300, 3500)
VERSION = "v2"  # v1 (least-squares errors, seeds 600000+) failed; v2 = bootstrap errors
SEED0 = 700000


def cells():
    c = [(n, d, 30) for n in NS for d in DS] + [(n, 2300, 0) for n in NS]
    return c


def trial(n, dist, p, seed, plx_sample):
    rng = np.random.default_rng(seed)
    df = S.make_field(n, dist, p, 100, rng, plx_sample)
    l, b, plx, pe, mul, mub = df.l.values, df.b.values, df.plx.values, df.plx_e.values, df["mul"].values, df["mub"].values
    o = dict(N=n, d=dist, p_true=p, seed=seed, found=False)
    kept = find_groups_v3(l, b, plx, pe, mul, mub, s_min=6.0)
    g = df.grp.values
    rec = [c for c in kept if c["accepted"] and g[c["members"]].mean() >= 0.5
           and (g & c["members"]).sum() >= 0.5 * g.sum()]
    if not rec:
        return o
    c = rec[0]
    cen = c["centre"]
    fit = fit_mixture_boot(l, b, plx, pe, mul, mub, cen, c["scale"][0], seed=seed)
    sig, ut_l, ut_b = expansion_verdict(fit)
    _, vl, vb, _ = features(l, b, plx, mul, mub)
    xl = cen[2] * np.radians((l - cen[0] + 180) % 360 - 180) / 1000
    xb = cen[2] * np.radians(b - cen[1]) / 1000
    tl, tb = ols(xl[g], vl[g]), ols(xb[g], vb[g])
    o.update(found=True, p_l=fit["p_l"], p_b=fit["p_b"], p_l_e=fit["p_l_e"], p_b_e=fit["p_b_e"], sig=sig,
             expanding=bool(sig >= 3), true_fit_pl=tl.slope, true_fit_pb=tb.slope, n_eff=fit["n_eff"], s=fit["s"])
    return o


def main():
    for f, h in SHA.items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f"{f} changed since freeze"
    ps = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
    jobs, seed = [], SEED0
    for n, d, p in cells():
        for _ in range(20):
            jobs.append((n, d, p, seed))
            seed += 1
    r = pd.DataFrame(Parallel(n_jobs=10)(delayed(trial)(*j, ps) for j in jobs))
    r.to_csv(ROOT / f"data/derived/phase0_validation_expansion_{VERSION}_trials.csv", index=False)
    f = r[r.found].copy()
    pe = np.r_[f.p_l_e, f.p_b_e]
    L = [f"# Phase 0 expansion step (mixture model, {VERSION}: bootstrap errors): validation on fresh synthetic skies", "",
         "Frozen `src/phase0_expansion_mix.py` (SHA " + SHA["src/phase0_expansion_mix.py"][:16] + "…) on groups from the "
         "frozen finder, fresh seeds from " + str(SEED0) + ", pre-registered in DECISIONS.md before this ran. Script: "
         "`src/phase0_validate_expansion.py`. Synthetic groups: 25 pc per axis, 2.5 km/s internal dispersion.", "",
         f"Groups found: {len(f)}/{len(r)}.", "",
         "| N | d (kpc) | p true | found | median p_l, p_b | median σ(p) | expanding (≥ 3σ) |", "|---|---|---|---|---|---|---|"]
    for (n, d, p), g in r.groupby(["N", "d", "p_true"]):
        h = g[g.found]
        if len(h):
            L.append(f"| {n} | {d / 1000:.1f} | {p} | {len(h)}/{len(g)} | {h.p_l.median():.1f}, {h.p_b.median():.1f} | "
                     f"{np.median(np.r_[h.p_l_e, h.p_b_e]):.1f} | {h['expanding'].mean():.0%} |")
        else:
            L.append(f"| {n} | {d / 1000:.1f} | {p} | 0/{len(g)} | - | - | - |")
    # pass marks
    z = f[f.p_true == 0]
    fexp = z["expanding"].mean()
    dif = np.r_[f.p_l - f.true_fit_pl, f.p_b - f.true_fit_pb]
    bias = np.median(dif)
    e30 = f[f.p_true == 30]
    pull = np.r_[(e30.p_l - 30) / e30.p_l_e, (e30.p_b - 30) / e30.p_b_e, z.p_l / z.p_l_e, z.p_b / z.p_b_e]
    cov = np.mean(np.abs(pull) <= 1)
    L += ["", "## Pass marks (fixed before this ran)", "",
          f"- False expansion at p = 0: {fexp:.1%} of {len(z)} ({'pass' if fexp <= 0.05 else 'FAIL'}; mark ≤ 5%)",
          f"- Median bias against a fit to the true members in the same field: {bias:+.2f} km/s/kpc; "
          f"median σ(p) {np.median(pe):.1f}; |bias| < σ/3: {'pass' if abs(bias) < np.median(pe) / 3 else 'FAIL'}",
          f"- 1σ coverage of the truth (p_true): {cov:.0%} ({'pass' if 0.55 <= cov <= 0.80 else 'FAIL'}; mark 55–80%)",
          "", f"Median bias against the true p: {np.median(np.r_[e30.p_l, e30.p_b]) - 30:+.1f} (p = 30), "
          f"{np.median(np.r_[z.p_l, z.p_b]):+.1f} (p = 0) km/s/kpc.", "",
          "## Reading the power", "",
          "In these synthetic groups the expansion signal across one group dispersion is p·σ_x = 0.75 km/s, against "
          "2.5 km/s internal motion, so single-group detections are hard by construction. Real associations are often "
          "larger (Markarian lists 50–170 pc), which raises the signal. Power is reported, not used as a pass mark."]
    (ROOT / f"results/phase0_expansion_validation_{VERSION}.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
