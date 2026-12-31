"""PRIVATE PROTOTYPE: development runs for the second (local) check. Records each found group's local score.
Usage: phase0b_local.py SEED0 N_FIELDS stress|sim PROCS"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_sim as S, phase0b_stress as T  # noqa: E402,E401
from phase0b_finder import Field, local_score  # noqa: E402


def one(a):
    kind, case, seed, plx_s = a
    rng = np.random.default_rng(seed)
    arr, g = (T.sky if kind == "stress" else S.sky)(case, rng, plx_s)
    F = Field(*arr); null = F.shuffled_max(rng, S.N_SHUF)
    rows = [dict(case=case, seed=seed, kind="field")]
    for x in F.find(null.max()):
        c = np.bincount(g[x["members"]], minlength=7); t = int(c[1:].argmax() + 1); m = c.sum()
        rows.append(dict(case=case, seed=seed, kind="true" if c[t] >= .5 * m else "false" if c[1:].sum() < .3 * m else "mixed", which=t, n=m,
                         score=x["score"], thr=null.max(), sp=x["scale"][0], sv=x["scale"][1], L2=local_score(F, x, 2), L3=local_score(F, x, 3)))
    return rows


if __name__ == "__main__":
    s0, nf, kind, pr = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    plx_s = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    cases = list(T.CASES) if kind == "stress" else [c for c in S.SC if "null" not in c and c != "_"]
    jobs = [(kind, c, s0 + 1000 * i + k, plx_s) for i, c in enumerate(cases) for k in range(nf)]
    with ProcessPoolExecutor(pr) as ex:
        r = pd.DataFrame([y for x in ex.map(one, jobs) for y in x])
    r.to_csv(Path(__file__).with_name(f"phase0b_local_{kind}_{s0}.csv"), index=False)
    for c in cases:
        q = r[r.case == c]; nf_ = (q.kind == "field").sum(); out = f"{c:36s} skies {nf_}"
        for k in ("true", "false", "mixed"):
            z = q[q.kind == k]
            if len(z):
                out += f" | {k} {len(z)}: n {z.n.median():.0f} score {z.score.median():.1f}; L2 10/50/90% " + "/".join(f"{v:.1f}" for v in z.L2.quantile([.1, .5, .9])) + "; L3 " + "/".join(f"{v:.1f}" for v in z.L3.quantile([.1, .5, .9]))
        print(out)
