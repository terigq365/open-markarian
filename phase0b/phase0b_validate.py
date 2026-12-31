"""PRIVATE: one-time final check of the frozen Phase 0B finder (drafts/phase0b_validation_plan.md). Usage: phase0b_validate.py PART(0-3) [trial]
'trial' uses development seeds and 3 skies per cell, only to see that the script runs."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_sim as S, phase0b_stress as T  # noqa: E402,E401
from phase0b_finder import Field, accepted  # noqa: E402
NULL = [("S", "null patchy sparse"), ("S", "null patchy"), ("S", "null patchy dense"), ("T", "stream 3 km/s"), ("T", "stream 6 km/s"), ("T", "stream 10 km/s")]
GRP = [("T", c) for c in list(T.CASES)[3:]] + [("S", c) for c in S.SC if "null" not in c]
CELLS = [(k, c, 300) for k, c in NULL] + [(k, c, 100) for k, c in GRP]
MARK = {"null patchy sparse": 5, "null patchy": 5, "null patchy dense": 5, "stream 6 km/s": 5, "40 at 0.4 kpc": 90, "40 at 0.7 kpc": 90, "40 at 1.5 kpc": 90}


def one(a):
    k, c, seed, plx = a
    rng = np.random.default_rng(seed); arr, g = (T.sky if k == "T" else S.sky)(c, rng, plx); ng = int(g.max())
    ms = [x["members"] for x in accepted(Field(*arr), rng)]
    fo, fa = S.tally(ms, g, ng)
    mixed = sum(1 for m in ms if ng and .3 * m.sum() <= (g[m] > 0).sum() and np.bincount(g[m], minlength=ng + 1)[1:].max() < .5 * m.sum())
    return dict(case=c, seed=seed, target=1 in fo, n_found=len(fo), n_planted=ng, false=fa, mixed=mixed)


def ci(k, n):
    return (0 if k == 0 else beta.ppf(.025, k, n - k + 1)), (1 if k == n else beta.ppf(.975, k + 1, n - k))


def report(r):
    for c, q in r.groupby("case", sort=False):
        nul = c.startswith(("null", "stream")); k = int((q.false > 0).sum() if nul else q.target.sum()); n = len(q); lo, hi = ci(k, n)
        mk = MARK.get(c); v = "" if mk is None else ("PASS" if (100 * k / n <= mk if nul else 100 * k / n >= mk) else "FAIL")
        ex = "" if nul else f"; false in {(q.false>0).sum()}, mixed in {(q.mixed>0).sum()}; groups {q.n_found.sum()}/{q.n_planted.sum()}"
        print(f"{'false' if nul else 'found'} {c:36s} {k}/{n} = {k/n:.1%} (95%: {lo:.1%}-{hi:.1%}) {v}{ex}")


if __name__ == "__main__":
    part, trial = int(sys.argv[1]), len(sys.argv) > 2
    plx = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    s0 = 9900000 if trial else 20000000
    jobs = [(k, c, s0 + 1000 * i + f, plx) for i, (k, c, n) in enumerate(CELLS) for f in range(3 if trial else n)][part::4]
    with ProcessPoolExecutor(2) as ex:
        r = pd.DataFrame(ex.map(one, jobs))
    r.to_csv(Path(__file__).with_name(f"phase0b_validation_{'trial' if trial else 'final'}_{part}.csv"), index=False)
    print(part, len(r), "done")
