"""PRIVATE: how strong is large-scale streaming in the real fields? Runs NO group search. Uses stars already on disk (fields
already graded). For pairs 100-200 pc apart (too far to be one compact group), the mean product of their detrended velocities
is the variance of shared motion; its root is the streaming strength. Same number for the made-up stream skies, as a scale."""
import os, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
os.environ["GAIA_SOURCE"] = "bulk"
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import pandas as pd
import phase0_grade as G, phase0b_stress as T  # noqa: E402,E401
from phase0b_finder import Field  # noqa: E402


def strength(l, b, plx, pe, mul, mub):
    k = (1000 / plx > 300) & (1000 / plx < 2500)
    F = Field(l[k], b[k], plx[k], pe[k], mul[k], mub[k])
    dd = np.abs(F.d[:, None] - F.d[None]); s = np.hypot(F.sky, dd); up = np.triu(np.ones_like(s, bool), 1)
    v = F.v; c = np.abs(v).max(1) < 25
    m = up & (s > 100) & (s < 200) & c[:, None] & c[None]
    i, j = np.nonzero(m)
    cov = (v[i] * v[j]).mean(0)
    return dict(n=len(F.d), pairs=len(i), l=np.sign(cov[0]) * abs(cov[0]) ** .5, b=np.sign(cov[1]) * abs(cov[1]) ** .5, spread=1.4826 * np.median(np.abs(v)))


def real(key):
    t = G.load_list(); r = t[t.key == key].iloc[0]; bx = G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, G.PAD)
    s = G.add_pm_gal(G.hot_stars(bx, key)); s["plx_c"] = G.corrected_parallax(s); s = G.input_stars(s)
    return dict(kind="real", name=key, **strength(*(s[c].to_numpy(float) for c in ("l", "b", "plx_c", "parallax_error", "mul", "mub"))))


def fake(a):
    case, seed = a
    plx = np.load(G.ROOT / "data/derived/phase0_sim_plx_sample.npy")
    return dict(kind=case, name=seed, **strength(*T.sky(case, np.random.default_rng(seed), plx)[0]))


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        a = ex.map(real, G.load_list().key); f = ex.map(fake, [(c, 8000000 + k) for c in list(T.CASES)[:3] for k in range(20)])
        r = pd.DataFrame(list(a) + list(f))
    r.to_csv(Path(__file__).with_name("phase0b_streams.csv"), index=False)
    print(r[r.kind == "real"].round(1).to_string(index=False)); print(r.groupby("kind")[["l", "b", "spread"]].quantile([.1, .5, .9]).unstack().round(1).to_string())
