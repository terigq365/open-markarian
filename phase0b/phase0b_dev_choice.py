"""PRIVATE, DEVELOPMENT: larger run for the choice between B, E and F (same choice rule as in the plan). Usage: SEED0 N PROCS"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_dev_loose as D  # noqa: E402
D.VAR = {k: v for k, v in D.VAR.items() if k[0] in "BEF"}
if __name__ == "__main__":
    s0, nf, pr = map(int, sys.argv[1:4]); plx = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    cs = ["stream 3 km/s", "stream 6 km/s", "loose 60 stars, 50 pc, 1.5 kpc"]
    with ProcessPoolExecutor(pr) as ex:
        r = pd.DataFrame([y for x in ex.map(D.one, [("T", c, s0 + 1000 * i + f, plx) for f in range(nf) for i, c in enumerate(cs)], chunksize=2) for y in x])
    r.to_csv(Path(__file__).with_name(f"phase0b_dev_choice_{s0}.csv"), index=False)
    print(r.groupby(["var", "case"], sort=False)[["target", "false"]].agg(["sum", "count"]).to_string())
