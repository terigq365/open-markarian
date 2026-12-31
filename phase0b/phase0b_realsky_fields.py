"""Apply the field rule of phase0b_realsky_plan.md and work out the download. Reads tables and ESA's cached file listing only."""
import os, sys
from pathlib import Path
os.environ["GAIA_SOURCE"] = "bulk"
R = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src"))
import numpy as np, pandas as pd
import gaia_bulk as B, phase0_grade as G
q = pd.read_csv(R / "phase0b/phase0b_q25_positions.csv")
t = G.load_list(); reg = [G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0) for r in t.itertuples()]
seen = [b for r in t.itertuples() for b in [G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, G.PAD)] + G.control_boxes(r, reg)]; assert len(seen) == 75
rows, keys, mk = [], {}, {}
for r in q.itertuples():
    why = ""
    if r.N < 25: why = "fewer than 25"
    elif not 300 <= r.d <= 1000: why = "distance"
    elif r.spread_l > 12: why = "spread"
    hw = max(5., np.degrees(100 / r.d)) if r.d > 0 else 5.
    bx = dict(lc=r.l, half_w=hw / np.cos(np.radians(r.b)), b0=r.b - hw, b1=r.b + hw)
    if not why and any(G.in_box(np.array([r.l]), np.array([r.b]), s)[0] for s in seen): why = "centre in Phase 0 sky"
    if why == "":
        L, BB = np.meshgrid(np.linspace(-1, 1, 81) * bx["half_w"] + r.l, np.linspace(bx["b0"], bx["b1"], 81))
        ov = np.any([G.in_box(L.ravel(), BB.ravel(), s) for s in seen], axis=0).mean()
    rows.append(dict(id=r.id, name=r.name, N=r.N, d=r.d, **bx, rejected=why, set="main" if r.N >= 40 else "second", overlap=ov if why == "" else np.nan))
    if not why:
        for f in B.files_galactic(bx):
            keys[f[0]] = f[1]
            if r.N >= 40: mk[f[0]] = f[1]
o = pd.DataFrame(rows); o.to_csv(R / "phase0b/phase0b_realsky_fields.csv", index=False)
print(o[o.rejected == ""].round(2).to_string()); print(o.rejected.value_counts().to_string())
disk = {k for k in keys if (B.STORE / Path(k).name).exists()}; new = {k: s for k, s in keys.items() if k not in disk}
al = {k: s for v in B.listing().values() for k, s in v}; done = sum(s for k, s in al.items() if (B.STORE / Path(k).name).exists())
fr = 80.96e9 / done    # 5.26 + 75.70 GB actually read for the files on disk
print('main set only: %.1f GB' % (sum(s for k, s in mk.items() if k not in disk) * fr / 1e9))
print(f"files {len(keys)}, on disk {len(disk)}, new {len(new)}; share of each file read {fr:.3f}; expected read {sum(new.values()) * fr / 1e9:.1f} GB; kept on disk about {len(new) * 0.26:.0f} MB")
