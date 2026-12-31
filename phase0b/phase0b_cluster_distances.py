"""PRIVATE, EXPLORATORY (no rule was published first): distances of the clusters Markarian named (Hunt & Reffert 2023, Gaia DR3) against his 1952
distances. Independent of our group finder. One value per association: median over its usable clusters."""
from pathlib import Path
import numpy as np, pandas as pd
D = Path(__file__).parent; t = pd.read_csv(D / "phase0b_named_clusters.csv"); t = t[(t.n_hits > 0) & (t.in_padded == True)]  # noqa: E712
g = t.groupby(["assoc", "printed"], sort=False)
u = g.agg(firm=("firm", "first"), d=("d", "median"), lo=("d", "min"), hi=("d", "max"), d_M=("d_M", "first"), age=("logage", "median")).reset_index()
u["ambig"] = (u.hi - u.lo) > .1 * u.lo
print("ambiguous names:", u.printed[u.ambig].tolist())
rng = np.random.default_rng(20261230)
for lab, q in (("firm, unambiguous", u[u.firm & ~u.ambig]), ("same, clusters younger than 30 Myr", u[u.firm & ~u.ambig & (u.age < np.log10(3e7))]), ("all unambiguous", u[~u.ambig])):
    a = q.groupby("assoc", sort=False).agg(n=("d", "size"), d=("d", "median"), lo=("lo", "min"), hi=("hi", "max"), d_M=("d_M", "first")); a["ratio"] = a.d / a.d_M
    b = [np.median(rng.choice(a.ratio, len(a))) for _ in range(10000)]
    print(f"\n{lab}: {len(a)} associations, farther than his in {(a.ratio>1).sum()}; median ratio {a.ratio.median():.2f} (95% {np.quantile(b,.025):.2f}-{np.quantile(b,.975):.2f})")
    if lab.startswith("firm"): print(a.round(2).to_string())
