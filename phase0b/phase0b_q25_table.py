"""PRIVATE: associations of Quintana et al. 2025 (arXiv:2512.05854v3, table of related open clusters) with positions from the related clusters in
Hunt & Reffert 2023. The paper's own positions are only in its online data. Writes drafts/phase0b_q25_positions.csv. Uses no Gaia stars.
Usage: phase0b_q25_table.py PAGE.html"""
import html, re, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase0b_named_clusters import key, read_hr  # noqa: E402
t = open(sys.argv[1]).read(); cl = lambda c: html.unescape(re.sub(r"<annotation.*?</annotation>|<[^>]+>", "", c, flags=re.S)).strip()  # noqa: E731
tab = [m for m in re.findall(r"<table.*?</table>", t, re.S) if "Related OCs" in m and "Fraction" in m][0]
rows = []
for r in re.findall(r"<tr.*?</tr>", tab, re.S)[1:]:
    c = [cl(x) for x in re.findall(r"<t[dh].*?</t[dh]>", r, re.S)]
    if c[0]: rows.append([int(c[0]), c[1], int(c[2]), int(c[3]), c[5], c[6]])
    else: rows[-1][5] += ", " + c[6]
q = pd.DataFrame(rows, columns=["id", "name", "N", "NOC", "ages", "ocs"]); assert len(q) == 56, len(q)
h = read_hr(); idx = {}
for i, r in h.iterrows():
    for n in {key(x) for x in r.AllNames.split(",") + [r.Name]}: idx.setdefault(n, []).append(i)
out = []
for r in q.itertuples():
    ii = [i for o in r.ocs.split(",") if o.strip() for i in idx.get(key(o), [])]
    c = h.loc[ii]; miss = sum(key(o) not in idx for o in r.ocs.split(",") if o.strip()); c = c[c.dist50 < 1300]
    if len(c) == 0: out.append(dict(id=r.id, name=r.name, N=r.N)); continue
    l = np.radians(c.GLON); l0 = np.degrees(np.angle(np.mean(np.exp(1j * l)))) % 360
    out.append(dict(id=r.id, name=r.name, N=r.N, ages=r.ages, n_oc=len(c), miss=miss, l=l0, b=c.GLAT.median(), d=c.dist50.median(),
                    spread_l=np.ptp((c.GLON - l0 + 180) % 360 - 180), spread_b=np.ptp(c.GLAT), dmin=c.dist50.min(), dmax=c.dist50.max(), ocs=";".join(c.Name)))
o = pd.DataFrame(out); o.to_csv(Path(__file__).with_name("phase0b_q25_positions.csv"), index=False)
pd.set_option("display.width", 220, "display.max_columns", 30, "display.max_rows", 99); print(o.drop(columns="ocs").round(1).to_string())
