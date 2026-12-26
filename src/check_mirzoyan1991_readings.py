"""Compare the two separate readings of the Mirzoyan et al. 1991 star tables."""
from pathlib import Path

import pandas as pd

D = Path(__file__).resolve().parents[1] / "data/derived"
rows, tab = [], None
for ln in (D / "mirzoyan1991_members_reading2.txt").read_text().splitlines():
    if ln.startswith("T"):
        tab = ln.strip()
    elif ln and not ln.startswith("#"):
        n, v, mv, av, dm = ln.split()
        rows.append((tab, int(n), float(v), -float(mv), float(av), float(dm)))
b = pd.DataFrame(rows, columns=["table", "blanco_no", "V", "Mv", "Av", "dm"])
a = pd.read_csv(D / "mirzoyan1991_members.csv")
print("rows:", a.groupby("table").size().to_dict(), b.groupby("table").size().to_dict(), "duplicates in reading 2:", b.blanco_no.duplicated().sum())
m = a.merge(b, on="blanco_no", how="outer", suffixes=("_1", "_2"), indicator=True)
print("numbers in one reading only:", m[m._merge != "both"].blanco_no.tolist())
m = m[m._merge == "both"]
bad = m[(m.table_1 != m.table_2) | sum(((m[f"{c}_1"] - m[f"{c}_2"]).abs() > 1e-6).astype(int) for c in ("V", "Mv", "Av", "dm")).gt(0)]
print(f"stars agreeing in table and all four values: {len(m) - len(bad)} of {len(m)}")
if len(bad):
    print(bad[["blanco_no"] + [f"{c}_{k}" for c in ("table", "V", "Mv", "Av", "dm") for k in (1, 2)]].to_string(index=False))
r = (b.V - b.Mv - b.Av - b.dm).abs()
print("reading 2, rows failing dm = V - Mv - Av by > 0.015:", b.blanco_no[r > 0.015].tolist())
