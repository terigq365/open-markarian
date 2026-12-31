"""PRIVATE: find the clusters Markarian 1952 names in Hunt & Reffert 2023 (J/A+A/673/A114, data/raw/hunt2023/clusters.tsv).
Names only, by the rule in phase0b_identity_rule.md. No comparison with any Gaia group. Writes drafts/phase0b_named_clusters.csv"""
import os, re, sys
from pathlib import Path
os.environ["GAIA_SOURCE"] = "bulk"
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import pandas as pd
from phase0_grade import load_list, dl  # noqa: E402


def read_hr():
    ln = [x.rstrip("\n").split("\t") for x in open(ROOT / "data/raw/hunt2023/clusters.tsv") if x.strip() and not x.startswith("#")]
    h = pd.DataFrame(ln[3:], columns=ln[0]).apply(lambda s: s.str.strip())
    for c in h.columns:
        if c not in ("Name", "AllNames", "Type"):
            h[c] = pd.to_numeric(h[c])
    assert len(h) == 7167 and h.ID.is_unique
    return h


def key(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


SHORT = {"Tr": "Trumpler", "H": "Harvard"}   # standard abbreviations
if __name__ == "__main__":
    h = read_hr(); idx = {}
    for i, r in h.iterrows():
        for n in {key(x) for x in r.AllNames.split(",") + [r.Name]}:
            idx.setdefault(n, set()).add(i)
    rows = []
    for r in load_list().itertuples():
        depth = 0
        for part in r.clusters.split(";"):
            s = part.strip(); depth += s.count("("); firm = depth == 0 and "?" not in s; depth -= s.count(")")
            nm = re.sub(r"[()?]", "", s).strip(); f = nm.split(" ")
            full = " ".join([SHORT.get(f[0], f[0])] + f[1:])
            hit = idx.get(key(full), set())
            base = dict(assoc=r.name, printed=s, looked_up=full, firm=firm, n_hits=len(hit), d_M=round(r.d_M))
            for i in hit or [None]:
                x = {} if i is None else dict(HR=h.Name[i], type=h.Type[i], CST=h.CST[i], n=h.N[i], l=h.GLON[i], b=h.GLAT[i], d=h.dist50[i], r50pc=h.r50pc[i],
                    pmra=h.pmRA[i], pmde=h.pmDE[i], ra=h.RA_ICRS[i], dec=h.DE_ICRS[i], logage=h.logAge50[i], cmd=h.CMDCl50[i],
                    in_region=bool(abs(dl(h.GLON[i], r.lc)) <= r.half_w and r.b_old_min <= h.GLAT[i] <= r.b_old_max),
                    in_padded=bool(abs(dl(h.GLON[i], r.lc)) <= r.half_w + 2 and r.b_old_min - 2 <= h.GLAT[i] <= r.b_old_max + 2))
                rows.append({**base, **x})
    t = pd.DataFrame(rows); t.to_csv(Path(__file__).with_name("phase0b_named_clusters.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 99)
    print(t[["assoc", "printed", "firm", "n_hits", "HR", "type", "n", "l", "b", "d", "d_M", "logage", "cmd", "in_region", "in_padded"]].round(2).to_string())
    miss = t[t.n_hits == 0]
    print("near-misses by loose search:")
    for q in ("trapez", "orionneb", "ngc1976", "belt", "epsori", "sigori", "lambdaori", "collinder69", "ngc3572", "ngc4755", "ngc3601", "ngc2175", "ngc2467", "haffner18", "harvard"):
        z = [n for n in idx if q in n]; print("  ", q, sorted(z)[:12])
