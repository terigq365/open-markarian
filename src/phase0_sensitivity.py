"""Sensitivity checks of rules section 13.8 (reported only, they never replace the result), for already fetched regions.

    GAIA_SOURCE=bulk python src/phase0_sensitivity.py Per_I      # or: all

Writes data/derived/phase0_<NAME>_grade.csv: one row per run (main, raw parallaxes, S_min 5 and 7, N_BOOT 400, second
bootstrap seed) and data/derived/phase0_<NAME>_groups.csv (NAME is "all" for the whole list): every accepted group in the search region and both control
boxes for the main run. The frozen modules are used as they are; only the settings named in 13.8 change, one at a time.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_grade as pg  # noqa: E402

RUNS = {"main": {}, "raw parallaxes": dict(raw=True), "S_min 5": dict(s_min=5.0), "S_min 7": dict(s_min=7.0),
        "N_BOOT 400": dict(n_boot=400), "seed 20261223": dict(seed=20261223)}


def region_row(name):
    t = pg.load_list()
    return t[t.key == name].iloc[0], [pg.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]


def one(args):
    name, label = args
    k = RUNS[label]
    row, regions = region_row(name)
    pg.S_MIN = k.get("s_min", pg.S_MIN)
    if "n_boot" in k:  # the frozen function's default was fixed when it was defined, so it is passed explicitly
        import phase0_expansion_mix as pm
        frozen = pm.fit_mixture_boot
        pm.fit_mixture_boot = lambda *a, **kw: frozen(*a, **{**kw, "n_boot": k["n_boot"]})
    o, _ = pg.grade_one(row, regions, k.get("raw", False), seed=k.get("seed", pg.BOOT_SEED))
    return {"run": label, **o}


def groups(name):
    row, regions = region_row(name)
    boxes = {"region": (pg.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, pg.PAD), name)}
    for i, cb in enumerate(pg.control_boxes(row, regions)):
        boxes[f"control {i}"] = (cb, f"{name}_ctrl{i}")
    ab = pg.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, 0.0)
    out = []
    for where, (bx, tag) in boxes.items():
        d = pg.hot_stars(bx, tag)
        s = pg.input_stars(pg.add_pm_gal(d.assign(plx_c=pg.corrected_parallax(d, False))), False)
        for c in pg.accepted_groups(s):
            m = s[c["members"]]
            p, pe, _ = pg.group_parallax(m.plx_c.values, m.parallax_error.values)
            out.append(dict(where=where, n_input=len(s), l=c["centre"][0] % 360, b=c["centre"][1], n=len(m), S=c["S"],
                            d_pc=1000 / p, d_pc_e=1000 * pe / p ** 2, pml=np.median(m["mul"]), pmb=np.median(m["mub"]),
                            in_association=bool(where == "region" and pg.in_box([c["centre"][0]], [c["centre"][1]], ab)[0]),
                            rv_peak=pg.rv_peak(m)))
    return pd.DataFrame(out)


def main():
    names = sys.argv[1:]
    names = list(pg.load_list().key) if names == ["all"] else names
    label = names[0] if len(names) == 1 else "all"
    pg.check_frozen()
    # a fresh process per run, so a changed setting can never leak into the next run
    with ProcessPoolExecutor(4, max_tasks_per_child=1) as ex:
        res = pd.DataFrame(ex.map(one, [(n, r) for n in names for r in RUNS]))
        g = pd.concat([d.assign(association=n) for n, d in zip(names, ex.map(groups, names))], ignore_index=True)
    res.to_csv(pg.ROOT / f"data/derived/phase0_{label}_grade.csv", index=False)
    g.to_csv(pg.ROOT / f"data/derived/phase0_{label}_groups.csv", index=False)
    print(res[["name", "run", "G1", "G2", "G3", "G3_without_flag", "d_G", "n_M2", "ctrl_groups", "n_cands", "M1_sig",
               "M2_sig", "M2_unstable"]].round(2).to_string())
    print(g.round(2).to_string())


if __name__ == "__main__":
    main()
