"""Writes the table of results/phase0_grades.md (between the TABLE marks) from the saved grades, so no number is typed by hand."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data/derived"
SHORT = {"real group": "**real group**", "no group above detection limit": "no group above limit",
         "below detection limit / outside tested": "not testable"}


def table():
    m, a = pd.read_csv(D / "phase0_grades.csv"), pd.read_csv(D / "phase0_all_grade.csv")
    L = ["| Association | G1: real group? | G1 holds in every check? | Markarian (pc) | Gaia (pc) | G2: distance | G3: expanding? "
         "| G3 without flag | Members | Groups in control boxes |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in m.itertuples():
        others = set(a.loc[a["name"] == r.name, "G1"]) | {r.G1_empty_ok}
        shared = isinstance(getattr(r, "shared_with", None), str)
        has = pd.notna(r.d_G)
        g2 = "shared, not given" if shared else (r.G2 if has else "–")
        L.append(f"| {r.name}{' (probable)' if r.part == 'probable' else ''} | {SHORT.get(r.G1, r.G1)} | "
                 f"{'yes' if others == {r.G1} else 'no'} | {r.d_M:.0f} | {f'{r.d_G:.0f}' if has else '–'} | {g2} | "
                 f"{r.G3 if has else '–'} | {r.G3_without_flag if has else '–'} | {int(r.n_M2) if has else '–'} | "
                 f"{r.ctrl_groups.replace(';', ', ')} |")
    return "\n".join(L)


if __name__ == "__main__":
    f = ROOT / "results/phase0_grades.md"
    s = f.read_text()
    a, b = s.index("<!-- TABLE -->") + 14, s.index("<!-- /TABLE -->")
    f.write_text(s[:a] + "\n" + table() + "\n" + s[b:])
