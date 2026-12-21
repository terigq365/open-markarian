"""List Gaia DR4 vs DR3 gaia_source columns and the DR4 reference epoch.

Writes data/derived/gaia_dr4_columns.txt. Run: .venv/bin/python src/check_gaia_schema.py
Source: ESA Gaia Archive, https://gea.esac.esa.int/archive/
"""
from pathlib import Path
from astroquery.gaia import Gaia

d4 = [c.name for c in Gaia.load_table("gaiadr4.gaia_source").columns]
d3 = [c.name for c in Gaia.load_table("gaiadr3.gaia_source").columns]
out = Path(__file__).resolve().parents[1] / "data/derived/gaia_dr4_columns.txt"
out.write_text(
    "# gaiadr4.gaia_source columns\n" + "\n".join(d4)
    + "\n\n# in DR4 not DR3\n" + "\n".join(c for c in d4 if c not in d3)
    + "\n\n# in DR3 not DR4\n" + "\n".join(c for c in d3 if c not in d4) + "\n"
)
epochs = Gaia.launch_job(
    "SELECT TOP 5 ref_epoch FROM gaiadr4.gaia_source WHERE phot_g_mean_mag < 10"
).get_results()["ref_epoch"]
print(f"DR4 {len(d4)} cols, DR3 {len(d3)} cols, DR4 ref_epoch sample: {sorted(set(epochs))}")
print(f"wrote {out}")
