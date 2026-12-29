"""Official Gaia DR4 gaia_source rows from ESA's bulk-download store, for when the archive's query service fails.

Rules: prereg/phase0_rules.md section 15 (Amendment 3), pushed before any data were downloaded with this script.
Only the needed columns are read (HTTP range requests on ESA's Parquet files), and only stars with G < 13 are kept.

Usage:
  .venv/bin/python src/gaia_bulk.py plan  mirzoyan Per_I    # files and GB, nothing downloaded except file footers
  .venv/bin/python src/gaia_bulk.py fetch mirzoyan Per_I    # download (finished files are skipped on a rerun)
  .venv/bin/python src/gaia_bulk.py check                   # section 15 checks against rows from the archive
  .venv/bin/python src/gaia_bulk.py write-mirzoyan          # field file for src/mirzoyan_two_assoc.py
"""
import functools
import http.client
import json
import re
import struct
import sys
import threading
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STORE = ROOT / "data/raw/gaia_bulk"
HOST = "cdn.gea.esac.esa.int"
LIST_HOST = "gaia-dr4.eu-1.cdn77-storage.com"  # the listing service that ESA's own file-browser page calls
PREFIX = "Gaia/gdr4/GaiaSource/data/"
GKEEP = 13.0
MARGIN = 0.05  # deg, around every box
STEP = 0.05    # deg, sampling of a box when choosing files (a level-8 HEALPix pixel is 0.23 deg wide)
ORDER = 8
COLS = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "parallax_over_error",
        "tentative_parallax_bias", "pmra", "pmdec", "pmra_error", "pmdec_error", "ruwe", "astrometric_params",
        "astrometry_origin", "phot_g_mean_mag", "radial_velocity", "radial_velocity_error", "teff"]
_local = threading.local()


def ang2pix_nest(ra, dec, order=ORDER):
    """HEALPix nested pixel (Gorski et al. 2005) of ICRS positions in degrees."""
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    n = 1 << order
    z, tt = np.sin(np.radians(dec)), (ra % 360) / 90
    za = np.abs(z)
    # equatorial belt
    t1, t2 = n * (0.5 + tt), n * z * 0.75
    jp, jm = np.floor(t1 - t2).astype(int), np.floor(t1 + t2).astype(int)
    fp, fm = jp // n, jm // n
    face_e = np.where(fp == fm, fp % 4 + 4, np.where(fp < fm, fp % 4, fm % 4 + 8))
    ix_e, iy_e = jm % n, n - jp % n - 1
    # polar caps
    nt = np.minimum(tt.astype(int), 3)
    tp, tm = tt - nt, n * np.sqrt(3 * (1 - za))
    a, b = np.minimum((tp * tm).astype(int), n - 1), np.minimum(((1 - tp) * tm).astype(int), n - 1)
    north, eq = z >= 0, za <= 2 / 3
    face = np.where(eq, face_e, np.where(north, nt, nt + 8))
    ix = np.where(eq, ix_e, np.where(north, n - b - 1, a))
    iy = np.where(eq, iy_e, np.where(north, n - a - 1, b))
    pix = face * n * n
    for k in range(order):
        pix = pix + (((ix >> k) & 1) << (2 * k)) + (((iy >> k) & 1) << (2 * k + 1))
    return pix


def region_code(pix, order=ORDER):
    """ESA's region name: base pixel (0-9, A, B), then one digit per HEALPix level."""
    return "0123456789AB"[pix >> (2 * order)] + "".join(str((pix >> (2 * (order - 1 - i))) & 3) for i in range(order))


# ---------------------------------------------------------------- network
def _get(host, path, rng=None):
    for k in range(3):
        try:
            conns = _local.__dict__.setdefault("conns", {})
            c = conns.get(host) or conns.setdefault(host, http.client.HTTPSConnection(host, timeout=60))
            c.request("GET", path, headers={"Range": f"bytes={rng[0]}-{rng[1]}"} if rng else {})
            r = c.getresponse()
            data = r.read()
            if r.status != (206 if rng else 200) or (rng and len(data) != rng[1] - rng[0] + 1):
                raise IOError(f"HTTP {r.status}, {len(data)} bytes")
            return data
        except Exception:
            _local.conns.pop(host, None)
            if k == 2:
                raise
            time.sleep(5 * (k + 1))


@functools.lru_cache(None)
def listing():
    """{region code: [(key, size), ...]} for the whole gaia_source table."""
    f = STORE / "listing.json"
    if f.exists():
        files = json.loads(f.read_text())
    else:
        files, marker = [], None
        while True:
            q = "/?prefix=" + PREFIX + ("&marker=" + urllib.parse.quote(marker) if marker else "")
            x = _get(LIST_HOST, q).decode()
            new = [(a, int(b)) for a, b in re.findall(r"<Key>(.*?)</Key>.*?<Size>(\d+)</Size>", x, re.S)]
            files += new
            if "<IsTruncated>true" not in x or not new:
                break
            marker = new[-1][0]
        STORE.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(files))
    out = {}
    for k, s in files:
        out.setdefault(re.search(r"region=([^/]+)/", k)[1], []).append((k, s))
    return out


class _Sparse:
    """Read-only file holding only the byte ranges already fetched; any other read is an error."""
    closed = False

    def __init__(self, size):
        self.n, self.i, self.seg = size, 0, []

    def add(self, a, data):
        self.seg.append((a, data))

    def read(self, k=-1):
        k = self.n - self.i if k is None or k < 0 else min(k, self.n - self.i)
        out, end = b"", self.i + k
        while self.i < end:  # a read may run across neighbouring columns, fetched separately
            for a, d in self.seg:
                if a <= self.i < a + len(d):
                    part = d[self.i - a:end - a]
                    out += part
                    self.i += len(part)
                    break
            else:
                raise IOError(f"bytes {self.i} to {end} were not fetched")
        return out

    def seek(self, o, w=0):
        self.i = o + (0, self.i, self.n)[w]
        return self.i

    def tell(self):
        return self.i

    def size(self):
        return self.n

    readable = seekable = lambda self: True
    writable = lambda self: False
    close = flush = lambda self: None


def _open(key, size):
    import pyarrow as pa
    import pyarrow.parquet as pq
    n = struct.unpack("<I", _get(HOST, "/" + key, (size - 8, size - 5)))[0]
    s = _Sparse(size)
    tail = min(size, max(n + 8, 65536))  # pyarrow always reads the last 64 KB first
    s.add(size - tail, _get(HOST, "/" + key, (size - tail, size - 1)))
    pf = pq.ParquetFile(pa.PythonFile(s, mode="r"), page_checksum_verification=True, pre_buffer=False)
    ranges = []
    for g in range(pf.metadata.num_row_groups):
        rg, seen = pf.metadata.row_group(g), set()
        for j in range(rg.num_columns):
            c = rg.column(j)
            if c.path_in_schema in COLS:
                seen.add(c.path_in_schema)
                a = min(c.data_page_offset, c.dictionary_page_offset or c.data_page_offset)
                ranges.append((g, a, a + c.total_compressed_size - 1))
        if seen != set(COLS):
            raise RuntimeError(f"{key}: missing columns {set(COLS) - seen}")
    return pf, s, ranges


def fetch_file(item):
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    import pyarrow as pa
    key, size = item
    f = STORE / Path(key).name
    if f.exists():
        return 0
    pf, s, ranges = _open(key, size)
    foot, parts, rows, got = list(s.seg), [], 0, 0
    for g in range(pf.metadata.num_row_groups):
        s.seg = list(foot)
        for _, a, b in (r for r in ranges if r[0] == g):
            s.add(a, _get(HOST, "/" + key, (a, b)))
            got += b - a + 1
        t = pf.read_row_group(g, columns=COLS, use_threads=False)
        rows += len(t)
        parts.append(t.filter(pc.less(t["phot_g_mean_mag"], GKEEP)))
    if rows != pf.metadata.num_rows:
        raise RuntimeError(f"{key}: {rows} rows read, header says {pf.metadata.num_rows}")
    tmp = f.with_suffix(".part")
    pq.write_table(pa.concat_tables(parts).replace_schema_metadata(None), tmp)
    tmp.rename(f)
    print(f"{f.name}: {rows} rows, {sum(map(len, parts))} kept, {got / 1e6:.0f} MB", flush=True)
    return got


# ---------------------------------------------------------------- areas
def _files(ra, dec):
    reg, lens = listing(), None
    lens = sorted({len(r) for r in reg})
    out = set()
    for p in np.unique(ang2pix_nest(ra, dec)):
        c = region_code(int(p))
        hit = [c[:n] for n in lens if c[:n] in reg]
        if not hit:
            raise RuntimeError(f"no bulk file covers pixel {c}")
        out.update(x for h in hit for x in reg[h])
    return sorted(out)


def files_galactic(bx):
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    w = bx["half_w"] + MARGIN / np.cos(np.radians(max(abs(bx["b0"]), abs(bx["b1"]))))
    L, B = np.meshgrid(np.arange(-w, w + STEP, STEP) + bx["lc"], np.arange(bx["b0"] - MARGIN, bx["b1"] + MARGIN + STEP, STEP))
    c = SkyCoord(L.ravel() * u.deg, B.ravel() * u.deg, frame="galactic").icrs
    return _files(c.ra.deg, c.dec.deg)


def files_mirzoyan():
    from mirzoyan_two_assoc import field_box_icrs
    r0, r1, d0, d1 = field_box_icrs()
    m = MARGIN / np.cos(np.radians(d1))
    R, D = np.meshgrid(np.arange(r0 - m, r1 + m + STEP, STEP), np.arange(d0 - MARGIN, d1 + MARGIN + STEP, STEP))
    return _files(R.ravel(), D.ravel())


def files_for(name):
    if name == "mirzoyan":
        return files_mirzoyan()
    import phase0_grade as p
    t = p.load_list()
    regions = [p.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
    row = t[t.key == name].iloc[0]
    bxs = [p.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, p.PAD)] + p.control_boxes(row, regions)
    return sorted({f for bx in bxs for f in files_galactic(bx)})


def load(files):
    miss = [k for k, _ in files if not (STORE / Path(k).name).exists()]
    if miss:
        raise RuntimeError(f"{len(miss)} of {len(files)} bulk files not downloaded (run: gaia_bulk.py fetch)")
    d = pd.concat([pd.read_parquet(STORE / Path(k).name) for k, _ in files], ignore_index=True)
    if d.source_id.duplicated().any():
        raise RuntimeError("duplicate source_id in bulk files")
    return d


# ---------------------------------------------------------------- section 15 checks
def compare(arch, bulk):
    """Archive rows against bulk rows: (missing rows, {column: mismatches})."""
    m = arch.merge(bulk, on="source_id", how="left", suffixes=("_a", "_k"), indicator=True)
    missing = int((m._merge != "both").sum())
    m = m[m._merge == "both"]
    bad = {}
    for c in COLS[1:]:
        if c not in arch:
            continue
        x, y = m[c + "_a"], m[c + "_k"]
        if not pd.api.types.is_numeric_dtype(arch[c]):
            bad[c] = int((x.astype(str) != y.astype(str)).sum())
            continue
        tol = 3e-7 if arch[c].dtype == np.float32 else 1e-12
        x, y = x.to_numpy(float, na_value=np.nan), y.to_numpy(float, na_value=np.nan)
        same = (np.isnan(x) & np.isnan(y)) | (np.abs(x - y) <= tol * np.abs(x))
        bad[c] = int((~same).sum())
    return missing, bad


def check():
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.table import Table
    from mirzoyan_two_assoc import GLIM, field_box_icrs
    ok = True
    bulk = pd.concat([pd.read_parquet(f) for f in sorted(STORE.glob("GaiaSource_*.parquet"))], ignore_index=True)
    r0, r1, d0, d1 = field_box_icrs()
    exact = bulk[bulk.ra.between(r0, r1) & bulk.dec.between(d0, d1) & (bulk.phot_g_mean_mag < GLIM)]
    # The archive COUNT was made on this box rounded to 0.01 deg (src/fetch_gavo_field.py), so it is compared on that box.
    from fetch_gavo_field import DE0, DE1, OUT, RA0, RA1
    box = bulk[bulk.ra.between(RA0, RA1) & bulk.dec.between(DE0, DE1) & (bulk.phot_g_mean_mag < GLIM)]
    diff = len(set(box.source_id) ^ set(Table.read(OUT)["source_id"].tolist()))
    print(f"Mirzoyan field, rounded box: {len(box)} rows (archive COUNT: 69721), {diff} stars differ from GAVO; "
          f"exact box: {len(exact)} rows")
    ok &= len(box) == 69721 and diff == 0
    for f in [ROOT / "data/raw/per_ob1_gaiadr4.ecsv", *sorted((ROOT / "data/raw/mirzoyan1991_strips").glob("*.ecsv"))]:
        a = Table.read(f).to_pandas()
        missing, bad = compare(a, bulk)
        print(f"{f.name}: {len(a)} archive rows, {missing} missing, mismatches {bad}")
        ok &= missing == 0 and not any(bad.values())
        if f.name.startswith("per_ob1"):  # the other way round: the same cuts on the bulk rows give the same stars
            c = SkyCoord(134.70 * u.deg, -3.14 * u.deg, frame="galactic").icrs
            s = SkyCoord(bulk.ra.values * u.deg, bulk.dec.values * u.deg).separation(c).deg
            k = bulk[(s <= 5) & (bulk.parallax_over_error > 10)]
            extra = len(set(k.source_id) ^ set(a.source_id))
            print(f"   same query on bulk rows: {len(k)} rows, {extra} stars differ")
            ok &= extra == 0
    print("CHECK PASSED" if ok else "CHECK FAILED: stop (section 15)")
    return ok


def write_mirzoyan():
    """The exact field of queries/mirzoyan1991_field.sql, saved where src/mirzoyan_two_assoc.py looks for it."""
    from astropy.table import Table
    from mirzoyan_two_assoc import GLIM, RAW, field_box_icrs
    r0, r1, d0, d1 = field_box_icrs()
    d = load(files_mirzoyan())
    d = d[d.ra.between(r0, r1) & d.dec.between(d0, d1) & (d.phot_g_mean_mag < GLIM)].sort_values("source_id")
    Table.from_pandas(d.reset_index(drop=True)).write(RAW, format="ascii.ecsv", overwrite=False)
    print(f"{len(d)} rows -> {RAW.name}")


def main():
    cmd, names = sys.argv[1], sys.argv[2:]
    if cmd == "write-mirzoyan":
        return write_mirzoyan()
    if cmd == "check":
        sys.exit(0 if check() else 1)
    files = sorted({f for n in names for f in files_for(n)})
    print(f"{names}: {len(files)} files, {sum(s for _, s in files) / 1e9:.1f} GB in full", flush=True)
    with ThreadPoolExecutor(4) as ex:
        if cmd == "plan":
            need = list(ex.map(lambda f: sum(b - a + 1 for _, a, b in _open(*f)[2]), files))
            print(f"needed columns: {sum(need) / 1e9:.2f} GB")
        elif cmd == "fetch":
            print(f"downloaded {sum(ex.map(fetch_file, files)) / 1e9:.2f} GB")


if __name__ == "__main__":
    main()
