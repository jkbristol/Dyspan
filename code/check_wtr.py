#!/usr/bin/env python3
"""
Check the active frequency groups found in the taxi analysis against Ofcom's
Wireless Telegraphy Register (Business Radio Technically Assigned / Area Defined).

  python check_wtr.py                       # downloads WTR.csv if not present
  python check_wtr.py --radius 25 --wtr WTR.csv

Outputs (in wtr_check/):
  wtr_near_nodes.csv      every licence row in the analysed bands within --radius km of each node
  wtr_cluster_matches.csv licences inside each active frequency group we observed
  wtr_band_counts.csv     number of licences (and licensees) per band and city -> "licences vs observed" table
"""
import argparse, math, os, re, urllib.request
import pandas as pd

URL = "https://static.ofcom.org.uk/static/radiolicensing/html/register/WTR.csv"

# Node positions (Bristol M Shed from its HDF5 header; Belfast from the CSB file header - check below)
NODES = {
    "Bristol M Shed": (51.4477942, -2.5975024),
    "Bristol BDFI": None,
    "Bristol HH Wills": None,
    "Bristol Sloane Robinson": None,
    "Belfast CSB": None,
}
FOLDER = {"Bristol M Shed": "Bristol-M-Shed", "Bristol BDFI": "Bristol-Bristol-Digital-Futures-Institute",
          "Bristol HH Wills": "Bristol-HH-Wills-Physics-Laboratory", "Bristol Sloane Robinson": "Bristol-Sloane-Robinson-Building",
          "Belfast CSB": "Belfast-Computer-Science-Building"}

BANDS = {  # name: (lo, hi) MHz
    "VHF High base": (165.0, 168.3), "VHF High mobile": (169.8, 173.1),
    "VHF Low base": (85.0, 87.25), "VHF Low mobile": (71.5, 77.5),
    "VHF Mid": (158.5, 164.7), "PMR446": (446.0, 446.2), "UHF 425-470": (425.0, 470.0),
}

# Active groups seen in the occupancy analysis (MHz, bin edges at 122 kHz)
CLUSTERS = [
    ("Belfast CSB", "VHF High base group A", 165.24, 165.73),
    ("Belfast CSB", "VHF High base group B", 165.98, 166.47),
    ("Belfast CSB", "VHF High mobile group A (A + 4.8)", 170.04, 170.53),
    ("Belfast CSB", "VHF High mobile group B (B + 4.8)", 170.78, 171.27),
    ("Belfast CSB", "VHF Low base group", 85.61, 86.10),
    ("Belfast CSB", "VHF Low mobile group (base - 13.5)", 72.11, 72.72),
    ("Bristol M Shed", "VHF High base group", 166.10, 166.47),
    ("Bristol M Shed", "VHF High base small group", 166.71, 167.20),
]


def parse_coord(v):
    """Decimal degrees, or DMS like 54N35'05" / 5W56'12" / '54 35 05 N'."""
    if pd.isna(v):
        return math.nan
    s = str(v).strip()
    try:
        return float(s)
    except ValueError:
        pass
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", s)]
    if not nums:
        return math.nan
    d = nums[0] + (nums[1] / 60 if len(nums) > 1 else 0) + (nums[2] / 3600 if len(nums) > 2 else 0)
    return -d if re.search(r"[SW]", s, re.I) or s.startswith("-") else d


def parse_freq_mhz(v):
    s = str(v).replace(",", "").strip()
    m = re.search(r"([\d.]+)\s*(GHz|MHz|kHz)?", s, re.I)
    if not m:
        return math.nan
    x = float(m.group(1)); u = (m.group(2) or "MHz").lower()
    return x * 1000 if u == "ghz" else x / 1000 if u == "khz" else x


def km(a, b, c, d):
    r = math.radians
    h = math.sin(r(c - a) / 2) ** 2 + math.cos(r(a)) * math.cos(r(c)) * math.sin(r(d - b) / 2) ** 2
    return 2 * 6371 * math.asin(math.sqrt(h))


def pos_from_h5(name):
    """Read a node's latitude/longitude from the header of one of its HDF5 files."""
    try:
        import glob, h5py
        root = "/mnt/Storageserver/Data/Mission-Manager-Server/Default_sweep_mission/continuous_data/" + FOLDER[name]
        fn = sorted(glob.glob(f"{root}/2026/*/*/sweep_sweepdata_*.h5"))[0]
        with h5py.File(fn, "r") as f:
            return float(f.attrs["node_latitude"]), float(f.attrs["node_longitude"])
    except Exception as e:
        print(f"[warn] could not read {name} position from HDF5:", e)
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wtr", default="WTR.csv")
    ap.add_argument("--radius", type=float, default=25.0, help="km around each node")
    ap.add_argument("--belfast", default=None, help="lat,lon if not readable from HDF5")
    ap.add_argument("--out", default="wtr_check")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    if not os.path.exists(a.wtr):
        print("Downloading", URL)
        urllib.request.urlretrieve(URL, a.wtr)
    for n in NODES:
        if NODES[n] is None:
            NODES[n] = pos_from_h5(n)
    if a.belfast:
        NODES["Belfast CSB"] = tuple(map(float, a.belfast.split(",")))
    for n in [k for k, v in NODES.items() if v is None]:
        print(f"[warn] skipping {n}: no position"); NODES.pop(n)
    print("Node positions:", NODES)

    df = pd.read_csv(a.wtr, dtype=str, encoding="latin-1", on_bad_lines="skip")
    df.columns = [c.strip() for c in df.columns]
    print("WTR rows:", len(df), "| columns:", list(df.columns)[:30])
    def col(*names, required=True):
        for c in df.columns:
            if any(n.lower() in c.lower() for n in names):
                return c
        if required:
            raise SystemExit(f"No column matching {names}")
        return None

    def dms(prefix):  # new register layout: SID_LAT_N_S, SID_LAT_DEG, SID_LAT_MIN, SID_LAT_SEC
        h, d, m_, s_ = (df[f"{prefix}_{k}"] for k in (("N_S" if "LAT" in prefix else "E_W"), "DEG", "MIN", "SEC"))
        v = pd.to_numeric(d, errors="coerce") + pd.to_numeric(m_, errors="coerce") / 60 + pd.to_numeric(s_, errors="coerce") / 3600
        return v.where(~h.fillna("").str.strip().str.upper().isin(["S", "W"]), -v)

    if "SID_LAT_DEG" in df.columns:                       # current WTR layout (Frequency in Hz)
        df["lat"], df["lon"] = dms("SID_LAT"), dms("SID_LONG")
        c_f = col("frequency (hz)")
        df["f_mhz"] = pd.to_numeric(df[c_f].str.replace(",", ""), errors="coerce") / 1e6
    else:                                                 # older layout (Freq like "165.48750 MHz")
        df["lat"], df["lon"] = df[col("latit")].map(parse_coord), df[col("longit")].map(parse_coord)
        df["f_mhz"] = df[col("freq")].map(parse_freq_mhz)
    c_lic = col("licensee", required=False) or col("licence number", "license number", "lic no")
    c_prod = col("product", required=False) or col("station type", required=False)
    c_txrx = col("tx rx", "txrx", "tx_rx", required=False) or col("station type", required=False)
    for c in (c_prod, c_txrx):
        if c is None:
            pass
    if c_prod is None: df["product"] = ""; c_prod = "product"
    if c_txrx is None: df["txrx"] = ""; c_txrx = "txrx"
    extra = [c for c in df.columns if c.lower().startswith(("channel width", "antenna erp", "antenna height", "height above", "ngr", "antenna location"))]
    print("Using: licence =", c_lic, "| type =", c_prod, "| freq rows parsed:", int(df.f_mhz.notna().sum()),
          "| positions parsed:", int(df.lat.notna().sum()))

    rows = []
    for node, pos in NODES.items():
        if not pos:
            continue
        for band, (lo, hi) in BANDS.items():
            sub = df[(df.f_mhz >= lo) & (df.f_mhz <= hi)].copy()
            sub["dist_km"] = [km(pos[0], pos[1], la, lo_) if not (math.isnan(la) or math.isnan(lo_)) else math.nan
                              for la, lo_ in zip(sub.lat, sub.lon)]
            sub = sub[sub.dist_km <= a.radius]
            sub.insert(0, "band", band); sub.insert(0, "node", node)
            rows.append(sub)
    near = pd.concat(rows, ignore_index=True)
    keep = list(dict.fromkeys(["node", "band", "f_mhz", c_lic, c_prod, c_txrx, "dist_km"] + extra))
    near = near[keep].sort_values(["node", "band", "f_mhz"])
    near.to_csv(os.path.join(a.out, "wtr_near_nodes.csv"), index=False)

    counts = (near.groupby(["band", "node"])
              .agg(assignments=("f_mhz", "size"), licences=(c_lic, "nunique"),
                   frequencies=("f_mhz", "nunique")).reset_index())
    counts.to_csv(os.path.join(a.out, "wtr_band_counts.csv"), index=False)
    print("\n=== Licences within %.0f km, per band ===" % a.radius)
    print(counts.to_string(index=False))

    m = []
    for node, name, lo, hi in CLUSTERS:
        g = near[(near.node == node) & (near.f_mhz >= lo) & (near.f_mhz <= hi)]
        for _, r in g.iterrows():
            m.append(dict(node=node, group=name, f_mhz=round(r.f_mhz, 5), licence=r[c_lic], type=r[c_prod],
                          dist_km=round(r.dist_km, 1), **{k: r[k] for k in extra[:3]}))
        if g.empty:
            m.append(dict(node=node, group=name, licence="(no licence within radius)"))
    mm = pd.DataFrame(m)
    mm.to_csv(os.path.join(a.out, "wtr_cluster_matches.csv"), index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 45); pd.set_option("display.max_rows", 300)
    print("\n=== Licences inside each active group ===")
    print(mm.to_string(index=False))
    print("\nSaved in ./%s/" % a.out)


if __name__ == "__main__":
    main()
