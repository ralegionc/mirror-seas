"""Round 2, R2-H0: do Pacific twins actually live in greener water?

1. Download 2012-2013 monthly MODIS-Aqua chlorophyll (ERDDAP erdMH1chlamday) at a
   0.5 degree stride over the tropical Americas and average it (geometric mean, since
   chlorophyll is log-normal).
2. Pull up to 600 GBIF occurrence coordinates per fish species inside the same box.
3. Read chlorophyll at each point (nearest valid ocean cell within 1 degree); species
   value = median over its points.
Outputs: data/raw/chl_2012_2013.nc, data/raw/gbif_points/<key>.json,
         data/derived/species_chl.csv
"""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import xarray as xr

from gbif_counts import API, get

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
NC = RAW / "chl_2012_2013.nc"
PTS = RAW / "gbif_points"
LAT = (-45, 33)
LON = (-130, -25)
URL = ("https://coastwatch.pfeg.noaa.gov/erddap/griddap/erdMH1chlamday.nc?chlorophyll"
       "[(2012-01-16T00:00:00Z):1:(2013-12-16T00:00:00Z)][({lat1}):12:({lat0})][({lon0}):12:({lon1})]")


def grid():
    if not NC.exists():
        u = URL.format(lat0=LAT[0], lat1=LAT[1], lon0=LON[0], lon1=LON[1])
        r = requests.get(u, timeout=600)
        r.raise_for_status()
        NC.write_bytes(r.content)
    ds = xr.open_dataset(NC)
    c = ds["chlorophyll"].where(ds["chlorophyll"] > 0)
    g = np.exp(np.log(c).mean("time", skipna=True))
    return g.load()


def points(key):
    f = PTS / f"{key}.json"
    if f.exists():
        return json.loads(f.read_text())
    wkt = f"POLYGON(({LON[0]} {LAT[0]},{LON[1]} {LAT[0]},{LON[1]} {LAT[1]},{LON[0]} {LAT[1]},{LON[0]} {LAT[0]}))"
    pts = []
    for off in (0, 300):
        d = get(f"{API}/occurrence/search", {"taxonKey": key, "geometry": wkt, "hasCoordinate": "true",
                                            "hasGeospatialIssue": "false", "limit": 300, "offset": off})
        pts += [(r["decimalLatitude"], r["decimalLongitude"]) for r in d.get("results", [])
                if "decimalLatitude" in r]
        if d.get("endOfRecords", True):
            break
    f.write_text(json.dumps(pts))
    return pts


def sample(g, pts):
    lats, lons = g["latitude"].values, g["longitude"].values
    vals = g.values
    out = []
    for la, lo in pts:
        i = np.abs(lats - la).argmin()
        j = np.abs(lons - lo).argmin()
        v = vals[i, j]
        if np.isnan(v):
            # nearest valid cell within 1 degree (2 cells at 0.5 deg)
            best, bd = np.nan, 9e9
            for di in range(-2, 3):
                for dj in range(-2, 3):
                    ii, jj = i + di, j + dj
                    if 0 <= ii < len(lats) and 0 <= jj < len(lons) and not np.isnan(vals[ii, jj]):
                        d = di * di + dj * dj
                        if d < bd:
                            best, bd = vals[ii, jj], d
            v = best
        if not np.isnan(v):
            out.append(float(v))
    return out


def main():
    PTS.mkdir(parents=True, exist_ok=True)
    g = grid()
    gb = pd.read_csv(ROOT / "data/derived/gbif_counts.csv").dropna(subset=["gbif_key"])
    keys = {r.accepted: int(r.gbif_key) for r in gb.itertuples()}
    with ThreadPoolExecutor(4) as ex:
        allpts = dict(zip(keys, ex.map(points, keys.values())))
    rows = []
    for name, pts in allpts.items():
        v = sample(g, pts)
        rows.append(dict(accepted=name, n_points=len(pts), n_valid=len(v),
                         chl_median=float(np.median(v)) if v else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "data/derived/species_chl.csv", index=False)
    print(df.describe().to_string())


if __name__ == "__main__":
    main()
