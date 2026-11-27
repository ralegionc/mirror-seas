"""Invertebrate body size from WoRMS "Body size" attributes (round 2, item 4).

For each invertebrate species name, look up its AphiaID (following to the accepted
name) and collect every "Body size" attribute with its unit and the measured dimension
(when WoRMS gives one). Cached. Only species names are sent.
Output: data/derived/worms_sizes.csv (one row per attribute)
"""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/worms_cache.json"
API = "https://www.marinespecies.org/rest"


def get(url):
    for k in range(4):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200:
                return r.json()
            if r.status_code == 204:
                return None
        except (requests.RequestException, ValueError):
            pass
        time.sleep(2 ** k)
    return None


def one(name):
    recs = get(f"{API}/AphiaRecordsByName/{quote(name)}?like=false&marine_only=false")
    if not recs:
        return name, {"aphia": None, "attrs": []}
    rec = next((r for r in recs if r.get("status") == "accepted"), recs[0])
    aid = rec.get("valid_AphiaID") or rec.get("AphiaID")
    attrs = get(f"{API}/AphiaAttributesByAphiaID/{aid}?include_inherited=false") or []
    out = []
    for a in attrs:
        if a.get("measurementType") != "Body size":
            continue
        row = {"value": a.get("measurementValue"), "reference": a.get("reference"), "unit": None, "dimension": None}
        for c in a.get("children") or []:
            t = c.get("measurementType", "").lower()
            if t == "unit":
                row["unit"] = c.get("measurementValue")
            elif "dimension" in t or "type" in t or "measurement" in t:
                row["dimension"] = c.get("measurementValue")
            for cc in c.get("children") or []:
                tt = cc.get("measurementType", "").lower()
                if tt == "unit":
                    row["unit"] = row["unit"] or cc.get("measurementValue")
        out.append(row)
    return name, {"aphia": aid, "valid_name": rec.get("valid_name"), "attrs": out}


def main():
    mem = pd.read_csv(ROOT / "data/derived/members.csv")
    names = sorted(set(mem.loc[mem["db"] == "slb", "name"]))
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    todo = [n for n in names if n not in cache]
    with ThreadPoolExecutor(4) as ex:
        for n, v in ex.map(one, todo):
            cache[n] = v
            CACHE.write_text(json.dumps(cache, indent=0))
    rows = []
    for n in names:
        for a in cache.get(n, {}).get("attrs", []):
            rows.append(dict(name=n, aphia=cache[n]["aphia"], **a))
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "data/derived/worms_sizes.csv", index=False)
    print(len(names), "names;", df["name"].nunique() if len(df) else 0, "with a body size")


if __name__ == "__main__":
    main()
