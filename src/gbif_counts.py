"""Number of GBIF occurrence records per species: a proxy for how many individuals have
been caught, measured and catalogued. Maximum length is the largest of all those
measurements, so better-sampled species get larger maxima for free.

Only species names are sent to GBIF. Results are cached.
Output: data/derived/gbif_counts.csv
"""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/gbif_cache.json"
OUT = ROOT / "data/derived/gbif_counts.csv"
API = "https://api.gbif.org/v1"


def get(url, params):
    for k in range(5):
        try:
            r = requests.get(url, params=params, timeout=30)
            if r.status_code == 200:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(2 ** k)
    raise RuntimeError(url)


def main():
    mem = pd.read_csv(ROOT / "data/derived/members.csv")
    # the pre-registered sampling test (H2) is for fishes only
    names = sorted(set(mem.loc[mem["db"] == "fb", "accepted"].dropna()))
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}

    def one(n):
        m = get(f"{API}/species/match", {"name": n, "strict": "true"})
        key = m.get("usageKey") if m.get("matchType") in ("EXACT", "FUZZY") else None
        if m.get("acceptedUsageKey"):
            key = m["acceptedUsageKey"]
        cnt = None
        if key:
            c = get(f"{API}/occurrence/search", {"taxonKey": key, "limit": 0})
            cnt = c.get("count")
        return n, {"key": key, "count": cnt, "match": m.get("matchType")}

    todo = [n for n in names if n not in cache]
    with ThreadPoolExecutor(4) as ex:
        for n, v in ex.map(one, todo):
            cache[n] = v
            CACHE.write_text(json.dumps(cache, indent=0))
    df = pd.DataFrame([dict(accepted=k, gbif_key=v["key"], gbif_records=v["count"]) for k, v in cache.items()
                       if k in names])
    df.to_csv(OUT, index=False)
    print(len(df), "species;", df["gbif_records"].isna().sum(), "without a GBIF match")


if __name__ == "__main__":
    main()
