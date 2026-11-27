"""Post-hoc known-answer check (added after the pre-registered H0 failed; see README).

For each fish species, the share of its GBIF records in the tropical Americas that fall
inside an eastern Pacific polygon (the polygon's eastern edge runs down the land of the
isthmus, so no Caribbean water is inside it). If the sides are right, the Pacific twin
has the higher share in every pair. This uses GBIF coordinates only, so it is
independent of the FishBase FAO areas the sides were set from.

Output: data/derived/side_check.csv
"""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from gbif_counts import API, get

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/gbif_geo_cache.json"

# counter-clockwise WKT rings (GBIF wants anticlockwise exterior rings)
EP = ("POLYGON((-130 -45,-70 -45,-75 -15,-77 -5,-76 2,-77 7,-78.5 8.4,-79.5 8.9,-80.5 8.5,"
      "-82.5 8.7,-84.2 10.2,-85.5 11.2,-87 12.8,-89 13.8,-91 14.5,-94 16.2,-96 16.8,"
      "-100 19,-105 22,-109 27,-114 33,-130 33,-130 -45))")
BOX = "POLYGON((-130 -45,-25 -45,-25 33,-130 33,-130 -45))"


def main():
    gb = pd.read_csv(ROOT / "data/derived/gbif_counts.csv")
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}

    def one(row):
        key = int(row.gbif_key)
        ep = get(f"{API}/occurrence/search", {"taxonKey": key, "geometry": EP, "limit": 0})["count"]
        bx = get(f"{API}/occurrence/search", {"taxonKey": key, "geometry": BOX, "limit": 0})["count"]
        return row.accepted, {"ep": ep, "box": bx}

    todo = [r for r in gb.dropna(subset=["gbif_key"]).itertuples() if r.accepted not in cache]
    with ThreadPoolExecutor(4) as ex:
        for n, v in ex.map(one, todo):
            cache[n] = v
            CACHE.write_text(json.dumps(cache, indent=0))

    mem = pd.read_csv(ROOT / "data/derived/members.csv")
    mem = mem[(mem["db"] == "fb") & mem["use"]].copy()
    mem["ep"] = mem["accepted"].map(lambda n: cache.get(n, {}).get("ep"))
    mem["box"] = mem["accepted"].map(lambda n: cache.get(n, {}).get("box"))
    side = mem.groupby(["pair_id", "ocean"])[["ep", "box"]].sum().reset_index()
    side["share_ep"] = side["ep"] / side["box"].where(side["box"] > 0)
    wide = side.pivot(index="pair_id", columns="ocean", values="share_ep")
    wide.columns = [f"share_ep_{c}" for c in wide.columns]
    wide["correct"] = wide["share_ep_Pacific"] > wide["share_ep_Atlantic"]
    wide.to_csv(ROOT / "data/derived/side_check.csv")
    ok = wide.dropna()
    print(f"Pacific twin has more eastern-Pacific records in {ok['correct'].sum()} of {len(ok)} pairs")
    print(ok.round(3).to_string())


if __name__ == "__main__":
    main()
