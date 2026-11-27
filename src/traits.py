"""Per-species traits and per-pair log ratios (Pacific / Atlantic).

Fishes (FishBase v25.04):
  lmax        estimate.MaxLengthTL: maximum length converted to total length by FishBase,
              so pairs recorded as SL and TL compare on one scale
  lcommon     species.CommonLength, only when both twins use the same length type
  temp_pref   estimate.TempPrefMean (AquaMaps preferred temperature, deg C)
  body_depth  morphmet BD / SL     } landmark measurements taken from the FishBase
  head_len    morphmet HL / SL     } reference photo of each species; median across
  eye_diam    morphmet ED / SL     } photos where there is more than one
  caudal_ar   morphmet AspectRatio }
Invertebrates (SeaLifeBase v25.04):
  lmax        species.Length, only when both twins use the same length type

Clade sides: mean of log values over members that live in the target ocean.
Outputs: data/derived/species_traits.csv, data/derived/pair_traits.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"

LOG_TRAITS = ["lmax", "lcommon", "body_depth", "head_len", "eye_diam", "caudal_ar", "gbif_records", "gbif_americas"]
DIFF_TRAITS = ["temp_pref"]


def species_traits(mem):
    out = []
    fb_sp = pd.read_parquet(RAW / "fb/species.parquet")
    fb_est = pd.read_parquet(RAW / "fb/estimate.parquet")
    mm = pd.read_parquet(RAW / "fb/morphmet.parquet")
    mm = mm[(mm["Doubtful"] != 1) & (mm["SL"] > 0)].copy()
    mm["body_depth"] = mm["BD"] / mm["SL"]
    mm["head_len"] = mm["HL"] / mm["SL"]
    mm["eye_diam"] = mm["ED"] / mm["SL"]
    mm["caudal_ar"] = mm["AspectRatio"]
    shape = mm.groupby("Speccode")[["body_depth", "head_len", "eye_diam", "caudal_ar"]].median()
    slb_sp = pd.read_parquet(RAW / "slb/species.parquet")

    for _, m in mem.drop_duplicates(["accepted", "db"]).iterrows():
        if pd.isna(m["SpecCode"]):
            out.append(dict(accepted=m["accepted"], db=m["db"]))
            continue
        c = int(m["SpecCode"])
        row = dict(accepted=m["accepted"], db=m["db"], SpecCode=c)
        if m["db"] == "fb":
            e = fb_est[fb_est["SpecCode"] == c]
            s = fb_sp[fb_sp["SpecCode"] == c]
            if len(e):
                row["lmax"] = e["MaxLengthTL"].iloc[0]
                row["temp_pref"] = e["TempPrefMean"].iloc[0]
            if len(s):
                row["lcommon"] = s["CommonLength"].iloc[0]
                row["lcommon_type"] = s["LTypeComM"].iloc[0]
                row["lmax_raw"] = s["Length"].iloc[0]
                row["lmax_raw_type"] = s["LTypeMaxM"].iloc[0]
            if c in shape.index:
                for k, v in shape.loc[c].items():
                    row[k] = v
        else:
            s = slb_sp[slb_sp["SpecCode"] == c]
            if len(s):
                row["lmax"] = s["Length"].iloc[0]
                row["lmax_type"] = s["LTypeMaxM"].iloc[0]
        out.append(row)
    st = pd.DataFrame(out)
    for k in ["lmax", "lcommon", "temp_pref", "body_depth", "head_len", "eye_diam", "caudal_ar"]:
        if k in st:
            st[k] = pd.to_numeric(st[k], errors="coerce")
            if k != "temp_pref":
                st.loc[st[k] <= 0, k] = np.nan
    return st


def side_value(sub, trait):
    v = sub[trait].dropna()
    if trait in LOG_TRAITS:
        v = v[v > 0]
    if not len(v):
        return np.nan
    if trait in LOG_TRAITS:
        return float(np.exp(np.log(v).mean()))
    return float(v.mean())


def side_type(sub, col):
    t = sub[col].dropna().unique() if col in sub else []
    return t[0] if len(t) == 1 else (None if len(t) == 0 else "mixed")


def main():
    pairs = pd.read_csv(ROOT / "data/derived/pairs_sided.csv")
    mem = pd.read_csv(ROOT / "data/derived/members.csv")
    st = species_traits(mem)
    gb = pd.read_csv(ROOT / "data/derived/gbif_counts.csv")
    st = st.merge(gb[["accepted", "gbif_records"]], on="accepted", how="left")
    geo = ROOT / "data/raw/gbif_geo_cache.json"
    if geo.exists():  # written by side_check.py (records inside the tropical-Americas box)
        import json
        g = json.loads(geo.read_text())
        st["gbif_americas"] = st["accepted"].map(lambda n: g.get(n, {}).get("box"))
    else:
        st["gbif_americas"] = np.nan
    st.to_csv(ROOT / "data/derived/species_traits.csv", index=False)

    m = mem[mem["use"]].merge(st.drop(columns=["SpecCode"]), on=["accepted", "db"], how="left")
    rows = []
    for _, p in pairs[pairs["status"] == "ok"].iterrows():
        r = dict(pair_id=p["pair_id"], group=p["group"], pacific=p["pacific_taxa"],
                 atlantic=p["atlantic_taxa"], mean_div=p["mean_div"],
                 east_atlantic_only=p["east_atlantic_only"])
        P = m[(m["pair_id"] == p["pair_id"]) & (m["ocean"] == "Pacific")]
        A = m[(m["pair_id"] == p["pair_id"]) & (m["ocean"] == "Atlantic")]
        for t in LOG_TRAITS + DIFF_TRAITS:
            vp, va = side_value(P, t), side_value(A, t)
            r[f"{t}_P"], r[f"{t}_A"] = vp, va
        # length-type guards
        if p["group"] == "Fishes":
            tp, ta = side_type(P, "lcommon_type"), side_type(A, "lcommon_type")
            if tp is None or ta is None or tp != ta or "mixed" in (tp, ta):
                r["lcommon_P"] = r["lcommon_A"] = np.nan
        else:
            tp, ta = side_type(P, "lmax_type"), side_type(A, "lmax_type")
            r["lmax_type"] = f"{tp}|{ta}"
            # SeaLifeBase leaves many types blank; accept blank-vs-blank and same-type,
            # reject a known mismatch (e.g. shell length vs width)
            if tp is not None and ta is not None and tp != ta:
                r["lmax_P"] = r["lmax_A"] = np.nan
            if (tp is None) != (ta is None):
                r["lmax_P"] = r["lmax_A"] = np.nan
        for t in LOG_TRAITS:
            r[f"{t}_lr"] = np.log(r[f"{t}_P"] / r[f"{t}_A"]) if r[f"{t}_P"] > 0 and r[f"{t}_A"] > 0 else np.nan
        r["temp_pref_d"] = r["temp_pref_P"] - r["temp_pref_A"]
        rows.append(r)
    pt = pd.DataFrame(rows)
    pt.to_csv(ROOT / "data/derived/pair_traits.csv", index=False)
    cov = pt.groupby("group")[[f"{t}_lr" for t in LOG_TRAITS] + ["temp_pref_d"]].count()
    print(cov.to_string())


if __name__ == "__main__":
    main()
