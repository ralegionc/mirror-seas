"""Resolve every species named in data/pairs_curated.csv to a FishBase (fishes) or
SeaLifeBase (invertebrates) SpecCode, following synonyms, and record which ocean it
lives in from its FAO areas.

FAO areas: 77 Pacific Eastern Central, 87 Pacific Southeast, 67 Pacific NE;
31 Atlantic Western Central, 41 Atlantic SW, 21 Atlantic NW;
34 Atlantic Eastern Central, 47 Atlantic SE, 37 Mediterranean, 27 Atlantic NE;
61/71/81/51/57 Indo-West Pacific.

Output: data/derived/species_resolved.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
OUT = ROOT / "data/derived/species_resolved.csv"

EPAC = {77, 87, 67}
WATL = {31, 41, 21}
EATL = {34, 47, 37, 27}
IWP = {51, 57, 61, 71, 81}

# Names in the source table that FishBase/SeaLifeBase hold under another spelling or
# genus. Each was checked by hand against WoRMS/FishBase.
ALIAS = {
    "Penaeus vannamei": "Litopenaeus vannamei",
    "Penaeus setiferus": "Litopenaeus setiferus",
    "Penaeus duorarum": "Farfantepenaeus duorarum",
    "Penaeus paulensis": "Farfantepenaeus paulensis",
    "Strombus peruvianus": "Lobatus peruvianus",
    "Strombus raninus": "Lobatus raninus",
    "Strombus gracilior": "Strombus gracilior",
    "Meoma ventricosa grandis": "Meoma grandis",
    "Minuca vocator": "Minuca vocator",
    "Eucidaris thouarsii": "Eucidaris thouarsii",
}


def load(db):
    sp = pd.read_parquet(RAW / db / "species.parquet")
    syn = pd.read_parquet(RAW / db / "synonyms.parquet")
    fao = pd.read_parquet(RAW / db / "faoareas.parquet")
    sp["name"] = sp["Genus"].str.strip() + " " + sp["Species"].str.strip()
    syn["name"] = syn["SynGenus"].str.strip() + " " + syn["SynSpecies"].str.strip()
    return sp, syn, fao


def resolve_one(name, sp, syn):
    n = ALIAS.get(name, name)
    parts = n.split()
    n2 = " ".join(parts[:2])
    hit = sp[sp["name"] == n2]
    if len(hit):
        return int(hit["SpecCode"].iloc[0]), n2, "accepted"
    s = syn[syn["name"] == n2]
    if len(s):
        code = int(s["SpecCode"].mode().iloc[0])
        acc = sp.loc[sp["SpecCode"] == code, "name"]
        return code, (acc.iloc[0] if len(acc) else n2), "synonym"
    return None, n2, "missing"


def ocean_of(codes, fao):
    a = set(fao.loc[fao["SpecCode"].isin(codes), "AreaCode"].dropna().astype(int))
    tags = []
    if a & EPAC:
        tags.append("EP")
    if a & WATL:
        tags.append("WA")
    if a & EATL:
        tags.append("EA")
    if a & IWP:
        tags.append("IWP")
    return "+".join(tags)


def main():
    pairs = pd.read_csv(ROOT / "data/pairs_curated.csv")
    dbs = {"fb": load("fb"), "slb": load("slb")}
    rows = []
    for _, p in pairs.iterrows():
        db = "fb" if p["group"] == "Fishes" else "slb"
        sp, syn, fao = dbs[db]
        for side in ("a", "b"):
            for name in p[f"taxa_{side}"].split(";"):
                name = name.strip()
                code, acc, how = resolve_one(name, sp, syn)
                rows.append(dict(pair_id=p["pair_id"], group=p["group"], side=side, name=name,
                                 db=db, SpecCode=code, accepted=acc, how=how,
                                 fao=ocean_of([code], fao) if code else ""))
    df = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    print(df["how"].value_counts())
    print(df[df["how"] == "missing"][["pair_id", "name"]].to_string())


if __name__ == "__main__":
    main()
