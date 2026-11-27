"""Decide which side of each pair is Pacific and which is Atlantic.

The O'Dea table lists pairs in no fixed order, so the side is set from FAO areas
(FishBase / SeaLifeBase) with hand overrides where the database distribution is
missing or sloppy. Every override is listed here with its reason.

Within a clade side (several species), only members that live in the target ocean
are kept for trait means (EP for the Pacific side, WA for the Atlantic side), so an
Indo-Pacific or east Atlantic relative does not stand in for the geminate.

Output: data/derived/pairs_sided.csv, data/derived/members.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

# pair_id -> which listed side ('a' or 'b') is the eastern Pacific one.
# Used when FAO areas are missing or put both sides in both oceans.
PACIFIC_OVERRIDE = {
    "F04": "b",  # Balistes polylepis is EP; B. capriscus is Atlantic (FB lists a stray EP record)
    "F08": "b",  # M. dorsalis EP
    "F10": "a",  # Plectrypops lima is the Indo-Pacific/EP member; P. retrospinis Caribbean
    "F56": "b",  # Leptophilypnus panamensis: Pacific slope freshwater (no FAO marine area)
    "G02": "b",  # Conus purpurascens EP
    "G06": "a",  # E. apicina, E. paytensis EP; E. riisei Caribbean
    "G07": "a",  # E. aspera group EP; E. interrupta Caribbean
    "G08": "a",  # E. modesta, E. conspersa EP; E. ziczac Caribbean
    "G09": "a",  # Bulla gouldiana, B. punctulata EP; B. mabillei is east Atlantic / Cape Verde
    "G10": "a",  # Nerita scabricosta EP
    "G12": "a",  # Nerita funiculata EP
    "G13": "a",  # Littoraria rosewateri EP
    "G14": "b",  # L. nebulosa Atlantic; L. varia, L. zebra EP; L. irrorata, L. variegata Atlantic -> clade mixed, see MIXED
    "G15": "a",  # Crepidula incurva EP
    "G21": "a",  # Tegula corteziana Gulf of California (EP)
    "B01": "a",  # Dallocardia senticosa EP
    "B02": "b",  # Arcopsis solida EP, A. adamsi Atlantic
    "B03": "b",  # Barbatia reeveana EP, B. candida Atlantic
    "B04": "a",  # Barbatia illota EP, B. tenera Atlantic
    "B05": "b",  # Phlogocardia belcheri EP
    "B06": "b",  # Laevicardium elenense EP
    "B07": "a",  # Papyridea aspersa EP
    "B08": "b",  # Anadara nux EP, A. chemnitzii Atlantic
    "B09": "b",  # Apiocardia obovalis, Trigoniocardia granifera EP
    "B10": "a",  # Arca mutabilis EP, A. imbricata Atlantic
    "B11": "a",  # Brachidontes semilaevis EP
    "B12": "a",  # Brachidontes adamsianus EP
    "E01": "b",  # Mellita notabilis, M. kanakoffi EP
    "E02": "a",  # M. longifissa, M. grantii EP
    "E03": "a",  # Meoma grandis EP
    "E09": "a",  # Arbacia spatuligera EP (Chile/Peru); A. lixula east Atlantic
    "E10": "a",  # Lytechinus semituberculatus EP (Galapagos)
    "C01": "a",  # Chthamalus mexicanus EP
    "C03": "a",  # Callinectes toxotes EP
    "C04": "a",  # Euraphia eastropacensis EP
    "C08": "a",  # Sesarma rhizophorae EP
    "C10": "a",  # Alpheus antepenultimus EP, A. chacei Caribbean
    "C11": "a",  # Sesarma sulcatum, S. aequatoriale EP
    "C12": "a",  # Alpheus rostratus EP
    "C13": "a",  # Petrolisthes glasselli EP
    "C14": "a",  # Alpheus colombiensis EP
    "C18": "a",  # Alpheus millsae EP
    "C20": "a",  # Alpheus panamensis EP
    "C22": "a",  # Synalpheus digueti EP
    "C24": "a",  # Xiphopenaeus riveti EP
    "C25": "a",  # Petrolisthes haigae, P. hirtispinosus EP
    "C27": "a",  # Litopenaeus vannamei EP
    "C29": "a",  # Alpheus umbo EP
    "C30": "a",  # Alpheus saxidomus EP
    "C33": "a",  # Emerita rathbunae EP
    "C34": "a",  # Alpheus naos, A. aequus EP
    "C36": "a",  # Austinixa felipensis EP
    "C37": "a",  # Synalpheus bannerorum EP
}

# Pairs dropped from every test, with the reason.
DROP = {
    "F50": "both Strongylura scapularis and S. fluviatilis are eastern Pacific in FishBase; table entry cannot be sided",
    "G14": "Littoraria clade sides mix Pacific and Atlantic species",
    "E03": "subspecies pair; SeaLifeBase holds one record for both",
    "B12": "Atlantic member duplicates B11 at species level",
}

# Atlantic member lives only in the eastern Atlantic, not the Caribbean.
EAST_ATLANTIC_ONLY = {"F03", "F06", "E09", "G09"}


def main():
    pairs = pd.read_csv(ROOT / "data/pairs_curated.csv")
    res = pd.read_csv(ROOT / "data/derived/species_resolved.csv")
    out = []
    for _, p in pairs.iterrows():
        pid = p["pair_id"]
        r = res[res["pair_id"] == pid]
        conspecific = str(p["note"]).startswith("conspecific")
        if pid in PACIFIC_OVERRIDE:
            pac, how = PACIFIC_OVERRIDE[pid], "override"
        else:
            def score(side):
                f = r[r["side"] == side]["fao"].fillna("")
                return sum(("EP" in x) - ("WA" in x) - ("EA" in x) for x in f) / max(len(f), 1)
            sa, sb = score("a"), score("b")
            pac = "a" if sa > sb else "b" if sb > sa else None
            how = "fao" if pac else "unresolved"
        status = "conspecific" if conspecific else ("drop" if pid in DROP else ("ok" if pac else "unresolved"))
        out.append(dict(pair_id=pid, group=p["group"], pacific_side=pac, side_how=how,
                        pacific_taxa=p[f"taxa_{pac}"] if pac else None,
                        atlantic_taxa=p[f"taxa_{'b' if pac == 'a' else 'a'}"] if pac else None,
                        mean_div=p["mean_div"], source=p["source"], status=status,
                        drop_reason=DROP.get(pid, ""),
                        east_atlantic_only=pid in EAST_ATLANTIC_ONLY))
    df = pd.DataFrame(out)
    df.to_csv(ROOT / "data/derived/pairs_sided.csv", index=False)

    # members table: one row per species per ocean side, with a flag for whether it
    # lives in the target ocean
    mem = []
    for _, s in df[df["status"] == "ok"].iterrows():
        r = res[res["pair_id"] == s["pair_id"]]
        for _, m in r.iterrows():
            ocean = "Pacific" if m["side"] == s["pacific_side"] else "Atlantic"
            fao = str(m["fao"]) if pd.notna(m["fao"]) else ""
            target = "EP" if ocean == "Pacific" else "WA"
            in_target = (target in fao) or fao == ""
            mem.append(dict(pair_id=s["pair_id"], group=s["group"], ocean=ocean, name=m["name"],
                            accepted=m["accepted"], db=m["db"], SpecCode=m["SpecCode"],
                            fao=fao, in_target=in_target))
    mem = pd.DataFrame(mem)
    # if no member of a side is in the target ocean (e.g. east Atlantic only), keep all
    keep = mem.groupby(["pair_id", "ocean"])["in_target"].transform("any")
    mem["use"] = mem["in_target"] | ~keep
    mem.to_csv(ROOT / "data/derived/members.csv", index=False)
    print(df["status"].value_counts())
    print(df.groupby(["group", "status"]).size().unstack(fill_value=0))
    # sanity: Pacific-side species flagged as Atlantic-only by FAO, and vice versa
    bad = mem[(mem["fao"] != "") & ~mem["in_target"]]
    print("members outside target ocean (dropped from means unless sole member):")
    print(bad[["pair_id", "ocean", "accepted", "fao", "use"]].to_string())


if __name__ == "__main__":
    main()
