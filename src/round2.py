"""Round 2 tests (PREREGISTRATION_ROUND2.md): R2-H0..R2-H4.
Output: results/round2.json, data/derived/round2_eggs.csv, data/derived/round2_invert.csv,
        data/derived/round2_congeners.csv
"""
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from analyze import ols_intercept, sign_test

ROOT = Path(__file__).resolve().parents[1]
RAW, DER, LIT = ROOT / "data/raw", ROOT / "data/derived", ROOT / "data/lit"

EP, WA = {77, 87, 67}, {31, 41, 21}
IWP, EA = {51, 57, 61, 71, 81}, {34, 47, 37, 27}

# McAlister & Moran 2012 PLoS ONE table 1, egg volume (nl)
MCALISTER = {"Echinometra lucunter": 0.31, "Echinometra vanbrunti": 0.17,
             "Eucidaris tribuloides": 0.43, "Eucidaris thouarsii": 0.40,
             "Diadema antillarum": 0.18, "Diadema mexicanum": 0.16}
# name spellings in Robertson & Collin's table that differ from FishBase
RC_FIX = {"Microspathadon bairdii": "Microspathodon bairdii",
          "Acanthemblamaria rivasi": "Acanthemblemaria rivasi",
          "Acanthemblamaria handcocki": "Acanthemblemaria hancocki"}


# ---------------------------------------------------------------- egg sources
def rc_table():
    """Robertson & Collin 2015 supplementary table 1 -> species, ocean, mean dry weight
    and volume over the seasons reported."""
    z = zipfile.ZipFile(LIT / "rc_table1.docx")
    x = z.read("word/document.xml").decode("utf8")
    rows = []
    sp = oc = None
    for r in re.findall(r"<w:tr[ >].*?</w:tr>", x, re.S):
        c = [re.sub(r"<[^>]+>", "", t).strip() for t in re.findall(r"<w:tc>.*?</w:tc>", r, re.S)]
        if len(c) < 9 or c[2] not in ("Warm", "Cool"):
            continue
        if c[0]:
            sp, oc = RC_FIX.get(c[0], c[0]), c[1]
        f = lambda s: float(s) if re.match(r"^[\d.]+$", s) else np.nan  # noqa: E731
        rows.append(dict(species=sp, ocean=oc, season=c[2], volume=f(c[3]), dry_weight=f(c[6])))
    d = pd.DataFrame(rows)
    return d.groupby(["species", "ocean"])[["volume", "dry_weight"]].mean().reset_index()


def hultgren():
    """Hultgren et al. 2021 (Dryad doi:10.5061/dryad.5tb2rbp4w) Alpheus mean egg volume.
    Not in the round-2 pre-registration (the file could not be fetched by script); used
    only in the post-hoc tests. Downloaded by hand into data/raw/hultgren/."""
    f = RAW / "hultgren/Alpheus_data_12Apr21.csv"
    if not f.exists():
        return {}
    h = pd.read_csv(f, encoding="utf-8-sig")
    out = {f"Alpheus {sp_}": float(v) for sp_, v in zip(h["species"], h["Mean.egg.vol"])}
    # second table from the same Dryad archive (egg volume, mm3, same units); fills
    # species missing above, e.g. A. saxidomus. Names with notes or suffixes are skipped.
    g = RAW / "hultgren/zip_extract/alpheus_repro_PGLS_19-Aug-21.csv"
    if g.exists():
        r = pd.read_csv(g, encoding="utf-8-sig")
        for n, v in zip(r["species"], r["egg.size"]):
            if re.fullmatch(r"Alpheus [a-z]+", n) and n not in out:
                out[n] = float(v)
    return out


def egg_sources(include_posthoc=False):
    """species -> {source: value}, in the pre-registered priority order. With
    include_posthoc, Hultgren's Alpheus volumes are added as a fifth source."""
    out = {}
    if include_posthoc:
        for k, v in hultgren().items():
            out.setdefault(k, {})["5_hultgren_vol"] = v
    for _, r in rc_table().iterrows():
        if not np.isnan(r["dry_weight"]):
            out.setdefault(r["species"], {})["1_rc_dryweight"] = r["dry_weight"]
    b = pd.read_csv(RAW / "eggs/fishEggsMSData.csv", encoding="latin-1")
    for s, v in b.groupby("Species")["eggSize_mm"].mean().items():
        out.setdefault(s, {})["2_barneche_diam"] = v
    fb = pd.read_parquet(RAW / "fb/eggs.parquet")
    fb["d"] = fb[["Eggdiammod", "Eggdiammin", "Eggdiammax"]].mean(axis=1)
    sp = pd.read_parquet(RAW / "fb/species.parquet")
    sp["name"] = sp["Genus"] + " " + sp["Species"]
    fb = fb.merge(sp[["SpecCode", "name"]], left_on="Speccode", right_on="SpecCode")
    for s, v in fb.dropna(subset=["d"]).groupby("name")["d"].mean().items():
        out.setdefault(s, {})["3_fishbase_diam"] = v
    for s, v in MCALISTER.items():
        out.setdefault(s, {})["4_mcalister_vol"] = v
    return out


def hatch_lengths():
    lv = pd.read_parquet(RAW / "fb/larvae.parquet")
    lv["h"] = lv[["LhMid", "LhMin", "LhMax"]].mean(axis=1)
    sp = pd.read_parquet(RAW / "fb/species.parquet")
    sp["name"] = sp["Genus"] + " " + sp["Species"]
    lv = lv.merge(sp[["SpecCode", "name"]], on="SpecCode")
    return lv.dropna(subset=["h"]).groupby("name")["h"].mean().to_dict()


def side_names(mem, pid, ocean):
    s = mem[(mem["pair_id"] == pid) & (mem["ocean"] == ocean) & mem["use"]]
    return list(dict.fromkeys(list(s["accepted"].dropna()) + list(s["name"].dropna())))


def geo(vals):
    v = [x for x in vals if x and x > 0]
    return float(np.exp(np.mean(np.log(v)))) if v else np.nan


def pair_eggs(mem, pairs, include_posthoc=False):
    src = egg_sources(include_posthoc)
    hatch = hatch_lengths()
    rows = []
    for pid in pairs["pair_id"]:
        P, A = side_names(mem, pid, "Pacific"), side_names(mem, pid, "Atlantic")
        rec = dict(pair_id=pid)
        for key in ["1_rc_dryweight", "2_barneche_diam", "3_fishbase_diam", "4_mcalister_vol", "5_hultgren_vol"]:
            vp = geo([src.get(n, {}).get(key) for n in P])
            va = geo([src.get(n, {}).get(key) for n in A])
            if not np.isnan(vp) and not np.isnan(va):
                rec.update(egg_source=key, egg_P=vp, egg_A=va, egg_lr=np.log(vp / va))
                break
        hp, ha = geo([hatch.get(n) for n in P]), geo([hatch.get(n) for n in A])
        if not np.isnan(hp) and not np.isnan(ha):
            rec.update(hatch_P=hp, hatch_A=ha, hatch_lr=np.log(hp / ha))
        rows.append(rec)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- invertebrate size
def to_mm(v, unit):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return np.nan
    u = (unit or "mm").strip().lower()
    return v * {"mm": 1, "cm": 10, "m": 1000, "µm": 0.001, "um": 0.001}.get(u, np.nan)


def pair_invert(mem, pt, reference=None):
    """reference: restrict WoRMS records to one source (post hoc: Schultz 2006 covers both
    oceans; Hendler 1995 covers only the Caribbean and inflates Caribbean maxima)."""
    w = pd.read_csv(DER / "worms_sizes.csv")
    if reference:
        w = w[w["reference"].fillna("").str.contains(reference, regex=False)]
    w["mm"] = [to_mm(v, u) for v, u in zip(w["value"], w["unit"])]
    wmax = w.dropna(subset=["mm"]).groupby("name")["mm"].max().to_dict()
    rows = []
    for _, p in pt[pt["group"] != "Fishes"].iterrows():
        pid = p["pair_id"]
        P, A = side_names(mem, pid, "Pacific"), side_names(mem, pid, "Atlantic")
        vp, va = geo([wmax.get(n) for n in P]), geo([wmax.get(n) for n in A])
        if not np.isnan(vp) and not np.isnan(va):
            rows.append(dict(pair_id=pid, group=p["group"], source="worms_max", size_P=vp, size_A=va,
                             size_lr=np.log(vp / va)))
        elif not reference and not np.isnan(p["lmax_lr"]):
            rows.append(dict(pair_id=pid, group=p["group"], source="sealifebase", size_P=p["lmax_P"],
                             size_A=p["lmax_A"], size_lr=p["lmax_lr"]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- chlorophyll
def pair_chl(mem, pairs):
    f = DER / "species_chl.csv"
    if not f.exists():
        return None
    chl = pd.read_csv(f).set_index("accepted")["chl_median"].to_dict()
    rows = []
    for pid in pairs["pair_id"]:
        s = mem[(mem["pair_id"] == pid) & mem["use"]]
        vp = geo([chl.get(n) for n in s[s["ocean"] == "Pacific"]["accepted"]])
        va = geo([chl.get(n) for n in s[s["ocean"] == "Atlantic"]["accepted"]])
        rows.append(dict(pair_id=pid, chl_P=vp, chl_A=va,
                         chl_lr=np.log(vp / va) if vp > 0 and va > 0 else np.nan))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- age effect
IMPORTANCE = {"highly commercial": 3, "commercial": 2, "minor commercial": 1, "subsistence fisheries": 1}


def age_model(fish, mem):
    sp = pd.read_parquet(RAW / "fb/species.parquet")
    imp = dict(zip(sp["SpecCode"], sp["Importance"].map(lambda v: IMPORTANCE.get(v, 0))))
    rows = []
    for _, p in fish.iterrows():
        s = mem[(mem["pair_id"] == p["pair_id"]) & mem["use"]]
        ip = np.mean([imp.get(c, 0) for c in s[s["ocean"] == "Pacific"]["SpecCode"].dropna()])
        ia = np.mean([imp.get(c, 0) for c in s[s["ocean"] == "Atlantic"]["SpecCode"].dropna()])
        rows.append(dict(pair_id=p["pair_id"], imp_diff=ip - ia, imp_mean=(ip + ia) / 2,
                         size_mean=0.5 * (np.log(p["lmax_P"]) + np.log(p["lmax_A"])),
                         lmax_lr=p["lmax_lr"], mean_div=p["mean_div"]))
    d = pd.DataFrame(rows).dropna()
    X = np.column_stack([np.ones(len(d)), d["mean_div"], d["imp_diff"], d["size_mean"]])
    y = d["lmax_lr"].values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    dof = len(d) - X.shape[1]
    cov = (res @ res / dof) * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    names = ["intercept", "divergence", "importance_diff", "pair_mean_log_size"]
    out = {n: dict(coef=float(b), se=float(s), p=float(2 * stats.t.sf(abs(b / s), dof)))
           for n, b, s in zip(names, beta, se)}
    out["n"] = len(d)
    out["spearman_divergence_vs_size_mean"] = dict(zip(["rho", "p"], map(float, stats.spearmanr(d["mean_div"], d["size_mean"]))))
    out["spearman_divergence_vs_importance_mean"] = dict(zip(["rho", "p"], map(float, stats.spearmanr(d["mean_div"], d["imp_mean"]))))
    return out, d


# ---------------------------------------------------------------- congener null
def congeners(pairs, mem):
    sp = pd.read_parquet(RAW / "fb/species.parquet")
    est = pd.read_parquet(RAW / "fb/estimate.parquet")[["SpecCode", "MaxLengthTL"]]
    fao = pd.read_parquet(RAW / "fb/faoareas.parquet")
    areas = fao.groupby("SpecCode")["AreaCode"].apply(lambda s: set(s.dropna().astype(int)))
    sp = sp[sp["Saltwater"] == 1]
    sp = sp.merge(est, on="SpecCode", how="left")
    sp["name"] = sp["Genus"] + " " + sp["Species"]
    sp["areas"] = sp["SpecCode"].map(areas)
    sp = sp.dropna(subset=["areas"])
    # "only" = not also in the other ocean, the Indo-West Pacific, or the east Atlantic
    # FAO area 77 reaches Hawaii and the central Pacific, so also require a record from a
    # tropical eastern Pacific country or island group
    cty = pd.read_parquet(RAW / "fb/country.parquet")
    tep = {"484", "320", "222", "340", "558", "188", "591", "170", "218", "604", "218A", "I188", "I250"}
    in_tep = set(cty.loc[cty["C_Code"].astype(str).isin(tep), "SpecCode"])
    sp["ep_only"] = sp["areas"].map(lambda a: bool(a & EP) and not (a & (WA | IWP | EA))) & sp["SpecCode"].isin(in_tep)
    sp["wa_only"] = sp["areas"].map(lambda a: bool(a & WA) and not (a & (EP | IWP)))
    fish = mem[(mem["db"] == "fb") & mem["use"]]
    genera = sorted(set(fish["accepted"].str.split().str[0]))
    # twin pairs to exclude: any (Pacific member, Atlantic member) combination
    twin = set()
    for pid, s in fish.groupby("pair_id"):
        for a in s[s["ocean"] == "Pacific"]["accepted"]:
            for b in s[s["ocean"] == "Atlantic"]["accepted"]:
                twin.add((a, b))
    eggs = egg_sources()
    egg_val = {k: next(iter(sorted(v.items())))[1] for k, v in eggs.items()}
    egg_src = {k: next(iter(sorted(v.items())))[0] for k, v in eggs.items()}
    rows = []
    for g in genera:
        G = sp[sp["Genus"] == g]
        for _, p in G[G["ep_only"]].iterrows():
            for _, a in G[G["wa_only"]].iterrows():
                if (p["name"], a["name"]) in twin:
                    continue
                r = dict(genus=g, pacific=p["name"], atlantic=a["name"],
                         lmax_lr=np.log(p["MaxLengthTL"] / a["MaxLengthTL"])
                         if p["MaxLengthTL"] > 0 and a["MaxLengthTL"] > 0 else np.nan)
                if p["name"] in egg_val and a["name"] in egg_val and egg_src[p["name"]] == egg_src[a["name"]]:
                    r["egg_lr"] = np.log(egg_val[p["name"]] / egg_val[a["name"]])
                rows.append(r)
    return pd.DataFrame(rows)


def alpheus_congeners(mem):
    """Post hoc: every eastern-Pacific-only x western-Atlantic-only Alpheus pair in
    Hultgren's egg data (SeaLifeBase FAO areas), excluding the twin pair."""
    hv = hultgren()
    if not hv:
        return None
    sp = pd.read_parquet(RAW / "slb/species.parquet")
    sp["name"] = sp["Genus"] + " " + sp["Species"]
    fao = pd.read_parquet(RAW / "slb/faoareas.parquet")
    areas = fao.groupby("SpecCode")["AreaCode"].apply(lambda x: set(x.dropna().astype(int)))
    sp = sp[sp["name"].isin(hv)].copy()
    sp["a"] = sp["SpecCode"].map(areas)
    sp = sp.dropna(subset=["a"])
    ep = [n for n, a in zip(sp["name"], sp["a"]) if a & EP and not a & (WA | IWP | EA)]
    wa = [n for n, a in zip(sp["name"], sp["a"]) if a & WA and not a & (EP | IWP)]
    twin = {("Alpheus panamensis", "Alpheus formosus"), ("Alpheus saxidomus", "Alpheus simus")}
    lr = [np.log(hv[p] / hv[a]) for p in ep for a in wa if (p, a) not in twin]
    lr = [x for x in lr if x != 0]
    k = sum(x < 0 for x in lr)
    return dict(pacific_species=ep, atlantic_species=wa, n=len(lr), caribbean_larger=int(k),
                share_caribbean=k / len(lr) if lr else None,
                note="one genus, so no clustered CI; Alpheus with abbreviated development have far larger eggs")


def clustered_share(df, col, n_boot=5000, seed=0):
    d = df.dropna(subset=[col])
    d = d[d[col] != 0]
    if d.empty:
        return dict(n=0)
    share = float((d[col] > 0).mean())
    rng = np.random.default_rng(seed)
    gs = d["genus"].unique()
    by = {g: (d[d["genus"] == g][col] > 0).values for g in gs}
    boots = []
    for _ in range(n_boot):
        pick = rng.choice(gs, len(gs), replace=True)
        v = np.concatenate([by[g] for g in pick])
        boots.append(v.mean())
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return dict(n=len(d), genera=len(gs), share_pacific=share, ci95=[float(lo), float(hi)])


def main():
    pairs = pd.read_csv(DER / "pairs_sided.csv")
    pairs = pairs[(pairs["status"] == "ok") & ~pairs["east_atlantic_only"]]
    mem = pd.read_csv(DER / "members.csv")
    pt = pd.read_csv(DER / "pair_traits.csv")
    pt = pt[~pt["east_atlantic_only"]]
    fish = pt[pt["group"] == "Fishes"]
    R = {}

    chl = pair_chl(mem, pairs[pairs["group"] == "Fishes"])
    if chl is not None:
        chl.to_csv(DER / "round2_chl.csv", index=False)
        R["R2H0_chlorophyll"] = sign_test(chl["chl_lr"], "greater")
        R["R2H0_chlorophyll"]["met_90pct"] = R["R2H0_chlorophyll"]["share_pacific"] >= 0.9
        R["R2H0_chlorophyll"]["median_ratio"] = float(np.exp(chl["chl_lr"].median()))

    eg = pair_eggs(mem, pairs)
    eg.to_csv(DER / "round2_eggs.csv", index=False)
    e = sign_test(-eg["egg_lr"], "greater")  # positive = Caribbean larger
    e = {("caribbean_larger" if k == "pacific_larger" else "share_caribbean" if k == "share_pacific" else k): v
         for k, v in e.items()}
    e["by_source"] = eg.dropna(subset=["egg_lr"]).groupby("egg_source").size().to_dict()
    e["median_ratio_caribbean_over_pacific"] = float(np.exp(-eg["egg_lr"].median()))
    R["R2H1_measured_eggs"] = e
    eg2 = pair_eggs(mem, pairs, include_posthoc=True)
    eg2.to_csv(DER / "round2_eggs_with_shrimp.csv", index=False)
    e2 = sign_test(-eg2["egg_lr"], "greater")
    R["posthoc_R2H1_eggs_with_shrimp"] = dict(n=e2["n"], caribbean_larger=e2["pacific_larger"], p=e2["p"],
                                             added=eg2[eg2["egg_source"] == "5_hultgren_vol"][["pair_id", "egg_P", "egg_A"]].round(3).values.tolist())
    R["posthoc_alpheus_congeners"] = alpheus_congeners(mem)
    h = eg.dropna(subset=["hatch_lr"])
    R["R2H1_hatch_descriptive"] = dict(n=len(h), caribbean_larger=int((h["hatch_lr"] < 0).sum()),
                                       pairs=h["pair_id"].tolist())

    inv = pair_invert(mem, pt)
    inv.to_csv(DER / "round2_invert.csv", index=False)
    R["R2H2_invert_size"] = sign_test(inv["size_lr"], "greater")
    R["R2H2_invert_size"]["by_source"] = inv.groupby("source").size().to_dict()
    R["R2H2_invert_size"]["by_group"] = {g: sign_test(s["size_lr"], "greater") for g, s in inv.groupby("group")}

    inv_s = pair_invert(mem, pt, reference="Schultz, H. (2006)")
    inv_s.to_csv(DER / "round2_invert_schultz.csv", index=False)
    r = sign_test(inv_s["size_lr"], "two-sided")
    r["pairs"] = inv_s[["pair_id", "size_P", "size_A"]].round(1).values.tolist()
    R["posthoc_R2H2_urchins_schultz_only"] = r
    w = pd.read_csv(DER / "worms_sizes.csv")
    R["posthoc_worms_records_per_species"] = dict(
        pacific=float(w[w["name"].isin(mem[mem["ocean"] == "Pacific"]["name"])].groupby("name").size().mean()),
        atlantic=float(w[w["name"].isin(mem[mem["ocean"] == "Atlantic"]["name"])].groupby("name").size().mean()))
    am, ad = age_model(fish, mem)
    ad.to_csv(DER / "round2_age.csv", index=False)
    R["R2H3_age_model"] = am
    R["R2H3_divergence_alone"] = dict(zip(["rho", "p"], map(float, stats.spearmanr(ad["mean_div"], ad["lmax_lr"]))))

    cg = congeners(pairs, mem)
    cg.to_csv(DER / "round2_congeners.csv", index=False)
    R["R2H4_congener_size"] = clustered_share(cg, "lmax_lr")
    eg_c = clustered_share(cg, "egg_lr")
    if eg_c.get("n"):
        eg_c["share_caribbean"] = 1 - eg_c["share_pacific"]
    R["R2H4_congener_eggs"] = eg_c
    R["R2H4_congener_egg_pairs"] = cg.dropna(subset=["egg_lr"])[["pacific", "atlantic", "egg_lr"]].round(3).values.tolist()
    tw = sign_test(fish["lmax_lr"], "greater")
    R["R2H4_twins_size_share"] = tw["share_pacific"]

    (ROOT / "results/round2.json").write_text(json.dumps(R, indent=2))
    short = {k: v for k, v in R.items() if k != "R2H4_congener_egg_pairs"}
    print(json.dumps(short, indent=1))
    print("congener genera:", cg.groupby("genus").size().to_dict())
    print("EP-only species used:", sorted(set(cg["pacific"])))


if __name__ == "__main__":
    main()
