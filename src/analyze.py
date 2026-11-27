"""Run the pre-registered tests (PREREGISTRATION.md) on data/derived/pair_traits.csv.
Output: results/results.json and results/summary.md
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def sign_test(x, alternative):
    """x: per-pair values whose sign says which twin is larger (positive = Pacific).
    Ties (exact zeros) are dropped."""
    x = pd.Series(x).dropna()
    x = x[x != 0]
    n, k = len(x), int((x > 0).sum())
    if n == 0:
        return dict(n=0)
    p = stats.binomtest(k, n, 0.5, alternative=alternative).pvalue
    lo, hi = stats.binomtest(k, n).proportion_ci(confidence_level=0.95, method="exact")
    return dict(n=n, pacific_larger=k, share_pacific=k / n, p=float(p), ci95=[float(lo), float(hi)],
                median_log_ratio=float(np.median(x)))


def ols_intercept(y, x):
    d = pd.DataFrame({"y": y, "x": x}).dropna()
    X = np.column_stack([np.ones(len(d)), d["x"].values])
    beta, *_ = np.linalg.lstsq(X, d["y"].values, rcond=None)
    resid = d["y"].values - X @ beta
    dof = len(d) - 2
    s2 = resid @ resid / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    t0 = beta[0] / se[0]
    return dict(n=len(d), intercept=float(beta[0]), intercept_se=float(se[0]),
                p_one_sided=float(stats.t.sf(t0, dof)), slope=float(beta[1]), slope_se=float(se[1]),
                p_slope=float(2 * stats.t.sf(abs(beta[1] / se[1]), dof)))


def holm(ps):
    order = np.argsort(ps)
    m = len(ps)
    adj = np.empty(m)
    run = 0
    for i, j in enumerate(order):
        run = max(run, (m - i) * ps[j])
        adj[j] = min(run, 1.0)
    return adj


def run(pt, label):
    fish = pt[pt["group"] == "Fishes"]
    inv = pt[pt["group"] != "Fishes"]
    R = {"label": label}
    # H0 known answer: Pacific twin prefers cooler water -> difference < 0
    R["H0_temp_pref"] = sign_test(-fish["temp_pref_d"], "greater")
    R["H0_temp_pref"]["median_diff_C"] = float(fish["temp_pref_d"].median())
    # H1
    R["H1_fish_lmax"] = sign_test(fish["lmax_lr"], "greater")
    R["H1_strong_met"] = R["H1_fish_lmax"]["share_pacific"] >= 0.9
    # H2
    R["H2_gbif_regression"] = ols_intercept(fish["lmax_lr"], fish["gbif_records_lr"])
    R["H2_fish_lcommon"] = sign_test(fish["lcommon_lr"], "greater")
    # H3
    R["H3_invert_lmax"] = sign_test(inv["lmax_lr"], "greater")
    for g, sub in inv.groupby("group"):
        R[f"H3_{g}"] = sign_test(sub["lmax_lr"], "greater")
    # H4
    shape = ["body_depth", "head_len", "eye_diam", "caudal_ar"]
    st = {s: sign_test(fish[f"{s}_lr"], "two-sided") for s in shape}
    adj = holm(np.array([st[s]["p"] for s in shape]))
    for s, a in zip(shape, adj):
        st[s]["p_holm"] = float(a)
    R["H4_shape"] = st
    # H6
    d = fish[["lmax_lr", "mean_div"]].dropna()
    rho, p = stats.spearmanr(d["mean_div"], d["lmax_lr"])
    R["H6_time_fish"] = dict(n=len(d), rho=float(rho), p=float(p))
    a = pt[["lmax_lr", "mean_div"]].dropna()
    rho, p = stats.spearmanr(a["mean_div"], a["lmax_lr"])
    R["H6_time_all"] = dict(n=len(a), rho=float(rho), p=float(p))
    # ---- post-hoc (added after H0 failed; labelled as such in the README) ----
    R["posthoc_gbif_americas_regression"] = ols_intercept(fish["lmax_lr"], fish["gbif_americas_lr"])
    sc = ROOT / "data/derived/side_check.csv"
    if sc.exists():
        s = pd.read_csv(sc).dropna()
        R["posthoc_side_check"] = dict(n=len(s), correct=int(s["correct"].sum()),
                                       median_share_ep_pacific=float(s["share_ep_Pacific"].median()),
                                       median_share_ep_atlantic=float(s["share_ep_Atlantic"].median()))
    eg = pd.read_csv(ROOT / "data/lit_egg_size.csv")
    car, pac = int(eg["caribbean_larger"].sum()), int(eg["pacific_larger"].sum())
    R["H5_egg_literature"] = dict(n=car + pac, caribbean_larger=car, share_caribbean=car / (car + pac),
                                  p=float(stats.binomtest(car, car + pac, 0.5, alternative="greater").pvalue))
    h1 = R["H1_fish_lmax"]
    # how consistent is body size, measured the same way as eggs: share in the majority direction
    t = [[car, pac], [h1["n"] - h1["pacific_larger"], h1["pacific_larger"]]]
    R["posthoc_egg_vs_size_fisher"] = dict(table=t, p=float(stats.fisher_exact(t)[1]))
    # power of the size sign test against a 70% and 80% consistency
    n = h1["n"]
    crit = next(k for k in range(n + 1) if stats.binomtest(k, n, 0.5, alternative="greater").pvalue < 0.05)
    R["posthoc_power"] = {str(q): float(stats.binom.sf(crit - 1, n, q)) for q in (0.65, 0.7, 0.8, 0.9)}
    R["posthoc_power"]["k_needed"] = crit
    # pooled across all taxa (descriptive)
    R["all_lmax"] = sign_test(pt["lmax_lr"], "greater")
    return R


def main():
    pt = pd.read_csv(ROOT / "data/derived/pair_traits.csv")
    main_set = pt[~pt["east_atlantic_only"]]
    out = {"main": run(main_set, "western Atlantic pairs only"),
           "sensitivity_with_east_atlantic": run(pt, "all pairs incl. east Atlantic members")}
    RES.mkdir(exist_ok=True)
    (RES / "results.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out["main"], indent=1))
    print("--- sensitivity H1:", out["sensitivity_with_east_atlantic"]["H1_fish_lmax"])


if __name__ == "__main__":
    main()
