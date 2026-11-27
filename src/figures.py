"""Figures for the README. Dark poster style.
  figures/mirror.png    hero: Pacific left, Caribbean right, one line per pair
  figures/tally.png     share of pairs where the Pacific twin is larger, per trait
  figures/sampling.png  size ratio vs sampling ratio (H2)
  figures/time.png      size ratio vs mitochondrial divergence (H6)
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
BG, INK, MUTED, GRID = "#1a1a19", "#f0efec", "#c3c2b7", "#383835"
PAC, CAR, TIE = "#3987e5", "#d95926", "#8a8984"

plt.rcParams.update({
    "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
    "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.edgecolor": GRID, "font.family": "DejaVu Sans", "font.size": 10,
})


def load():
    pt = pd.read_csv(ROOT / "data/derived/pair_traits.csv")
    pt = pt[~pt["east_atlantic_only"]]
    res = json.loads((ROOT / "results/results.json").read_text())["main"]
    return pt, res


def mirror_panel(ax, lr, title, sub, direction_only=False):
    """lr: log(Pacific/Atlantic). Each pair is centred on its own midpoint, so the line
    runs from -lr/2 (Pacific side, left) to +lr/2... drawn so that the HIGHER end is the
    larger twin. Pacific value at x=0 is +lr/2, Caribbean at x=1 is -lr/2."""
    lr = pd.Series(lr).dropna()
    lr = lr[lr != 0].sort_values()
    rng = np.random.default_rng(1)
    for v in lr:
        c = PAC if v > 0 else CAR
        if direction_only:
            j = rng.uniform(-0.06, 0.06)
            y0, y1 = 0.5 * np.sign(v) + j, -0.5 * np.sign(v) + j
        else:
            y0, y1 = v / 2, -v / 2
        ax.plot([0, 1], [y0, y1], color=c, lw=1.6, alpha=0.75, solid_capstyle="round")
        ax.scatter([0, 1], [y0, y1], s=14, color=c, edgecolor=BG, linewidth=0.8, zorder=3)
    n, k = len(lr), int((lr > 0).sum())
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1], ["Pacific", "Caribbean"])
    ax.tick_params(axis="x", length=0, labelsize=10)
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_title(title, color=INK, fontsize=12, fontweight="bold", pad=38, loc="left")
    ax.text(0, 1.015, sub, transform=ax.transAxes, color=MUTED, fontsize=8.5, va="bottom")
    ax.text(0.5, -0.11, f"{n - k} of {n} tilt to the Caribbean", transform=ax.transAxes,
            ha="center", color=CAR if (n - k) / n >= 0.75 else INK, fontsize=10, fontweight="bold")
    return n, k


def fig_mirror(pt, res):
    eggs = pd.read_csv(ROOT / "data/derived/round2_eggs.csv")["egg_lr"]
    n_e = int(eggs.replace(0, np.nan).count())
    fish = pt[pt["group"] == "Fishes"]
    fig, axes = plt.subplots(1, 4, figsize=(14, 6.4), gridspec_kw=dict(wspace=0.35))
    mirror_panel(axes[0], eggs, "Egg size", f"{n_e} pairs measured on both twins\n(7 fish, 3 urchins; log scale)")
    mirror_panel(axes[1], fish["lmax_lr"], "Body length", f"{fish['lmax_lr'].replace(0,np.nan).count()} fish pairs, FishBase max length\n(log scale, each pair centred)")
    mirror_panel(axes[2], fish["body_depth_lr"], "Body depth", f"{fish['body_depth_lr'].replace(0,np.nan).count()} fish pairs, depth / standard length\nfrom FishBase photos")
    mirror_panel(axes[3], fish["eye_diam_lr"], "Eye size", f"{fish['eye_diam_lr'].replace(0,np.nan).count()} fish pairs, eye / standard length\nfrom FishBase photos")
    fig.text(0.07, 0.97, "Eggs lean to the Caribbean. Bodies do not.", fontsize=19, fontweight="bold", color=INK, va="top")
    fig.text(0.07, 0.905, "Each line is one DNA-confirmed pair of twin species split by the Isthmus of Panama. "
             "The higher end is the larger twin.  ", fontsize=10.5, color=MUTED, va="top")
    fig.text(0.07, 0.875, "Blue: Pacific twin larger.  Orange: Caribbean twin larger.", fontsize=10.5, color=MUTED, va="top")
    fig.text(0.07, 0.035, "Each panel has its own vertical scale. Eggs: Robertson & Collin 2015, Barneche et al. 2018, FishBase, McAlister & Moran 2012.", fontsize=8.5, color=MUTED)
    fig.subplots_adjust(top=0.72, bottom=0.14, left=0.07, right=0.97)
    fig.savefig(FIG / "mirror.png", dpi=160)
    plt.close(fig)


def fig_tally(res):
    r2 = json.loads((ROOT / "results/round2.json").read_text())
    me, cg = r2["R2H1_measured_eggs"], r2["R2H4_congener_size"]
    hd = r2["R2H1_hatch_descriptive"]
    iv = r2["posthoc_R2H2_urchins_schultz_only"]
    rows = [
        ("Egg size (measured)", me["n"], me["n"] - me["caribbean_larger"]),
        ("Hatchling length", hd["n"], hd["n"] - hd["caribbean_larger"]),
        ("Egg size (published)", res["H5_egg_literature"]["n"], res["H5_egg_literature"]["n"] - res["H5_egg_literature"]["caribbean_larger"]),
        ("Max length, fish", res["H1_fish_lmax"]["n"], res["H1_fish_lmax"]["pacific_larger"]),
        ("Common length, fish", res["H2_fish_lcommon"]["n"], res["H2_fish_lcommon"]["pacific_larger"]),
        ("Max length, non-twin congeners", cg["n"], round(cg["share_pacific"] * cg["n"])),
        ("Urchin test diameter", iv["n"], iv["pacific_larger"]),
        ("Body depth", res["H4_shape"]["body_depth"]["n"], res["H4_shape"]["body_depth"]["pacific_larger"]),
        ("Head length", res["H4_shape"]["head_len"]["n"], res["H4_shape"]["head_len"]["pacific_larger"]),
        ("Eye size", res["H4_shape"]["eye_diam"]["n"], res["H4_shape"]["eye_diam"]["pacific_larger"]),
        ("Tail-fin aspect ratio", res["H4_shape"]["caudal_ar"]["n"], res["H4_shape"]["caudal_ar"]["pacific_larger"]),
        ("Chlorophyll where they live", r2["R2H0_chlorophyll"]["n"], r2["R2H0_chlorophyll"]["pacific_larger"]),
    ]
    from scipy import stats
    fig, ax = plt.subplots(figsize=(9.5, 6.4))
    for i, (lab, n, k) in enumerate(rows):
        lo, hi = stats.binomtest(k, n).proportion_ci(method="exact")
        share = k / n
        c = PAC if share > 0.5 else CAR
        if lab.startswith("Chlorophyll"):
            c = "#1baf7a"
        if lab.startswith("Max length, non-twin"):
            lo, hi = cg["ci95"]
        ax.plot([lo, hi], [i, i], color=c, lw=2.2, solid_capstyle="round", alpha=0.85)
        ax.scatter([share], [i], s=70, color=c, edgecolor=BG, linewidth=2, zorder=3)
        ax.text(1.03, i, f"{k}/{n}" if n < 200 else f"{share:.0%} of {n}", va="center", color=MUTED, fontsize=9, transform=ax.get_yaxis_transform())
    ax.axvline(0.5, color=MUTED, lw=1, ls=(0, (2, 3)))
    for x in (0.1, 0.9):
        ax.axvspan(0 if x == 0.1 else 0.9, x if x == 0.1 else 1, color="#2a2a28", zorder=0)
    ax.text(0.95, -0.95, "\"every time\"\nPacific larger", ha="center", fontsize=8, color=MUTED)
    ax.text(0.05, -0.95, "\"every time\"\nCaribbean larger", ha="center", fontsize=8, color=MUTED)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_ylim(len(rows) - 0.5, -1.4)
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of pairs in which the Pacific twin is larger (95% CI)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.axhline(len(rows) - 1.5, color=GRID, lw=0.8)
    ax.set_title("Only eggs go one way (and the food gap is real)", loc="left", fontsize=14, fontweight="bold", color=INK, pad=12)
    fig.tight_layout()
    fig.savefig(FIG / "tally.png", dpi=160)
    plt.close(fig)


def scatter(ax, x, y, xlabel, ylabel):
    d = pd.DataFrame({"x": x, "y": y}).dropna()
    c = np.where(d["y"] > 0, PAC, CAR)
    ax.scatter(d["x"], d["y"], s=34, color=c, edgecolor=BG, linewidth=1, alpha=0.9)
    ax.axhline(0, color=GRID, lw=1)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    b = np.polyfit(d["x"], d["y"], 1)
    xs = np.linspace(d["x"].min(), d["x"].max(), 50)
    ax.plot(xs, np.polyval(b, xs), color=MUTED, lw=1.2, ls=(0, (3, 2)))


def fig_checks(pt, res):
    fish = pt[pt["group"] == "Fishes"]
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    scatter(ax, fish["gbif_americas_lr"], fish["lmax_lr"], "log(Pacific / Caribbean GBIF records, tropical Americas)",
            "log(Pacific / Caribbean max length)")
    r = res["posthoc_gbif_americas_regression"]
    ax.set_title("Caribbean twins are sampled ~10x more,\nbut that does not set their size", loc="left",
                 fontsize=12, fontweight="bold", color=INK)
    ax.text(0.98, 0.95, f"slope {r['slope']:.2f} Â± {r['slope_se']:.2f}, n = {r['n']}", transform=ax.transAxes,
            color=MUTED, fontsize=9, ha="right")
    fig.tight_layout()
    fig.savefig(FIG / "sampling.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    scatter(ax, fish["mean_div"], fish["lmax_lr"], "mitochondrial divergence between twins (%)",
            "log(Pacific / Caribbean max length)")
    h = res["H6_time_fish"]
    ax.set_title("Older splits lean slightly Pacific-large", loc="left", fontsize=12, fontweight="bold", color=INK)
    ax.text(0.98, 0.95, f"Spearman rho {h['rho']:.2f}, p = {h['p']:.3f}, n = {h['n']}", transform=ax.transAxes,
            color=MUTED, fontsize=9, ha="right")
    fig.tight_layout()
    fig.savefig(FIG / "time.png", dpi=160)
    plt.close(fig)


def fig_chl():
    import xarray as xr
    ds = xr.open_dataset(ROOT / "data/raw/chl_2012_2013.nc")
    c = ds["chlorophyll"].where(ds["chlorophyll"] > 0)
    g = np.exp(np.log(c).mean("time", skipna=True)).sel(latitude=slice(30, -10), longitude=slice(-115, -55))
    d = pd.read_csv(ROOT / "data/derived/round2_chl.csv").dropna()
    fig = plt.figure(figsize=(13, 5.6))
    ax = fig.add_axes([0.04, 0.1, 0.6, 0.72])
    from matplotlib.colors import LogNorm, LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("chl", ["#10261d", "#146b4a", "#1baf7a", "#9be3c4", "#f0fff7"])
    cmap.set_bad("#2b2b29")
    ax.pcolormesh(g["longitude"], g["latitude"], g.values, norm=LogNorm(0.05, 5), cmap=cmap, shading="auto")
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.text(-108, 4, "eastern\nPacific", color=INK, fontsize=12, fontweight="bold")
    ax.text(-75, 15, "Caribbean", color=INK, fontsize=12, fontweight="bold")
    ax.text(0, 1.04, "Satellite chlorophyll, 2012-2013 mean (MODIS-Aqua). Grey is land.", transform=ax.transAxes,
            color=MUTED, fontsize=9)
    ax2 = fig.add_axes([0.70, 0.14, 0.26, 0.66])
    for _, r in d.sort_values("chl_lr").iterrows():
        col = "#1baf7a" if r["chl_lr"] > 0 else TIE
        ax2.plot([0, 1], [r["chl_P"], r["chl_A"]], color=col, lw=1.4, alpha=0.8)
        ax2.scatter([0, 1], [r["chl_P"], r["chl_A"]], s=12, color=col, edgecolor=BG, linewidth=0.6, zorder=3)
    ax2.set_yscale("log")
    ax2.set_xlim(-0.3, 1.3)
    ax2.set_xticks([0, 1], ["Pacific twin", "Caribbean twin"])
    ax2.tick_params(axis="x", length=0)
    for s_ in ("top", "right", "bottom"):
        ax2.spines[s_].set_visible(False)
    ax2.set_ylabel("median chlorophyll at GBIF records (mg/m3)")
    k = int((d["chl_lr"] > 0).sum())
    ax2.set_title(f"{k} of {len(d)} Pacific twins live in greener water", loc="left", fontsize=11,
                  fontweight="bold", color=INK)
    fig.text(0.04, 0.93, "The premise holds: the Pacific twin eats from a richer sea", fontsize=17,
             fontweight="bold", color=INK)
    fig.text(0.70, 0.04, "Grey lines: exceptions, mostly estuarine species with\nAtlantic twins in sediment-laden coastal water", color=MUTED, fontsize=8.5)
    fig.savefig(FIG / "chlorophyll.png", dpi=160)
    plt.close(fig)


def fig_age():
    d = pd.read_csv(ROOT / "data/derived/round2_age.csv")
    r2 = json.loads((ROOT / "results/round2.json").read_text())["R2H3_age_model"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    scatter(axes[0], d["mean_div"], d["lmax_lr"], "mitochondrial divergence between twins (%)",
            "log(Pacific / Caribbean max length)")
    axes[0].set_title("Older splits lean Pacific-large...", loc="left", fontsize=12, fontweight="bold", color=INK)
    ax = axes[1]
    ax.scatter(d["mean_div"], np.exp(d["size_mean"]), s=34, color=MUTED, edgecolor=BG, linewidth=1)
    ax.set_yscale("log")
    ax.set_xlabel("mitochondrial divergence between twins (%)")
    ax.set_ylabel("pair's typical max length (cm)")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_title("...but young pairs are mostly big fish", loc="left", fontsize=12, fontweight="bold", color=INK)
    rho = r2["spearman_divergence_vs_size_mean"]
    ax.text(0.98, 0.95, f"rho {rho['rho']:.2f}, p = {rho['p']:.3f}", transform=ax.transAxes, ha="right",
            color=MUTED, fontsize=9)
    dv = r2["divergence"]
    fig.text(0.01, 0.005, f"With pair size and fishing importance in the model, the divergence slope is "
             f"{dv['coef']:.3f} ± {dv['se']:.3f} (p = {dv['p']:.2f}).", color=MUTED, fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(FIG / "age.png", dpi=160)
    plt.close(fig)


def main():
    FIG.mkdir(exist_ok=True)
    pt, res = load()
    fig_mirror(pt, res)
    fig_tally(res)
    fig_checks(pt, res)
    if (ROOT / "results/round2.json").exists():
        fig_chl()
        fig_age()


if __name__ == "__main__":
    main()
