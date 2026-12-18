"""Fisheries consequences of prey behavior (experiment E21 and the E19 pairs), Fig. 13.

    python3 analysis/fisheries.py          → results/fisheries_*.csv, figures/Fig13_fisheries.*

1. Catchability and hyperstability (E21). Catch in each run is a Poisson count with exposure
   equal to gear units × fishing time. A quasi-Poisson GLM, log(catch) = log(exposure) +
   log q + beta log n, gives the catchability q and the exponent beta of catch per unit effort
   (CPUE) on fish density. beta = 1 means CPUE is proportional to abundance, beta < 1 is
   hyperstability (CPUE stays high as the stock declines) and beta > 1 is hyperdepletion.

2. Predation mortality (E19 pairs). For one predator, per-capita mortality of its prey from
   the functional response is m = a / (1 + a h n), with h the larger of the handling time and
   the interval between meals at the ration. Models that compute predation mortality from a
   fixed ration divided among available prey (multispecies virtual population analysis and the
   age- and length-structured assessment models that use it) give m = (ration / prey mass) / n
   for a prey that makes up the whole diet. The ratio of the two is
       m_ration / m_encounter = 1 / (a tau_d n) + h / tau_d,
   so the ration-based form overstates predation once prey are scarce enough that predators
   can no longer meet the ration, that is below n*. We evaluate the ratio against prey density
   scaled by the unaware threshold of the same pair, and report the prey biomass below which
   ration-based mortality is at least twice the encounter-limited value.

3. Forage needed by predators. The prey biomass at which a predator just meets its ration,
   n* × prey mass, by prey behavior (from the time budget in allometry.py).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from figio import save, PRINT_RC, DOUBLE
from palette import WES, TEXT, TEXT2, GRAY
from allometry import load, budget, BEH, COL, style, letter, YEAR

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
plt.rcParams.update(PRINT_RC)
GEAR_BEH = ["unaware", "school", "avoid", "avoid + school", "avoid + refuge",
            "attracted (bait)", "attracted + school"]
GCOL = dict(zip(GEAR_BEH, [GRAY, WES[4], WES[0], WES[2], WES[1], WES[3], WES[5]]))
GEARS = ["trawl", "stationary", "stationary, saturating"]


# ------------------------------------------------------------------ 1. gear (E21)
def gear_data():
    f = pd.read_csv(RES / "fishing.csv")
    f["dens"] = f.NP / f.L ** f.dims
    f["expo"] = f.NZ * f.T_meas
    f["cpue"] = f.captures / f.expo
    # Baited gear that never saturates let a whole 3D school settle on it at the two lowest
    # densities, and replacement fish rejoined it, so catches rose about 100-fold to tens of fish
    # per gear per time unit. A real hook or trap holds a limited number of fish, so we drop this
    # combination and report schooling around bait only for saturating gear.
    bad = (f.gear == "stationary") & (f.behavior == "attracted + school") & (f.dims == 3)
    print(f"excluded {bad.sum()} runs of non-saturating baited gear with 3D schools "
          f"(catches by density: {f[bad].groupby('NP').captures.median().to_dict()})")
    return f[~bad]


def catchability(f):
    rows = []
    for (gear, dims, b), x in f.groupby(["gear", "dims", "behavior"]):
        r = dict(gear=gear, dims=dims, behavior=b, runs=len(x), captures=int(x.captures.sum()))
        if x.captures.sum() >= 10 and (x.captures > 0).sum() >= 4:
            m = smf.glm("captures ~ np.log(dens)", x, family=sm.families.Poisson(),
                        offset=np.log(x.expo)).fit(scale="X2")
            ci = m.conf_int()
            r.update(beta=m.params.iloc[1], beta_lo=ci.iloc[1, 0], beta_hi=ci.iloc[1, 1],
                     q_at_n1=np.exp(m.params.iloc[0]), dispersion=m.scale)
        rows.append(r)
    out = pd.DataFrame(rows)
    # catchability relative to fish that ignore the gear, at each density, then the median
    u = f[f.behavior == "unaware"].groupby(["gear", "dims", "NP"]).cpue.mean()
    rel = (f.groupby(["gear", "dims", "behavior", "NP"]).cpue.mean() / u.reindex(
        pd.MultiIndex.from_frame(f.groupby(["gear", "dims", "behavior", "NP"]).cpue.mean()
                                 .reset_index()[["gear", "dims", "NP"]])).values)
    rel = rel.groupby(["gear", "dims", "behavior"]).agg(["min", "median", "max"])
    rel.columns = ["q_rel_min", "q_rel_median", "q_rel_max"]
    out = out.merge(rel.reset_index(), on=["gear", "dims", "behavior"], how="left")
    out.to_csv(RES / "fisheries_catchability.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 200)
    print(out.round(3).to_string())
    return out


# ------------------------------------------------------------------ 2–3. predation mortality
def mortality(d, g):
    """Per-pair ratio of ration-based to encounter-limited predation mortality."""
    u = g[g.behavior == "unaware"].set_index(["draw", "dims"]).n_star_SI
    x = np.logspace(-2, 2, 41)                      # prey density / n*_unaware
    curves, rows = [], []
    for _, r in g.iterrows():
        nsu = u.get((r.draw, r.dims), np.nan)
        if not np.isfinite(nsu):
            continue
        h = max(r.h_s, r.tau_d_s)
        n = x * nsu
        ratio = 1 / (r.a_SI * r.tau_d_s * n) + h / r.tau_d_s
        curves.append(pd.DataFrame(dict(draw=r.draw, dims=r.dims, behavior=r.behavior, x=x,
                                        ratio=ratio)))
        n2 = 1 / (r.a_SI * r.tau_d_s * (2 - h / r.tau_d_s)) if h / r.tau_d_s < 2 else np.inf
        rows.append(dict(draw=r.draw, dims=r.dims, behavior=r.behavior, Mp=r.Mp, Mz=r.Mz,
                         B_ration_g=r.n_star_SI * r.Mp, B_twofold_g=n2 * r.Mp,
                         ratio_at_unaware_nstar=1 / (r.a_SI * r.tau_d_s * nsu) + h / r.tau_d_s,
                         n_star_vs_unaware=r.n_star_vs_unaware,
                         m_plateau_per_yr_per_gpred=r.a_SI / r.Mz * YEAR))
    c = pd.concat(curves)
    p = pd.DataFrame(rows)
    p.to_csv(RES / "fisheries_mortality_pairs.csv", index=False, float_format="%.4g")
    s = p.replace([np.inf], np.nan).groupby(["dims", "behavior"]).agg(
        pairs=("draw", "size"),
        B_ration_median=("B_ration_g", "median"), B_ration_q25=("B_ration_g", lambda v: v.quantile(.25)),
        B_ration_q75=("B_ration_g", lambda v: v.quantile(.75)),
        B_twofold_median=("B_twofold_g", "median"),
        ratio_at_unaware_nstar_median=("ratio_at_unaware_nstar", "median"),
        m_plateau_median=("m_plateau_per_yr_per_gpred", "median")).reset_index()
    s = s.merge(p.groupby(["dims", "behavior"]).n_star_vs_unaware.median()
                .rename("B_ration_vs_unaware_paired").reset_index(), on=["dims", "behavior"])
    s.to_csv(RES / "fisheries_mortality_summary.csv", index=False, float_format="%.4g")
    print(s.round(4).to_string())
    return c, p, s


def m2_curves(g, dims=3):
    """Median per-capita predation mortality (per year) imposed by 1 g of predator per m³
    (or m²) across prey biomass densities, encounter-limited and ration-based."""
    B = np.logspace(-5, 1, 61)
    out = []
    for b in BEH:
        x = g[(g.dims == dims) & (g.behavior == b)]
        h = np.maximum(x.h_s, x.tau_d_s).values[:, None]
        a, Mp, Mz, td = (x[k].values[:, None] for k in ("a_SI", "Mp", "Mz", "tau_d_s"))
        enc = a / Mz / (1 + a * h * B / Mp) * YEAR
        rat = (Mp / td / Mz) / B * YEAR
        out.append(pd.DataFrame(dict(behavior=b, B=B, enc=np.median(enc, 0), ration=np.median(rat, 0))))
    return pd.concat(out)


# ------------------------------------------------------------------ figure
def figure(f, cq, c, p, g):
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 4.9))
    for k, gear in enumerate(("trawl", "stationary, saturating")):
        ax = axes[0, k]; style(ax)
        for b in GEAR_BEH:
            for dims, ls, mk in ((3, "-", "o"), (2, "--", "s")):
                x = f[(f.gear == gear) & (f.dims == dims) & (f.behavior == b)]
                if x.empty:
                    continue
                m = x.groupby("dens").cpue.mean()
                m = m[m > 0]
                ax.plot(m.index, m.values, mk, color=GCOL[b], ms=2.5, alpha=0.9 if dims == 3 else 0.6)
                r = cq[(cq.gear == gear) & (cq.dims == dims) & (cq.behavior == b)]
                if len(r) and np.isfinite(r.beta.iloc[0]):
                    xx = np.array([x.dens.min(), x.dens.max()])
                    ax.plot(xx, r.q_at_n1.iloc[0] * xx ** r.beta.iloc[0], ls=ls, color=GCOL[b], lw=0.9)
        ax.set(xscale="log", yscale="log", xlabel="fish density (per R³ or R²)",
               ylabel="catch per gear unit per time unit")
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_title(("towed gear (trawl)", "saturating stationary gear")[k], fontsize=6.5, color=TEXT2)
        letter(ax, "ab"[k])
    h = [plt.Line2D([], [], color=GCOL[b], marker="o", ls="-", ms=3, lw=0.9, label=b) for b in GEAR_BEH]
    h += [plt.Line2D([], [], color=TEXT, marker="o", ls="-", ms=3, lw=0.9, label="3D"),
          plt.Line2D([], [], color=TEXT, marker="s", ls="--", ms=3, lw=0.9, alpha=0.6, label="2D")]
    fig.legend(handles=h, loc="upper center", ncol=9, frameon=False, fontsize=6, columnspacing=1.2,
               handlelength=1.8, bbox_to_anchor=(0.5, 1.0))
    # c: CPUE exponent beta
    ax = axes[0, 2]; style(ax)
    ytick, ylab, yy, heads = [], [], 0, []
    for gear in GEARS:
        ytick.append(yy); ylab.append({"trawl": "TRAWL", "stationary": "STATIONARY",
                                       "stationary, saturating": "SATURATING"}[gear])
        heads.append(len(ylab) - 1); yy -= 1
        for b in GEAR_BEH:
            sub = cq[(cq.gear == gear) & (cq.behavior == b)]
            if sub.empty:
                continue
            for dims, mk, dy in ((3, "o", 0.17), (2, "s", -0.17)):
                r = sub[sub.dims == dims]
                if len(r) and np.isfinite(r.beta.iloc[0]):
                    ax.errorbar(r.beta.iloc[0], yy + dy, xerr=[[r.beta.iloc[0] - r.beta_lo.iloc[0]],
                                [r.beta_hi.iloc[0] - r.beta.iloc[0]]], fmt=mk, color=GCOL[b], ms=3, lw=0.8,
                                alpha=1 if dims == 3 else 0.6)
            ytick.append(yy); ylab.append(b); yy -= 1
        yy -= 0.4
    ax.axvline(1, color=TEXT2, ls=":", lw=0.8)
    ax.set_yticks(ytick); ax.set_yticklabels(ylab, fontsize=6)
    for i in heads:
        t = ax.get_yticklabels()[i]; t.set_fontweight("bold"); t.set_fontsize(5.5)
        ax.yaxis.get_major_ticks()[i].tick1line.set_visible(False)
    ax.set(xlabel="CPUE exponent β (CPUE ∝ N^β)")
    letter(ax, "c")
    # d: predation mortality vs prey biomass
    ax = axes[1, 0]; style(ax)
    m = m2_curves(g, 3)
    for b in BEH:
        x = m[m.behavior == b]
        ax.plot(x.B, x.enc, color=COL[b], lw=1.1, label=b)
    x = m[m.behavior == "unaware"]
    ax.plot(x.B, x.ration, color=TEXT, ls="--", lw=0.9, label="fixed ration")
    ax.set(xscale="log", yscale="log", xlabel="prey biomass (g m⁻³)",
           ylabel="prey mortality per g m⁻³\nof predator (yr⁻¹)", ylim=(1e-3, None))
    ax.legend(frameon=False, loc="lower left", fontsize=6)
    letter(ax, "d")
    # e: ratio ration-based / encounter-limited
    ax = axes[1, 1]; style(ax)
    for b in BEH:
        for dims, ls in ((3, "-"), (2, "--")):
            x = c[(c.behavior == b) & (c.dims == dims)].groupby("x").ratio.median()
            ax.plot(x.index, x.values, color=COL[b], ls=ls, lw=1)
    ax.axhline(1, color=TEXT2, lw=0.5); ax.axhline(2, color=TEXT2, ls=":", lw=0.7)
    ax.axvline(1, color=TEXT2, ls=":", lw=0.7)
    ax.set(xscale="log", yscale="log", xlabel="prey density / n* for unaware prey",
           ylabel="ration-based ÷ encounter-limited\npredation mortality")
    ax.plot([], [], "k-", lw=1, label="3D"); ax.plot([], [], "k--", lw=1, label="2D")
    ax.legend(frameon=False, loc="upper right", fontsize=6)
    letter(ax, "e")
    # f: forage biomass needed to meet the ration
    ax = axes[1, 2]; style(ax)
    for i, b in enumerate(BEH):
        for dims in (3, 2):
            v = p[(p.dims == dims) & (p.behavior == b)].B_ration_g
            v = np.log10(v[np.isfinite(v) & (v > 0)])
            bp = ax.boxplot(v, positions=[i + (0.18 if dims == 3 else -0.18)], widths=0.3,
                            showfliers=False, patch_artist=True)
            for k in bp["boxes"]:
                k.set(facecolor=COL[b], alpha=0.9 if dims == 3 else 0.45, lw=0.5)
            for k in bp["medians"]:
                k.set(color=TEXT, lw=0.8)
    ax.set_xticks(range(4)); ax.set_xticklabels([b.replace("flight + ", "") for b in BEH], fontsize=6)
    ax.set(ylabel="log10 prey biomass needed for\nthe ration (g m⁻³ or g m⁻²)")
    ax.text(0.02, 0.97, "left 2D, right 3D", transform=ax.transAxes, fontsize=6, color=TEXT2, va="top")
    letter(ax, "f")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "Fig13_fisheries")


def main():
    d = load()
    g = budget(d)
    c, p, s = mortality(d, g)
    f = gear_data()
    cq = catchability(f)
    figure(f, cq, c, p, g)


if __name__ == "__main__":
    main()
