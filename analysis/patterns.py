"""Pattern-oriented checks of the model against independent empirical patterns (Fig. S10).

    python3 analysis/patterns.py [/path/to/FoRAGE_V6_..._sources_and_meta.csv]

(a) Escape probability against flight-initiation radius (factorial experiment), the pattern
    reported for guppies attacked by pike cichlids (Walker et al. 2005; Milton & Bergmann 2023).
(b) Capture rate against school size for one predator (school_size experiment), compared with
    the collapse of capture success at school sizes of eight and above reported by Landeau &
    Terborgh (1986).
(c) FoRAGE V6: odds that a refuge type III model predicts better than type II, by design
    (prey replacement, predators per arena), as the depletion experiment predicts.
(d) Realism envelope: simulated speed ratio and flight radius against the ranges implied by
    the literature values used for the mackerel–clupeid pair (Table 2) and the light scenario.
"""
import sys
from pathlib import Path

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

from figio import save, PRINT_RC, DOUBLE
from palette import ORDERED, WES, TEXT, TEXT2, GRID, GREY

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FORAGE = Path("/tmp/claude-0/forage/repo/FoRAGE_V6_November_2026_sources_and_meta.csv")
plt.rcParams.update(PRINT_RC)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)


def letter(ax, s):
    ax.text(-0.02, 1.03, s, transform=ax.transAxes, fontweight="bold", fontsize=7.5,
            va="bottom", ha="right", color=TEXT)


def forage_design(path):
    from forage_diagnostic import classify
    m = pd.read_csv(path, encoding="latin1")
    m = m[m.PredationOrParasitism == "Predator"].copy()
    m["mob"] = m.apply(classify, axis=1)
    m["ref"] = pd.to_numeric(m.REF_over_type2, errors="coerce")
    m["npred"] = pd.to_numeric(m.PredPerArena, errors="coerce")
    d = m.dropna(subset=["mob", "ref", "npred"]).copy()
    d["type3"] = (d.ref > 0).astype(int)
    d["replaced"] = (d.PreyReplaced == "Y").astype(int)
    d["multi"] = (d.npred > 1).astype(int)
    g = smf.glm("type3 ~ replaced + multi + C(mob) + C(Dim)", d,
                family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(d.Source)[0]})
    ci = np.exp(g.conf_int())
    rows = []
    for term, lab in (("replaced", "prey replaced"), ("multi", "> 1 predator per arena"),
                      ("C(mob)[T.passive]", "passive prey")):
        rows.append(dict(term=lab, odds_ratio=np.exp(g.params[term]), lo=ci.loc[term, 0],
                         hi=ci.loc[term, 1], p=g.pvalues[term]))
    out = pd.DataFrame(rows)
    out["n_curves"] = len(d); out["n_sources"] = d.Source.nunique()
    out["share_type3_replaced"] = d[d.replaced == 1].type3.mean()
    out["share_type3_depleted"] = d[d.replaced == 0].type3.mean()
    out.to_csv(RES / "forage_design_test.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())
    return out


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else FORAGE
    fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 4.8))
    axes = axes.ravel()
    for ax in axes:
        style(ax)

    # (a) escape probability against flight radius
    f = pd.read_csv(RES / "factorial.csv")
    f = f[(f.nu < 1) & (f.nu > 0)]
    ax = axes[0]
    for c, nu in zip(ORDERED, (0.25, 0.5, 0.75, 0.9)):
        g = f[np.isclose(f.nu, nu)].groupby("rho").p_capture.agg(["mean", "std"])
        ax.errorbar(g.index, 1 - g["mean"], yerr=g["std"], color=c, marker="o", ms=3,
                    capsize=1.5, lw=1.1, label=f"ν = {nu}")
    ax.set_xlabel("flight-initiation radius ρ (detection radii)")
    ax.set_ylabel("escape probability per pursuit")
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "a")

    # (b) capture rate against school size
    s = pd.read_csv(RES / "school_size.csv")
    ax = axes[1]
    for c, (lab, txt) in zip((GREY, WES[0], WES[1]),
                             (("no confusion", "no confusion"), ("confusion", "confusion, free misses"),
                              ("confusion, miss pause 1", "confusion, 1-unit miss pause"))):
        g = s[s.setting == lab].groupby("NP").f.agg(["mean", "std"])
        g1 = g.loc[1, "mean"]
        ax.errorbar(g.index, g["mean"] / g1, yerr=g["std"] / g1, color=c, marker="o", ms=3,
                    capsize=1.5, lw=1.1, label=txt)
    ax.axvspan(8, 16, color=GRID, alpha=0.6, lw=0)
    ax.text(10.9, 0.62, "bass stymied\n(Landeau &\nTerborgh 1986)", ha="center", va="bottom",
            fontsize=6, color=TEXT2)
    ax.set_xscale("log", base=2); ax.set_xticks([1, 2, 4, 8, 15]); ax.set_xticklabels(["1", "2", "4", "8", "15"])
    ax.set_xlabel("school size (prey per arena)")
    ax.set_ylabel("capture rate relative to a single prey")
    ax.set_ylim(0, None)
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "b")

    # (c) FoRAGE design test
    ax = axes[2]
    if path.exists():
        t = forage_design(path)
        y = np.arange(len(t))[::-1]
        ax.errorbar(t.odds_ratio, y, xerr=[t.odds_ratio - t.lo, t.hi - t.odds_ratio], fmt="o",
                    color=WES[0], ms=3.5, capsize=1.5, lw=1.1)
        ax.axvline(1, color=TEXT2, lw=0.7)
        ax.set_yticks(y); ax.set_yticklabels(t.term)
        ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 3]); ax.set_xticklabels(["0.5", "1", "2", "3"])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel("odds that type III (refuge) predicts better than type II")
        ax.text(0.98, 0.02, f"{int(t.n_curves[0])} curves, {int(t.n_sources[0])} sources",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=TEXT2)
    letter(ax, "c")

    # (d) realism envelope
    ax = axes[3]
    pts = f.groupby(["rho", "nu"]).size().reset_index()
    ax.scatter(pts.rho, pts.nu, s=10, color=GREY, lw=0, label="simulated settings", zorder=2)
    ax.add_patch(plt.Rectangle((0.54, 0.19), 2.68 - 0.54, 0.91 - 0.19, fc=WES[0], alpha=0.18,
                               ec=WES[0], lw=0.8, zorder=1, label="mackerel–clupeid (Table 2)"))
    ax.add_patch(plt.Rectangle((0.35, 0.33), 1.07 - 0.35, 0.05, fc=WES[1], alpha=0.5, ec="none",
                               zorder=1, label="light scenario"))
    ax.axhline(1, color=TEXT2, lw=0.7, ls="--")
    ax.text(2.95, 1.02, "equal speed", ha="right", va="bottom", fontsize=6, color=TEXT2)
    ax.set_xlim(-0.1, 3.0); ax.set_ylim(0, 1.6)
    ax.set_xlabel("flight-initiation radius ρ (detection radii)")
    ax.set_ylabel("prey escape speed / predator speed ν")
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.93))
    letter(ax, "d")

    fig.tight_layout()
    save(fig, "FigS10_pattern_checks")


if __name__ == "__main__":
    main()
