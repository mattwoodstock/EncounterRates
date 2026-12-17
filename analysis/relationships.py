"""Every trait–response relationship in the database-derived runs (Appendix S5, Figs S12–S…).

    python3 analysis/relationships.py   (after analysis/allometry.py)

Writes
  figures/appendix_S5/FigS12_trait_covariation      pairwise covariation of the database-derived inputs
  figures/appendix_S5/FigS13_spearman_3D, S14_2D     Spearman correlations of every response with every
                                         input, by prey behavior
  figures/appendix_S5/FigS15_standardized_effects    standardized partial effects from multiple regression
  figures/appendix_S5/FigS16_… onwards               one figure per response and space: the response
                                         against each of 28 inputs, colored by prey behavior
  results/relationships_spearman.csv, results/relationships_multiple_regression.csv,
  manuscript/appendix_S5_captions.md     captions in figure order
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
from matplotlib.ticker import LogLocator, NullFormatter, MaxNLocator

from figio import save, PRINT_RC, DOUBLE
from palette import WES, TEXT, TEXT2, GRID, GRAY
import allometry as al

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SUB = "appendix_S5"
plt.rcParams.update(PRINT_RC)
BEH, COL = al.BEH, al.COL

# inputs: column, label, log axis
X = [("Lz", "predator length (m)", True), ("Lp", "prey length (m)", True),
     ("ratio", "length ratio", True), ("Mz", "predator mass (g)", True),
     ("Mp", "prey mass (g)", True), ("mass_ratio", "mass ratio", True),
     ("T", "temperature (°C)", False), ("Uz", "predator burst speed (m/s)", True),
     ("Up", "prey burst speed (m/s)", True), ("nu", "speed ratio prey:predator", True),
     ("search_speed", "predator search speed (m/s)", True), ("cz", "predator cruise:burst", False),
     ("cp", "prey cruise:burst", False), ("R", "detection distance R (m)", True),
     ("kappa", "R / prey length", True), ("rho", "prey detection / R", False),
     ("rc", "strike distance / R", False), ("omega", "turning advantage ω", True),
     ("ctz", "predator turning radius (BL)", False), ("ctp", "prey turning radius (BL)", False),
     ("phi", "refuge or school fraction φ", False), ("miss_s", "pause after miss (s)", False),
     ("Ez", "E predator speed (eV)", False), ("Ep", "E prey speed (eV)", False),
     ("dE", "E prey − E predator (eV)", False), ("tau_h_s", "handling time τh (s)", True),
     ("QB", "Q/B (per year)", True), ("tau_d_s", "meal interval τd (s)", True)]

# responses: column, label, log axis, source (d = all runs, g = budget subset)
Y = [("a_day", "attack rate a (m³ or m² d⁻¹)", True),
     ("enc_day", "encounter kernel a/p (m³ or m² d⁻¹)", True),
     ("p_capture", "capture probability p", False),
     ("p_strike", "strike success", False),
     ("frac_fleeing", "share of encounters with prey fleeing", False),
     ("t_pursuit_s", "mean pursuit duration (s)", True),
     ("h_behav_s", "chase time per capture t̄p/p (s)", True),
     ("h_s", "handling time h (s)", True),
     ("h_share", "share of h from pursuit", True),
     ("a_vs_unaware", "a / a for unaware prey", True),
     ("H_biomass", "half-saturation prey biomass (g m⁻³ or m⁻²)", True),
     ("n_star_SI", "prey density to meet ration n* (m⁻³ or m⁻²)", True),
     ("n_star_vs_unaware", "n* / n* for unaware prey", True),
     ("chases_per_meal", "chases per meal", True),
     ("chase_share_1", "chase share of foraging time at n*", True),
     ("chase_share_10", "chase share of foraging time at 10 n*", True),
     ("chase_energy_share_1", "chase share of activity energy at n*", True),
     ("activity_cost_SMR_1", "activity cost / SMR at n*", True),
     ("activity_cost_SMR_10", "activity cost / SMR at 10 n*", True),
     ("smr_mgO2_h", "SMR (mg O₂ h⁻¹)", True)]


def data():
    d = al.load()
    g = pd.read_csv(RES / "allometry_budget.csv")
    d["mass_ratio"] = d.Mz / d.Mp
    d["search_speed"] = d.cz * d.Uz
    d["kappa"] = d.R / d.Lp
    d["a_day"] = d.a_SI * 86400
    d["enc_day"] = d.a_SI / d.p_capture * 86400
    d["t_pursuit_s"] = d.t_pursuit * d.T_unit_s
    d["h_share"] = d.h_behav_s / d.h_s
    d["H_biomass"] = d.Mp / (d.a_SI * np.maximum(d.h_s, d.tau_d_s))
    u = d[d.behavior == "unaware"].set_index(["draw", "dims"]).a_SI
    d["a_vs_unaware"] = d.a_SI.values / u.reindex(pd.MultiIndex.from_frame(d[["draw", "dims"]])).values
    d.loc[d.behavior == "unaware", "a_vs_unaware"] = np.nan
    cols = ["n_star_SI", "n_star_vs_unaware", "chases_per_meal", "chase_share_1", "chase_share_10",
            "chase_energy_share_1", "activity_cost_SMR_1", "activity_cost_SMR_10", "smr_mgO2_h"]
    d = d.merge(g[["draw", "dims", "behavior"] + cols], on=["draw", "dims", "behavior"], how="left")
    d.loc[d.behavior == "unaware", "n_star_vs_unaware"] = np.nan
    return d.replace([np.inf, -np.inf], np.nan)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(color=GRID, lw=0.3); ax.set_axisbelow(True)
    ax.tick_params(labelsize=6, length=1.5, pad=1)


def binned(x, y, logx, k=8):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3 * k or np.unique(x).size < k:
        return None
    q = np.quantile(np.log(x) if logx else x, np.linspace(0, 1, k + 1))
    xx = np.log(x) if logx else x
    idx = np.clip(np.searchsorted(q, xx, side="right") - 1, 0, k - 1)
    mx = [np.median(x[idx == i]) for i in range(k) if (idx == i).sum() >= 5]
    my = [np.median(y[idx == i]) for i in range(k) if (idx == i).sum() >= 5]
    return mx, my


def response_grid(d, ycol, ylab, ylog, dims, stem):
    dd = d[d.dims == dims]
    fig, axes = plt.subplots(6, 5, figsize=(DOUBLE, 8.6))
    axes = axes.ravel()
    for ax, (xcol, xlab, xlog) in zip(axes, X):
        style(ax)
        for b in BEH:
            s = dd[dd.behavior == b]
            x, y = s[xcol].values.astype(float), s[ycol].values.astype(float)
            ok = np.isfinite(x) & np.isfinite(y)
            if xlog: ok &= x > 0
            if ylog: ok &= y > 0
            if ok.sum() == 0:
                continue
            ax.scatter(x[ok], y[ok], s=1.2, color=COL[b], lw=0, alpha=0.35, rasterized=True)
            m = binned(x[ok], y[ok], xlog)
            if m:
                ax.plot(*m, color=COL[b], lw=1.0)
        ax.set_xlabel(xlab, fontsize=6, labelpad=1)
        for axis, lg in ((ax.xaxis, xlog), (ax.yaxis, ylog)):
            if lg:
                (ax.set_xscale if axis is ax.xaxis else ax.set_yscale)("log")
                axis.set_major_locator(LogLocator(base=10, numticks=4))
                axis.set_minor_formatter(NullFormatter())
            else:
                axis.set_major_locator(MaxNLocator(4))
    for ax in axes[len(X):]:
        ax.axis("off")
    ax = axes[len(X)]
    for b in BEH:
        ax.plot([], [], "o-", color=COL[b], ms=2.5, lw=1, label=b)
    ax.legend(frameon=False, loc="center", fontsize=6.5, title=f"{dims}D", title_fontsize=7)
    fig.supylabel(ylab, fontsize=7)
    fig.tight_layout(h_pad=0.6, w_pad=0.4, rect=(0.015, 0, 1, 1))
    save(fig, stem, SUB)


def covariation(d):
    u = d[(d.behavior == "unaware") & (d.dims == 3)]
    keys = ["Lz", "Lp", "Mz", "Mp", "T", "Uz", "Up", "search_speed", "R", "kappa", "ctz", "ctp",
            "tau_h_s", "QB", "tau_d_s", "Ez", "Ep"]
    lab = {k: l for k, l, _ in X}
    lab.update(search_speed="search speed (m/s)")
    lg = {k: g for k, _, g in X}
    n = len(keys)
    fig, axes = plt.subplots(n, n, figsize=(DOUBLE, DOUBLE))
    for i, yi in enumerate(keys):
        for j, xj in enumerate(keys):
            ax = axes[i, j]
            ax.set_xticks([]); ax.set_yticks([])
            for s_ in ax.spines.values():
                s_.set_linewidth(0.3)
            x = np.log10(u[xj]) if lg[xj] else u[xj]
            y = np.log10(u[yi]) if lg[yi] else u[yi]
            if j > i:
                r = spearmanr(x, y, nan_policy="omit").statistic
                ax.set_facecolor(plt.cm.RdBu_r(0.5 + r / 2))
                ax.text(0.5, 0.5, f"{r:.2f}", ha="center", va="center", fontsize=6,
                        color="white" if abs(r) > 0.6 else TEXT)
            elif j == i:
                ax.hist(x.dropna(), bins=20, color=WES[0], lw=0)
            else:
                ax.scatter(x, y, s=0.4, color=TEXT, lw=0, alpha=0.5, rasterized=True)
            if i == n - 1:
                ax.set_xlabel(lab[xj] + (" (log)" if lg[xj] else ""), fontsize=6, rotation=90, ha="right",
                              va="top", rotation_mode="anchor")
            if j == 0:
                ax.set_ylabel(lab[yi] + (" (log)" if lg[yi] else ""), fontsize=6, rotation=0, ha="right",
                              va="center")
    fig.subplots_adjust(wspace=0.05, hspace=0.05, left=0.2, bottom=0.2, right=0.99, top=0.99)
    save(fig, "FigS12_trait_covariation", SUB)


SHORT = dict(a_day="a", enc_day="a/p", p_capture="p", p_strike="strike success",
             frac_fleeing="fleeing share", t_pursuit_s="pursuit duration", h_behav_s="chase per capture",
             h_s="h", h_share="pursuit share of h", a_vs_unaware="a / a unaware",
             H_biomass="half-saturation", n_star_SI="n*", n_star_vs_unaware="n* / n* unaware",
             chases_per_meal="chases per meal", chase_share_1="chase time n*",
             chase_share_10="chase time 10n*", chase_energy_share_1="chase energy n*",
             activity_cost_SMR_1="activity n*", activity_cost_SMR_10="activity 10n*", smr_mgO2_h="SMR")
DRAW = {}


def spearman(d):
    rows = []
    for dims in (3, 2):
        for b in BEH:
            s = d[(d.dims == dims) & (d.behavior == b)]
            for yc, _, _ in Y:
                for xc, _, _ in X:
                    ok = s[[xc, yc]].dropna()
                    if len(ok) < 10 or ok[xc].nunique() < 3 or ok[yc].nunique() < 3:
                        continue
                    r = spearmanr(ok[xc], ok[yc])
                    rows.append(dict(dims=dims, behavior=b, response=yc, input=xc,
                                     rho=r.statistic, p=r.pvalue, n=len(ok)))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "relationships_spearman.csv", index=False, float_format="%.4g")
    for k, dims in ((13, 3), (14, 2)):
        if not DRAW.get("spearman", True):
            continue
        fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 8.2), sharey=True, sharex=True)
        for ax, b in zip(axes.ravel(), BEH):
            m = out[(out.dims == dims) & (out.behavior == b)].pivot(index="input", columns="response", values="rho")
            m = m.reindex(index=[x for x, _, _ in X], columns=[y for y, _, _ in Y])
            im = ax.imshow(m.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
            ax.set_xticks(range(len(Y))); ax.set_xticklabels([SHORT[y] for y, _, _ in Y], rotation=90, fontsize=6)
            ax.set_yticks(range(len(X))); ax.set_yticklabels([l for _, l, _ in X], fontsize=6)
            ax.tick_params(length=1.5, pad=1, labelbottom=True)
            ax.set_title(b, fontsize=7.5, color=COL[b] if b != "unaware" else TEXT)
            for s_ in ax.spines.values():
                s_.set_visible(False)
        fig.tight_layout(h_pad=1.0, w_pad=0.5, rect=(0, 0, 0.93, 1))
        cax = fig.add_axes([0.945, 0.35, 0.015, 0.3])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label("Spearman ρ", fontsize=6.5); cb.ax.tick_params(labelsize=6)
        save(fig, f"FigS{k}_spearman_{dims}D", SUB)
    return out


def multiple_regression(d):
    """Standardized partial effects of the independent inputs on log responses."""
    ins = ["lnMz", "lnMp", "invkT", "ln_kappa", "cz", "cp", "ctz", "ctp", "phi", "miss_s",
           "Ez", "Ep", "ln_tau_h", "ln_QB"]
    names = dict(lnMz="ln predator mass", lnMp="ln prey mass", invkT="temperature (1/kT₀ − 1/kT)",
                 ln_kappa="ln R / prey length", cz="predator cruise:burst", cp="prey cruise:burst",
                 ctz="predator turning radius", ctp="prey turning radius", phi="φ",
                 miss_s="pause after miss", Ez="E predator speed", Ep="E prey speed",
                 ln_tau_h="ln handling time τh", ln_QB="ln Q/B")
    d = d.assign(ln_kappa=np.log(d.kappa), ln_tau_h=np.log(d.tau_h_s), ln_QB=np.log(d.QB))
    resp = [("a_day", "ln a"), ("enc_day", "ln encounter kernel"), ("p_capture", "logit p"),
            ("h_behav_s", "ln chase time per capture"), ("h_s", "ln h"), ("n_star_SI", "ln n*"),
            ("chase_share_10", "logit chase share 10 n*")]
    rows = []
    for dims in (3, 2):
        for b in BEH:
            s = d[(d.dims == dims) & (d.behavior == b)].copy()
            for yc, ylab in resp:
                y = s[yc]
                if ylab.startswith("logit"):
                    y = np.log(y / (1 - y))
                else:
                    y = np.log(y)
                z = s[ins].copy()
                z["y"] = y
                z = z.replace([np.inf, -np.inf], np.nan).dropna()
                if len(z) < 40:
                    continue
                z = (z - z.mean()) / z.std()
                m = smf.ols("y ~ " + " + ".join(ins), z).fit()
                ci = m.conf_int()
                for t in ins:
                    rows.append(dict(dims=dims, behavior=b, response=ylab, input=names[t],
                                     beta=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1],
                                     p=m.pvalues[t], r2=m.rsquared, n=int(m.nobs)))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "relationships_multiple_regression.csv", index=False, float_format="%.4g")
    fig, axes = plt.subplots(2, len(resp), figsize=(DOUBLE, 5.6), sharey=True)
    for i, dims in enumerate((3, 2)):
        for j, (_, ylab) in enumerate(resp):
            ax = axes[i, j]; style(ax)
            for k, b in enumerate(BEH):
                s = out[(out.dims == dims) & (out.behavior == b) & (out.response == ylab)]
                if s.empty:
                    continue
                yy = np.arange(len(ins)) + (k - 1.5) * 0.18
                ax.errorbar(s.beta, yy[:len(s)], xerr=[s.beta - s.lo, s.hi - s.beta], fmt="o",
                            ms=1.8, lw=0.6, color=COL[b])
            ax.axvline(0, color=TEXT2, lw=0.5)
            ax.set_yticks(range(len(ins))); ax.set_yticklabels([names[t] for t in ins], fontsize=6)
            ax.invert_yaxis() if j == 0 and i == 0 else None
            ax.set_title(f"{ylab}\n({dims}D)", fontsize=6.5)
            ax.set_xlabel("standardized β", fontsize=6)
    for b in BEH:
        axes[0, -1].plot([], [], "o", color=COL[b], ms=3, label=b)
    axes[0, -1].legend(frameon=False, fontsize=6, loc="lower right")
    fig.tight_layout(w_pad=0.3)
    save(fig, "FigS15_standardized_effects", SUB)
    return out


CAP_GRID = ("{ylab} against each database-derived input for the {dims}D runs. Each point is one "
            "predator–prey pair and prey behavior (400 pairs per behavior), and lines join the "
            "medians of eight quantile bins of the input. Colors mark prey behavior: gray unaware, "
            "blue flight, green flight with schooling, orange flight with a refuge. {note}")
NOTES = {"a_vs_unaware": "Unaware prey are omitted because the ratio is 1 by definition.",
         "n_star_vs_unaware": "Unaware prey are omitted because the ratio is 1 by definition.",
         "rho": ""}
BUDGET = {"n_star_SI", "n_star_vs_unaware", "chases_per_meal", "chase_share_1", "chase_share_10",
          "chase_energy_share_1", "activity_cost_SMR_1", "activity_cost_SMR_10", "smr_mgO2_h"}


def main():
    import sys
    quick = len(sys.argv) > 1 and sys.argv[1] == "spearman"   # redraw Figs S13–S14 and captions only
    d = data()
    caps = []
    if not quick:
        covariation(d)
    caps.append(("S12", "Covariation of the database-derived inputs across the 400 predator–prey "
                 "pairs (3D runs, unaware prey). The diagonal shows histograms, the lower triangle "
                 "scatterplots and the upper triangle Spearman correlations, shaded from blue "
                 "(negative) to red (positive). Variables marked log are on a log10 scale."))
    spearman(d)
    for k, dims in (("S13", 3), ("S14", 2)):
        caps.append((k, f"Spearman correlations between every response (columns) and every input "
                     f"(rows) in the {dims}D runs, by prey behavior. Blank cells mark responses "
                     "that are undefined for a behavior or have fewer than ten pairs. In the response "
                     "labels, a is the attack rate and a/p the encounter kernel, p is the capture "
                     "probability, fleeing share is the share of encounters with prey fleeing, "
                     "pursuit duration is the mean duration of a pursuit, chase per capture is the "
                     "chase time per capture and h is the handling time. Half-saturation is the "
                     "half-saturation prey biomass, n* is the prey density needed to meet the "
                     "ration, chase time n* and 10n* are the chase shares of foraging time at n* "
                     "and 10 n*, chase energy n* is the chase share of activity energy at n*, "
                     "activity n* and 10n* are activity costs relative to the standard metabolic "
                     "rate and SMR is the standard metabolic rate."))
    if not quick:
        multiple_regression(d)
    caps.append(("S15", "Standardized partial effects (± 95% confidence intervals) of 14 "
                 "independently drawn inputs on seven log or logit responses, from ordinary "
                 "least squares on standardized variables, in 3D (top) and 2D (bottom). Colors "
                 "mark prey behavior as in Fig. 10. Effects of predator and prey mass include "
                 "every trait that the database relationships tie to mass, such as speed, "
                 "detection distance and ration."))
    k = 16
    for ycol, ylab, ylog in Y:
        for dims in (3, 2):
            stem = f"FigS{k}_{ycol}_{dims}D"
            if not quick:
                response_grid(d, ycol, ylab, ylog, dims, stem)
            note = NOTES.get(ycol, "")
            if ycol in BUDGET:
                note = (note + " Budget responses use pairs with at least five captures.").strip()
            caps.append((f"S{k}", CAP_GRID.format(ylab=ylab[0].upper() + ylab[1:], dims=dims,
                                                  note=note).strip(), stem))
            k += 1
    with open(ROOT / "manuscript" / "appendix_S5_captions.md", "w") as f:
        for c in caps:
            f.write(f"{c[0]}\t{c[-1] if len(c) == 3 else ''}\t{c[1]}\n")
    print(f"last figure S{k - 1}")


if __name__ == "__main__":
    main()
