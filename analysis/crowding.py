"""Predator crowding and chase success (experiment E22), Fig. 14.

    python3 analysis/crowding.py          → results/crowding_*.csv, figures/Fig14_crowding.*

Shrinking the arena with fixed numbers of predators and prey (as the simulator's arena slider
does) raises both densities. E22 separates arena size, predator density and prey density, and
the model counts, for every chase, whether the chased prey was taken by another predator and
whether it was already fleeing another predator when the chase began.

1. Chase success. The model's episode counter opens a "chase" whenever a prey is within R,
   including while a predator rests after giving up and cannot pursue, so at high prey density
   passing prey inflate the number of failed chases. We therefore report active chases, in
   which the predator pursued for at least one step (`p_capture_active`), and show the
   episode-based value for comparison, as the simulator reports it. Failures are split into
   chases lost because another predator caught the target (`fail_stolen`), and chases are split
   by whether the prey was already reacting to a threat when the chase began
   (`prealerted_active`, `prealerted_successes`).

2. Interference in the functional response. Captures in a run are Poisson with mean
   f * NZ * T. We fit the Beddington-DeAngelis form, with interference from the other predators,
       f = a n / (1 + a h n + gamma * P_other),   P_other = (NZ - 1) / L^dims,
   by quasi-likelihood to the arena, predator-number and prey-number designs of each prey
   behavior, and compare it with the type II form without interference by QAIC. gamma is in
   units of R^3 (volume per predator), and 1/gamma is the density of other predators that
   adds as much to the denominator as the first term. The Hassell-Varley exponent m comes from
   the predator-number design alone: log f = c - m log P at fixed prey density.

3. Arena size alone: chase success and intake against arena side at fixed densities.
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
from scipy.optimize import minimize
from scipy.special import gammaln

sys.path.insert(0, str(Path(__file__).resolve().parent))
from figio import save, PRINT_RC, DOUBLE
from palette import WES, TEXT, TEXT2, GRAY
from allometry import style, letter

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
plt.rcParams.update(PRINT_RC)

BEH = ["unaware", "flight", "flight, predator gives up", "flight + school", "flight + refuge"]
COL = dict(zip(BEH, [GRAY, WES[0], WES[4], WES[2], WES[1]]))


def data():
    d = pd.read_csv(RES / "crowding.csv")
    d["vol"] = d.L ** d.dims
    d["pred"] = d.NZ / d.vol
    d["pred_other"] = (d.NZ - 1) / d.vol
    d["prey"] = d.NP / d.vol
    d["expo"] = d.NZ * d.T_meas
    d["pc_all"] = d.successes / d.episodes
    d["pc"] = d.active_successes / d.active_episodes
    d["p_pre"] = d.prealerted_successes / d.prealerted_active
    d["p_fresh"] = (d.active_successes - d.prealerted_successes) / (d.active_episodes - d.prealerted_active)
    d["share_pre"] = d.prealerted_active / d.active_episodes
    d["stolen"] = d.fail_stolen / d.episodes
    d["prealert"] = d.chases_prealerted / d.chase_starts
    d["escape"] = (d.failures - d.fail_stolen) / d.episodes
    return d


def summary(d):
    g = (d.groupby(["design", "behavior", "L", "NZ", "NP"])
         [["pred", "prey", "pc", "pc_all", "stolen", "escape", "prealert", "share_pre", "p_pre", "p_fresh", "f"]].mean().reset_index())
    g.to_csv(RES / "crowding_summary.csv", index=False)
    return g


def _nll(theta, x, interf):
    la, lh = theta[0], theta[1]
    g = theta[2] if interf else 0.0
    a, h = np.exp(la), np.exp(lh)
    den = 1 + a * h * x.prey + g * x.pred_other
    if np.any(den <= 0):
        return 1e12
    mu = a * x.prey / den * x.expo
    return -np.sum(x.captures * np.log(mu) - mu - gammaln(x.captures + 1))


def fit_bd(d):
    rows = []
    for b in BEH:
        x = d[(d.behavior == b) & d.design.isin(["arena, fixed numbers", "predator number", "prey number"])]
        f0 = (x.captures.sum() / x.expo.sum()) / x.prey.mean()
        fits = {}
        for interf in (False, True):
            th0 = [np.log(f0), np.log(1.0)] + ([0.0] if interf else [])
            best = None
            for lh in (-2.0, 0.0, 2.0):
                th0[1] = lh
                r = minimize(_nll, th0, args=(x, interf), method="Nelder-Mead",
                             options=dict(maxiter=20000, xatol=1e-8, fatol=1e-8))
                r = minimize(_nll, r.x, args=(x, interf), method="BFGS")
                if best is None or r.fun < best.fun:
                    best = r
            fits[interf] = best
        full = fits[True]
        a, h = np.exp(full.x[:2]); g = full.x[2]
        mu = a * x.prey / (1 + a * h * x.prey + g * x.pred_other) * x.expo
        k = 3
        disp = np.sum((x.captures - mu) ** 2 / mu) / (len(x) - k)
        cov = full.hess_inv * disp if hasattr(full, "hess_inv") else np.full((3, 3), np.nan)
        se_g = np.sqrt(cov[2, 2])
        qaic = {i: 2 * fits[i].fun / disp + 2 * (3 if i else 2) for i in fits}
        rows.append(dict(behavior=b, runs=len(x), a=a, h=h, gamma=g, gamma_lo=g - 1.96 * se_g,
                         gamma_hi=g + 1.96 * se_g, dispersion=disp,
                         dQAIC_no_interference=qaic[False] - qaic[True],
                         pred_density_halving=(1 / g) if g > 0 else np.nan))
    return pd.DataFrame(rows)


def fit_hv(d):
    rows = []
    for b in BEH:
        x = d[(d.behavior == b) & (d.design == "predator number")]
        m = smf.glm("captures ~ np.log(pred)", x, family=sm.families.Poisson(),
                    offset=np.log(x.expo)).fit(scale="X2")
        s, (lo, hi) = m.params.iloc[1], m.conf_int().iloc[1]
        one = x[x.NZ == 1].f.mean(); top = x[x.NZ == x.NZ.max()].f.mean()
        p1 = x[x.NZ == 1].pc.mean(); pt = x[x.NZ == x.NZ.max()].pc.mean()
        st = x[x.NZ == x.NZ.max()]
        pre = st.prealerted_successes.sum() / max(st.prealerted_active.sum(), 1)
        fr = ((st.active_successes - st.prealerted_successes).sum()
              / max((st.active_episodes - st.prealerted_active).sum(), 1))
        rows.append(dict(behavior=b, m=-s, m_lo=-hi, m_hi=-lo,
                         intake_80_vs_1=top / one, chase_success_1=p1, chase_success_80=pt,
                         stolen_share_of_failures_80=st.fail_stolen.sum() / max(st.failures.sum(), 1),
                         prealerted_share_80=st.prealerted_active.sum() / st.active_episodes.sum(),
                         success_prealerted_80=pre, success_fresh_80=fr))
    return pd.DataFrame(rows)


def arena_alone(d):
    rows = []
    for b in BEH:
        x = d[(d.behavior == b) & (d.design == "arena, fixed densities")]
        # chase success as a binomial count of successes out of finished chases
        y = np.column_stack([x.active_successes, x.active_episodes - x.active_successes])
        g = sm.GLM(y, sm.add_constant(np.log(x.L)), family=sm.families.Binomial()).fit(scale="X2")
        q = smf.glm("captures ~ np.log(L)", x, family=sm.families.Poisson(),
                    offset=np.log(x.expo)).fit(scale="X2")
        rows.append(dict(behavior=b, pc_slope_logL=g.params.iloc[1], pc_p=g.pvalues.iloc[1],
                         intake_slope_logL=q.params.iloc[1], intake_p=q.pvalues.iloc[1],
                         pc_smallest=x[x.L == x.L.min()].pc.mean(), pc_largest=x[x.L == x.L.max()].pc.mean()))
    return pd.DataFrame(rows)


def figure(d, bd):
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 4.9))
    def lines(ax, design, xcol, ycol, ls="-", mk="o", **kw):
        for b in BEH:
            x = d[(d.design == design) & (d.behavior == b)].groupby(xcol)[ycol].agg(["mean", "std"])
            ax.errorbar(x.index, x["mean"], yerr=x["std"], color=COL[b], ls=ls, marker=mk, ms=2.5,
                        lw=0.9, capsize=0, elinewidth=0.5, **kw)
    ax = axes[0, 0]; style(ax)
    lines(ax, "arena, fixed numbers", "L", "pc")
    lines(ax, "arena, fixed numbers", "L", "pc_all", ls=":", mk="", alpha=0.6)
    ax.plot([], [], "k-", lw=0.9, label="active chases")
    ax.plot([], [], "k:", lw=0.9, label="all prey within R")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    ax.set(xscale="log", xlabel="arena side (R), 20 predators and 100 prey",
           ylabel="chases ending in capture")
    ax.set_xticks([4, 6, 10, 20]); ax.set_xticklabels(["4", "6", "10", "20"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    letter(ax, "a")
    ax = axes[0, 1]; style(ax)
    lines(ax, "arena, fixed densities", "L", "pc")
    ax.set(xscale="log", xlabel="arena side (R), fixed densities", ylabel="chases ending in capture",
           ylim=axes[0, 0].get_ylim())
    ax.set_xticks([5, 8, 14]); ax.set_xticklabels(["5", "8", "14"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    letter(ax, "b")
    ax = axes[0, 2]; style(ax)
    lines(ax, "predator number", "pred", "pc")
    ax.set(xscale="log", xlabel="predator density (per R³)", ylabel="chases ending in capture",
           ylim=axes[0, 0].get_ylim())
    letter(ax, "c")
    ax = axes[1, 0]; style(ax)
    lines(ax, "prey number", "prey", "pc")
    ax.set(xscale="log", xlabel="prey density (per R³), 20 predators", ylabel="chases ending in capture",
           ylim=axes[0, 0].get_ylim())
    letter(ax, "d")
    ax = axes[1, 1]; style(ax)
    for b in BEH[1:]:
        x = d[(d.design == "predator number") & (d.behavior == b) & (d.NZ >= 5)]
        g = x.groupby("pred")[["prealerted_successes", "prealerted_active", "active_successes",
                               "active_episodes"]].sum()
        fresh = (g.active_successes - g.prealerted_successes) / (g.active_episodes - g.prealerted_active)
        pre = g.prealerted_successes / g.prealerted_active
        ax.plot(g.index, fresh, "-o", color=COL[b], ms=2.5, lw=0.9)
        ax.plot(g.index, pre, "--s", color=COL[b], ms=2.5, lw=0.9, alpha=0.7)
    ax.set(xscale="log", xlabel="predator density (per R³)", ylabel="chases ending in capture",
           ylim=(0, 1.32)); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.plot([], [], "k-", lw=0.9, label="prey not yet fleeing")
    ax.plot([], [], "k--", lw=0.9, label="prey already fleeing another predator")
    ax.legend(frameon=False, loc="upper left", fontsize=6, handlelength=1.6, borderaxespad=0.1)
    letter(ax, "e")
    ax = axes[1, 2]; style(ax)
    xs = np.logspace(-3, np.log10(0.08), 60)
    for b in BEH:
        x = d[(d.design == "predator number") & (d.behavior == b)]
        one = x[x.NZ == 1].f.mean()
        m = x.groupby("pred").f.mean() / one
        ax.plot(m.index, m.values, "o", color=COL[b], ms=2.5)
        r = bd[bd.behavior == b].iloc[0]
        n = x.prey.iloc[0]; L3 = x.vol.iloc[0]
        po = np.maximum(xs - 1 / L3, 0)
        fb = r.a * n / (1 + r.a * r.h * n + r.gamma * po)
        ax.plot(xs, fb / (r.a * n / (1 + r.a * r.h * n)), color=COL[b], lw=0.9)
    ax.axhline(1, color=TEXT2, lw=0.5)
    ax.set(xscale="log", xlabel="predator density (per R³)", ylabel="intake per predator\nrelative to a lone predator")
    letter(ax, "f")
    h = [plt.Line2D([], [], color=COL[b], marker="o", ms=3, lw=0.9, label=b) for b in BEH]
    for a_ in axes.flat:
        a_.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.legend(handles=h, loc="upper center", ncol=5, frameon=False, fontsize=6, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "Fig14_crowding")


def main():
    d = data()
    summary(d)
    bd = fit_bd(d); hv = fit_hv(d); ar = arena_alone(d)
    out = bd.merge(hv, on="behavior").merge(ar, on="behavior")
    out.to_csv(RES / "crowding_fits.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(out.round(4).to_string())
    figure(d, bd)


if __name__ == "__main__":
    main()
