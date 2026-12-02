"""Analysis and figures for the EncounterABM manuscript.

    python3 analysis/make_figures.py

Reads results/*.csv (from experiments/run_experiments.jl), writes figures/*.png and
results/fr_fits.csv.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)

# Reference palette (dataviz skill): categorical slots + ordinal blue ramp (steps 250→700).
from palette import WES, zissou
from figio import save, PRINT_RC, SINGLE, DOUBLE
CAT = WES[:4]
TEXT2, GRID = "#666666", "#e5e5e5"


def ramp(k):
    """k ordered colours from the blue ramp, light→dark."""
    return zissou(k)


plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": TEXT2, "axes.labelcolor": "#191919", "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "lines.linewidth": 2, "lines.markersize": 5, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight",
})
plt.rcParams.update(PRINT_RC)


def gs_mean_speed(u, v):
    u, v = np.asarray(u, float), np.asarray(v, float)
    hi, lo = np.maximum(u, v), np.minimum(u, v)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(hi > 0, (lo**2 + 3 * hi**2) / (3 * hi), 0.0)


def type2(n, a, h):
    return a * n / (1 + a * h * n)


def real(n, a, h, q):
    return a * n**q / (1 + a * h * n**q)


def label_panel(ax, s):
    ax.text(-0.14, 1.04, s, transform=ax.transAxes, fontweight="bold", va="bottom")


# ---------------------------------------------------------------- Fig. 2 validation
def fig_validation():
    v = pd.read_csv(RES / "validation.csv")
    v["norm"] = v.f / (np.pi * v.rc**2 * v.n)          # = mean relative speed
    t = pd.read_csv(RES / "timestep.csv")
    if "scenario" not in t:
        t["scenario"] = "pursuit_evasion"
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6))
    ax = axes[0]
    nus = np.linspace(0, 2, 200)
    for k, (uz, name) in enumerate([(1.0, "cruising collector (u = 1)"),
                                    (0.0, "stationary collector (u = 0)")]):
        ax.plot(nus, gs_mean_speed(uz, nus), color=CAT[k], lw=1.5, label=f"theory, {name}")
        for tau, mk, fill in [(np.inf, "o", CAT[k]), (0.2, "o", "white")]:
            s = v[(v.uz == uz) & (v.tau_z == tau)].groupby("nu").norm.agg(["mean", "std"])
            ax.errorbar(s.index, s["mean"], s["std"], fmt=mk, mfc=fill, mec=CAT[k],
                        ecolor=CAT[k], ms=3.5, lw=0.8, capsize=0)
    ax.plot([], [], "o", color=TEXT2, label="simulated, ballistic")
    ax.plot([], [], "o", mfc="white", mec=TEXT2, label="simulated, diffusive (τ = 0.2)")
    ax.set(xlabel="prey speed ν (units of predator speed)",
           ylabel="encounter rate / (π r²n)")
    ax.legend(loc="upper left", fontsize=6.2)
    label_panel(ax, "a")

    ax = axes[1]
    for k, (scen, name) in enumerate([("kinetic", "no pursuit"),
                                      ("pursuit_evasion", "pursuit + evasion")]):
        sub = t[t.scenario == scen]
        if sub.empty:
            continue
        ref = sub[(sub.swept) & (sub.dt == sub.dt.min())].f.mean()
        for swept, ls, mk in [(True, "-", "o"), (False, "--", "s")]:
            s = sub[sub.swept == swept].groupby("dt").f.mean() / ref
            ax.plot(s.index, s.values, ls, marker=mk, color=CAT[k],
                    label=f"{name}, {'swept' if swept else 'endpoint'} test")
    ax.axhline(1, color=TEXT2, lw=0.8)
    ax.set_xscale("log")
    ax.set_xticks([0.0125, 0.025, 0.05, 0.1, 0.2, 0.4])
    ax.set_xticklabels(["0.0125", "0.025", "0.05", "0.1", "0.2", "0.4"])
    ax.minorticks_off()
    ax.set(xlabel="time step Δt (units of R/v)",
           ylabel="capture rate / converged value")
    ax.legend(fontsize=6.2, loc="lower left")
    label_panel(ax, "b")
    fig.tight_layout()
    save(fig, "FigS1_validation")
    plt.close(fig)


# ---------------------------------------------------------- functional-response fits
def fit_functional_responses(fa):
    fa = fa.copy()
    # runs with no completed episode (chase lock at speed parity) have undefined components
    for c in ["lambda", "p_capture", "t_pursuit"]:
        fa.loc[fa.episodes == 0, c] = np.nan
    g = fa.groupby(["nu", "rho", "n"]).agg(
        f=("f", "mean"), f_sd=("f", "std"), lam=("lambda", "mean"),
        p=("p_capture", "mean"), tp=("t_pursuit", "mean"), tau_h=("tau_h", "first"),
    ).reset_index()
    rows = []
    for (nu, rho), d in g.groupby(["nu", "rho"]):
        d = d.sort_values("n")
        if (d.f <= 0).any():
            rows.append(dict(nu=nu, rho=rho, a_fit=np.nan, h_fit=np.nan, q_real=np.nan))
            continue
        sig = np.maximum(d.f.values * 0.05, d.f_sd.fillna(0).values)
        try:
            (a, h), _ = curve_fit(type2, d.n, d.f, p0=[1, 2], sigma=sig, bounds=(0, np.inf),
                                  maxfev=20000)
        except RuntimeError:
            a = h = np.nan
        try:
            (ar, hr, q), cov = curve_fit(real, d.n, d.f, p0=[1, 2, 1], sigma=sig,
                                         bounds=([0, 0, 0.3], [np.inf, np.inf, 3]),
                                         maxfev=20000)
            q_se = np.sqrt(np.diag(cov))[2]
        except RuntimeError:
            q, q_se = np.nan, np.nan
        low, high = d.iloc[:2], d.iloc[-3:]
        # mechanistic components: attack rate from low density, handling from high density
        a_mech = float(np.mean(low.lam * low.p / low.n))
        h_mech = float(np.mean(high.tau_h + high.tp / high.p))
        rows.append(dict(nu=nu, rho=rho, a_fit=a, h_fit=h, q_real=q, q_se=q_se,
                         a_mech=a_mech, h_mech=h_mech,
                         a_gs=np.pi * gs_mean_speed(1.0, nu),
                         f_max_sim=float(d.f.max())))
    fits = pd.DataFrame(rows)
    fits.to_csv(RES / "fr_fits.csv", index=False, float_format="%.5g")
    return g, fits


# ------------------------------------------------------------ Fig. 3 functional responses
NU_SHOW = [0.0, 0.5, 0.75, 0.9, 1.0, 1.25]
RHO_SHOW = [0.0, 0.25, 0.5, 1.0, 2.0]


def fig_functional_response(g, fits):
    fig = plt.figure(figsize=(DOUBLE, 4.6))
    gs = fig.add_gridspec(2, 10, height_ratios=[1, 1], hspace=0.55, wspace=1.2)
    top = [fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(5)]
    for ax in top[1:]:
        ax.sharey(top[0]); ax.tick_params(labelleft=False)
    cols = ramp(len(NU_SHOW))
    nn = np.logspace(-2.1, 0.4, 100)
    for ax, rho in zip(top, RHO_SHOW):
        for c, nu, mk in zip(cols, NU_SHOW, ["o", "o", "o", "o", "s", "^"]):
            d = g[(g.rho == rho) & np.isclose(g.nu, nu)].sort_values("n")
            ax.plot(d.n, d.f, mk, color=c, ms=3.5 if mk == "o" else 4, label=f"{nu:g}")
            ft = fits[(fits.rho == rho) & np.isclose(fits.nu, nu)]
            if len(ft) and np.isfinite(ft.a_fit.iloc[0]) and nu < 1:
                ax.plot(nn, type2(nn, ft.a_fit.iloc[0], ft.h_fit.iloc[0]), color=c, lw=1.5)
        ax.set(xscale="log", title="blind prey (ρ = 0)" if rho == 0 else f"ρ = {rho:g}",
               xlabel="prey density n")
    top[0].set_ylabel("captures per predator\nper unit time")
    fig.legend(*top[0].get_legend_handles_labels(), title="prey speed ν", loc="upper center",
               ncol=6, fontsize=6.2, title_fontsize=6.2, bbox_to_anchor=(0.5, 1.03))
    label_panel(top[0], "a")
    # fitted parameters
    axa = fig.add_subplot(gs[1, 1:5]); axh = fig.add_subplot(gs[1, 6:10])
    f = fits[fits.nu < 1]
    rcols = ramp(len(RHO_SHOW))
    for c, rho in zip(rcols, RHO_SHOW):
        s_ = f[f.rho == rho].sort_values("nu")
        lab = "blind" if rho == 0 else f"ρ = {rho:g}"
        axa.plot(s_.nu, s_.a_fit, "o-", color=c, ms=4, label=lab)
        if rho <= 1:
            axh.plot(s_.nu, s_.h_fit, "o-", color=c, ms=4, label=lab)
    axh.axhline(2.0, color=TEXT2, lw=0.8, ls="--")
    axh.text(0.45, 1.3, "physiological handling time", color=TEXT2, fontsize=6.2)
    axa.set(xlabel="prey escape speed ν", ylabel="fitted attack rate a", ylim=(0, None))
    axh.set(xlabel="prey escape speed ν", ylabel="fitted handling time h", ylim=(0, None))
    axa.legend(fontsize=6.2, title="prey flight\nradius", title_fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
    label_panel(axa, "b"); label_panel(axh, "c")
    save(fig, "Fig2_flight_functional_responses")
    plt.close(fig)


# -------------------------------------------------------------- Fig. 4 decomposition
def fig_decomposition(g, fits, n_ref=0.05):
    d = g[np.isclose(g.n, n_ref)]
    cols = ramp(len(RHO_SHOW))
    fig, axes = plt.subplots(1, 4, figsize=(DOUBLE, 2.1))
    nus = np.linspace(0, 1.5, 100)
    axes[0].plot(nus, np.pi * gs_mean_speed(1, nus), color=TEXT2, lw=1, ls="--",
                 label="mass-action kernel (π R² ū)")
    for c, rho in zip(cols, RHO_SHOW):
        s = d[d.rho == rho].sort_values("nu")
        lab = "blind" if rho == 0 else f"ρ = {rho:g}"
        axes[0].plot(s.nu, s.lam / s.n, "o-", color=c, label=lab, ms=4)
        axes[1].plot(s.nu, s.p, "o-", color=c, ms=4)
        axes[2].plot(s.nu, s.tp, "o-", color=c, ms=4)
        ft = fits[fits.rho == rho].sort_values("nu")
        axes[3].plot(ft.nu, ft.a_mech / ft.a_gs.where(ft.nu >= 0), "o-", color=c, ms=4)
    axes[0].set(ylabel="detection kernel λ/n", xlabel="prey speed ν")
    axes[1].set(ylabel="capture probability p", xlabel="prey speed ν", ylim=(0, 1.05))
    axes[2].set(ylabel="mean pursuit time t̄ₚ", xlabel="prey speed ν", yscale="log")
    axes[3].set(ylabel="attack rate / mass-action kernel", xlabel="prey speed ν", ylim=(0, None))
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=6,
               fontsize=7, bbox_to_anchor=(0.5, 1.08))
    for ax, s in zip(axes, "abcd"):
        label_panel(ax, s)
    fig.tight_layout()
    save(fig, "FigS2_decomposition")
    plt.close(fig)


def fig_mech_vs_fit(fits):
    f = fits.dropna(subset=["a_fit", "h_fit"])
    f = f[(f.h_fit < 1e3) & (f.a_fit > 0) & (f.nu < 1)]   # Type II regime only
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.9))
    for ax, (x, y, lab) in zip(axes, [("a_mech", "a_fit", "attack rate a"),
                                      ("h_mech", "h_fit", "handling time h")]):
        ax.scatter(f[x], f[y], s=18, color=CAT[0], edgecolor="white", linewidth=0.5)
        lo = min(f[x].min(), f[y].min()); hi = max(f[x].max(), f[y].max())
        ax.plot([lo, hi], [lo, hi], color=TEXT2, lw=1, ls="--")
        ax.set(xscale="log", yscale="log", xlabel=f"{lab}, from components",
               ylabel=f"{lab}, fitted Type II")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for ax, s in zip(axes, "ab"):
        label_panel(ax, s)
    fig.tight_layout()
    save(fig, "FigS3_mechanistic_vs_fitted")
    plt.close(fig)


# -------------------------------------------------------------- Fig. 5 spatial structure
def fig_spatial(fa, n_ref=1.0, rho=1.0):
    gr = pd.read_csv(RES / "factorial_gr.csv")
    fa2 = fa[["run_id", "nu", "rho", "n"]]
    gr = gr.merge(fa2, on="run_id")
    nus = [0.0, 0.5, 0.75, 0.9]          # ν ≥ 1 omitted: chase lock / no captures
    cols = ramp(len(nus))
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5))
    for c, nu in zip(cols, nus):
        s = gr[np.isclose(gr.nu, nu) & (gr.rho == rho) & np.isclose(gr.n, n_ref)]
        s = s.groupby("r").g.mean()
        axes[0].plot(s.index, s.values, color=c, label=f"ν = {nu:g}")
        l = fa[np.isclose(fa.nu, nu) & (fa.rho == rho)].groupby("n").apply(
            lambda d: (d.local_mean / d.local_expected).mean(), include_groups=False)
        axes[1].plot(l.index, l.values, "o-", color=c, ms=4)
    axes[0].axhline(1, color=TEXT2, lw=0.8)
    axes[0].axvline(1, color=TEXT2, lw=0.8, ls=":")
    axes[0].set(xlabel="predator–prey distance r (units of R)",
                ylabel="pair correlation g(r)")
    axes[0].legend(fontsize=6.2)
    axes[1].axhline(1, color=TEXT2, lw=0.8)
    axes[1].set(xscale="log", xlabel="prey density n", ylim=(0, None),
                ylabel="local / uniform prey count")
    for ax, s in zip(axes, "ab"):
        label_panel(ax, s)
    fig.tight_layout()
    save(fig, "FigS4_spatial_structure")
    plt.close(fig)


# -------------------------------------------------------------- Fig. 6 predator density
def fig_predators():
    p = pd.read_csv(RES / "predators.csv")
    g = p.groupby(["nu", "NZ"]).agg(f=("f", "mean"), pc=("p_capture", "mean")).reset_index()
    nus = sorted(g.nu.unique())
    cols = ramp(len(nus))
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5))
    for c, nu in zip(cols, nus):
        s = g[g.nu == nu]
        axes[0].plot(s.NZ / 1000, s.f, "o-", color=c, ms=4, label=f"ν = {nu:g}")
        axes[1].plot(s.NZ / 1000, s.pc, "o-", color=c, ms=4)
    axes[0].set(xscale="log", yscale="log", xlabel="predator density",
                ylabel="captures per predator per R/v")
    axes[1].set(xscale="log", xlabel="predator density", ylabel="capture probability p",
                ylim=(0, 1.05))
    axes[0].legend(fontsize=6.2, title="prey speed", title_fontsize=7)
    for ax, s in zip(axes, "ab"):
        label_panel(ax, s)
    fig.tight_layout()
    save(fig, "FigS5_predator_density")
    plt.close(fig)


# -------------------------------------------------------------- Fig. 7 gear / foraging mode
def fig_gear():
    d = pd.read_csv(RES / "gear.csv")
    g = d.groupby(["mode", "rho", "nu"]).f.agg(["mean", "std"]).reset_index()
    rhos = sorted(g.rho.unique())
    cols = ramp(len(rhos))
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5), sharey=True)
    nus = np.linspace(0.05, 1.5, 100)
    for ax, mode, uz, title in [(axes[0], "passive", 0.0, "stationary (ambush / passive gear)"),
                                (axes[1], "active", 1.0, "cruising (active / towed gear)")]:
        ax.plot(nus, np.pi * 0.25**2 * gs_mean_speed(uz, nus) * 0.25, color=TEXT2, lw=1,
                ls="--", label="mass action, no avoidance")
        for c, rho in zip(cols, rhos):
            s = g[(g["mode"] == mode) & (g.rho == rho)]
            ax.errorbar(s.nu, s["mean"], s["std"], fmt="o-", color=c, ms=4, lw=1.5,
                        capsize=0, label="no detection" if rho == 0 else f"detects at {rho:g} R")
        ax.set(title=title, xlabel="fish speed ν (units of tow speed)")
    axes[0].set_ylabel("catch per collector per R/v")
    axes[1].legend(fontsize=6.2, loc="upper left")
    for ax, s in zip(axes, "ab"):
        label_panel(ax, s)
    fig.tight_layout()
    save(fig, "FigS9_foraging_mode_gear")
    plt.close(fig)


# -------------------------------------------------------------- Fig. 8 realistic fish pair
def fig_fish(T_unit=0.1097, R_m=0.839, axes=None, letters="ab"):
    f = pd.read_csv(RES / "fish.csv")
    f["rho_eff"] = (f.rho * f.phi).round(2)
    f["strike"] = f.omega > 0
    g = f.groupby(["strike", "rho_eff", "n"]).f.mean().reset_index()
    rhos = sorted(g.rho_eff.unique())
    cols = ramp(len(rhos))
    own = axes is None
    if own:
        fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6), sharey=True)
    for ax, strike, title in [(axes[0], False, "every strike succeeds"),
                              (axes[1], True, "strike success calibrated (p_s = 0.25)")]:
        for k, (c, r) in enumerate(zip(cols, rhos)):
            s = g[(g.strike == strike) & (g.rho_eff == r)]
            y = s.f / T_unit * 3600
            zero = (y < 2).all()
            lab = f"FID = {r:g} R" + (" (≈ no captures)" if zero else "")
            if zero:
                yz = 1.0 if r == max(rhos) else 1.5      # offset so overlapping series stay visible
                ax.plot(s.n / R_m**3, np.full(len(s), yz), "x" if r == max(rhos) else "+", color=c,
                        ms=5.5, mew=1.4, label=lab)
            else:
                ax.plot(s.n / R_m**3, y, "o-" if k == 0 else "s--", color=c, ms=4 if k == 0 else 3.5,
                        lw=2.2 if k == 0 else 1.4, label=lab, zorder=3 + k)
        ax.set(xscale="log", yscale="log", title=title, xlabel="clupeid density (m⁻³)",
               ylim=(0.5, 100))
    axes[0].set_ylabel("captures per predator per h")
    axes[0].legend(fontsize=6.2, loc="center right", bbox_to_anchor=(1.0, 0.45))
    axes[1].text(0.98, 0.36, "× and + = (almost) no captures, plotted near 1", transform=axes[1].transAxes,
                 ha="right", fontsize=6, color=TEXT2)
    for ax, s_ in zip(axes, letters):
        label_panel(ax, s_)
    if own:
        plt.close(fig)


# -------------------------------------------------------------- Fig. 9 closed-form theory
def fig_theory(axes=None, letters="ab"):
    import importlib.util
    spec = importlib.util.spec_from_file_location("theory", ROOT / "analysis" / "theory.py")
    th = importlib.util.module_from_spec(spec); spec.loader.exec_module(th)
    tv = pd.read_csv(RES / "theory_vs_sim.csv")
    own = axes is None
    if own:
        fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6))
    nus = np.linspace(0, 0.999, 200)
    rhos = [1.25, 2.0, 3.0, 5.0]
    cols = ramp(len(rhos))
    for c, r in zip(cols, rhos):
        axes[0].plot(nus, [th.avoidance_factor(v, r) for v in nus], color=c, lw=1.5,
                     label=f"theory, ρ = {r:g}")
    s = tv[tv.rho == 2.0]
    axes[0].plot(s.nu, s.A_sim, "o", color=cols[1], mec="white", ms=6, label="simulation, ρ = 2")
    axes[0].set(xlabel="prey escape speed ν", ylabel="attack rate / mass-action kernel",
                yscale="log", ylim=(1e-3, 1.5))
    axes[0].legend(fontsize=6.2, loc="lower left")
    t = tv.dropna(subset=["tp_sim"])
    t = t[np.isfinite(t.tp_theory)]
    for k, (lab, sel) in enumerate([("blind prey", t.rho == 0), ("sighted prey", t.rho > 0)]):
        axes[1].scatter(t.tp_theory[sel], t.tp_sim[sel], s=20, color=CAT[k], edgecolor="white",
                        linewidth=0.5, label=lab)
    lim = [0.4, 12]
    axes[1].plot(lim, lim, color=TEXT2, lw=1, ls="--")
    axes[1].set(xscale="log", yscale="log", xlim=lim, ylim=lim,
                xlabel="pursuit time, closed form", ylabel="pursuit time, simulated")
    for ax in axes:
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axes[1].xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    axes[1].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    axes[1].legend(fontsize=6.2)
    for ax, s_ in zip(axes, letters):
        label_panel(ax, s_)
    if own:
        plt.close(fig)


# -------------------------------------------------------------- crepuscular window (E6)
def fig_light(phi=0.2, axes=None, letters="ab"):
    d = pd.read_csv(RES / "light.csv")
    g = d.groupby(["c_att", "phi", "pupil_ratio", "c_prey", "I"]).captures_per_h.agg(
        ["mean", "std"]).reset_index()
    own = axes is None
    if own:
        fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6), sharey=True)
    combos = [(1.0, 1.0, "equal pupils, conspicuous prey"), (1.0, 0.5, "equal pupils, camouflaged prey"),
              (3.16, 1.0, "large-eyed predator, conspicuous prey"),
              (3.16, 0.5, "large-eyed predator, camouflaged prey")]
    cols = [CAT[1], CAT[3], CAT[0], CAT[2]]
    for ax, c_att, title in [(axes[0], 0.0, "clear water"), (axes[1], 0.5, "turbid water (c = 0.5 m⁻¹)")]:
        for c, (ar, cp, lab) in zip(cols, combos):
            s_ = g[(g.c_att == c_att) & (g.phi == phi) & (g.pupil_ratio == ar) & (g.c_prey == cp)]
            ax.errorbar(s_.I, s_["mean"], s_["std"], fmt="o-", color=c, ms=4, lw=1.5,
                        capsize=0, label=lab)
        ax.set(xscale="log", title=title, xlabel="irradiance (units of prey half-saturation)")
    axes[0].set_ylabel("captures per predator per h")
    if own:
        fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, fontsize=6.2,
                   bbox_to_anchor=(0.5, -0.1))
    else:
        axes[0].legend(fontsize=6.3, loc="upper left")
    for ax, s_ in zip(axes, letters):
        label_panel(ax, s_)
    if own:
        plt.close(fig)


# -------------------------------------------------------------- Fig. 2 encounter vs capture
def fig_encounter_vs_capture(axes=None, letters="ab"):
    t = pd.read_csv(RES / "central_question_test.csv")
    t = t[t.nu.isin([0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5])]
    rhos = [0.25, 0.5, 1.0, 2.0]
    cols = ramp(len(rhos))
    own = axes is None
    if own:
        fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6), sharey=True)
    for ax, col, lo, hi, title in [(axes[0], "enc_ratio", "enc_lo", "enc_hi", "encounters (detections)"),
                                   (axes[1], "cap_ratio", "cap_lo", "cap_hi", "captures")]:
        for c, r in zip(cols, rhos):
            s_ = t[t.rho == r].sort_values("nu")
            ax.errorbar(s_.nu, s_[col], [s_[col] - s_[lo], s_[hi] - s_[col]], fmt="o-",
                        color=c, ms=4, lw=1.5, capsize=0, label=f"ρ = {r:g}")
        ax.axhline(1, color=TEXT2, lw=0.8)
        ax.axvline(1, color=TEXT2, lw=0.8, ls=":")
        ax.set(ylim=(0, 4.3), yticks=[0, 0.5, 1, 2, 3, 4], title=title, xlabel="prey speed ν")
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    axes[0].set_ylabel("rate relative to blind prey")
    axes[0].legend(fontsize=6.2, title="prey flight radius", title_fontsize=7, loc="upper left")
    for ax, s_ in zip(axes, letters):
        label_panel(ax, s_)
    if own:
        plt.close(fig)


def fig_combined():
    """Merged main-text figures: Fig. 3 (mechanism + closed form) and Fig. 8 (natural scenarios)."""
    fig, ax = plt.subplots(2, 2, figsize=(DOUBLE, 5.4))
    fig_encounter_vs_capture(axes=ax[0], letters="ab")
    ax[0, 1].set_ylim(ax[0, 0].get_ylim())
    fig_theory(axes=ax[1], letters="cd")
    fig.tight_layout()
    save(fig, "Fig3_encounter_capture_theory")
    plt.close(fig)
    fig, ax = plt.subplots(2, 2, figsize=(DOUBLE, 6.2))
    fig_light(axes=ax[0], letters="ab")
    ax[0, 1].set_ylim(ax[0, 0].get_ylim())
    h, lab = ax[0, 0].get_legend_handles_labels()
    ax[0, 0].get_legend().remove()
    fig_fish(axes=ax[1], letters="cd")
    ax[1, 1].set_ylim(ax[1, 0].get_ylim())
    fig.tight_layout(rect=(0, 0, 1, 1))
    fig.subplots_adjust(hspace=0.72)
    fig.legend(h, lab, loc="center", ncol=2, fontsize=6.2, bbox_to_anchor=(0.5, 0.5), frameon=False)
    save(fig, "Fig8_natural_scenarios")
    plt.close(fig)


def main():
    fig_validation()
    fa = pd.read_csv(RES / "factorial.csv")
    g, fits = fit_functional_responses(fa)
    fig_functional_response(g, fits)
    fig_decomposition(g, fits)
    fig_mech_vs_fit(fits)
    fig_spatial(fa)
    if (RES / "predators.csv").exists():
        fig_predators()
    if (RES / "gear.csv").exists():
        fig_gear()
    fig_combined()
    print(fits.round(3).to_string())


if __name__ == "__main__":
    main()
