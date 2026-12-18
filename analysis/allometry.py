"""Body-mass and temperature scaling of the functional response (experiments E19–E20, Fig. 10,
Fig. S11).

    python3 analysis/allometry.py            → results/allometry_*.csv, figures/Fig10_allometry.*
    python3 analysis/allometry.py plan       → results/allometry_validation_plan.csv (for E20)

Attack rates: captures in each run are Poisson counts with exposure = search time × prey
density, so a quasi-Poisson GLM with a log link gives
    ln a = β0 + βz ln M_pred + βp ln M_prey + E_a (1/kT0 − 1/kT),
where βz and βp are allometric exponents and E_a is an apparent activation energy (eV). Runs
with no capture keep their exposure, so prey that escape detection altogether pull the
estimates down instead of being dropped. A second model replaces prey mass with the mass ratio
and its square (the hump of Rall et al. 2012). Handling times (s) are fitted by OLS on log10
values for runs with at least 10 captures.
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

from figio import save, PRINT_RC, DOUBLE, SINGLE
from palette import WES, TEXT, TEXT2, GRID, GRAY

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
plt.rcParams.update(PRINT_RC)
BEH = ["unaware", "flight", "flight + school", "flight + refuge"]
COL = dict(zip(BEH, [GRAY, WES[0], WES[2], WES[1]]))


def forage_refs():
    """FoRAGE fish-predator exponents (analysis/forage_fish.py); E converted to eV."""
    f = pd.read_csv(RES / "forage_fish_scaling.csv")
    f = f[(f.model == "masses") & f.response.str.startswith("log10 a")]
    out = {}
    for sub in ("fish eating fish", "all fish predators"):
        g = f[f.subset == sub].set_index("term")
        k = {"lMz": "lnMz", "lMp": "lnMp", "invkT": "invkT"}
        out[sub] = {k[t]: (g.estimate[t] * (np.log(10) if t == "invkT" else 1),
                           g.se[t] * (np.log(10) if t == "invkT" else 1)) for t in k}
    return out


def load():
    d = pd.read_csv(RES / "allometry.csv")
    # capture probability per active chase: predators rest after giving up a chase or missing a
    # strike, and prey that pass a resting predator open episodes that are not chases. The
    # episode-based value is kept as p_capture_episode. The attack rate (lambda * p) is unchanged.
    # A capture counts as a chase even without a step of pursuit (a lunge at the end of a rest
    # when strike distance equals R); runs made before the model counted these do so here.
    if "p_capture_active" in d:
        d["p_capture_episode"] = d.p_capture
        act = d.successes + d.active_episodes - d.active_successes
        d["p_capture"] = d.p_capture_active = np.where(act > 0, d.successes / act, np.nan)
    d["lnMz"], d["lnMp"] = np.log(d.Mz), np.log(d.Mp)
    d["lnR"] = d.lnMz - d.lnMp
    unitV = np.where(d.dims == 3, d.R ** 3, d.R ** 2)
    # successes = a_SI · n_SI · search time (s)
    d["expo"] = d.n_nd / unitV * d.T_search_nd * d.T_unit_s
    d["dE"] = d.Ep - d.Ez
    d["h_eff_s"] = np.maximum(d.h_s, d.tau_d_s)
    return d


def glm_a(g, rhs):
    m = smf.glm(f"successes ~ {rhs}", g, family=sm.families.Poisson(),
                offset=np.log(g.expo)).fit(scale="X2")
    return m


def habitat_matched(d):
    """Each pair in the space of its predator's habitat: pelagic predators in 3D, others in 2D."""
    m = d[(d.dims == 3) == (d.pelagic_z == 1)].copy()
    m["dims"] = 0                                         # 0 = habitat-matched
    return m


def scaling(d):
    rows = []
    for (dims, b), g in pd.concat([d, habitat_matched(d)]).groupby(["dims", "behavior"]):
        if dims == 0:
            g = g.assign(expo=g.expo, dim3=(g.pelagic_z == 1).astype(int))
        extra = " + dim3" if dims == 0 else ""
        for form, rhs in (("masses", "lnMz + lnMp + invkT" + extra),
                          ("hump", "lnMz + lnR + I(lnR**2) + invkT" + extra),
                          ("asymmetry", "lnMz + lnMp + invkT + invkT:dE" + extra)):
            m = glm_a(g, rhs)
            ci = m.conf_int()
            for t in m.params.index:
                rows.append(dict(response="a", dims=dims, behavior=b, model=form, term=t,
                                 estimate=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1],
                                 p=m.pvalues[t], n=len(g), dispersion=m.scale))
        ok = g[(g.successes >= 10) & np.isfinite(g.h_s)]
        for y in ("h_s", "h_eff_s"):
            m = smf.ols(f"np.log({y}) ~ lnMz + lnMp + invkT", ok).fit()
            ci = m.conf_int()
            for t in m.params.index:
                rows.append(dict(response=y, dims=dims, behavior=b, model="masses", term=t,
                                 estimate=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1],
                                 p=m.pvalues[t], n=len(ok), dispersion=np.nan))
    return pd.DataFrame(rows)


def summary(d):
    rows = []
    for (dims, b), g in d.groupby(["dims", "behavior"]):
        ok = g[g.successes >= 10]
        rows.append(dict(dims=dims, behavior=b, draws=len(g),
                         share_no_capture=(g.successes == 0).mean(),
                         median_a_ratio_vs_unaware=np.nan,
                         median_frac_h_behavior=(ok.h_behav_s / ok.h_s).median(),
                         share_digestion_limited=(ok.tau_d_s > ok.h_s).mean(),
                         median_p=ok.p_capture.median()))
    s = pd.DataFrame(rows)
    # paired ratio of attack rate to the unaware class (same draw, same space)
    u = d[d.behavior == "unaware"].set_index(["draw", "dims"]).a_SI
    for i, r in s.iterrows():
        g = d[(d.behavior == r.behavior) & (d.dims == r.dims)].set_index(["draw", "dims"]).a_SI
        rr = (g / u.reindex(g.index)).replace([np.inf], np.nan).dropna()
        s.loc[i, "median_a_ratio_vs_unaware"] = rr.median()
    return s


def coef(trait, term):
    f = pd.read_csv(ROOT / "data" / "trait_fits.csv")
    return float(f[(f.trait == trait) & (f.term == term)].estimate.iloc[0])


LEVELS = (1, 10, 100)


def budget(d):
    """Time and energy budget of feeding events, anchored on the predator's documented ration
    (FishBase Q/B). Meals arrive at most every τ_d = prey mass / ration. Each meal costs a
    search time 1/(a n), a chase time t_c = t̄_p/p (all pursuits per capture, failed ones
    included) and a handling time τ_h. The prey density at which foraging just meets the
    ration is n* = 1/[a (τ_d − t_c − τ_h)]. Below n* the predator forages all the time and eats
    less than its ration, and above it the predator meets its ration and rests for the rest of
    the interval. We evaluate the budget at n = 1, 10 and 100 n*. Energy uses the FishBase
    metabolic fits: standard metabolic rate (SMR) × 10^(b U), with U in body lengths per second
    at cruise speed while searching, at burst speed capped at the fastest aerobic test speed
    while chasing, and U = 0 while handling or resting. Activity energy is the cost above SMR.
    The chase cost is a lower bound because it omits the anaerobic recovery debt."""
    g = d[(d.successes >= 5) & np.isfinite(d.h_behav_s)].copy()
    bU, Umax = coef("MR_speed", "U"), 7.75
    g["smr_mgO2_h"] = 10 ** (coef("SMR", "Intercept") + coef("SMR", "lM") * np.log10(g.Mz) +
                             coef("SMR", "invkT") * g.invkT) * g.Mz / 1000
    g["t_chase"], g["t_handle"], g["t_meal"] = g.h_behav_s, g.tau_h_s, g.tau_d_s
    t_s_star = g.t_meal - g.t_chase - g.t_handle
    g["ration_feasible"] = t_s_star > 0
    g = g[g.ration_feasible].copy()
    g["n_star_SI"] = 1 / (g.a_SI * t_s_star[g.index])
    g["chases_per_meal"] = 1 / g.p_capture
    ms = 10 ** (bU * np.minimum(g.cz * g.Uz / g.Lz, Umax)) - 1      # activity multiples of SMR
    mc = 10 ** (bU * np.minimum(g.Uz / g.Lz, Umax)) - 1
    for k in LEVELS:
        ts = t_s_star[g.index] / k
        g[f"forage_frac_{k}"] = (ts + g.t_chase + g.t_handle) / g.t_meal
        g[f"chase_share_{k}"] = g.t_chase / (ts + g.t_chase)
        es, ec = ms * ts, mc * g.t_chase
        g[f"chase_energy_share_{k}"] = ec / (es + ec)
        g[f"activity_cost_SMR_{k}"] = (es + ec) / g.t_meal       # fraction of SMR over the day
    u = g[g.behavior == "unaware"].set_index(["draw", "dims"])
    key = pd.MultiIndex.from_frame(g[["draw", "dims"]])
    g["n_star_vs_unaware"] = g.n_star_SI.values / u.n_star_SI.reindex(key).values
    g["chase_vs_unaware"] = g.t_chase.values / u.t_chase.reindex(key).values
    return g


def budget_summary(d, g):
    rows = []
    for (dims, b), x in g.groupby(["dims", "behavior"]):
        sel = (d.dims == dims) & (d.behavior == b)
        n_cap = (sel & (d.successes >= 5) & np.isfinite(d.h_behav_s)).sum()
        r = dict(dims=dims, behavior=b, pairs=len(x), too_few_captures=1 - n_cap / sel.sum(),
                 ration_unreachable=1 - len(x) / n_cap,
                 median_t_meal_h=x.t_meal.median() / 3600, median_t_handle_s=x.t_handle.median(),
                 median_t_chase_s=x.t_chase.median(), median_chases_per_meal=x.chases_per_meal.median(),
                 median_n_star_vs_unaware=x.n_star_vs_unaware.median(),
                 median_chase_vs_unaware=x.chase_vs_unaware.median())
        for k in LEVELS:
            for c in ("forage_frac", "chase_share", "chase_energy_share", "activity_cost_SMR"):
                r[f"median_{c}_{k}"] = x[f"{c}_{k}"].median()
        rows.append(r)
    out = pd.DataFrame(rows)
    sc = []
    for (dims, b), x in g.groupby(["dims", "behavior"]):
        x = x[(x.chase_share_10 > 0) & (x.chase_share_10 < 1)]
        for y in ("np.log(t_chase)", "np.log(chase_share_10 / (1 - chase_share_10))"):
            m = smf.ols(f"{y} ~ lnMz + lnR + invkT", x).fit()
            ci = m.conf_int()
            sc += [dict(response=y, dims=dims, behavior=b, term=t, estimate=m.params[t],
                        lo=ci.loc[t, 0], hi=ci.loc[t, 1], n=int(m.nobs))
                   for t in m.params.index if t != "Intercept"]
    return out, pd.DataFrame(sc)


def ecosystem_parameters(d, g, sc):
    """Translate the database-derived results into parameters of ecosystem models.

    Atlantis   clearance rate C (m³ or m² per predator per day) = a × 86 400, as a power law
               of predator and prey mass and temperature, and the prey-availability multiplier
               (pPREY) implied by prey behavior, a / a_unaware for the same pair.
    Ecosim     the same multiplier scales the effective search rate a_ij, and the prey
               density needed to meet the Ecopath Q/B, n*, rises by n*/n*_unaware. The ratio
               of the interval between meals at the Q/B ration to chase plus handling time,
               τ_d/(t_c + τ_h), is the maximum relative consumption (QBmax/QB) that handling
               alone would allow, and the share of time spent foraging at 10 n* indicates
               the feeding-time adjustment that Ecosim applies.
    Size spectra the search-volume exponent on predator mass (q in γ W^q) and on prey mass."""
    rows = []
    s = sc[(sc.response == "a") & (sc.model == "masses")]
    for (dims, b), x in g.groupby(["dims", "behavior"]):
        t = s[(s.dims == dims) & (s.behavior == b)].set_index("term")
        dd = d[(d.dims == dims) & (d.behavior == b)]
        u = d[(d.dims == dims) & (d.behavior == "unaware")].set_index("draw").a_SI
        ratio = (dd.set_index("draw").a_SI / u).replace([np.inf, -np.inf], np.nan)
        rows.append(dict(
            dims=dims, behavior=b,
            C_intercept_per_day=np.exp(t.estimate["Intercept"]) * 86400,
            C_exp_pred_mass=t.estimate["lnMz"], C_exp_prey_mass=t.estimate["lnMp"],
            C_activation_eV=t.estimate["invkT"],
            median_C_per_day=dd.a_SI.median() * 86400,
            availability_multiplier=ratio.median(),
            availability_q25=ratio.quantile(0.25), availability_q75=ratio.quantile(0.75),
            share_pairs_no_capture=(dd.successes == 0).mean(),
            n_star_multiplier=x.n_star_vs_unaware.median(),
            QBmax_over_QB_handling=(x.t_meal / (x.t_chase + x.t_handle)).median(),
            forage_time_share_at_10nstar=x.forage_frac_10.median(),
            behavior_share_of_h=(x.h_behav_s / x.h_s).median()))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "ecosystem_model_parameters.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())
    return out


KB, T0 = 8.617e-5, 15.0
YEAR = 365 * 86400
RATIO_BINS = [(1.5, 3), (3, 10), (10, 50)]


def ecosystem_models(d, g, sc):
    """Parameters of eight families of ecosystem models implied by the database-derived runs.

    Each row gives one parameter for one model, space (2D/3D) and prey behavior, with the
    median and the 25th and 75th percentiles across pairs where the parameter varies by pair.

    mizer / therMizer (multispecies size spectrum). The encounter rate is γ W^q φ(W/w), so
    writing our fit a = c M_z^βz M_p^βp as a function of predator mass and the mass ratio
    R = M_z/M_p gives q = βz + βp and a kernel that falls as R^(-βp) within the diet window.
    γ is the clearance at W = 1 g and the default preferred ratio β = 100 (m³ or m² per year).
    The maximum intake is h W^n with n the gill-area exponent and h = C_max/W^n per year. The
    interaction θ is a/a_unaware. therMizer scales encounter with an Arrhenius E.
    OSMOSE. I_max is the maximum ingestion rate (g food per g predator per year) and the
    accessibility coefficient is a/a_unaware, reported per predator:prey length-ratio class
    because OSMOSE accessibility can vary with life stage.
    FEISTY. The mass-specific encounter slope b_E = q − 1 and the temperature coefficient
    k_E = E/(k T²) per °C at 15 °C.
    APECOSM. Encounter follows from visual range and swimming speed. We report the median
    detection distance R (m), search speed (m/s) and their exponents on predator mass.
    Gadget and other type II models. The half-feeding (half-saturation) prey density
    H = 1/(a h_eff) in prey per m³ (or m²) and as prey biomass (g per m³ or m²), where h_eff
    is the larger of the handling time and the digestion interval.
    Wisconsin bioenergetics. The activity multiplier ACT = total metabolism / SMR over a day
    at n* and 10 n*.
    Atlantis and Ecopath with Ecosim are in ecosystem_model_parameters.csv."""
    rows = []

    def add(model, par, unit, dims, b, x, note=""):
        x = pd.Series(x).replace([np.inf, -np.inf], np.nan).dropna()
        if len(x) == 0:
            return
        rows.append(dict(model=model, parameter=par, unit=unit, dims=dims, behavior=b,
                         median=x.median(), q25=x.quantile(0.25) if len(x) > 1 else np.nan,
                         q75=x.quantile(0.75) if len(x) > 1 else np.nan, n=len(x), note=note))
    s = sc[(sc.response == "a") & (sc.model == "masses")]
    T0K = T0 + 273.15
    for dims in (2, 3):
        vol = "m3" if dims == 3 else "m2"
        u = d[(d.dims == dims) & (d.behavior == "unaware")].set_index("draw")
        for b in BEH:
            t = s[(s.dims == dims) & (s.behavior == b)].set_index("term")
            dd = d[(d.dims == dims) & (d.behavior == b)].set_index("draw")
            gg = g[(g.dims == dims) & (g.behavior == b)]
            bz, bp, c, E = (t.estimate[k] for k in ("lnMz", "lnMp", "Intercept", "invkT"))
            q = bz + bp
            add("mizer", "q (search-volume exponent)", "-", dims, b, [q],
                f"95% CI of βp {t.lo['lnMp']:.2f} to {t.hi['lnMp']:.2f}")
            add("mizer", "gamma at beta = 100", f"{vol} per year per g^q", dims, b,
                [np.exp(c) * 0.01 ** bp * YEAR], "clearance of a 1 g predator on 0.01 g prey at 15 °C")
            add("mizer", "kernel slope on mass ratio", "-", dims, b, [-bp],
                "added to any diet preference kernel")
            if b != "unaware":
                add("mizer", "theta (interaction)", "-", dims, b, (dd.a_SI / u.a_SI))
            add("therMizer", "E encounter", "eV", dims, b, [E])
            add("FEISTY", "b_E (mass-specific encounter slope)", "-", dims, b, [q - 1])
            add("FEISTY", "k_E at 15 °C", "per °C", dims, b, [E / (KB * T0K ** 2)])
            if b != "unaware":
                for lo, hi in RATIO_BINS:
                    sel = (dd.ratio >= lo) & (dd.ratio < hi)
                    add("OSMOSE / Atlantis / mizer", f"accessibility at length ratio {lo}-{hi}",
                        "-", dims, b, (dd.a_SI / u.a_SI)[sel])
            hh = np.maximum(dd.h_s, dd.tau_d_s)
            H = 1 / (dd.a_SI * hh)
            add("Gadget / type II", "half-saturation prey density", f"prey per {vol}", dims, b, H)
            add("Gadget / type II", "half-saturation prey biomass", f"g per {vol}", dims, b, H * dd.Mp)
            if b != "unaware":
                Hu = 1 / (u.a_SI * np.maximum(u.h_s, u.tau_d_s))
                add("Gadget / type II", "half-saturation multiplier", "-", dims, b, H / Hu)
            add("Wisconsin bioenergetics", "ACT at n*", "-", dims, b, 1 + gg.activity_cost_SMR_1)
            add("Wisconsin bioenergetics", "ACT at 10 n*", "-", dims, b, 1 + gg.activity_cost_SMR_10)
            add("Wisconsin bioenergetics", "chase share of activity energy at n*", "-", dims, b,
                gg.chase_energy_share_1)
        ud = u.reset_index()
        add("OSMOSE", "I_max", "g food per g predator per year", dims, "all",
            ud.Cmax_g_day * 365 / ud.Mz)
        add("mizer", "n (maximum-intake exponent)", "-", dims, "all", [coef("gill_area", "lM")])
        add("mizer", "h", "g^(1-n) per year", dims, "all",
            ud.Cmax_g_day * 365 / ud.Mz ** coef("gill_area", "lM"))
        add("APECOSM", "detection distance R", "m", dims, "all", ud.R)
        add("APECOSM", "search speed", "m/s", dims, "all", ud.cz * ud.Uz)
        add("APECOSM", "exponent of R on predator mass", "-", dims, "all",
            [np.polyfit(np.log(ud.Mz), np.log(ud.R), 1)[0]])
        add("APECOSM", "exponent of search speed on predator mass", "-", dims, "all",
            [np.polyfit(np.log(ud.Mz), np.log(ud.cz * ud.Uz), 1)[0]])
    out = pd.DataFrame(rows)
    out.to_csv(RES / "ecosystem_models_by_family.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 500)
    print(out.drop(columns="note").round(4).to_string())
    return out


def figure_ecosystem(d, g, sc):
    """Fig. 12: parameters for ecosystem models across prey behaviors."""
    s = sc[(sc.response == "a") & (sc.model == "masses")]
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 4.3))
    off = dict(zip(BEH, (-0.24, -0.08, 0.08, 0.24)))
    # a: clearance rate per day vs predator mass at a fixed mass ratio of 100 (mizer beta)
    ax = axes[0, 0]; style(ax)
    W = np.logspace(0, 5, 50)
    for b in BEH:
        for dims, ls in ((3, "-"), (2, "--")):
            t = s[(s.dims == dims) & (s.behavior == b)].set_index("term").estimate
            ax.plot(W, np.exp(t.Intercept) * W ** t.lnMz * (W / 100) ** t.lnMp * 86400,
                    color=COL[b], ls=ls, lw=1)
    ax.set(xscale="log", yscale="log", xlabel="predator mass (g)",
           ylabel="clearance on prey 1/100 of\npredator mass (m³ or m² d⁻¹)")
    ax.plot([], [], "k-", lw=1, label="3D (m³)"); ax.plot([], [], "k--", lw=1, label="2D (m²)")
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "a")
    # b: q exponent vs mizer default 0.8 and FEISTY 0.79
    ax = axes[0, 1]; style(ax)
    for i, b in enumerate(BEH):
        for dims, mk in ((3, "o"), (2, "s")):
            t = s[(s.dims == dims) & (s.behavior == b)].set_index("term")
            q = t.estimate.lnMz + t.estimate.lnMp
            ax.errorbar(i + (0.12 if dims == 3 else -0.12), q, fmt=mk, color=COL[b], ms=3.5,
                        yerr=[[t.estimate.lnMp - t.lo.lnMp], [t.hi.lnMp - t.estimate.lnMp]], lw=0.8)
    ax.axhline(0.8, color=TEXT2, ls=":", lw=0.8)
    ax.text(3.45, 0.8, "mizer default\nq = 0.8", fontsize=6, color=TEXT2, va="center", ha="left")
    ax.set_xticks(range(4)); ax.set_xticklabels([b.replace("flight + ", "flight +\n") for b in BEH], fontsize=6)
    ax.set(ylabel="search-volume exponent q", xlim=(-0.5, 4.6))
    ax.plot([], [], "ko", ms=3, label="3D"); ax.plot([], [], "ks", ms=3, label="2D")
    ax.legend(frameon=False, loc="upper left", ncol=2)
    letter(ax, "b")
    # c: accessibility by length-ratio class
    ax = axes[0, 2]; style(ax)
    for dims, mk in ((3, "o"), (2, "s")):
        u = d[(d.dims == dims) & (d.behavior == "unaware")].set_index("draw")
        for b in BEH[1:]:
            dd = d[(d.dims == dims) & (d.behavior == b)].set_index("draw")
            r = (dd.a_SI / u.a_SI).replace([np.inf, -np.inf], np.nan)
            med = [r[(dd.ratio >= lo) & (dd.ratio < hi)].median() for lo, hi in RATIO_BINS]
            ax.plot(np.arange(3) + (0.06 if dims == 3 else -0.06), med, mk + ("-" if dims == 3 else "--"),
                    color=COL[b], ms=3, lw=0.8)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{lo}–{hi}" for lo, hi in RATIO_BINS])
    ax.set(yscale="log", xlabel="predator:prey length ratio",
           ylabel="accessibility (a / a unaware)")
    letter(ax, "c")
    # d: half-saturation biomass density
    ax = axes[1, 0]; style(ax)
    for i, b in enumerate(BEH):
        for dims in (3, 2):
            dd = d[(d.dims == dims) & (d.behavior == b)]
            H = (dd.Mp / (dd.a_SI * np.maximum(dd.h_s, dd.tau_d_s))).replace([np.inf, -np.inf], np.nan).dropna()
            bp = ax.boxplot(np.log10(H), positions=[i + off[b] * 0 + (0.18 if dims == 3 else -0.18)],
                            widths=0.3, showfliers=False, patch_artist=True)
            for k in bp["boxes"]:
                k.set(facecolor=COL[b], alpha=0.9 if dims == 3 else 0.45, lw=0.5)
            for k in bp["medians"]:
                k.set(color=TEXT, lw=0.8)
    ax.set_xticks(range(4)); ax.set_xticklabels([b.replace("flight + ", "flight +\n") for b in BEH], fontsize=6)
    ax.set(ylabel="log10 half-saturation prey\nbiomass (g m⁻³ or g m⁻²)")
    ax.text(0.02, 0.97, "left 2D, right 3D", transform=ax.transAxes, fontsize=6, color=TEXT2, va="top")
    letter(ax, "d")
    # e: activation energy vs FEISTY and metabolic
    ax = axes[1, 1]; style(ax)
    for i, b in enumerate(BEH):
        for dims, mk in ((3, "o"), (2, "s")):
            t = s[(s.dims == dims) & (s.behavior == b)].set_index("term")
            ax.errorbar(i + (0.12 if dims == 3 else -0.12), t.estimate.invkT, fmt=mk, color=COL[b], ms=3.5,
                        yerr=[[t.estimate.invkT - t.lo.invkT], [t.hi.invkT - t.estimate.invkT]], lw=0.8)
    feisty = 0.063 * KB * (T0 + 273.15) ** 2
    ax.axhline(feisty, color=TEXT2, ls=":", lw=0.8)
    ax.axhline(0.65, color=TEXT2, ls="--", lw=0.8)
    ax.text(3.45, feisty, "FEISTY\nencounter", fontsize=6, color=TEXT2, va="center")
    ax.text(3.45, 0.70, "metabolic\n0.65 eV", fontsize=6, color=TEXT2, va="bottom")
    ax.axhline(0, color=TEXT2, lw=0.5)
    ax.set_xticks(range(4)); ax.set_xticklabels([b.replace("flight + ", "flight +\n") for b in BEH], fontsize=6)
    ax.set(ylabel="activation energy of a (eV)", xlim=(-0.5, 4.6))
    letter(ax, "e")
    # f: maximum ingestion vs predator mass (OSMOSE Imax, mizer h W^n)
    ax = axes[1, 2]; style(ax)
    u = d[(d.behavior == "unaware") & (d.dims == 3)]
    ax.scatter(u.Mz, u.Cmax_g_day * 365 / u.Mz, s=3, color=WES[0], lw=0, alpha=0.6)
    ax.axhline(3.5, color=TEXT2, ls=":", lw=0.8)
    ax.text(u.Mz.min(), 3.0, "3.5 in Shin & Cury (2001)", fontsize=6, color=TEXT2, va="top", ha="left")
    ax.set(xscale="log", yscale="log", xlabel="predator mass (g)",
           ylabel="maximum ingestion I_max\n(g g⁻¹ yr⁻¹)")
    letter(ax, "f")
    fig.tight_layout()
    save(fig, "Fig12_ecosystem_parameters")


def plan(d, k=12):
    """Pick draws for the full functional-response check (E20)."""
    g = d[(d.dims == 3) & d.behavior.isin(["unaware", "flight"]) & (d.successes >= 40)].copy()
    g["a_nd"] = g.a_nd
    g["h_nd"] = g.h_s / g.T_unit_s
    g = g[(g.h_nd < 400) & (g.h_nd > 5)]
    g = g.sort_values("ratio")
    pick = g.iloc[np.linspace(0, len(g) - 1, min(k, len(g))).astype(int)]
    pick[["draw", "dims", "behavior", "a_nd", "h_nd"]].to_csv(RES / "allometry_validation_plan.csv",
                                                              index=False)
    print(pick[["draw", "behavior", "ratio", "a_nd", "h_nd"]].round(3).to_string())


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)


def letter(ax, s):
    ax.text(-0.02, 1.03, s, transform=ax.transAxes, fontweight="bold", fontsize=7.5,
            va="bottom", ha="right", color=TEXT)


def figure(d, sc):
    sys.path.insert(0, str(Path(__file__).parent))
    from forage_fish import load as forage_load
    fz = forage_load()
    fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 5.2))
    ax = axes[0, 0]; style(ax)
    # (a) attack rate against predator mass, 3D; points standardised to prey mass ratio 100, T0
    g3 = d[(d.dims == 3) & (d.successes > 0)]
    ax.scatter(fz.Mz[~fz.fish_prey], 10 ** fz.la[~fz.fish_prey] / 1e6 / 86400, s=6, color=GRAY,
               alpha=0.5, lw=0, label="FoRAGE, fish eating other prey", zorder=1)
    ax.scatter(fz.Mz[fz.fish_prey], 10 ** fz.la[fz.fish_prey] / 1e6 / 86400, s=9, marker="D",
               color=TEXT, alpha=0.8, lw=0, label="FoRAGE, fish eating fish", zorder=4)
    xs = np.logspace(np.log10(d.Mz.min()), np.log10(d.Mz.max()), 50)
    for b in BEH:
        g = g3[g3.behavior == b]
        ax.scatter(g.Mz, g.a_SI, s=4, color=COL[b], alpha=0.35, lw=0, zorder=2)
        m = glm_a(d[(d.dims == 3) & (d.behavior == b)], "lnMz + lnMp + invkT")
        pr = np.exp(m.params.Intercept + m.params.lnMz * np.log(xs) + m.params.lnMp * np.log(xs / 100))
        ax.plot(xs, pr, color=COL[b], lw=1.4, label=f"{b} ({m.params.lnMz:.2f})", zorder=3)
    ax.set(xscale="log", yscale="log", xlabel="predator mass (g)",
           ylabel="attack rate a (m³ s⁻¹)")
    ax.legend(frameon=False, fontsize=5.8, loc="upper left")
    letter(ax, "a")

    # (b) exponents and activation energies with 95% CIs, against FoRAGE
    ax = axes[0, 1]; style(ax)
    terms = [("lnMz", "predator mass"), ("lnMp", "prey mass"), ("invkT", "temperature")]
    yk = 0; yt, yl = [], []
    refs = forage_refs()
    for t, lab in terms:
        for sub, alpha in (("all fish predators", 0.35), ("fish eating fish", 1.0)):
            m_, se_ = refs[sub][t]
            ax.add_patch(plt.Rectangle((m_ - 1.96 * se_, yk - 0.6), 3.92 * se_, 9.2,
                                       color=GRID if alpha < 1 else "#cfd8dc", alpha=0.9, lw=0,
                                       zorder=0 if alpha < 1 else 0.5))
            ax.plot([m_] * 2, [yk - 0.6, yk + 8.6], color=TEXT2 if alpha < 1 else TEXT,
                    lw=0.8, ls=":" if alpha < 1 else "-", zorder=1)
        for dims, mk in ((3, "o"), (2, "s")):
            for b in BEH:
                r = sc[(sc.response == "a") & (sc.model == "masses") & (sc.dims == dims) &
                       (sc.behavior == b) & (sc.term == t)].iloc[0]
                ax.errorbar(r.estimate, yk, xerr=[[r.estimate - r.lo], [r.hi - r.estimate]],
                            fmt=mk, color=COL[b], ms=3, capsize=1.2, lw=0.9, mfc=COL[b] if dims == 3 else "white")
                yk += 1
        yt.append(yk - 4.5); yl.append(lab); yk += 2
    ax.set_yticks(yt); ax.set_yticklabels(yl)
    ax.axvline(0, color=TEXT2, lw=0.5, ls=":")
    ax.set_xlabel("scaling exponent or activation energy (eV) of a")
    ax.invert_yaxis()
    ax.set_xlim(-2.2, 4.5)
    letter(ax, "b")

    # (c) partial residual of a against predator:prey mass ratio (hump), 3D
    ax = axes[1, 0]; style(ax)
    for b in BEH:
        g = d[(d.dims == 3) & (d.behavior == b)]
        m = glm_a(g, "lnMz + lnR + I(lnR**2) + invkT")
        rr = np.linspace(g.lnR.min(), g.lnR.max(), 60)
        eff = m.params.lnR * rr + m.params["I(lnR ** 2)"] * rr ** 2
        eff -= eff.max()
        ax.plot(np.exp(rr), np.exp(eff), color=COL[b], lw=1.4, label=b)
    ax.set(xscale="log", yscale="log", xlabel="predator:prey mass ratio",
           ylabel="relative attack rate (predator mass, T fixed)")
    ax.legend(frameon=False, fontsize=5.8, loc="lower left")
    letter(ax, "c")

    # (d) share of handling time from pursuit and escape, and digestion limit
    ax = axes[1, 1]; style(ax)
    ok = d[(d.dims == 3) & (d.successes >= 10)]
    bins = np.logspace(np.log10(d.ratio.min() ** 3), np.log10(d.ratio.max() ** 3), 7)
    for b in BEH:
        g = ok[ok.behavior == b].copy()
        g["bin"] = pd.cut(g.ratio ** 3, bins)
        q = g.groupby("bin", observed=True).apply(lambda x: (x.h_behav_s / x.h_s).median())
        mids = [iv.mid for iv in q.index]
        ax.plot(mids, q.values, "o-", color=COL[b], ms=3, lw=1.2, label=b)
    ax.set(xscale="log", ylim=(0, 1), xlabel="predator:prey mass ratio",
           ylabel="share of h from pursuit and escape, 3D")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    letter(ax, "d")
    fig.tight_layout()
    save(fig, "Fig10_allometry")


def figure_budget(g):
    fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 5.0))
    pos = {b: i for i, b in enumerate(BEH)}
    # (a) prey density needed to meet the ration, relative to unaware prey of the same pair
    ax = axes[0, 0]; style(ax)
    for i, d in enumerate((3, 2)):
        for b in BEH[1:]:
            v = g[(g.dims == d) & (g.behavior == b)].n_star_vs_unaware.dropna()
            x = pos[b] + (i - 0.5) * 0.36
            bp = ax.boxplot(np.log10(v), positions=[x], widths=0.3, patch_artist=True,
                            showfliers=False, medianprops=dict(color=TEXT, lw=1))
            for pa in bp["boxes"]:
                pa.set(facecolor=COL[b], alpha=1 if d == 3 else 0.45, lw=0.5)
    ax.axhline(0, color=TEXT2, lw=0.6, ls=":")
    ax.set_xticks(range(1, 4)); ax.set_xticklabels([b.replace(" + ", "\n+ ") for b in BEH[1:]])
    ax.set_ylabel("prey density needed to meet ration,\nlog10 ratio to unaware prey")
    ax.text(0.02, 0.97, "solid: 3D, faded: 2D", transform=ax.transAxes, va="top", fontsize=6,
            color=TEXT2)
    letter(ax, "a")
    # (b, c) share of foraging time and of activity energy spent chasing, by prey density
    for ax, col, lab, let in ((axes[0, 1], "chase_share", "share of foraging time chasing", "b"),
                              (axes[1, 0], "chase_energy_share", "share of activity energy chasing", "c")):
        style(ax)
        for b in BEH:
            for d, ls in ((3, "-"), (2, "--")):
                x = g[(g.dims == d) & (g.behavior == b)]
                med = [x[f"{col}_{k}"].median() for k in LEVELS]
                ax.plot(LEVELS, med, ls, marker="o", ms=3, color=COL[b], lw=1.3,
                        label=b if d == 3 else None)
        ax.set(xscale="log", yscale="log", xlabel="prey density relative to n* (ration just met)",
               ylabel=lab)
        if let == "b":
            ax.legend(frameon=False, fontsize=6, loc="upper left")
            ax.text(0.98, 0.03, "solid: 3D, dashed: 2D", transform=ax.transAxes, ha="right",
                    fontsize=6, color=TEXT2)
        letter(ax, let)
    # (d) chase time per meal against predator:prey mass ratio, 3D
    ax = axes[1, 1]; style(ax)
    f3 = g[g.dims == 3]
    bins = np.logspace(np.log10(f3.ratio.min() ** 3), np.log10(f3.ratio.max() ** 3), 8)
    for b in BEH:
        x = f3[f3.behavior == b].copy()
        ax.scatter(x.ratio ** 3, x.t_chase, s=4, color=COL[b], alpha=0.3, lw=0)
        x["bin"] = pd.cut(x.ratio ** 3, bins)
        q = x.groupby("bin", observed=True).t_chase.median()
        ax.plot([iv.mid for iv in q.index], q.values, "o-", color=COL[b], ms=3, lw=1.3)
    ax.set(xscale="log", yscale="log", xlabel="predator:prey mass ratio",
           ylabel="chase time per meal (s), 3D")
    letter(ax, "d")
    fig.tight_layout()
    save(fig, "Fig11_time_energy_budget")


def validation():
    """E20: type II fits to full functional responses against the component shortcut."""
    from scipy.optimize import minimize
    v = pd.read_csv(RES / "allometry_validation.csv")
    plan_ = pd.read_csv(RES / "allometry_validation_plan.csv")
    rows = []
    for (draw, dims, b), g in v.groupby(["draw", "dims", "behavior"]):
        expo = g.NZ * g.T_meas

        def nll(x):
            a, h = np.exp(x)
            mu = expo * a * g.n / (1 + a * h * g.n)
            return float(np.sum(mu - g.captures * np.log(mu)))
        pl = plan_[(plan_.draw == draw) & (plan_.dims == dims) & (plan_.behavior == b)].iloc[0]
        r = minimize(nll, np.log([pl.a_nd, pl.h_nd]), method="Nelder-Mead")
        a, h = np.exp(r.x)
        rows.append(dict(draw=draw, dims=dims, behavior=b, a_shortcut=pl.a_nd, h_shortcut=pl.h_nd,
                         a_fit=a, h_fit=h, captures=g.captures.sum()))
    out = pd.DataFrame(rows)
    out["a_ratio"], out["h_ratio"] = out.a_fit / out.a_shortcut, out.h_fit / out.h_shortcut
    out.to_csv(RES / "allometry_validation_fits.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.3))
    for ax, k, lab in ((axes[0], "a", "attack rate a"), (axes[1], "h", "handling time h")):
        style(ax)
        ax.scatter(out[f"{k}_shortcut"], out[f"{k}_fit"], s=12,
                   c=[COL[b] for b in out.behavior], lw=0)
        lo = min(out[f"{k}_shortcut"].min(), out[f"{k}_fit"].min()) / 1.5
        hi = max(out[f"{k}_shortcut"].max(), out[f"{k}_fit"].max()) * 1.5
        ax.plot([lo, hi], [lo, hi], color=TEXT2, lw=0.6, ls=":")
        ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
               xlabel=f"{lab}, components (Eq. 2)", ylabel=f"{lab}, type II fit")
    letter(axes[0], "a"); letter(axes[1], "b")
    ax = axes[2]; style(ax)
    for (draw, dims, b), g in v.groupby(["draw", "dims", "behavior"]):
        pl = out[(out.draw == draw)].iloc[0]
        x = g.n * pl.a_shortcut * pl.h_shortcut
        ax.plot(x, g.f * pl.h_shortcut, "o", ms=2, color=COL[b], alpha=0.7)
    xs = np.logspace(-1, 1, 50)
    ax.plot(xs, xs / (1 + xs), color=TEXT, lw=1)
    ax.set(xscale="log", xlabel="a h n (components)", ylabel="intake × h (components)")
    letter(ax, "c")
    fig.tight_layout()
    save(fig, "FigS11_allometry_validation")
    return out


def main():
    d = load()
    if len(sys.argv) > 1 and sys.argv[1] == "plan":
        plan(d); return
    if len(sys.argv) > 1 and sys.argv[1] == "validate":
        validation(); return
    if len(sys.argv) > 1 and sys.argv[1] == "ecosystem":
        sc = pd.read_csv(RES / "allometry_scaling.csv")
        g = pd.read_csv(RES / "allometry_budget.csv")
        ecosystem_parameters(d, g, sc); ecosystem_models(d, g, sc); figure_ecosystem(d, g, sc)
        return
    sc = scaling(d)
    sc.to_csv(RES / "allometry_scaling.csv", index=False, float_format="%.4g")
    sm_ = summary(d)
    sm_.to_csv(RES / "allometry_summary.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 200)
    print(sc[(sc.model == "masses") & (sc.term != "Intercept")].round(3).to_string())
    print(sc[(sc.model != "masses") & sc.term.str.contains("lnR|dE")].round(3).to_string())
    print(sm_.round(3).to_string())
    figure(d, sc)
    g = budget(d)
    bs, bsc = budget_summary(d, g)
    g.to_csv(RES / "allometry_budget.csv", index=False, float_format="%.5g")
    bs.to_csv(RES / "allometry_budget_summary.csv", index=False, float_format="%.4g")
    bsc.to_csv(RES / "allometry_budget_scaling.csv", index=False, float_format="%.4g")
    print(bs.round(3).to_string()); print(bsc.round(3).to_string())
    figure_budget(g)
    ecosystem_parameters(d, g, sc)
    ecosystem_models(d, g, sc)
    figure_ecosystem(d, g, sc)


if __name__ == "__main__":
    main()
