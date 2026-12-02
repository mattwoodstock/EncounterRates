"""Model-vs-data diagnostic: does pursuit cost show up in empirical handling times?

Prediction (Eq. 2 of the manuscript): for prey that can flee, effective handling time
h = τh + t̄p/p rises as prey approach predators in size (speed ratio ν ↑), on top of the
ingestion-driven rise that also applies to immobile prey. So the slope of log h on
log(prey mass / predator mass) should be steeper for mobile prey than for immobile prey.

Data: FoRAGE V6 (Uiterwaal et al. 2022, Ecology; updated Nov 2026), metadata file
`FoRAGE_V6_November_2026_sources_and_meta.csv` from github.com/jpdelong/FoRAGE-database
(canonical archive: KNB doi:10.5063/F17H1GTQ). The raw data are not redistributed here.

    python3 analysis/forage_diagnostic.py /path/to/FoRAGE_V6_..._sources_and_meta.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
from palette import WES
from figio import save, PRINT_RC, SINGLE
CAT = WES[:2]
TEXT2 = "#666666"

PASSIVE_GROUPS = {"Chlorophyte", "Diatom", "Cryptophyte", "Haptophyte", "Non living food",
                  "Yeast", "Ochrophyte", "Cyanobacteria", "Eubacteria", "Basidiomycote",
                  "Chrysophyte", "Heterokont", "Euglenid"}
AMBIGUOUS_GROUPS = {"Ciliate", "Dinoflagellate", "Rotifer"}   # swim, weak escape: excluded
PASSIVE_STAGES = ("egg", "pupa", "pupae", "dead", "pellet", "seed", "cyst", "frozen")


def classify(row):
    g = str(row.PreyMajorGrouping1)
    stage = str(row.PreyYype).lower()
    if g in AMBIGUOUS_GROUPS:
        return None
    if g in PASSIVE_GROUPS or any(s in stage for s in PASSIVE_STAGES):
        return "passive"
    return "mobile"


def load(path):
    m = pd.read_csv(path, encoding="latin1")
    m = m[m.PredationOrParasitism == "Predator"].copy()
    m["h"] = pd.to_numeric(m["Fittted h (day)"], errors="coerce")
    m["a"] = pd.to_numeric(m["Fitted a (median of BS samples)"], errors="coerce")
    m["Mz"] = pd.to_numeric(m["Predator mass (mg)"], errors="coerce")
    m["Mp"] = pd.to_numeric(m["Prey mass (mg)"], errors="coerce")
    m["mob"] = m.apply(classify, axis=1)
    m = m.dropna(subset=["h", "Mz", "Mp", "mob"])
    # drop degenerate fits (h at numerical floor or > 10 d)
    m = m[(m.h > 1e-6) & (m.h < 10) & (m.Mz > 0) & (m.Mp > 0)]
    m["log_h"] = np.log10(m.h)
    m["log_Mz"] = np.log10(m.Mz)
    m["log_ratio"] = np.log10(m.Mp / m.Mz)
    m["Dim"] = m["Dim"].astype(str)
    m["source"] = m["Source"].astype(str)
    # arena linear scale relative to predator body length (length from mass, L ≈ (M/ρ)^(1/3),
    # with M in g and a generic shape factor 0.01 g cm⁻³, i.e. L_cm = (M_g / 0.01)^(1/3))
    a2 = pd.to_numeric(m["2DArenaSize_cm2"], errors="coerce")
    a3 = pd.to_numeric(m["3DArenaSize _cm3"], errors="coerce")
    m["arena_cm"] = np.where(a3.notna() & (a3 > 0), np.cbrt(a3), np.sqrt(a2))
    m["pred_len_cm"] = np.cbrt((m.Mz / 1000) / 0.01)
    m["log_rel_arena"] = np.log10(m.arena_cm / m.pred_len_cm)
    return m


def fit(m, label):
    mod = smf.ols("log_h ~ log_Mz + log_ratio * C(mob, Treatment('passive')) + C(Dim)",
                  data=m).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(m.source)[0]})
    key = "log_ratio:C(mob, Treatment('passive'))[T.mobile]"
    return dict(subset=label, n=len(m), n_sources=m.source.nunique(),
                n_mobile=int((m.mob == "mobile").sum()), n_passive=int((m.mob == "passive").sum()),
                slope_passive=mod.params["log_ratio"],
                slope_mobile=mod.params["log_ratio"] + mod.params[key],
                interaction=mod.params[key], ci_low=mod.conf_int().loc[key, 0],
                ci_high=mod.conf_int().loc[key, 1], p_value=mod.pvalues[key],
                r2=mod.rsquared), mod


def arena_test(m):
    """Pursuit cost can only appear when the arena is large relative to the predator."""
    d = m.dropna(subset=["log_rel_arena"])
    d = d[np.isfinite(d.log_rel_arena)]
    mod = smf.ols("log_h ~ log_Mz + C(Dim) + log_ratio * C(mob, Treatment('passive')) * log_rel_arena",
                  data=d).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d.source)[0]})
    key = "log_ratio:C(mob, Treatment('passive'))[T.mobile]:log_rel_arena"
    rows = [dict(test="3-way interaction (all predators)", n=len(d), estimate=mod.params[key],
                 ci_low=mod.conf_int().loc[key, 0], ci_high=mod.conf_int().loc[key, 1],
                 p_value=mod.pvalues[key])]
    d = d.copy()
    d["arena_tercile"] = pd.qcut(d.log_rel_arena, 3, labels=["small", "medium", "large"])
    for t, dd in d.groupby("arena_tercile", observed=True):
        if dd.mob.nunique() < 2 or (dd.mob == "passive").sum() < 10:
            continue
        r, _ = fit(dd, f"arena {t}")
        rows.append(dict(test=f"mobile − immobile slope, {t} arenas (rel. size "
                              f"{10**dd.log_rel_arena.min():.1f}–{10**dd.log_rel_arena.max():.0f} BL)",
                         n=r["n"], estimate=r["interaction"], ci_low=r["ci_low"],
                         ci_high=r["ci_high"], p_value=r["p_value"]))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "forage_arena_test.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())


def main(path):
    m = load(path)
    rows, mods = [], {}
    for label, d in [("all predators", m),
                     ("aquatic predators", m[m.Habitat == "Aquatic"]),
                     ("fish predators", m[m.PredMajorGrouping1 == "Fish"])]:
        if d.mob.nunique() < 2 or len(d) < 30:
            continue
        r, mod = fit(d, label)
        rows.append(r); mods[label] = (d, mod)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "forage_handling_test.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())
    arena_test(m)

    d, mod = mods["all predators"]
    plt.rcParams.update(PRINT_RC)
    fig, ax = plt.subplots(figsize=(SINGLE, 2.6))
    # partial residuals: remove predator-mass and dimensionality effects
    adj = d.log_h - mod.params["log_Mz"] * (d.log_Mz - d.log_Mz.mean())
    for k, (mob, lab) in enumerate([("passive", "immobile prey"), ("mobile", "mobile prey")]):
        s = d.mob == mob
        ax.scatter(d.log_ratio[s], adj[s], s=6, alpha=0.35, color=CAT[k], linewidths=0)
        x = np.linspace(d.log_ratio[s].quantile(0.02), d.log_ratio[s].quantile(0.98), 50)
        b = np.polyfit(d.log_ratio[s], adj[s], 1)
        ax.plot(x, np.polyval(b, x), color=CAT[k], lw=2, label=f"{lab} (n = {s.sum()})")
    ax.set(xlabel="log₁₀ prey : predator mass", ylabel="log₁₀ handling time (d), adjusted")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e5e5e5", lw=0.6)
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, "FigS8_forage_handling")


if __name__ == "__main__":
    main(sys.argv[1])
