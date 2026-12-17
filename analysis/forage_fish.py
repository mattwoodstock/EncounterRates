"""Empirical body-mass and temperature scaling of fish functional responses in FoRAGE V6.

    python3 analysis/forage_fish.py [FoRAGE_sources_and_meta.csv]  → results/forage_fish_scaling.csv

FoRAGE attack rates are per arena per predator per day, so they are multiplied by arena size
(cm² or cm³) to give space clearance rates; handling times are converted from days to seconds.
Masses are in g. Temperature enters as the Arrhenius term 1/kT0 − 1/kT with T0 = 15 °C, so a
coefficient c on log10 scale corresponds to an activation energy E = c·ln(10) eV.
Standard errors are clustered by source.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
FORAGE = Path("/tmp/claude-0/forage/repo/FoRAGE_V6_November_2026_sources_and_meta.csv")
K_B, T0 = 8.617e-5, 15.0


def load(path=FORAGE):
    m = pd.read_csv(path, encoding="latin1")
    m = m[(m.PredationOrParasitism == "Predator") & (m.PredMajorGrouping1 == "Fish")].copy()
    num = lambda c: pd.to_numeric(m[c], errors="coerce")
    m["a"] = num("Fitted a (median of BS samples)"); m["h"] = num("Fittted h (day)")
    m["Mz"] = num("Predator mass (mg)") / 1000; m["Mp"] = num("Prey mass (mg)") / 1000
    m["T"] = num("Temp_C")
    a2, a3 = num("2DArenaSize_cm2"), num("3DArenaSize _cm3")
    m["Dim"] = m.Dim.astype(str)
    m["arena"] = np.where(m.Dim.str.startswith("3"), a3, a2)
    d = m.dropna(subset=["a", "h", "Mz", "Mp", "T", "arena"])
    d = d[(d.a > 0) & (d.h > 0) & (d.arena > 0) & d.Dim.str.startswith("3")].copy()
    d["la"] = np.log10(d.a * d.arena)            # cm³ per day
    d["lh"] = np.log10(d.h * 86400)              # s
    d["lMz"], d["lMp"] = np.log10(d.Mz), np.log10(d.Mp)
    d["lR"] = d.lMz - d.lMp
    d["invkT"] = 1 / (K_B * (T0 + 273.15)) - 1 / (K_B * (d["T"] + 273.15))
    d["fish_prey"] = d.PreyMajorGrouping1.eq("Fish")
    return d


def fit(d, y, rhs):
    return smf.ols(f"{y} ~ {rhs}", d).fit(cov_type="cluster",
                                          cov_kwds={"groups": pd.factorize(d.Source)[0]})


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else FORAGE
    d = load(path)
    rows = []
    for sub, dd in (("all fish predators", d), ("fish eating fish", d[d.fish_prey])):
        for y, lab in (("la", "log10 a (cm3/day)"), ("lh", "log10 h (s)")):
            for form, rhs in (("masses", "lMz + lMp + invkT"), ("hump", "lMz + lR + I(lR**2) + invkT")):
                if len(dd) < 15:
                    continue
                f = fit(dd, y, rhs)
                for term in f.params.index:
                    rows.append(dict(subset=sub, response=lab, model=form, term=term,
                                     estimate=f.params[term], se=f.bse[term], p=f.pvalues[term],
                                     n=len(dd), n_sources=dd.Source.nunique(),
                                     resid_sd=np.sqrt(f.scale), r2=f.rsquared))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "forage_fish_scaling.csv", index=False, float_format="%.4g")
    print(out[out.model == "masses"].round(3).to_string())
    print(out[out.model == "hump"].round(3).to_string())
    print(d[["Mz", "Mp", "T"]].describe().round(4).to_string())
    return d


if __name__ == "__main__":
    main()
