"""Database-derived traits for the allometric scenarios (E19–E20) and Table 3.

    python3 analysis/trait_database.py <fishbase_parquet_dir> <FishBase_and_Morphometrics.rda> [ndraws]
    python3 analysis/trait_database.py            (re-draws pairs from the cached CSVs in data/)

Sources
  FishBase (v25.04 tables species, fooditems, speed, popqb, gillarea, oxygen, read as the parquet
  release used by rfishbase) and FishLife (species-level trait predictions from FishBase and
  morphometric records with phylogenetic imputation).

Steps
  1. Species table: FishLife asymptotic length and mass, length at maturity and habitat
     temperature, joined to FishBase habitat (demersal/pelagic zone, fresh/brackish/marine).
  2. Trophic links: FishBase diet records in which a fish eats an identified bony fish, with
     predator and prey life stage. Only links whose two species both have FishLife traits are
     kept.
  3. Allometries fitted to FishBase records (OLS on log10 values, SEs clustered by species):
     burst and sustained swimming speed against length, population consumption per unit
     biomass (Q/B, per year) of fish-eating species against asymptotic mass and temperature,
     and gill surface area against body mass, and standard and active metabolic rates against
     body mass, temperature and swimming speed (species random intercepts).
  4. Pairs: a predator species is drawn uniformly from those with links, then one of its prey
     species. Body lengths are drawn log-uniformly within the reported life stage (recruits or
     juveniles 0.1 L∞–L_mat, adults L_mat–L∞, juveniles and adults 0.1 L∞–L∞), subject to
     predator:prey length ratios of 1.5–50 and prey ≥ 1 cm. Mass is W∞ (L/L∞)³ for each
     species. Water temperature is the predator's habitat temperature plus N(0, 2 °C).

Outputs
  data/fishlife_species.csv   species-level traits (FishLife + FishBase habitat)
  data/fish_links.csv         documented fish–fish trophic links with both species' traits
  data/trait_fits.csv         fitted coefficients read by experiments/allometry.jl
  data/trait_pairs.csv        Monte Carlo predator–prey pairs read by experiments/allometry.jl
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
KB, T0 = 8.617e-5, 15.0
COLS = {"log(length_infinity)": "Linf_cm", "log(weight_infinity)": "Winf_g",
        "log(length_maturity)": "Lmat_cm", "temperature": "T_C", "trophic_level": "troph",
        "log(aspect_ratio)": "AR"}
PELAGIC = {"pelagic", "pelagic-neritic", "pelagic-oceanic", "bathypelagic"}


def invkT(T):
    return 1 / (KB * (T0 + 273.15)) - 1 / (KB * (T + 273.15))


def fishlife(rda):
    import rdata
    fl = rdata.read_rda(rda)["FishBase_and_Morphometrics"]
    b, pc = fl["beta_gv"], fl["ParentChild_gz"]
    names = [str(c) for c in b.coords[b.dims[1]].values]
    d = pd.DataFrame({"taxon": pc["ChildName"].astype(str).values})
    for i, n in enumerate(names):
        if n in COLS and COLS[n] not in d:
            d[COLS[n]] = np.exp(b.values[:, i]) if n.startswith("log(") else b.values[:, i]
    d = d[(d.taxon.str.split("_").str.len() == 5) & ~d.taxon.str.contains("predictive")].copy()
    d["species"] = d.taxon.str.split("_").str[-2:].str.join(" ")
    d["family"] = d.taxon.str.split("_").str[2]
    return d.drop(columns="taxon")


def build_tables(fb, rda):
    fb = Path(fb)
    sp = pd.read_parquet(fb / "species.parquet")
    sp["species"] = sp.Genus + " " + sp.Species
    hab = sp[["SpecCode", "species", "DemersPelag", "Fresh", "Brack", "Saltwater"]]
    fl = fishlife(rda).merge(hab, on="species", how="inner")
    fl.to_csv(DATA / "fishlife_species.csv", index=False, float_format="%.5g")

    fi = pd.read_parquet(fb / "fooditems.parquet")
    fi = fi[(fi.FoodII == "finfish") & (fi.PreySpecCode > 0)]
    fi = fi[["SpecCode", "PreySpecCode", "PredatorStage", "PreyStage", "Locality"]]
    z = fl.add_suffix("_z").rename(columns={"SpecCode_z": "SpecCode"})
    p = fl.add_suffix("_p").rename(columns={"SpecCode_p": "PreySpecCode"})
    links = fi.merge(z, on="SpecCode").merge(p, on="PreySpecCode")
    links = links[links.SpecCode != links.PreySpecCode]
    links.to_csv(DATA / "fish_links.csv", index=False, float_format="%.5g")

    fits = []
    sp_codes = sp[["SpecCode"]]
    s = pd.read_parquet(fb / "speed.parquet").merge(sp_codes, on="SpecCode")
    for mode in ("burst", "sustained"):
        d = s[(s.Mode == mode) & (s.Length > 0) & (s.Speedms > 0) & s.Reliable.isna()].copy()
        d["lL"], d["lU"] = np.log10(d.Length / 100), np.log10(d.Speedms)
        m = smf.ols("lU ~ lL", d).fit(cov_type="cluster", cov_kwds={"groups": d.SpecCode})
        fits += [dict(trait=f"{mode}_speed", term=t, estimate=m.params[t], se=m.bse[t],
                      resid_sd=np.sqrt(m.scale), n=len(d), species=d.SpecCode.nunique(),
                      units="log10 m/s ~ log10 length (m)") for t in m.params.index]
    q = pd.read_parquet(fb / "popqb.parquet")
    q = q[(q.PopQB > 0) & (q.Winf > 0) & q.Temperature.notna()].copy()
    q["lQB"], q["lW"], q["invkT"] = np.log10(q.PopQB), np.log10(q.Winf), invkT(q.Temperature)
    q["piscivore"] = (q.FoodType == "nekton").astype(int)
    m = smf.ols("lQB ~ lW + invkT + C(FoodType)", q).fit(cov_type="cluster",
                                                           cov_kwds={"groups": q.SpecCode})
    nek = m.params.Intercept + m.params.get("C(FoodType)[T.nekton]", 0.0)
    fits += [dict(trait="QB", term="Intercept_nekton", estimate=nek,
                  se=m.bse.get("C(FoodType)[T.nekton]", np.nan), resid_sd=np.sqrt(m.scale),
                  n=len(q), species=q.SpecCode.nunique(),
                  units="log10 Q/B (1/yr) ~ log10 W∞ (g) + 1/kT0 − 1/kT (1/eV)")]
    fits += [dict(trait="QB", term=t, estimate=m.params[t], se=m.bse[t],
                  resid_sd=np.sqrt(m.scale), n=len(q), species=q.SpecCode.nunique(),
                  units="log10 Q/B (1/yr) ~ log10 W∞ (g) + 1/kT0 − 1/kT (1/eV)")
              for t in ("lW", "invkT")]
    g = pd.read_parquet(fb / "gillarea.parquet")
    g = g[(g.GillArea > 0) & (g.BodyWeight > 0)].copy()
    g["lA"], g["lM"] = np.log10(g.GillArea), np.log10(g.BodyWeight)
    m = smf.mixedlm("lA ~ lM", g, groups=g.SpecCode).fit()
    fits.append(dict(trait="gill_area", term="lM", estimate=m.params.lM, se=m.bse.lM,
                     resid_sd=np.sqrt(m.scale), n=len(g), species=g.SpecCode.nunique(),
                     units="log10 cm² ~ log10 body mass (g) with species intercepts"))
    # metabolic rate (mg O2 kg⁻¹ h⁻¹): standard rates alone, and standard plus active rates at
    # known swimming speed (body lengths per second, standard rate at speed 0); unstressed,
    # normoxic measurements, species random intercepts
    o = pd.read_parquet(fb / "oxygen.parquet")
    o = o[(o.AppliedStress == "none specified") & (o.Weight > 0) & (o.OxygenCons > 0) &
          (o.Oxygen.isna() | (o.Oxygen >= 80))].copy()
    o["lM"], o["lV"], o["invkT"] = np.log10(o.Weight), np.log10(o.OxygenCons), invkT(o.Temp)
    o["U"] = np.where(o.MetabolicLevel == "standard", 0.0, o.SwimmingSpeed)
    sm = o[o.MetabolicLevel == "standard"]
    m = smf.mixedlm("lV ~ lM + invkT", sm, groups=sm.SpecCode).fit()
    fits += [dict(trait="SMR", term=t, estimate=m.params[t], se=m.bse[t],
                  resid_sd=np.sqrt(m.scale), n=len(sm), species=sm.SpecCode.nunique(),
                  units="log10 mg O2/kg/h ~ log10 M (g) + 1/kT0 − 1/kT with species intercepts")
             for t in ("Intercept", "lM", "invkT")]
    ac = o[o.U.notna() & (o.MetabolicLevel != "routine")]
    m = smf.mixedlm("lV ~ lM + invkT + U", ac, groups=ac.SpecCode).fit()
    fits.append(dict(trait="MR_speed", term="U", estimate=m.params.U, se=m.bse.U,
                     resid_sd=np.sqrt(m.scale), n=len(ac), species=ac.SpecCode.nunique(),
                     units="log10 mg O2/kg/h per body length/s (max tested speed "
                           f"{ac.U.max():.2f})"))
    fits = pd.DataFrame(fits)
    fits.to_csv(DATA / "trait_fits.csv", index=False, float_format="%.5g")
    print(fits.round(3).to_string())
    print(f"{len(links)} diet records, {links.SpecCode.nunique()} predators, "
          f"{links.PreySpecCode.nunique()} prey species with traits")
    return links


STAGE = {"recruits/juv.": ("lo", "mat"), "adults": ("mat", "inf"),
         "juv./adults": ("lo", "inf"), "larvae": None, "eggs": None}


def stage_range(stage, Linf, Lmat):
    lim = STAGE.get(stage, ("lo", "inf"))
    if lim is None:
        return None
    pick = {"lo": 0.1 * Linf, "mat": min(Lmat, Linf), "inf": Linf}
    return pick[lim[0]], pick[lim[1]]


def draw_pairs(links, n, seed=19_000):
    rng = np.random.default_rng(seed)
    ul = links.drop_duplicates(["SpecCode", "PreySpecCode"])
    preds = ul.SpecCode.unique()
    rows, tries = [], 0
    while len(rows) < n and tries < 200 * n:
        tries += 1
        z = preds[rng.integers(len(preds))]
        c = ul[ul.SpecCode == z]
        r = c.iloc[rng.integers(len(c))]
        rz = stage_range(r.PredatorStage, r.Linf_cm_z, r.Lmat_cm_z)
        rp = stage_range(r.PreyStage, r.Linf_cm_p, r.Lmat_cm_p)
        if rz is None or rp is None:
            continue
        Lz = np.exp(rng.uniform(np.log(rz[0]), np.log(rz[1])))
        lo, hi = max(rp[0], Lz / 50, 1.0), min(rp[1], Lz / 1.5)
        if lo >= hi or Lz > 300:
            continue
        Lp = np.exp(rng.uniform(np.log(lo), np.log(hi)))
        T = float(np.clip(r.T_C_z + rng.normal(0, 2), 0, 32))
        rows.append(dict(draw=len(rows) + 1, pred_species=r.species_z, pred_family=r.family_z,
                         prey_species=r.species_p, prey_family=r.family_p,
                         Lz=Lz / 100, Lp=Lp / 100, ratio=Lz / Lp,
                         Mz=r.Winf_g_z * (Lz / r.Linf_cm_z) ** 3,
                         Mp=r.Winf_g_p * (Lp / r.Linf_cm_p) ** 3,
                         Winf_z=r.Winf_g_z, T=T,
                         zone_z=r.DemersPelag_z, zone_p=r.DemersPelag_p,
                         pelagic_z=int(r.DemersPelag_z in PELAGIC),
                         fresh_z=int(r.Fresh_z == 1 and r.Saltwater_z != 1)))
    out = pd.DataFrame(rows)
    out.to_csv(DATA / "trait_pairs.csv", index=False, float_format="%.6g")
    print(f"{len(out)} pairs from {out.pred_species.nunique()} predator and "
          f"{out.prey_species.nunique()} prey species ({tries} tries)")
    print(out[["Lz", "Lp", "ratio", "Mz", "Mp", "T"]].describe().round(3).to_string())
    print(out.pred_family.value_counts().head(10).to_string())
    print(out.prey_family.value_counts().head(10).to_string())
    return out


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    if len(sys.argv) >= 3:
        links = build_tables(sys.argv[1], sys.argv[2])
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    else:
        links = pd.read_csv(DATA / "fish_links.csv")
        n = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    draw_pairs(links, n)
