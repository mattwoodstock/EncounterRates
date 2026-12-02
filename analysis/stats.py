"""Statistical comparisons of scenarios.

    python3 analysis/stats.py   → results/stats_*.csv

Captures in each run are counts with exposure NZ·T, so every model is fitted by maximum
likelihood with Poisson errors and inference is scaled by the Pearson dispersion
(quasi-Poisson). Tests:
  1. trait vs baseline: indicator-variable comparison of attack rate and handling time
     (Juliano 2001), A = a·exp(Δa·x), H = h·exp(Δh·x); Wald tests, Benjamini–Hochberg FDR.
  2. curve shape: QAICc weights for capped-linear (abrupt), type II, type III (Real 1977) and
     dome-shaped type IV (f = an / (1 + ahn + n²/k)); quasi-likelihood-ratio test of q = 1.
  3. factorial: quasi-Poisson GLM of low-density captures on prey speed × flight radius.
  4. sensitivity: sign test that avoidance lowers encounter rates in every model variant.
  5. depletion, switching and gear (run when their result files exist).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from scipy.optimize import minimize
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


# ---------------------------------------------------------------- likelihood machinery
def expo(d):
    return (d.NZ * d.T_meas).values.astype(float)


def nll(mu, y):
    mu = np.maximum(mu, 1e-12)
    return np.sum(mu - y * np.log(mu))


def fit(model, p0s, y, n, E, x=None, bounds=None):
    """Poisson ML fit from several starts. Returns (params, nll, mu)."""
    best = None
    for p0 in p0s:
        try:
            r = minimize(lambda p: nll(E * model(p, n, x), y), p0, method="Nelder-Mead",
                         options=dict(maxiter=20000, maxfev=20000, xatol=1e-7, fatol=1e-9))
            r = minimize(lambda p: nll(E * model(p, n, x), y), r.x, method="BFGS")
            if best is None or r.fun < best.fun:
                best = r
        except (ValueError, FloatingPointError):
            pass
    return best.x, best.fun, E * model(best.x, n, x)


def hessian(f, p, eps=1e-4):
    k = len(p); H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            pp = np.array(p, float)
            def g(di, dj):
                q = pp.copy(); q[i] += di; q[j] += dj; return f(q)
            H[i, j] = (g(eps, eps) - g(eps, -eps) - g(-eps, eps) + g(-eps, -eps)) / (4 * eps * eps)
    return H


def dispersion(y, mu, k):
    return max(1.0, np.sum((y - mu) ** 2 / np.maximum(mu, 1e-12)) / max(1, len(y) - k))


# ---------------------------------------------------------------- 1. trait vs baseline
def m_joint(p, n, x):          # log a, log h, Δa, Δh
    A = np.exp(p[0] + p[2] * x); H = np.exp(p[1] + p[3] * x)
    return A * n / (1 + A * H * n)


def trait_vs_baseline(d):
    base = d[d.trait == "baseline"]
    rows = []
    for (tr, lv), g in d.groupby(["trait", "level"], sort=False):
        if tr == "baseline" or tr.startswith("planar"):
            continue
        both = pd.concat([base.assign(x=0.0), g.assign(x=1.0)])
        y, n, E, x = both.captures.values.astype(float), both.n.values, expo(both), both.x.values
        if g.captures.sum() < 5:
            rows.append(dict(trait=tr, level=lv, note="no predation")); continue
        p, f0, mu = fit(m_joint, [[np.log(3), np.log(5), 0, 0], [np.log(3), np.log(5), -2, 1]], y, n, E, x)
        phi = dispersion(y, mu, 4)
        H = hessian(lambda q: nll(E * m_joint(q, n, x), y), p)
        try:
            cov = np.linalg.inv(H) * phi
            se = np.sqrt(np.maximum(np.diag(cov), 0))
        except np.linalg.LinAlgError:
            se = np.full(4, np.nan)
        r = dict(trait=tr, level=lv, dispersion=phi)
        for k, nm in ((2, "a"), (3, "h")):
            z = p[k] / se[k] if se[k] > 0 else np.nan
            r.update({f"ratio_{nm}": np.exp(p[k]), f"ratio_{nm}_lo": np.exp(p[k] - 1.96 * se[k]),
                      f"ratio_{nm}_hi": np.exp(p[k] + 1.96 * se[k]),
                      f"p_{nm}": 2 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan})
        rows.append(r)
    t = pd.DataFrame(rows)
    for nm in ("a", "h"):
        ok = t[f"p_{nm}"].notna()
        t.loc[ok, f"q_{nm}"] = multipletests(t.loc[ok, f"p_{nm}"], method="fdr_bh")[1]
    return t


# ---------------------------------------------------------------- 2. curve shape
SHAPES = {
    "abrupt (capped linear)": (lambda p, n, x: np.minimum(np.exp(p[0]) * n, np.exp(p[1])),
                               [[np.log(3), np.log(0.1)], [np.log(1), np.log(0.05)]]),
    "type II": (lambda p, n, x: np.exp(p[0]) * n / (1 + np.exp(p[0] + p[1]) * n),
                [[np.log(3), np.log(5)], [np.log(0.3), np.log(10)]]),
    "type III": (lambda p, n, x: np.exp(p[0]) * n ** np.exp(p[2]) / (1 + np.exp(p[0] + p[1]) * n ** np.exp(p[2])),
                 [[np.log(3), np.log(5), 0], [np.log(1), np.log(5), np.log(2)], [np.log(0.3), np.log(5), np.log(3)]]),
    "type IV (dome)": (lambda p, n, x: np.exp(p[0]) * n / (1 + np.exp(p[0] + p[1]) * n + n * n / np.exp(p[2])),
                       [[np.log(3), np.log(5), np.log(10)], [np.log(1), np.log(5), np.log(0.5)]]),
}


def shape_selection(d):
    rows = []
    for (tr, lv), g in d.groupby(["trait", "level"], sort=False):
        y, n, E = g.captures.values.astype(float), g.n.values, expo(g)
        if y.sum() < 5:
            rows.append(dict(trait=tr, level=lv, best="no predation")); continue
        fits = {k: fit(m, p0, y, n, E) for k, (m, p0) in SHAPES.items()}
        phi = dispersion(y, fits["type III"][2], 3)
        N = len(y); r = dict(trait=tr, level=lv, dispersion=phi)
        qa = {}
        for k, (p, f0, mu) in fits.items():
            K = len(p) + 1
            qa[k] = 2 * f0 / phi + 2 * K + 2 * K * (K + 1) / max(1, N - K - 1)
        m = min(qa.values())
        w = {k: np.exp(-(v - m) / 2) for k, v in qa.items()}; s = sum(w.values())
        for k in qa:
            r["w_" + k] = w[k] / s
        r["q"] = np.exp(fits["type III"][0][2])
        best = min(qa, key=qa.get)
        if best == "type III":
            best = "generalised, q > 1 (sigmoid)" if r["q"] > 1 else "generalised, q < 1 (sublinear)"
        r["best"] = best
        F = 2 * (fits["type II"][1] - fits["type III"][1]) / phi          # quasi-LR, 1 df
        r["p_q_eq_1"] = stats.chi2.sf(max(F, 0), 1)
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 3. factorial GLM
def factorial_glm():
    f = pd.read_csv(RES / "factorial.csv")
    f = f[(f.n <= 0.05) & (f.nu < 1)].copy()
    f["off"] = np.log(f.NZ * f.T_meas * f.n)
    f["rho_f"] = f.rho.astype(str)
    full = smf.glm("captures ~ nu * C(rho_f)", f, family=sm.families.Poisson(), offset=f.off).fit(scale="X2")
    red = smf.glm("captures ~ nu + C(rho_f)", f, family=sm.families.Poisson(), offset=f.off).fit(scale="X2")
    phi = full.scale
    F = (red.deviance - full.deviance) / (red.df_resid - full.df_resid) / phi
    p = stats.f.sf(F, red.df_resid - full.df_resid, full.df_resid)
    slopes = {}
    for r in sorted(f.rho.unique()):
        g = f[f.rho == r]
        m = smf.glm("captures ~ nu", g, family=sm.families.Poisson(), offset=g.off).fit(scale="X2")
        lo, hi = m.conf_int().loc["nu"]
        slopes[r] = (m.params["nu"], lo, hi, m.pvalues["nu"])
    out = pd.DataFrame([dict(rho=r, slope_nu=v[0], lo=v[1], hi=v[2], p=v[3]) for r, v in slopes.items()])
    out["interaction_F"] = F; out["interaction_df"] = red.df_resid - full.df_resid
    out["interaction_p"] = p; out["dispersion"] = phi
    return out


# ---------------------------------------------------------------- 4. sensitivity sign test
def sensitivity_sign():
    s = pd.read_csv(RES / "sensitivity_summary.csv")
    col = [c for c in s.columns if "ratio" in c.lower() and "enc" in c.lower()]
    col = col[0] if col else [c for c in s.columns if "ratio" in c.lower()][0]
    v = s[col].dropna()
    k, nobs = int((v < 1).sum()), len(v)
    return pd.DataFrame([dict(measure=col, below_one=k, n=nobs,
                              p_sign=stats.binomtest(k, nobs, 0.5, alternative="greater").pvalue)])


# ---------------------------------------------------------------- 5. design experiments
def switching_test():
    d = pd.read_csv(RES / "switching.csv")
    # n1/n2 recorded for the diet design were mislabelled (Julia parses 500f1 as 5000); derive them
    d["n2"] = np.round(d.NP * d.frac_type2).astype(int)
    d["n1"] = d.NP - d.n2
    d = d[d.design == "diet"].copy()
    d["c1"] = d.captures - d.captures_type2
    d["la"] = np.log(d.n1 / d.n2)
    rows = []
    for s, g in d.groupby("search_image"):
        y = np.column_stack([g.c1, g.captures_type2])
        m = sm.GLM(y, sm.add_constant(g.la), family=sm.families.Binomial()).fit()   # binomial variance (data underdispersed)
        b, se = m.params["la"], m.bse["la"]
        rows.append(dict(search_image=s, slope=b, lo=b - 1.96 * se, hi=b + 1.96 * se,
                         p_slope_gt_1=stats.norm.sf((b - 1) / se)))
    return pd.DataFrame(rows)


def switching_shape():
    d = pd.read_csv(RES / "switching.csv")
    d = d[d.design == "fr"].copy()
    d["captures"] = d.captures - d.captures_type2
    d["n"] = d.n1 / d.L ** 3
    d["trait"] = "type-1 response"
    d["level"] = np.where(d.search_image < 1, "search image", "no search image")
    return shape_selection(d)


def gear_test():
    d = pd.read_csv(RES / "gear_response.csv")
    d["off"] = np.log(d.NZ * d.T_meas)
    rows = []
    for mode, g in d.groupby("mode"):
        tot = g.groupby("response").captures.transform("sum")
        zero = sorted(g.loc[tot == 0, "response"].unique())
        for resp in zero:                        # no catch at any speed: not estimable
            rows.append(dict(mode=mode, response=resp, slope_nu=np.nan, lo=np.nan, hi=np.nan,
                             p=np.nan, interaction_F=np.nan, interaction_p=np.nan, note="no catch"))
        g = g[tot > 0]
        full = smf.glm("captures ~ C(response) * nu", g, family=sm.families.Poisson(), offset=g.off).fit(scale="X2")
        red = smf.glm("captures ~ C(response) + nu", g, family=sm.families.Poisson(), offset=g.off).fit(scale="X2")
        F = (red.deviance - full.deviance) / (red.df_resid - full.df_resid) / full.scale
        p = stats.f.sf(F, red.df_resid - full.df_resid, full.df_resid)
        for resp, h in g.groupby("response"):
            m = smf.glm("captures ~ nu", h, family=sm.families.Poisson(), offset=h.off).fit(scale="X2")
            lo, hi = m.conf_int().loc["nu"]
            rows.append(dict(mode=mode, response=resp, slope_nu=m.params["nu"], lo=lo, hi=hi,
                             p=m.pvalues["nu"], interaction_F=F, interaction_p=p))
    return pd.DataFrame(rows)


def main():
    d = pd.read_csv(RES / "traits_merged.csv", dtype={"level": str})
    out = {"stats_trait_vs_baseline": trait_vs_baseline(d), "stats_shape_selection": shape_selection(d),
           "stats_factorial_glm": factorial_glm(), "stats_sensitivity_sign": sensitivity_sign()}
    if (RES / "switching.csv").exists():
        out["stats_switching"] = switching_test()
        out["stats_switching_shape"] = switching_shape()
    if (RES / "gear_response.csv").exists():
        out["stats_gear"] = gear_test()
    for k, v in out.items():
        v.to_csv(RES / f"{k}.csv", index=False, float_format="%.4g")
        print("\n==", k); print(v.round(3).to_string())


if __name__ == "__main__":
    main()
