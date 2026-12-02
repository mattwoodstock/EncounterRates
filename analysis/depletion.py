"""Laboratory-style depletion trials: Rogers random-predator fits, Juliano logistic test for
the shape of the response, and comparison with the replacement design.

    python3 analysis/depletion.py   → results/depletion_fits.csv, figures/fig8_depletion_switching.png (panel a)
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import least_squares
from scipy.special import lambertw

from trait_screen import RES

V, T = 1000.0, 100.0          # arena volume (R³) and trial length (time units)
REF = {"baseline": "baseline|—", "blind prey": "blind prey|—",
       "refuge (constant number) 10": "refuge (constant number)|10",
       "schooling": "schooling|cohesive flight", "satiation": "satiation|—"}


def rogers(N0, a, h):
    ap = a / V
    return N0 - np.real(lambertw(ap * h * N0 * np.exp(-ap * (T - h * N0)))) / (ap * h)


def fit_rogers(g):
    N0, Ne = g.NP.values.astype(float), g.captures.values.astype(float)
    best = None
    for a0, h0 in ((3, 5), (1, 10), (10, 2), (0.3, 20)):
        try:
            r = least_squares(lambda p: rogers(N0, *np.exp(p)) - Ne, np.log([a0, h0]))
            if best is None or r.cost < best.cost:
                best = r
        except (ValueError, FloatingPointError):
            pass
    return np.exp(best.x)


def juliano(g):
    """Logistic regression of proportion eaten on N0 and N0² (Juliano 2001)."""
    N0 = g.NP.values.astype(float) / 100
    X = sm.add_constant(np.column_stack([N0, N0 ** 2]))
    y = np.column_stack([g.captures.values, g.NP.values - g.captures.values])
    m = sm.GLM(y, X, family=sm.families.Binomial()).fit()
    return m.params[1], m.pvalues[1]


def main():
    d = pd.read_csv(RES / "depletion.csv")
    ref = pd.read_csv(RES / "trait_screen_fits.csv", dtype={"level": str})
    ref["key"] = ref.trait + "|" + ref.level
    rows = []
    for s, g in d.groupby("setting", sort=False):
        a, h = fit_rogers(g)
        b1, p1 = juliano(g)
        r0 = ref[ref.key == REF[s]].iloc[0]
        rows.append(dict(setting=s, a_rogers=a, h_rogers=h, a_replacement=r0.a, h_replacement=r0.h,
                         q_replacement=r0.q, juliano_linear=b1, juliano_p=p1,
                         shape="type III" if (b1 > 0 and p1 < 0.05) else "type II"))
    t = pd.DataFrame(rows)
    t.to_csv(RES / "depletion_fits.csv", index=False, float_format="%.4g")
    print(t.round(3).to_string())


if __name__ == "__main__":
    main()
