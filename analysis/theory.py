"""Closed-form approximations for the components of the functional response.

Units: R = 1 (predator detection radius), predator speed u = 1.

Avoidance (rho > 1). A predator moving in a straight line enters the prey's flight radius
rho at angle alpha0 between its heading and the line of sight. The prey then flees
radially at speed nu. Along the encounter, dd/dt = -(cos a - nu) and da/dt = sin a / d,
so d(a) = K tan(a/2)^nu / sin a. The minimum separation occurs at cos a* = nu. The predator
detects the prey (d_min <= 1) iff G(alpha0) <= G(a*)/rho, with G(a) = sin a / tan(a/2)^nu.
Entry angles through a sphere are distributed as 2 sin a cos a, so the fraction that
penetrates is sin^2(alpha_c). Relative to the non-avoiding kernel (pi R^2), the attack rate
is scaled by

    A(nu, rho) = rho^2 sin^2(alpha_c),   G(alpha_c) = G(a*) / rho,   (rho > 1, nu < 1)

with A = 1 for rho <= 1, and A = 0 for nu >= 1 and rho >= 1.

Pursuit time (pure pursuit, prey flee straight away once within rho, cruise otherwise):

    t_p ≈ (1 - r_c) Phi(nu)                  for blind prey (rho = 0),
           Phi(nu) = ln[(1+nu)/(1-nu)]/(2nu)  (random prey heading during the chase)
    t_p ≈ (1 - rho) + (rho - r_c)/(1 - nu)   for 0 < rho < 1,
    t_p ≈ (1 - r_c)/(1 - nu)                 for rho >= 1,

and p ≈ p_s (strike success) for nu < 1 with a single predator.

Effective type II parameters (Eq. 2): a = pi R^2 ubar A p, h = tau_h + t_p/p.
"""
import numpy as np
from scipy.optimize import brentq


def G(a, nu):
    return np.sin(a) / np.tan(a / 2) ** nu


def avoidance_factor(nu, rho):
    if rho <= 1:
        return 1.0
    if nu >= 1:
        return 0.0
    if nu <= 0:
        return 1.0
    a_star = np.arccos(nu)
    target = G(a_star, nu) / rho
    # G increases from 0 at a=0 to its maximum at a*; solve on (0, a*)
    lo = 1e-12
    if G(lo, nu) >= target:          # root below numerical floor (nu -> 1): no penetration
        return 0.0
    a_c = brentq(lambda a: G(a, nu) - target, lo, a_star)
    return rho**2 * np.sin(a_c) ** 2


def closing_factor(nu):
    """Mean of 1/(1 - nu cos psi) over isotropic prey headings psi (blind, cruising prey)."""
    return 1.0 if nu <= 0 else np.log((1 + nu) / (1 - nu)) / (2 * nu)


def pursuit_time(nu, rho, rc=0.05):
    if nu >= 1:
        return np.inf
    if rho <= 0:
        return (1 - rc) * closing_factor(nu)
    if rho < 1:
        return (1 - rho) + (rho - rc) / (1 - nu)
    return (1 - rc) / (1 - nu)


if __name__ == "__main__":
    import pandas as pd
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    fits = pd.read_csv(root / "results" / "fr_fits.csv")
    fa = pd.read_csv(root / "results" / "factorial.csv")
    low = fa[(fa.n == 0.05) & (fa.episodes > 0)].groupby(["nu", "rho"]).t_pursuit.mean()
    rows = []
    for _, r in fits[(fits.nu < 1)].iterrows():
        rows.append(dict(nu=r.nu, rho=r.rho,
                         A_sim=r.a_mech / r.a_gs, A_theory=avoidance_factor(r.nu, r.rho),
                         tp_sim=low.get((r.nu, r.rho), np.nan),
                         tp_theory=pursuit_time(r.nu, r.rho) if r.nu > 0 or r.rho >= 0 else np.nan))
    out = pd.DataFrame(rows)
    out.to_csv(root / "results" / "theory_vs_sim.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())
