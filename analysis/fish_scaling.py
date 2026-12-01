"""Map a piscivore–forage-fish pair onto the model's non-dimensional parameters.

Visual ranges use the SwimmingIndividuals implementation (Woodstock et al. 2026, PLoS
Comput Biol, Eq. 2) of the Aksnes & Giske (1993) model:

    r = sqrt(I_z L_target² / (E_s C²)),  E_s = r_max² / (P_image C),
    P_image = 0.75 (L/0.01)(L/4),  r_max = 30 L,  r ≤ r_max

where L is the observer's length and L_target the length of what it is looking at. Since
E_s = 48/C is independent of observer size, ρ = r_prey/r_pred = L_pred/L_prey whenever
neither range is capped. That is, prey see a larger predator proportionally farther.

Swimming speeds and endurance are ILLUSTRATIVE values in body lengths (BL) s⁻¹ and must be
replaced with species-specific estimates; see docs/questions_for_author.md.

    python3 analysis/fish_scaling.py      → results/fish_scaling.csv (printed as a table)
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

C = 0.3  # inherent contrast (SwimmingIndividuals default)


def visual_range(L_obs, L_target, I_z):
    r_max = 30 * L_obs
    p_image = 0.75 * (L_obs / 0.01) * (L_obs / 4.0)
    e_s = r_max**2 / (p_image * C)
    return min(np.sqrt(I_z * L_target**2 / (e_s * C**2)), r_max)


PAIR = dict(
    L_pred=0.50, L_prey=0.10,           # m
    pred_burst=5.0, pred_cruise=1.0,    # BL/s (illustrative)
    prey_burst=10.0, prey_cruise=1.0,   # BL/s (illustrative)
    burst_dur=15.0, rest=60.0,          # s (illustrative)
    strike=0.2,                         # capture radius, predator BL
    handling=3.0,                       # s, ingestion only (digestion excluded)
)


def scale(I_z, phi, prey_density_m3, pair=PAIR):
    R = visual_range(pair["L_pred"], pair["L_prey"], I_z)
    r_prey = visual_range(pair["L_prey"], pair["L_pred"], I_z)
    u = pair["pred_burst"] * pair["L_pred"]              # reference speed, m/s
    T = R / u                                              # time unit, s
    return dict(
        I_z=I_z, R_m=R, r_prey_m=r_prey, time_unit_s=T,
        rho_detect=r_prey / R, phi=phi, rho_eff=phi * r_prey / R,
        nu=pair["prey_burst"] * pair["L_prey"] / u,
        nu_cruise=pair["prey_cruise"] * pair["L_prey"] / u,
        uz_cruise=pair["pred_cruise"] * pair["L_pred"] / u,
        rc=pair["strike"] * pair["L_pred"] / R,
        tau_h=pair["handling"] / T,
        burst=pair["burst_dur"] / T, rest=pair["rest"] / T,
        nR3=prey_density_m3 * R**3,
    )


def main():
    rows = [scale(I, 1.0, 1.0) for I in (450.0, 45.0, 4.5, 0.45)]
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "fish_scaling.csv", index=False, float_format="%.4g")
    print(df.round(3).to_string())


if __name__ == "__main__":
    main()
