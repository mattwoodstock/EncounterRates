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


# Generic mackerel (scombrid, 0.9 m) – clupeid (0.15 m) pair. Sources (manuscript Table 2):
#   predator burst (strike) speed 8.5 BL/s: king mackerel ram strikes 3.3–15.8 BL/s (Ferguson et al. 2015)
#   predator cruise 1 BL/s: typical scombroid speeds 0.33–2.19 BL/s (Magnuson 1973)
#   prey burst 18 BL/s: schooling herring escape (Domenici & Batty 1994)
#   prey cruise 3 BL/s: clupeoid sustained schooling 3–4 BL/s (Blaxter & Dickson 1959)
#   strike distance 0.7 predator BL: ram-striking macrodont piscivores (Porter & Motta 2004;
#       Mihalitsis & Bellwood 2021)
#   burst endurance 15 s (< 20 s, Beamish 1978); recovery 40 min (Jain et al. 1998; Farrell et al. 1998)
#   handling 120 s: 10th percentile of fish-on-fish handling times in FoRAGE (this study)
#   strike success per attack 0.25 (Juanes et al. 2002; Turesson & Brönmark 2004) → calibrates k
#   pause after a missed strike 1 s: ASSUMED (repeated attacks reported; no duration found)
PAIR = dict(
    L_pred=0.90, L_prey=0.15,             # m
    pred_burst=8.5, pred_cruise=1.0,      # BL/s
    prey_burst=18.0, prey_cruise=3.0,     # BL/s
    pred_burst_dur=15.0, pred_rest=2400.0,
    prey_burst_dur=15.0, prey_rest=2400.0,
    strike=0.7,                           # predator BL
    handling=120.0,                       # s
    miss_rest=1.0,                        # s (assumed)
    strike_success=0.25,
)


def scale(I_z, phi, prey_density_m3, pair=PAIR):
    R = visual_range(pair["L_pred"], pair["L_prey"], I_z)
    r_prey = visual_range(pair["L_prey"], pair["L_pred"], I_z)
    u = pair["pred_burst"] * pair["L_pred"]              # reference speed, m/s
    T = R / u                                              # time unit, s
    nu = pair["prey_burst"] * pair["L_prey"] / u
    omega = nu * pair["L_pred"] / pair["L_prey"]
    k = np.log(1 / pair["strike_success"] - 1) / np.log(omega)
    return dict(
        I_z=I_z, R_m=R, r_prey_m=r_prey, time_unit_s=T,
        rho_detect=r_prey / R, phi=phi, rho_eff=phi * r_prey / R,
        nu=nu, nu_cruise=pair["prey_cruise"] * pair["L_prey"] / u,
        uz_cruise=pair["pred_cruise"] * pair["L_pred"] / u,
        rc=pair["strike"] * pair["L_pred"] / R,
        tau_h=pair["handling"] / T,
        burst_z=pair["pred_burst_dur"] / T, rest_z=pair["pred_rest"] / T,
        burst_p=pair["prey_burst_dur"] / T, rest_p=pair["prey_rest"] / T,
        rest_miss=pair["miss_rest"] / T, omega=omega, k_strike=k,
        nR3=prey_density_m3 * R**3,
    )


def main():
    rows = [scale(I, 1.0, 1.0) for I in (450.0, 45.0, 4.5, 0.45)]
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "fish_scaling.csv", index=False, float_format="%.4g")
    print(df.round(3).to_string())


if __name__ == "__main__":
    main()
