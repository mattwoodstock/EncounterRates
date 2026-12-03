"""Mackerel–clupeid pair with digestion (Fig. S11).

    python3 analysis/fish_gut.py   → figures/FigS11_mackerel_digestion.*, results/fish_gut_summary.csv

Encounter-limited intake (fish.csv, per-strike success 0.25) is compared with intake when
digestion limits consumption (fish_gut.csv), for daily rations of 5.8% and 14.2% of body mass
(Nakatsuka et al. 2010), i.e. 12.5 and 30.7 prey per day.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figio import save, PRINT_RC, DOUBLE
from palette import ORDERED, TEXT, TEXT2, GRID

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
T_UNIT, R_M = 0.1096, 0.839            # seconds per time unit, predator detection distance (m)
plt.rcParams.update(PRINT_RC)


def per_hour(f):
    return f / T_UNIT * 3600


def main():
    g = pd.read_csv(RES / "fish_gut.csv")
    e = pd.read_csv(RES / "fish.csv")
    e = e[e.omega > 0]
    for d in (g, e):
        d["rho_eff"] = (d.rho * d.phi).round(2)
        d["dens"] = d.n / R_M ** 3
        d["perh"] = per_hour(d.f)
    rhos = sorted(g.rho_eff.unique())
    cols = [ORDERED[0], ORDERED[2], ORDERED[4]]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.7), sharey=True)
    rows = []
    for ax, (ration, perday) in zip(axes, (("low ration", 12.5), ("high ration", 30.7))):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        cap = perday / 24
        ax.axhline(cap, color=TEXT2, lw=0.8, ls="--")
        ax.text(0.0013, cap * 1.15, f"digestion limit ({perday:g} prey per day)", fontsize=6, color=TEXT2)
        for c, r in zip(cols, rhos):
            ee = e[e.rho_eff == r].groupby("dens").perh.mean()
            if len(ee):
                ax.plot(ee.index, np.maximum(ee.values, 0.011), ":", color=c, lw=1)
            gg = g[(g.ration == ration) & (g.rho_eff == r)].groupby("dens").perh.agg(["mean", "std"])
            ax.errorbar(gg.index, np.maximum(gg["mean"], 0.011), yerr=gg["std"], fmt="o-", color=c,
                        ms=3, lw=1.2, capsize=1.5, label=f"FID = {r:g} R")
            for dens, row in gg.iterrows():
                rows.append(dict(ration=ration, rho_eff=r, dens_m3=dens, per_hour=row["mean"],
                                 per_day=row["mean"] * 24, frac_of_limit=row["mean"] / cap))
        ax.set(xscale="log", yscale="log", xlabel="clupeid density (m⁻³)", ylim=(0.01, 100))
        ax.set_title(f"daily ration {'5.8' if perday < 20 else '14.2'}% of body mass", fontsize=7)
    axes[0].set_ylabel("captures per predator per h")
    axes[0].plot([], [], ":", color=TEXT2, lw=1, label="no digestion limit")
    axes[0].legend(frameon=False, loc="upper left", fontsize=6.2)
    for ax, s in zip(axes, "ab"):
        ax.text(-0.02, 1.03, s, transform=ax.transAxes, fontweight="bold", fontsize=7.5,
                va="bottom", ha="right", color=TEXT)
    fig.tight_layout()
    save(fig, "FigS11_mackerel_digestion")
    out = pd.DataFrame(rows)
    out.to_csv(RES / "fish_gut_summary.csv", index=False, float_format="%.4g")
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
