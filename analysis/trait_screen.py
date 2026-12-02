"""Trait screen: effect of each predator/prey trait on the fitted functional response.

    python3 analysis/trait_screen.py   → results/trait_screen_fits.csv, figures/fig7_trait_screen.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
CAT = ["#257de0", "#f47230", "#00b894"]
TEXT2 = "#666666"


def type2(n, a, h):
    return a * n / (1 + a * h * n)


def real(n, a, h, q):
    return a * n**q / (1 + a * h * n**q)


def fit(d):
    g = d.groupby("n").f.agg(["mean", "std"]).reset_index()
    if (g["mean"] <= 0).sum() > 2:
        return dict(a=np.nan, h=np.nan, q=np.nan, fmax=g["mean"].max())
    sig = np.maximum(g["mean"] * 0.05, g["std"].fillna(0)) + 1e-6
    try:
        (a, h), _ = curve_fit(type2, g.n, g["mean"], p0=[3, 2], sigma=sig, bounds=(0, [1e3, 1e3]),
                              maxfev=20000)
    except RuntimeError:
        a = h = np.nan
    try:
        (_, _, q), _ = curve_fit(real, g.n, g["mean"], p0=[3, 2, 1], sigma=sig,
                                 bounds=([0, 0, 0.3], [1e3, 1e3, 3]), maxfev=20000)
    except RuntimeError:
        q = np.nan
    return dict(a=a, h=h, q=q, fmax=g["mean"].max())


def main():
    d = pd.read_csv(RES / "traits.csv")
    rows = []
    for (trait, level, group), g in d.groupby(["trait", "level", "group"], sort=False):
        r = fit(g)
        r.update(trait=trait, level=level, group=group,
                 crowding=g.crowding.mean() if "crowding" in g else np.nan,
                 captures=g.captures.sum())
        rows.append(r)
    t = pd.DataFrame(rows)
    b = t[t.trait == "baseline"].iloc[0]
    t["a_ratio"] = t.a / b.a
    t["h_ratio"] = t.h / b.h
    t["fmax_ratio"] = t.fmax / b.fmax
    t.to_csv(RES / "trait_screen_fits.csv", index=False, float_format="%.4g")
    print(t[["group", "trait", "level", "a", "h", "q", "a_ratio", "h_ratio", "fmax_ratio",
             "crowding"]].round(3).to_string())

    # figure: log2 change in attack rate and maximum intake for each trait level
    s = t[~t.trait.isin(["baseline"])].copy()
    s["label"] = s.trait + np.where(s.level == "—", "", " (" + s.level + ")")
    order = {"reference": 0, "prey": 1, "predator": 2, "environment": 3}
    s = s.sort_values(["group", "trait"], key=lambda c: c.map(order) if c.name == "group" else c)
    y = np.arange(len(s))[::-1]
    fig, axes = plt.subplots(1, 3, figsize=(10, 0.24 * len(s) + 1.2), sharey=True)
    cols = s.group.map({"reference": TEXT2, "prey": CAT[0], "predator": CAT[1],
                        "environment": CAT[2]})
    for ax, col, title in [(axes[0], "a_ratio", "attack rate a"),
                           (axes[1], "fmax_ratio", "maximum intake"),
                           (axes[2], "q", "shape exponent q")]:
        v = s[col].values.astype(float)
        if col != "q":
            v = np.log2(np.clip(v, 1 / 64, 64))
            ax.axvline(0, color=TEXT2, lw=0.8)
            ax.set_xlabel(f"log₂ change in {title}")
        else:
            ax.axvline(1, color=TEXT2, lw=0.8)
            ax.set_xlabel("generalised exponent q (1 = type II)")
        ax.barh(y, v - (1 if col == "q" else 0), left=(1 if col == "q" else 0), color=cols,
                height=0.7)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(s.label, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig7_trait_screen.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
