"""Two prey types and predator switching (search image): diet composition and the functional
response for type 1 at fixed type-2 density.

    python3 analysis/switching.py   → results/switching_summary.csv
"""
import numpy as np
import pandas as pd

from trait_screen import RES, fit


def main():
    d = pd.read_csv(RES / "switching.csv")
    # n1/n2 recorded for the diet design were mislabelled (Julia parses 500f1 as 5000); derive them
    d["n2"] = np.round(d.NP * d.frac_type2).astype(int)
    d["n1"] = d.NP - d.n2
    d["c1"] = d.captures - d.captures_type2
    diet = d[d.design == "diet"].groupby(["search_image", "n1"]).agg(
        c1=("c1", "sum"), c=("captures", "sum")).reset_index()
    diet["p_avail"] = diet.n1 / 500
    diet["p_diet"] = diet.c1 / diet.c
    fr = d[d.design == "fr"].copy()
    fr["f"] = fr.c1 / (fr.NZ * fr.T_meas)
    fr["n"] = fr.n1 / fr.L ** 3
    fits = {s: fit(g) for s, g in fr.groupby("search_image")}
    diet.to_csv(RES / "switching_summary.csv", index=False, float_format="%.4g")
    print(diet.round(3).to_string())
    for s, r in fits.items():
        print("search image", s, r)
    pd.DataFrame([dict(search_image=s, **r) for s, r in fits.items()]).to_csv(
        RES / "switching_fr_fits.csv", index=False, float_format="%.4g")


if __name__ == "__main__":
    main()
