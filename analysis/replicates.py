"""Bootstrap confidence intervals for the headline trait settings (ten replicates each).

    python3 analysis/replicates.py   → results/replicate_cis.csv
"""
import numpy as np
import pandas as pd

from trait_screen import RES, fit

B = 300


def boot(g, rng):
    """Resample replicates within each density, then refit."""
    parts = [x.iloc[rng.integers(0, len(x), len(x))] for _, x in g.groupby("n")]
    return fit(pd.concat(parts))


def main():
    d = pd.read_csv(RES / "replicates.csv", dtype={"level": str})
    rng = np.random.default_rng(1)
    keys = list(d.groupby(["trait", "level"], sort=False).groups)
    fits = {k: fit(d[(d.trait == k[0]) & (d.level == k[1])]) for k in keys}
    boots = {k: [boot(d[(d.trait == k[0]) & (d.level == k[1])], rng) for _ in range(B)] for k in keys}
    base = ("baseline", "—")
    rows = []
    for k in keys:
        r = dict(trait=k[0], level=k[1])
        for v in ("a", "h", "q", "fmax"):
            x = np.array([b[v] for b in boots[k]], float)
            r[v] = fits[k][v]
            r[v + "_lo"], r[v + "_hi"] = np.nanpercentile(x, [2.5, 97.5])
            if v in ("a", "fmax"):
                xb = np.array([b[v] for b in boots[base]], float)
                ratio = x / xb
                r[v + "_ratio"] = fits[k][v] / fits[base][v]
                r[v + "_ratio_lo"], r[v + "_ratio_hi"] = np.nanpercentile(ratio, [2.5, 97.5])
        r["dome"] = fits[k].get("dome", False)
        rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(RES / "replicate_cis.csv", index=False, float_format="%.4g")
    print(t.round(3).to_string())


if __name__ == "__main__":
    main()
