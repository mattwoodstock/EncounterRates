"""Replace satiation rows in realism.csv, replicates.csv and depletion.csv with the rerun after
the fix that stops full predators from capturing prey they contact (experiment E18).

    python3 analysis/splice_satiation.py

Non-satiation rows are unchanged: the fix only acts when the gut capacity is finite, and it
does not change the random-number stream of any other run.
"""
from pathlib import Path

import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"


def splice(main, new, key):
    m = pd.read_csv(RES / f"{main}.csv", dtype={"level": str})
    n = pd.read_csv(RES / f"{new}.csv", dtype={"level": str})
    drop = m[key].isin(n[key].unique()) if isinstance(key, str) else None
    if main == "realism":
        drop = m.trait.eq("satiation")
    elif main == "replicates":
        drop = m.trait.eq("satiation")
    elif main == "depletion":
        drop = m.setting.eq("satiation")
    before = len(m)
    m = pd.concat([m[~drop], n[m.columns.intersection(n.columns)]], ignore_index=True)
    m["run_id"] = range(1, len(m) + 1)
    m.to_csv(RES / f"{main}.csv", index=False)
    print(f"{main}: replaced {drop.sum()} of {before} rows with {len(n)} rerun rows")


if __name__ == "__main__":
    splice("realism", "realism_gut", "trait")
    splice("replicates", "replicates_gut", "trait")
    splice("depletion", "depletion_gut", "setting")
