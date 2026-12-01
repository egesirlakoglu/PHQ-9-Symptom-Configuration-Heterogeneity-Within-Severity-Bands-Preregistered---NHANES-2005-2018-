"""PHQ-9 Symptom-Configuration Heterogeneity Within Severity Bands (NHANES 2005–2018 Preregistered Analysis)

This code is from a preregistered OSF project: https://doi.org/10.17605/OSF.IO/ZJ4QY
It downloads the DEMO and DPQ files from CDC, then builds the analytic sample and writes the result tables as CSV.

To run: python analysis.py
"""

import platform, subprocess
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from scipy.stats import entropy

CYCLES = [("2005_2006", 2005, "D"), ("2007_2008", 2007, "E"), ("2009_2010", 2009, "F"),
          ("2011_2012", 2011, "G"), ("2013_2014", 2013, "H"), ("2015_2016", 2015, "I"),
          ("2017_2018", 2017, "J")]
URL = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{mod}_{suf}.xpt"
PHQ = [f"DPQ0{i}0" for i in range(1, 10)]
BANDS = ["minimal", "mild", "moderate", "moderately_severe", "severe"]
SEED, REPEATS = 42, 1000
deviations = []

# Downloading & merging
frames, flow = [], []
for cycle, year, suf in CYCLES:
    demo = pd.read_sas(URL.format(year=year, mod="DEMO", suf=suf), format="xport")
    dpq = pd.read_sas(URL.format(year=year, mod="DPQ", suf=suf), format="xport")[["SEQN"] + PHQ]
    dpq[PHQ] = dpq[PHQ].mask((dpq[PHQ] > 0) & (dpq[PHQ] < 1e-50), 0)  # SAS 0 number fix
    demo["WTMEC2YR"] = demo["WTMEC2YR"].mask((demo["WTMEC2YR"] > 0) & (demo["WTMEC2YR"] < 1e-50), 0)

    df = demo[demo["RIDAGEYR"] >= 18][["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "WTMEC2YR"]]
    df = df.merge(dpq, on="SEQN", how="left", indicator=True)
    df["has_dpq"] = df.pop("_merge") == "both"

    # Unexpected deviation log
    bad = sorted(set(df.loc[df["has_dpq"], PHQ].stack().dropna()) - {0, 1, 2, 3, 7, 9})
    if bad:
        pd.DataFrame([{"cycle": cycle, "unexpected": str(bad)}]).to_csv("deviation_log.csv", index=False)
        raise ValueError(f"Unexpected code ({cycle}): {bad}")

    complete = df[PHQ].notna().all(axis=1)
    valid = df[PHQ].isin([0, 1, 2, 3]).all(axis=1)
    df["included"] = complete & valid
    frames.append(df)
    flow.append({"cycle": cycle, "adults": len(df), "has_dpq": df["has_dpq"].sum(),
                 "excl_missing": (df["has_dpq"] & ~complete).sum(),
                 "excl_invalid": (complete & ~valid).sum(), "included": df["included"].sum()})

adults = pd.concat(frames, ignore_index=True)
adults["sex"] = adults["RIAGENDR"].map({1: "male", 2: "female"})
adults["race"] = adults["RIDRETH1"].map({1: "mexican_american", 2: "other_hispanic", 3: "non_hispanic_white", 4: "non_hispanic_black", 5: "other_race_or_multiracial"})
adults["age_group"] = pd.cut(adults["RIDAGEYR"], [17, 29, 44, 64, 150], labels=["18_29", "30_44", "45_64", "65+"])

# analytic sampling
data = adults[adults["included"]].copy()
data[PHQ] = data[PHQ].astype(int)
data["total"] = data[PHQ].sum(axis=1)
data["band"] = pd.cut(data["total"], [-1, 4, 9, 14, 19, 27], labels=BANDS)
data["profile"] = data[PHQ].astype(str).agg("".join, axis=1)
data["weight"] = data["WTMEC2YR"] / len(CYCLES)

weights_ok = data["weight"].notna().all() and (data["weight"] > 0).all()
if not weights_ok:
    deviations.append({"setting": "weighted_entropy", "reason": "missing or non-positive weight"})
deviations.append({"setting": "git_commit", "reason": "not recorded, because this project is not under version control"})

# rarefaction + shannon entropy
counts = data["band"].value_counts()
m = max([s for s in [10, 25, 50, 100, 250, 500] if (counts >= s).sum() >= 4], default=10)
rng = np.random.default_rng(SEED)

results = []
for b in BANDS:
    sub = data[data["band"] == b]
    h = entropy(sub["profile"].value_counts()) if len(sub) else np.nan
    wh = entropy(sub.groupby("profile")["weight"].sum()) if (weights_ok and len(sub)) else np.nan
    draws = [len(set(rng.choice(sub["profile"], m, replace=False))) for _ in range(REPEATS)] if len(sub) >= m else [np.nan]
    results.append({"band": b, "n": len(sub), "m": m, "raref_mean": np.mean(draws),
                    "raref_p2_5": np.percentile(draws, 2.5), "raref_p97_5": np.percentile(draws, 97.5),
                    "H": h, "exp_H": np.exp(h), "weighted_H": wh, "weighted_exp_H": np.exp(wh)})

# saving
pd.DataFrame(flow).to_csv("sample_flow.csv", index=False)
pd.DataFrame(results).to_csv("band_results.csv", index=False)

melted = data.melt(id_vars="band", value_vars=PHQ)
pd.crosstab([melted["band"], melted["variable"]], melted["value"]).to_csv("item_dist_counts.csv")
pd.crosstab([melted["band"], melted["variable"]], melted["value"], normalize="index").mul(100).to_csv("item_dist_pct.csv")

# missing items
miss = adults[adults["has_dpq"]][PHQ].apply(lambda s: s.value_counts(dropna=False)).T
miss.to_csv("item_missingness.csv")
miss.div(miss.sum(axis=1), axis=0).mul(100).to_csv("item_missingness_pct.csv")

# included and excluded table
adults.groupby("included")["RIDAGEYR"].agg(["count", "mean", "std"]).to_csv("inc_vs_exc_age.csv")
for col in ["sex", "age_group", "race"]:
    pd.crosstab(adults[col], adults["included"]).to_csv(f"inc_vs_exc_{col}.csv")
    pd.crosstab(data[col], data["band"]).to_csv(f"subgroup_{col}_counts.csv")

# run record and deviation log
try:
    git_hash = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
except Exception:
    git_hash = "not available"
pd.DataFrame([("run_date_utc", datetime.now(timezone.utc).isoformat()), ("git_commit", git_hash),
              ("python", platform.python_version()), ("seed", SEED)], columns=["field", "value"]).to_csv("run_record.csv", index=False)
pd.DataFrame(deviations).to_csv("deviation_log.csv", index=False)
print("Complete")
