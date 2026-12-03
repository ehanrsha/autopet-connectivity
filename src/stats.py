"""Statistics for the paper, from results/patient_counts.csv (docs/protocol.md).

  python -m src.stats

Writes results/summary.json and results/table1_cohort.csv, table2_changed_by_threshold.csv,
table3_transitions_1ml.csv, table_s1_label_vs_mask.csv.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from src import config
from src.pipeline import thr_tag

R = config.RESULTS_DIR


def cp(k, n):
    lo, hi = proportion_confint(k, n, alpha=0.05, method="beta") if n else (np.nan, np.nan)
    return float(lo), float(hi)


def med_iqr(s):
    s = pd.Series(s).dropna()
    if s.empty:
        return {"median": None, "q1": None, "q3": None}
    return {"median": float(s.median()), "q1": float(s.quantile(0.25)), "q3": float(s.quantile(0.75))}


def fmt(d, nd=1):
    return f"{d['median']:.{nd}f} ({d['q1']:.{nd}f}-{d['q3']:.{nd}f})" if d["median"] is not None else "NA"


def bucket(n):
    return np.select([n == 0, n == 1], ["0", "1"], ">=2")


def changed_row(c, t):
    a, b = c[f"n_ret_6_t{t}"], c[f"n_ret_26_t{t}"]
    n, k = len(c), int((a != b).sum())
    lo, hi = cp(k, n)
    return {
        "threshold_ml": float(t.replace("p", ".")),
        "n_patients": n, "n_changed": k, "pct_changed": 100 * k / n if n else np.nan,
        "ci95_lo_pct": 100 * lo, "ci95_hi_pct": 100 * hi,
        "n_26_fewer": int((b < a).sum()), "n_26_more": int((b > a).sum()),
        "total_regions_6": int(a.sum()), "total_regions_26": int(b.sum()),
        "median_abs_diff_among_changed": float((a - b).abs()[a != b].median()) if k else 0.0,
    }


def main(prefix=""):
    c = pd.read_csv(R / ("pilot_counts.csv" if prefix else "patient_counts.csv"))
    flow = pd.read_csv(R / f"{prefix}flow.csv").set_index("step").n.to_dict()
    n = len(c)

    # Checks (protocol): must hold for everyone
    checks = {
        "pre6_ge_pre26_all": bool((c.n_pre_6 >= c.n_pre_26).all()),
        "total_volume_identical_all": bool((c.total_vol_6 == c.total_vol_26).all()),
        "uptake_flags": int(c.uptake_flag.fillna(False).astype(bool).sum()),
    }

    tags = [thr_tag(t) for t in config.ALL_THRESHOLDS_ML]
    t2 = pd.DataFrame([changed_row(c, t) for t in tags])
    t2.to_csv(R / f"{prefix}table2_changed_by_threshold.csv", index=False)
    prim = t2[t2.threshold_ml == config.MIN_VOLUME_ML].iloc[0].to_dict()

    # Table 3: transitions 0 / 1 / >=2 at 1.0 mL (rows: 6-neighbor, cols: 26-neighbor)
    t1 = thr_tag(config.MIN_VOLUME_ML)
    cats = ["0", "1", ">=2"]
    tr = pd.crosstab(pd.Categorical(bucket(c[f"n_ret_6_t{t1}"]), cats),
                     pd.Categorical(bucket(c[f"n_ret_26_t{t1}"]), cats), dropna=False)
    tr.index.name, tr.columns.name = "6-neighbor", "26-neighbor"
    tr.to_csv(R / f"{prefix}table3_transitions_1ml.csv")
    cat_changed = int(n - np.trace(tr.to_numpy()))

    # Table 1: cohort by diagnosis
    def describe(g):
        return pd.Series({
            "n_patients": len(g),
            "age_years": fmt(med_iqr(g.age_years), 0),
            "female_n": int((g.PatientSex == "F").sum()),
            "male_n": int((g.PatientSex == "M").sum()),
            "total_lesion_volume_ml": fmt(med_iqr(g.total_vol_6)),
            "regions_prefilter_6": fmt(med_iqr(g.n_pre_6), 0),
            "regions_prefilter_26": fmt(med_iqr(g.n_pre_26), 0),
            f"regions_retained_6_{t1}ml": fmt(med_iqr(g[f"n_ret_6_t{t1}"]), 0),
            f"regions_retained_26_{t1}ml": fmt(med_iqr(g[f"n_ret_26_t{t1}"]), 0),
            "n_changed_1ml": int((g[f"n_ret_6_t{t1}"] != g[f"n_ret_26_t{t1}"]).sum()),
        })
    dx = c.diagnosis.fillna("UNKNOWN").replace({"NEGATIVE": "label NEGATIVE"})
    table1 = c.groupby(dx).apply(describe, include_groups=False)
    table1.loc["All"] = describe(c)
    table1.index.name = "diagnosis"
    table1.to_csv(R / f"{prefix}table1_cohort.csv")

    # Label vs mask agreement over all scanned studies
    scan = pd.read_csv(R / "seg_scan.csv")
    st = pd.read_csv(config.STUDY_TABLE)[["StudyInstanceUID", "diagnosis"]].merge(scan, on="StudyInstanceUID")
    st["mask"] = np.where(st.labeled_voxels > 0, "mask-positive", "mask-empty")
    st["label"] = np.where(st.diagnosis == "NEGATIVE", "label NEGATIVE", "label cancer")
    lm = pd.crosstab(st.label, st["mask"])
    lm.to_csv(R / f"{prefix}table_s1_label_vs_mask.csv")

    summary = {
        "n_patients_analysed": n,
        "flow": flow,
        "checks": checks,
        "primary": {
            "threshold_ml": config.MIN_VOLUME_ML,
            "n_changed": int(prim["n_changed"]), "n": n,
            "pct": round(prim["pct_changed"], 2),
            "ci95_pct": [round(prim["ci95_lo_pct"], 2), round(prim["ci95_hi_pct"], 2)],
            "n_26_fewer": int(prim["n_26_fewer"]), "n_26_more": int(prim["n_26_more"]),
        },
        "sensitivity": {f"{r.threshold_ml:g}": {"n_changed": int(r.n_changed), "pct": round(r.pct_changed, 2),
                                                "ci95_pct": [round(r.ci95_lo_pct, 2), round(r.ci95_hi_pct, 2)]}
                        for r in t2.itertuples()},
        "transitions_1ml": {"table": tr.to_dict(), "n_changed_category": cat_changed},
        "retained_volume_ml_1ml": {"6": med_iqr(c[f"vol_ret_6_t{t1}"]), "26": med_iqr(c[f"vol_ret_26_t{t1}"])},
        "total_volume_ml": med_iqr(c.total_vol_6),
        "regions_prefilter": {"6": med_iqr(c.n_pre_6), "26": med_iqr(c.n_pre_26)},
        "label_vs_mask": lm.to_dict(),
        "software": {"requirements": (config.ROOT / "requirements.txt").read_text().split()},
    }
    (R / f"{prefix}summary.json").write_text(json.dumps(summary, indent=2, default=float))

    print(json.dumps({k: summary[k] for k in ("n_patients_analysed", "checks", "primary")}, indent=2))
    print("\nTable 2 (changed by threshold):\n", t2.round(2).to_string(index=False))
    print("\nTable 3 (transitions at 1 mL; rows 6-nb, cols 26-nb):\n", tr.to_string())
    print("\nLabel vs mask:\n", lm.to_string())
    p = summary["primary"]
    print(f"\nPrimary result: in {p['n_changed']} of {n} patients ({p['pct']:.1f}%; 95% CI "
          f"{p['ci95_pct'][0]:.1f}-{p['ci95_pct'][1]:.1f}%), the number of lesion regions of at least "
          f"{config.MIN_VOLUME_ML:g} mL differed between 6- and 26-connectivity on the same expert mask.")


if __name__ == "__main__":
    import sys

    main("pilot_" if "--pilot" in sys.argv else "")
