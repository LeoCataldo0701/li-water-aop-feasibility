"""Sensitivity of 1-h PFOA removal to unvalidated parameters.

Conditions match Tang et al. 2012 (20 uM PFOA, pH 3.0, 30 mM H2O2, 2 mM Fe2+).
Reference temperature 25 C is assumed (not reported by Tang).

Run from repo root:  python examples/sensitivity_table.py
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from photofenton import sensitivity_analysis

PARAMS = ["k_s", "k_I", "k_hv_fe", "k_hv_h2o2"]
FACTORS = (0.1, 0.5, 1.0, 2.0, 10.0)
CONDITIONS = dict(
    pfas_name="PFOA",
    pfas_ng_l=20e-6 * 414.07 * 1e9,  # 20 uM expressed in ng/L
    pH=3.0,
    temp_C=25.0,
    H2O2_mM=30.0,
    Fe_uM=2000.0,
    t_end=3600.0,  # 1 h, matching Tang's reported time point
)
TANG_1H_PCT = 87.9  # Tang et al. 2012, reported PFOA removal at 1 h


def main():
    rows = []
    for name in PARAMS:
        results = sensitivity_analysis(**CONDITIONS, param_name=name, factors=FACTORS)
        for r in results:
            rows.append({
                "parameter": name,
                "factor": r["factor"],
                "param_value": r["param_value"],
                "removal_pct_1h": round(r["removal_final"] * 100, 2),
            })

    with open("sensitivity_table.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    print(f"Tang 2012 reported: {TANG_1H_PCT}% at 1 h\n")
    print("| Parameter | Factor | Value | Removal at 1 h (%) |")
    print("|---|---|---|---|")
    for r in rows:
        print(f"| {r['parameter']} | {r['factor']} | {r['param_value']:.3g} | {r['removal_pct_1h']} |")
    print("\nSaved sensitivity_table.csv")


if __name__ == "__main__":
    main()
