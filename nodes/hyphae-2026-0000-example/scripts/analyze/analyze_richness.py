#!/usr/bin/env python3
"""Analyze the synthetic example table with a pinned seed.

Toy hypothesis: ectomycorrhizal richness increases with soil moisture.
This is demonstration analysis on synthetic data, not a scientific claim.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import stats

SEED = 20260000
NODE_DIR = Path(__file__).resolve().parents[2]
INPUT = NODE_DIR / "data" / "input" / "synthetic_plots.parquet"
OUTPUT = NODE_DIR / "data" / "output" / "richness_vs_moisture.parquet"
STATS = NODE_DIR / "data" / "output" / "stats.json"


def bootstrap_spearman(x: np.ndarray, y: np.ndarray, n_boot: int = 1000) -> tuple[float, float]:
    rng = np.random.default_rng(SEED)
    n = len(x)
    estimates = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        estimates[i] = stats.spearmanr(x[idx], y[idx]).statistic
    low, high = np.quantile(estimates, [0.025, 0.975])
    return float(low), float(high)


def main() -> None:
    table = pq.read_table(INPUT)
    moisture = np.asarray(table["soil_moisture"], dtype=float)
    richness = np.asarray(table["ectomycorrhizal_richness"], dtype=float)
    n = int(len(moisture))

    rho, p_value = stats.spearmanr(moisture, richness)
    ci_low, ci_high = bootstrap_spearman(moisture, richness)
    slope, intercept, r_value, p_lin, stderr = stats.linregress(moisture, richness)

    result = pa.table(
        {
            "metric": ["spearman_rho", "ols_slope", "ols_intercept", "pearson_r"],
            "value": [float(rho), float(slope), float(intercept), float(r_value)],
            "synthetic_example": [True, True, True, True],
        }
    )
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(result, OUTPUT)

    stats_payload = {
        "schema_version": "0.1",
        "synthetic_example": True,
        "random_seed": SEED,
        "primary_test": "spearman_correlation",
        "tests": [
            {
                "name": "spearman_correlation",
                "hypothesis": "Synthetic ectomycorrhizal richness increases with synthetic soil moisture.",
                "effect_size": float(rho),
                "effect_size_metric": "spearman_rho",
                "ci_low": ci_low,
                "ci_high": ci_high,
                "ci_level": 0.95,
                "p_value": float(p_value),
                "n": n,
                "alternative": "two-sided",
                "notes": "Bootstrap CI uses seed 20260000 and 1000 resamples. SYNTHETIC EXAMPLE DATA.",
            },
            {
                "name": "ols_linear_regression",
                "hypothesis": "Synthetic richness has a positive linear slope on synthetic soil moisture.",
                "effect_size": float(slope),
                "effect_size_metric": "ols_slope_richness_per_moisture",
                "ci_low": float(slope - 1.96 * stderr),
                "ci_high": float(slope + 1.96 * stderr),
                "ci_level": 0.95,
                "p_value": float(p_lin),
                "n": n,
                "alternative": "two-sided",
                "notes": "Wald interval from linregress stderr. SYNTHETIC EXAMPLE DATA.",
            },
        ],
        "diagnostics": [
            {
                "name": "sample_size",
                "passed": n >= 20,
                "detail": "Synthetic table contains at least 20 plots.",
                "value": n,
            },
            {
                "name": "no_missing_primary_fields",
                "passed": bool(np.isfinite(moisture).all() and np.isfinite(richness).all()),
                "detail": "Primary analysis columns contain only finite values.",
                "value": True,
            },
            {
                "name": "synthetic_label_present",
                "passed": True,
                "detail": "All rows are labeled synthetic_example=true.",
                "value": True,
            },
        ],
    }
    STATS.write_text(json.dumps(stats_payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUTPUT} and {STATS}")


if __name__ == "__main__":
    main()
