#!/usr/bin/env python3
"""Analyze within-study root vs soil rarefied fungal genus richness for hyphae-2026-0004.

Reads platinum inputs from nodes/hyphae-2026-0004/data/input/ and writes:
  - nodes/hyphae-2026-0004/data/output/stats.json
  - nodes/hyphae-2026-0004/data/output/primary_study_contrasts.csv
  - nodes/hyphae-2026-0004/data/output/bh_fdr_summary.csv
  - nodes/hyphae-2026-0004/data/output/loso_primary.csv
  - nodes/hyphae-2026-0004/data/output/guild_contrasts_summary.csv
  - nodes/hyphae-2026-0004/data/output/moderator_meta_regression.csv
  - nodes/hyphae-2026-0004/data/output/coord_overlap_clusters.csv
  - nodes/hyphae-2026-0004/data/output/overlap_0001_0003_summary.csv
  - nodes/hyphae-2026-0004/data/output/lmm_summary.csv

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import platform
import re
import sys
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any

import jsonschema
import numpy as np
import pandas as pd
import pyarrow
import scipy
from scipy import stats
import statsmodels
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels.stats.multitest import multipletests

RANDOM_SEED = 20260004
N_BOOT = 5000
N_PERM = 20000  # Legacy draw count retained only to preserve the shared RNG stream
WILCOXON_EXACT_MAX_N = 60
N_WITHIN_STUDY_BOOT = 400
Z_975 = 1.959963984540054
Z_800 = 0.8416212335729143
MDE_MULT_80 = Z_975 + Z_800  # 2.8015852181129684

GUILD_ORDER = (
    "ectomycorrhizal",
    "root_endophyte",
    "plant_pathogen",
    "soil_saprotroph",
    "litter_saprotroph",
    "wood_saprotroph",
    "other",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_candidates_md(path: Path) -> dict[str, Any]:
    """Parse expected cohort counts and screening disclosure from CANDIDATES.md.

    Raises SystemExit(1) if file is missing or any required pattern fails to match.
    """
    if not path.is_file():
        raise SystemExit(f"ERROR: CANDIDATES.md not found at {path}")
    text = path.read_text(encoding="utf-8")

    # Isolate Candidate 1 section (from "### 1. Root vs soil" to next "### 2." or EOF)
    sec_m = re.search(
        r"###\s+1\.\s+Root vs soil:.*?(?=\n###\s+2\.|\Z)",
        text,
        flags=re.DOTALL,
    )
    if not sec_m:
        raise SystemExit("ERROR: Could not locate Candidate 1 section in CANDIDATES.md")
    sec = sec_m.group(0)

    def must_match(pattern: str, label: str, target: str = sec) -> re.Match[str]:
        m = re.search(pattern, target)
        if not m:
            raise SystemExit(f"ERROR: CANDIDATES.md regex failed for {label}: {pattern}")
        return m

    m_counts = must_match(
        r"-\s+(\d+)\s+studies,\s+([\d,]+)\s+samples\s+\(root\s+([\d,]+),\s+soil\s+([\d,]+)\)",
        "live_counts",
    )
    m_shared = must_match(
        r"studies with at least 1 shared coordinate\s+(\d+);\s+with at least 5:\s+(\d+)",
        "shared_coords",
    )
    m_coords = must_match(
        r"-\s+Coordinates:\s+([\d,]+)\.\s+Coordinates shared by more than one paper:\s+(\d+)",
        "unique_coords",
    )
    m_rar = must_match(
        r"depth 1,000 keeps\s+(\d+)\s+studies and\s+([\d,]+)\s+samples;\s+2,000 keeps\s+(\d+)\s+and\s+([\d,]+);\s+5,000 keeps\s+(\d+)\s+and\s+([\d,]+)",
        "rarefaction_survival",
    )
    m_ov01 = must_match(
        r"Overlap 0001:\s+samples\s+([\d,]+),\s+studies\s+(\d+),\s+coordinates\s+([\d,]+)",
        "overlap_0001",
    )
    m_ov02 = must_match(
        r"Overlap 0002:\s+samples\s+([\d,]+),\s+studies\s+(\d+),\s+coordinates\s+([\d,]+)",
        "overlap_0002",
    )
    m_ov03 = must_match(
        r"Overlap 0003:\s+samples\s+([\d,]+),\s+studies\s+(\d+),\s+coordinates\s+([\d,]+)",
        "overlap_0003",
    )
    m_ov_union = must_match(
        r"Overlap union of 0001[–-]0003:\s+samples\s+([\d,]+)\s+\((\d+(?:\.\d+)?)%\),\s+studies\s+(\d+),\s+coordinates\s+([\d,]+)",
        "overlap_union_67",
    )
    m_ov_union80 = must_match(
        r"80-study 0003 file instead of its 67-study primary cohort:\s+samples\s+([\d,]+)\s+\((\d+(?:\.\d+)?)%\)",
        "overlap_union_80",
    )
    m_screen = must_match(
        r"Coordinate-paired rarefied richness at 1,000 reads, root minus soil:\s+(\d+)\s+studies,\s+(\d+)\s+positive,\s+(\d+)\s+negative,\s+median\s+([−\-]?\d+(?:\.\d+)?)\s+genera",
        "screening_rar1000",
    )
    m_screen_obs = must_match(
        r"Observed richness:\s+(\d+)\s+of\s+(\d+)\s+negative,\s+median\s+([−\-]?\d+(?:\.\d+)?)",
        "screening_observed",
    )
    m_screen_sap = must_match(
        r"Coordinate-paired soil-saprotroph share:\s+root lower in\s+(\d+)\s+of\s+(\d+)\s+studies,\s+median difference\s+([−\-]?\d+(?:\.\d+)?)",
        "screening_soil_sap",
    )

    def to_int(s: str) -> int:
        return int(s.replace(",", ""))

    def to_float(s: str) -> float:
        return float(s.replace("−", "-").replace(",", ""))

    return {
        "candidates_md_path": str(path),
        "candidates_md_sha256": sha256_file(path),
        "expected": {
            "n_studies": to_int(m_counts.group(1)),
            "n_samples": to_int(m_counts.group(2)),
            "n_root": to_int(m_counts.group(3)),
            "n_soil": to_int(m_counts.group(4)),
            "n_studies_shared_ge1": to_int(m_shared.group(1)),
            "n_studies_shared_ge5": to_int(m_shared.group(2)),
            "n_unique_coords": to_int(m_coords.group(1)),
            "n_cross_paper_exact_coords": to_int(m_coords.group(2)),
            "rar1000_studies": to_int(m_rar.group(1)),
            "rar1000_samples": to_int(m_rar.group(2)),
            "rar2000_studies": to_int(m_rar.group(3)),
            "rar2000_samples": to_int(m_rar.group(4)),
            "rar5000_studies": to_int(m_rar.group(5)),
            "rar5000_samples": to_int(m_rar.group(6)),
            "overlap_0001_samples": to_int(m_ov01.group(1)),
            "overlap_0001_studies": to_int(m_ov01.group(2)),
            "overlap_0001_coords": to_int(m_ov01.group(3)),
            "overlap_0002_samples": to_int(m_ov02.group(1)),
            "overlap_0002_studies": to_int(m_ov02.group(2)),
            "overlap_0002_coords": to_int(m_ov02.group(3)),
            "overlap_0003_samples": to_int(m_ov03.group(1)),
            "overlap_0003_studies": to_int(m_ov03.group(2)),
            "overlap_0003_coords": to_int(m_ov03.group(3)),
            "overlap_union67_samples": to_int(m_ov_union.group(1)),
            "overlap_union67_pct": to_float(m_ov_union.group(2)),
            "overlap_union67_studies": to_int(m_ov_union.group(3)),
            "overlap_union67_coords": to_int(m_ov_union.group(4)),
            "overlap_union80_samples": to_int(m_ov_union80.group(1)),
            "overlap_union80_pct": to_float(m_ov_union80.group(2)),
        },
        "screening_disclosure": {
            "rar1000_studies": to_int(m_screen.group(1)),
            "rar1000_n_positive": to_int(m_screen.group(2)),
            "rar1000_n_negative": to_int(m_screen.group(3)),
            "rar1000_median_diff": to_float(m_screen.group(4)),
            "observed_n_negative": to_int(m_screen_obs.group(1)),
            "observed_studies": to_int(m_screen_obs.group(2)),
            "observed_median_diff": to_float(m_screen_obs.group(3)),
            "soil_sap_n_negative": to_int(m_screen_sap.group(1)),
            "soil_sap_studies": to_int(m_screen_sap.group(2)),
            "soil_sap_median_diff": to_float(m_screen_sap.group(3)),
        },
    }


def hodges_lehmann_1sample(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    if n == 0:
        return float("nan")
    iu = np.triu_indices(n)
    walsh = 0.5 * (x[iu[0]] + x[iu[1]])
    return float(np.median(walsh))


def wilcoxon_hl_test(
    values: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
    n_perm: int = N_PERM,
) -> dict[str, Any]:
    """Two-sided Wilcoxon signed-rank test with Hodges-Lehmann estimate and bootstrap CI.

    Zero differences are discarded before ranking (scipy zero_method="wilcox").
    If the remaining nonzero differences have distinct absolute values and there
    are at most WILCOXON_EXACT_MAX_N of them (the previously used limit; scipy's
    explicit exact method has no hard limit), p comes from the exact null
    distribution: scipy.stats.wilcoxon(..., method="exact").
    Otherwise (ties, or more nonzero differences), p comes from the normal
    approximation: method="approx" (an alias for "asymptotic" in scipy 1.18.1),
    correction=True. In scipy 1.18.1, tied absolute values receive average ranks,
    and this approximation always applies the tie correction to the null variance:
        Var = [n(n+1)(2n+1) - sum_k (t_k**3 - t_k) / 2] / 24,
    where n is the number of nonzero differences and t_k is the size of each tie
    group. correction=True shifts W+ by 0.5 toward the null mean n(n+1)/4.
    Scipy's exact method does not apply that tie correction, so it is not used
    when ties are present. If all differences are zero, p = 1.
    The minimum attainable p is the p-value of the most extreme sign pattern
    (all nonzero differences the same sign) under the same method.
    """
    x = np.asarray(values, dtype=np.float64)
    x = x[np.isfinite(x)]
    n = int(len(x))
    n_neg = int((x < 0).sum())
    n_pos = int((x > 0).sum())
    n_zero = int((x == 0).sum())
    med = float(np.median(x)) if n > 0 else float("nan")
    mean_v = float(np.mean(x)) if n > 0 else float("nan")
    hl = hodges_lehmann_1sample(x)

    nz = x[x != 0]
    n_nz = int(len(nz))

    if n_nz == 0:
        w_stat = 0.0
        p_val = 1.0
        min_p = 1.0
        method_used = "degenerate_all_zero"
    else:
        abs_nz = np.abs(nz)
        has_ties = len(np.unique(abs_nz)) < n_nz
        if not has_ties and n_nz <= WILCOXON_EXACT_MAX_N:
            res = stats.wilcoxon(nz, zero_method="wilcox", alternative="two-sided", method="exact")
            # Two of the 2**n equally likely sign patterns are the most extreme.
            # Compute directly because scipy's floating-point exact distribution
            # can underflow to zero at these extreme values.
            min_p = float(min(1.0, 2.0 / (2.0 ** n_nz)))
            method_used = "exact"
        else:
            res = stats.wilcoxon(
                nz, zero_method="wilcox", alternative="two-sided", method="approx", correction=True
            )
            min_res = stats.wilcoxon(
                abs_nz, zero_method="wilcox", alternative="two-sided", method="approx", correction=True
            )
            min_p = float(min(1.0, min_res.pvalue))
            method_used = "approx_tie_correction_continuity_correction"
            # Preserve the shared RNG stream of the original design: the earlier
            # permutation test drew these signs here. They are discarded and are
            # not used for any p-value; keeping the draws leaves every bootstrap
            # CI and meta-regression variance unchanged.
            rng.choice(np.array([-1.0, 1.0]), size=(n_perm, n_nz))
        w_stat = float(res.statistic)
        p_val = float(res.pvalue)

    assert np.isfinite(p_val) and 0.0 <= p_val <= 1.0, f"Invalid Wilcoxon p-value: {p_val}"
    assert p_val >= min_p - 1e-15, f"Wilcoxon p-value {p_val} below minimum attainable p {min_p}"

    # Bootstrap 95% CI for Hodges-Lehmann estimate
    if n >= 2:
        idx = rng.integers(0, n, size=(n_boot, n))
        boot_vals = np.empty(n_boot, dtype=np.float64)
        for b in range(n_boot):
            boot_vals[b] = hodges_lehmann_1sample(x[idx[b]])
        ci_low = float(np.percentile(boot_vals, 2.5))
        ci_high = float(np.percentile(boot_vals, 97.5))
        se_boot = float(np.std(boot_vals, ddof=1))
    else:
        ci_low = float(hl)
        ci_high = float(hl)
        se_boot = 0.0

    ci_half_width = 0.5 * (ci_high - ci_low)
    mde_80 = float(MDE_MULT_80 * se_boot)

    return {
        "n": n,
        "n_nonzero": n_nz,
        "n_neg": n_neg,
        "n_pos": n_pos,
        "n_zero": n_zero,
        "median": med,
        "mean": mean_v,
        "hl": hl,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "se_boot": se_boot,
        "ci_half_width": ci_half_width,
        "mde_80": mde_80,
        "w_stat": w_stat,
        "p_value": p_val,
        "min_attainable_p": min_p,
        "method": method_used,
        "uninformative_alpha05": bool(min_p > 0.05),
        "small_n_flag": bool(n < 5),
    }


def compute_study_contrasts(
    df: pd.DataFrame,
    value_col: str,
    min_arm_samples: int = 5,
    min_shared_coords: int = 1,
    log_ratio: bool = False,
) -> pd.DataFrame:
    """Compute coordinate-paired study contrasts (median over shared coords of root_med - soil_med)."""
    sub = df.dropna(subset=[value_col, "latitude", "longitude"]).copy()
    ct = sub.groupby(["paper_ID", "arm"]).size().unstack(fill_value=0)
    elig_pids = sorted(
        ct[(ct.get("root", 0) >= min_arm_samples) & (ct.get("soil", 0) >= min_arm_samples)].index.tolist()
    )
    rows = []
    for pid in elig_pids:
        grp = sub[sub["paper_ID"] == pid]
        coord_arm = (
            grp.groupby(["latitude", "longitude", "arm"], sort=True)[value_col]
            .median()
            .unstack()
        )
        if "root" not in coord_arm.columns or "soil" not in coord_arm.columns:
            continue
        shared = coord_arm.dropna(subset=["root", "soil"])
        n_shared = int(len(shared))
        if n_shared < min_shared_coords:
            continue
        if log_ratio:
            assert (shared["root"] > 0).all() and (shared["soil"] > 0).all(), (
                f"Non-positive richness in log_ratio for {pid}"
            )
            diffs = np.log(shared["root"].to_numpy() / shared["soil"].to_numpy())
        else:
            diffs = (shared["root"] - shared["soil"]).to_numpy(dtype=np.float64)
        rows.append(
            {
                "paper_ID": str(pid),
                "n_samples": int(len(grp)),
                "n_root": int((grp["arm"] == "root").sum()),
                "n_soil": int((grp["arm"] == "soil").sum()),
                "n_shared_coords": n_shared,
                "contrast": float(np.median(diffs)),
                "mean_coord_diff": float(np.mean(diffs)),
                "root_coord_median": float(np.median(shared["root"].to_numpy())),
                "soil_coord_median": float(np.median(shared["soil"].to_numpy())),
            }
        )
    return pd.DataFrame(rows)


def compute_within_study_bootstrap_var(
    df: pd.DataFrame,
    study_ids: list[str],
    value_col: str,
    rng: np.random.Generator,
    n_boot: int = N_WITHIN_STUDY_BOOT,
) -> dict[str, float]:
    """Estimate within-study sampling variance of the coordinate-paired study contrast."""
    var_map: dict[str, float] = {}
    for pid in study_ids:
        grp = df[df["paper_ID"] == pid].dropna(subset=[value_col, "latitude", "longitude"]).copy()
        # Group sample values by (coord, arm)
        coord_groups: list[tuple[np.ndarray, np.ndarray]] = []
        for (_, _), cg in grp.groupby(["latitude", "longitude"], sort=True):
            rv = cg.loc[cg["arm"] == "root", value_col].to_numpy(dtype=np.float64)
            sv = cg.loc[cg["arm"] == "soil", value_col].to_numpy(dtype=np.float64)
            if len(rv) > 0 and len(sv) > 0:
                coord_groups.append((rv, sv))
        k = len(coord_groups)
        assert k >= 1
        boot_c = np.empty(n_boot, dtype=np.float64)
        for b in range(n_boot):
            # Two-stage bootstrap: resample coordinates (if k>1) and samples within each coordinate x arm
            c_idx = rng.integers(0, k, size=k) if k > 1 else np.array([0])
            diffs = np.empty(k, dtype=np.float64)
            for j, ci in enumerate(c_idx):
                rv, sv = coord_groups[ci]
                rm = float(np.median(rv[rng.integers(0, len(rv), size=len(rv))]))
                sm = float(np.median(sv[rng.integers(0, len(sv), size=len(sv))]))
                diffs[j] = rm - sm
            boot_c[b] = float(np.median(diffs))
        v = float(np.var(boot_c, ddof=1))
        var_map[pid] = max(v, 1.0)
    return var_map


def dl_meta_regression_continuous(
    y: np.ndarray,
    v: np.ndarray,
    x: np.ndarray,
) -> dict[str, Any]:
    """DerSimonian-Laird random-effects meta-regression y ~ 1 + x."""
    mask = np.isfinite(y) & np.isfinite(v) & np.isfinite(x)
    y = y[mask].astype(np.float64)
    v = v[mask].astype(np.float64)
    x = x[mask].astype(np.float64)
    k = int(len(y))
    X = np.column_stack([np.ones(k), x])
    p = X.shape[1]

    # Fixed-effects step
    w_fe = 1.0 / v
    XtW = X.T * w_fe
    XtWX_inv = np.linalg.inv(XtW @ X)
    beta_fe = XtWX_inv @ (XtW @ y)
    resid_fe = y - X @ beta_fe
    q_e = float(np.sum(w_fe * (resid_fe ** 2)))
    df_e = k - p
    c_denom = float(np.sum(w_fe) - np.trace(XtWX_inv @ ((X.T * (w_fe ** 2)) @ X)))
    tau2 = max(0.0, (q_e - df_e) / c_denom) if c_denom > 0 and df_e > 0 else 0.0

    # Random-effects step
    w_re = 1.0 / (v + tau2)
    XtW_re = X.T * w_re
    cov_re = np.linalg.inv(XtW_re @ X)
    beta_re = cov_re @ (XtW_re @ y)
    se_re = np.sqrt(np.diag(cov_re))
    slope = float(beta_re[1])
    se_slope = float(se_re[1])
    z_val = slope / se_slope if se_slope > 0 else 0.0
    p_val = float(2.0 * (1.0 - stats.norm.cdf(abs(z_val))))
    ci_low = slope - Z_975 * se_slope
    ci_high = slope + Z_975 * se_slope

    # Null model tau2 for R2_meta and I2
    q_0 = float(np.sum(w_fe * ((y - np.sum(w_fe * y) / np.sum(w_fe)) ** 2)))
    c_0 = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2_0 = max(0.0, (q_0 - (k - 1)) / c_0) if c_0 > 0 else 0.0
    i2_resid = max(0.0, (q_e - df_e) / q_e) * 100.0 if q_e > 0 else 0.0
    r2_meta = max(0.0, (tau2_0 - tau2) / tau2_0) if tau2_0 > 0 else 0.0

    # Unweighted OLS check for transparency
    ols_res = stats.linregress(x, y)

    return {
        "n": k,
        "intercept": float(beta_re[0]),
        "slope": slope,
        "se": se_slope,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "z": float(z_val),
        "p_value": p_val,
        "tau2": float(tau2),
        "tau2_null": float(tau2_0),
        "i2_resid_pct": float(i2_resid),
        "r2_meta": float(r2_meta),
        "q_e": q_e,
        "ols_slope": float(ols_res.slope),
        "ols_p": float(ols_res.pvalue),
    }


def dl_meta_regression_categorical(
    y: np.ndarray,
    v: np.ndarray,
    groups: pd.Series,
    min_group_n: int = 5,
) -> dict[str, Any]:
    """DerSimonian-Laird omnibus Q_M test across categorical levels with >= min_group_n studies."""
    vc = groups.value_counts()
    kept_levels = sorted(vc[vc >= min_group_n].index.tolist())
    mask = groups.isin(kept_levels).to_numpy() & np.isfinite(y) & np.isfinite(v)
    y_sub = y[mask].astype(np.float64)
    v_sub = v[mask].astype(np.float64)
    g_sub = groups[mask].reset_index(drop=True)
    k = int(len(y_sub))
    n_levels = len(kept_levels)
    assert n_levels >= 2, f"Need >=2 levels with n>={min_group_n}, got {kept_levels}"

    # Design matrix: intercept + (n_levels - 1) dummies
    X = np.zeros((k, n_levels), dtype=np.float64)
    X[:, 0] = 1.0
    for j, lvl in enumerate(kept_levels[1:], start=1):
        X[:, j] = (g_sub == lvl).to_numpy(dtype=np.float64)
    p = X.shape[1]

    w_fe = 1.0 / v_sub
    XtW = X.T * w_fe
    XtWX_inv = np.linalg.inv(XtW @ X)
    beta_fe = XtWX_inv @ (XtW @ y_sub)
    resid_fe = y_sub - X @ beta_fe
    q_e = float(np.sum(w_fe * (resid_fe ** 2)))
    df_e = k - p
    c_denom = float(np.sum(w_fe) - np.trace(XtWX_inv @ ((X.T * (w_fe ** 2)) @ X)))
    tau2 = max(0.0, (q_e - df_e) / c_denom) if c_denom > 0 and df_e > 0 else 0.0

    w_re = 1.0 / (v_sub + tau2)
    XtW_re = X.T * w_re
    cov_re = np.linalg.inv(XtW_re @ X)
    beta_re = cov_re @ (XtW_re @ y_sub)

    # Omnibus Wald Q_M test for beta_re[1:] == 0
    b_mod = beta_re[1:]
    cov_mod = cov_re[1:, 1:]
    q_m = float(b_mod.T @ np.linalg.inv(cov_mod) @ b_mod)
    df_m = n_levels - 1
    p_val = float(1.0 - stats.chi2.cdf(q_m, df=df_m))

    # Null tau2 for R2
    q_0 = float(np.sum(w_fe * ((y_sub - np.sum(w_fe * y_sub) / np.sum(w_fe)) ** 2)))
    c_0 = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2_0 = max(0.0, (q_0 - (k - 1)) / c_0) if c_0 > 0 else 0.0
    r2_meta = max(0.0, (tau2_0 - tau2) / tau2_0) if tau2_0 > 0 else 0.0

    # Kruskal-Wallis check
    kw_groups = [y_sub[(g_sub == lvl).to_numpy()] for lvl in kept_levels]
    kw_stat, kw_p = stats.kruskal(*kw_groups)

    level_medians = {
        lvl: {
            "n": int((g_sub == lvl).sum()),
            "median": float(np.median(y_sub[(g_sub == lvl).to_numpy()])),
        }
        for lvl in kept_levels
    }

    return {
        "n": k,
        "levels": kept_levels,
        "df_m": df_m,
        "q_m": q_m,
        "p_value": p_val,
        "tau2": float(tau2),
        "r2_meta": float(r2_meta),
        "kw_stat": float(kw_stat),
        "kw_p": float(kw_p),
        "level_medians": level_medians,
    }


def build_paper_coord_clusters(
    df: pd.DataFrame,
    study_ids: list[str],
    tol_deg: float,
) -> tuple[dict[str, int], list[dict[str, Any]]]:
    """Connected components of studies sharing any coordinate within tol_deg (Chebyshev)."""
    sub = df[df["paper_ID"].isin(study_ids)][["paper_ID", "latitude", "longitude"]].dropna().drop_duplicates()
    pids = sorted(study_ids)
    parent = {p: p for p in pids}

    def find(a: str) -> str:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    if tol_deg == 0.0:
        for (_, _), grp in sub.groupby(["latitude", "longitude"]):
            ps = sorted(grp["paper_ID"].unique().tolist())
            for p in ps[1:]:
                union(ps[0], p)
    else:
        arr = sub.sort_values(["latitude", "longitude"]).to_records(index=False)
        n = len(arr)
        for i in range(n):
            pi, lati, loni = str(arr[i][0]), float(arr[i][1]), float(arr[i][2])
            for j in range(i + 1, n):
                latj = float(arr[j][1])
                if latj - lati > tol_deg:
                    break
                lonj = float(arr[j][2])
                if abs(lonj - loni) <= tol_deg:
                    pj = str(arr[j][0])
                    if pi != pj:
                        union(pi, pj)

    comp_members: dict[str, list[str]] = defaultdict(list)
    for p in pids:
        comp_members[find(p)].append(p)

    pid_to_cid: dict[str, int] = {}
    cluster_rows = []
    for cid, (root_p, members) in enumerate(sorted(comp_members.items()), start=1):
        members_s = sorted(members)
        for m in members_s:
            pid_to_cid[m] = cid
        cluster_rows.append(
            {
                "tol_deg": tol_deg,
                "cluster_id": cid,
                "n_studies": len(members_s),
                "paper_IDs": ";".join(members_s),
            }
        )
    return pid_to_cid, cluster_rows


def compute_prior_overlap(
    df: pd.DataFrame,
    p01: Path,
    p02: Path,
    p03: Path,
) -> dict[str, Any]:
    for label, p in (("0001", p01), ("0002", p02), ("0003", p03)):
        if not p.is_file():
            raise SystemExit(f"ERROR: prior node {label} parquet missing: {p}")

    d01 = pd.read_parquet(p01)
    d02 = pd.read_parquet(p02)
    d03 = pd.read_parquet(p03)
    d03_67 = d03[d03["pass_primary_coord_rule"] == True].copy()  # noqa: E712

    our_sids = set(df["sample_ID"].astype(str))
    our_pids = set(df["paper_ID"].astype(str))
    our_coords = set(zip(df["latitude"], df["longitude"]))

    def ov(other: pd.DataFrame) -> dict[str, Any]:
        osids = set(other["sample_ID"].astype(str))
        opids = set(other["paper_ID"].astype(str))
        ocoords = set(zip(other["latitude"], other["longitude"]))
        hit_s = our_sids & osids
        hit_p = our_pids & opids
        hit_c = our_coords & ocoords
        return {
            "samples": len(hit_s),
            "sample_pct": round(100.0 * len(hit_s) / len(our_sids), 2),
            "studies": len(hit_p),
            "coordinates": len(hit_c),
            "overlapping_sample_ids": hit_s,
        }

    r01 = ov(d01)
    r02 = ov(d02)
    r03_67 = ov(d03_67)
    r03_80 = ov(d03)

    union67_sids = r01["overlapping_sample_ids"] | r02["overlapping_sample_ids"] | r03_67["overlapping_sample_ids"]
    union80_sids = r01["overlapping_sample_ids"] | r02["overlapping_sample_ids"] | r03_80["overlapping_sample_ids"]

    union67_df = pd.concat(
        [d01[["sample_ID", "paper_ID", "latitude", "longitude"]],
         d02[["sample_ID", "paper_ID", "latitude", "longitude"]],
         d03_67[["sample_ID", "paper_ID", "latitude", "longitude"]]],
        ignore_index=True,
    )
    union80_df = pd.concat(
        [d01[["sample_ID", "paper_ID", "latitude", "longitude"]],
         d02[["sample_ID", "paper_ID", "latitude", "longitude"]],
         d03[["sample_ID", "paper_ID", "latitude", "longitude"]]],
        ignore_index=True,
    )
    ru67 = ov(union67_df)
    ru80 = ov(union80_df)

    # Strip sets from JSON-serializable summary
    summary = {}
    for k, v in [
        ("node_0001", r01),
        ("node_0002", r02),
        ("node_0003_primary67", r03_67),
        ("node_0003_all80", r03_80),
        ("union_0001_0003_primary67", ru67),
        ("union_0001_0003_all80", ru80),
    ]:
        summary[k] = {kk: vv for kk, vv in v.items() if kk != "overlapping_sample_ids"}
    return {
        "summary": summary,
        "union67_sample_ids": union67_sids,
        "union80_sample_ids": union80_sids,
    }


def make_test_entry(
    name: str,
    hypothesis: str,
    effect_size: float,
    effect_size_metric: str,
    ci_low: float,
    ci_high: float,
    p_value: float,
    n: int,
    family: str,
    extra_notes: str,
    alternative: str = "two-sided",
    method: str = "",
) -> dict[str, Any]:
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": float(effect_size),
        "effect_size_metric": effect_size_metric,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "ci_level": 0.95,
        "p_value": float(p_value),
        "n": int(n),
        "alternative": alternative,
        "_family": family,
        "_extra_notes": extra_notes,
        "_method": method,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze hyphae-2026-0004 root vs soil rarefied genus richness.")
    parser.add_argument("--input-dir", default="nodes/hyphae-2026-0004/data/input")
    parser.add_argument("--output-dir", default="nodes/hyphae-2026-0004/data/output")
    parser.add_argument("--candidates-md", default="nodes/hyphae-2026-0004/data/input/CANDIDATES.md")
    parser.add_argument("--schema-path", default="schema/stats.schema.json")
    parser.add_argument("--node0001-parquet", default="nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet")
    parser.add_argument("--node0002-parquet", default="nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet")
    parser.add_argument("--node0003-parquet", default="nodes/hyphae-2026-0003/data/input/forest_soil_ph_samples.parquet")
    args = parser.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    cand_path = Path(args.candidates_md)
    schema_path = Path(args.schema_path)

    # 1. Parse CANDIDATES.md BEFORE anything else (fail-loud!)
    cand = parse_candidates_md(cand_path)
    exp = cand["expected"]
    scr = cand["screening_disclosure"]

    samples_path = in_dir / "root_soil_richness_samples.parquet"
    cascade_path = in_dir / "cohort_filtering_summary.parquet"
    if not samples_path.is_file() or not cascade_path.is_file():
        raise SystemExit(f"ERROR: platinum input missing in {in_dir}")

    df = pd.read_parquet(samples_path)
    df["sample_ID"] = df["sample_ID"].astype(str)
    df["paper_ID"] = df["paper_ID"].astype(str)
    cascade_df = pd.read_parquet(cascade_path)
    meta_row = cascade_df[cascade_df["step"] == "metadata_json"]
    if len(meta_row) != 1:
        raise SystemExit("ERROR: metadata_json row missing from cohort_filtering_summary.parquet")
    build_meta = json.loads(str(meta_row["detail"].iloc[0]))

    # 2. Overlap with Nodes 0001-0003
    ov_info = compute_prior_overlap(
        df,
        Path(args.node0001_parquet),
        Path(args.node0002_parquet),
        Path(args.node0003_parquet),
    )
    ov_sum = ov_info["summary"]

    # 3. Live reconciliation assertions against CANDIDATES.md (fail-loud BEFORE writing outputs!)
    live_n_studies = int(df["paper_ID"].nunique())
    live_n_samples = int(len(df))
    live_n_root = int((df["arm"] == "root").sum())
    live_n_soil = int((df["arm"] == "soil").sum())
    live_n_shared_ge1 = int(df.loc[df["pass_primary_shared_coord"], "paper_ID"].nunique())
    live_n_shared_ge5 = int(df.loc[df["pass_ge5_shared_coords"], "paper_ID"].nunique())
    live_n_coords = int(df[["latitude", "longitude"]].dropna().drop_duplicates().shape[0])

    # Rarefaction survival at 2,000 and 5,000 (on >=5 samples/arm)
    def depth_survival(depth: int) -> tuple[int, int]:
        sub = df[df["genus_assigned_reads"] >= depth]
        ct = sub.groupby(["paper_ID", "arm"]).size().unstack(fill_value=0)
        elig = ct[(ct.get("root", 0) >= 5) & (ct.get("soil", 0) >= 5)].index
        esub = sub[sub["paper_ID"].isin(elig)]
        return int(len(elig)), int(len(esub))

    live_rar2000_st, live_rar2000_sa = depth_survival(2000)
    live_rar5000_st, live_rar5000_sa = depth_survival(5000)

    # Cross-paper exact coordinate duplicates across all 58 studies
    coord_paper_counts = df.dropna(subset=["latitude", "longitude"]).groupby(["latitude", "longitude"])["paper_ID"].nunique()
    live_cross_paper_exact_coords = int((coord_paper_counts > 1).sum())

    reconcile_checks = {
        "n_studies": (live_n_studies, exp["n_studies"]),
        "n_samples": (live_n_samples, exp["n_samples"]),
        "n_root": (live_n_root, exp["n_root"]),
        "n_soil": (live_n_soil, exp["n_soil"]),
        "n_studies_shared_ge1": (live_n_shared_ge1, exp["n_studies_shared_ge1"]),
        "n_studies_shared_ge5": (live_n_shared_ge5, exp["n_studies_shared_ge5"]),
        "n_unique_coords": (live_n_coords, exp["n_unique_coords"]),
        "n_cross_paper_exact_coords": (live_cross_paper_exact_coords, exp["n_cross_paper_exact_coords"]),
        "rar2000_studies": (live_rar2000_st, exp["rar2000_studies"]),
        "rar2000_samples": (live_rar2000_sa, exp["rar2000_samples"]),
        "rar5000_studies": (live_rar5000_st, exp["rar5000_studies"]),
        "rar5000_samples": (live_rar5000_sa, exp["rar5000_samples"]),
        "overlap_0001_samples": (ov_sum["node_0001"]["samples"], exp["overlap_0001_samples"]),
        "overlap_0002_samples": (ov_sum["node_0002"]["samples"], exp["overlap_0002_samples"]),
        "overlap_0003_samples": (ov_sum["node_0003_primary67"]["samples"], exp["overlap_0003_samples"]),
        "overlap_union67_samples": (ov_sum["union_0001_0003_primary67"]["samples"], exp["overlap_union67_samples"]),
        "overlap_union80_samples": (ov_sum["union_0001_0003_all80"]["samples"], exp["overlap_union80_samples"]),
    }
    mismatches = {k: v for k, v in reconcile_checks.items() if v[0] != v[1]}
    if mismatches:
        raise SystemExit(f"ERROR: CANDIDATES.md reconciliation failed: {mismatches}")

    # All assertions passed; now create output dir and run deterministic analyses
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(RANDOM_SEED)

    tests_raw: list[dict[str, Any]] = []

    # =========================================================================
    # PRIMARY TEST & PROPORTIONAL LOG-RATIO
    # =========================================================================
    primary_df = compute_study_contrasts(df, "richness_rar1000", min_arm_samples=5, min_shared_coords=1)
    assert len(primary_df) == live_n_shared_ge1
    res_primary = wilcoxon_hl_test(primary_df["contrast"].to_numpy(), rng)

    tests_raw.append(
        make_test_entry(
            name="primary_wilcoxon_richness_diff_rar1000",
            hypothesis="Within studies, coordinate-paired median difference in rarefied fungal genus richness (root minus soil at 1,000 genus-assigned reads) differs from 0.",
            effect_size=res_primary["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_primary["ci_low"],
            ci_high=res_primary["ci_high"],
            p_value=res_primary["p_value"],
            method=res_primary["method"],
            n=res_primary["n"],
            family="primary_robustness",
            extra_notes=(
                f"median={res_primary['median']:.4f}; mean={res_primary['mean']:.4f}; "
                f"W={res_primary['w_stat']:.1f}; method={res_primary['method']}; "
                f"sign_split={res_primary['n_neg']}neg/{res_primary['n_pos']}pos/{res_primary['n_zero']}zero; "
                f"min_attainable_p={res_primary['min_attainable_p']:.3e}; "
                f"ci_half_width={res_primary['ci_half_width']:.4f}; mde_80pct={res_primary['mde_80']:.4f}"
            ),
        )
    )

    log_df = compute_study_contrasts(df, "richness_rar1000", min_arm_samples=5, min_shared_coords=1, log_ratio=True)
    res_log = wilcoxon_hl_test(log_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="primary_proportional_log_ratio_rar1000",
            hypothesis="Within studies, coordinate-paired median log(root/soil) rarefied genus richness at 1,000 reads differs from 0.",
            effect_size=res_log["hl"],
            effect_size_metric="hodges_lehmann_log_ratio",
            ci_low=res_log["ci_low"],
            ci_high=res_log["ci_high"],
            p_value=res_log["p_value"],
            method=res_log["method"],
            n=res_log["n"],
            family="primary_robustness",
            extra_notes=(
                f"median={res_log['median']:.4f}; exp_hl_ratio={math.exp(res_log['hl']):.4f}; "
                f"W={res_log['w_stat']:.1f}; method={res_log['method']}; "
                f"sign_split={res_log['n_neg']}neg/{res_log['n_pos']}pos/{res_log['n_zero']}zero; "
                f"min_attainable_p={res_log['min_attainable_p']:.3e}"
            ),
        )
    )

    # =========================================================================
    # STANDING-RULE CHECKS
    # =========================================================================
    # 1. Cross-paper duplicate coordinates: exact & 0.01 deg
    primary_pids = primary_df["paper_ID"].tolist()
    pid_to_c_exact, rows_c_exact = build_paper_coord_clusters(df, primary_pids, tol_deg=0.0)
    pid_to_c_001, rows_c_001 = build_paper_coord_clusters(df, primary_pids, tol_deg=0.01)
    pd.DataFrame(rows_c_exact + rows_c_001).to_csv(out_dir / "coord_overlap_clusters.csv", index=False)

    primary_df["cluster_exact"] = primary_df["paper_ID"].map(pid_to_c_exact)
    primary_df["cluster_001deg"] = primary_df["paper_ID"].map(pid_to_c_001)

    c_exact_vals = primary_df.groupby("cluster_exact")["contrast"].median().to_numpy()
    res_c_exact = wilcoxon_hl_test(c_exact_vals, rng)
    tests_raw.append(
        make_test_entry(
            name="standing_coord_dedup_exact",
            hypothesis="Primary contrast collapsed to exact-coordinate cross-paper connected-component clusters differs from 0.",
            effect_size=res_c_exact["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_c_exact["ci_low"],
            ci_high=res_c_exact["ci_high"],
            p_value=res_c_exact["p_value"],
            method=res_c_exact["method"],
            n=res_c_exact["n"],
            family="primary_robustness",
            extra_notes=(
                f"effective_units={res_c_exact['n']}; cross_paper_exact_coords={live_cross_paper_exact_coords}; "
                f"median={res_c_exact['median']:.4f}; W={res_c_exact['w_stat']:.1f}; "
                f"sign_split={res_c_exact['n_neg']}neg/{res_c_exact['n_pos']}pos; "
                f"min_attainable_p={res_c_exact['min_attainable_p']:.3e}"
            ),
        )
    )

    c_001_vals = primary_df.groupby("cluster_001deg")["contrast"].median().to_numpy()
    res_c_001 = wilcoxon_hl_test(c_001_vals, rng)
    n_merged_001 = int(sum(1 for r in rows_c_001 if r["n_studies"] > 1))
    tests_raw.append(
        make_test_entry(
            name="standing_coord_cluster_001deg",
            hypothesis="Primary contrast collapsed to 0.01-degree cross-paper connected-component clusters (within-paper contrast first, then cluster median) differs from 0.",
            effect_size=res_c_001["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_c_001["ci_low"],
            ci_high=res_c_001["ci_high"],
            p_value=res_c_001["p_value"],
            method=res_c_001["method"],
            n=res_c_001["n"],
            family="primary_robustness",
            extra_notes=(
                f"effective_units={res_c_001['n']}; multi_study_clusters={n_merged_001}; "
                f"median={res_c_001['median']:.4f}; W={res_c_001['w_stat']:.1f}; "
                f"sign_split={res_c_001['n_neg']}neg/{res_c_001['n_pos']}pos; "
                f"min_attainable_p={res_c_001['min_attainable_p']:.3e}"
            ),
        )
    )

    # 2. Rarefaction at 2,000 and 5,000 reads
    df_2000 = df[df["genus_assigned_reads"] >= 2000].copy()
    c2000_df = compute_study_contrasts(df_2000, "richness_rar2000", min_arm_samples=5, min_shared_coords=1)
    res_2000 = wilcoxon_hl_test(c2000_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="standing_rar2000",
            hypothesis="Primary richness contrast at 2,000-read rarefaction differs from 0.",
            effect_size=res_2000["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_2000["ci_low"],
            ci_high=res_2000["ci_high"],
            p_value=res_2000["p_value"],
            method=res_2000["method"],
            n=res_2000["n"],
            family="primary_robustness",
            extra_notes=(
                f"samples_kept={int(c2000_df['n_samples'].sum())}; studies_dropped_vs_primary={len(primary_df) - len(c2000_df)}; "
                f"median={res_2000['median']:.4f}; W={res_2000['w_stat']:.1f}; "
                f"sign_split={res_2000['n_neg']}neg/{res_2000['n_pos']}pos; "
                f"min_attainable_p={res_2000['min_attainable_p']:.3e}"
            ),
        )
    )

    df_5000 = df[df["genus_assigned_reads"] >= 5000].copy()
    c5000_df = compute_study_contrasts(df_5000, "richness_rar5000", min_arm_samples=5, min_shared_coords=1)
    res_5000 = wilcoxon_hl_test(c5000_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="standing_rar5000",
            hypothesis="Primary richness contrast at 5,000-read rarefaction differs from 0.",
            effect_size=res_5000["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_5000["ci_low"],
            ci_high=res_5000["ci_high"],
            p_value=res_5000["p_value"],
            method=res_5000["method"],
            n=res_5000["n"],
            family="primary_robustness",
            extra_notes=(
                f"samples_kept={int(c5000_df['n_samples'].sum())}; studies_dropped_vs_primary={len(primary_df) - len(c5000_df)}; "
                f"median={res_5000['median']:.4f}; W={res_5000['w_stat']:.1f}; "
                f"sign_split={res_5000['n_neg']}neg/{res_5000['n_pos']}pos; "
                f"min_attainable_p={res_5000['min_attainable_p']:.3e}"
            ),
        )
    )

    # 3. Root vs soil sequencing-depth gap (paired study-level test) & depth-adjusted LMM
    df["log10_genus_reads"] = np.log10(df["genus_assigned_reads"].astype(np.float64))
    depth_df = compute_study_contrasts(df, "log10_genus_reads", min_arm_samples=5, min_shared_coords=1)
    res_depth_gap = wilcoxon_hl_test(depth_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="standing_depth_gap_paired",
            hypothesis="Within studies, coordinate-paired log10(root/soil) genus-assigned sequencing depth differs from 0.",
            effect_size=res_depth_gap["hl"],
            effect_size_metric="hodges_lehmann_log10_depth_diff",
            ci_low=res_depth_gap["ci_low"],
            ci_high=res_depth_gap["ci_high"],
            p_value=res_depth_gap["p_value"],
            method=res_depth_gap["method"],
            n=res_depth_gap["n"],
            family="primary_robustness",
            extra_notes=(
                f"median_log10_diff={res_depth_gap['median']:.4f}; "
                f"root_median_reads={float(df.loc[df['arm']=='root', 'genus_assigned_reads'].median()):.1f}; "
                f"soil_median_reads={float(df.loc[df['arm']=='soil', 'genus_assigned_reads'].median()):.1f}; "
                f"sign_split={res_depth_gap['n_neg']}neg/{res_depth_gap['n_pos']}pos; "
                f"min_attainable_p={res_depth_gap['min_attainable_p']:.3e}"
            ),
        )
    )

    # Depth-adjusted LMM on coordinate-level paired contrasts: diff_rar1000 ~ 1 + log10_depth_diff_centered + (1 | paper_ID)
    coord_pairs_rows = []
    for pid in primary_pids:
        grp = df[df["paper_ID"] == pid].dropna(subset=["latitude", "longitude", "richness_rar1000", "log10_genus_reads"])
        c_rich = grp.groupby(["latitude", "longitude", "arm"])["richness_rar1000"].median().unstack()
        c_dep = grp.groupby(["latitude", "longitude", "arm"])["log10_genus_reads"].median().unstack()
        if "root" not in c_rich.columns or "soil" not in c_rich.columns:
            continue
        sh_r = c_rich.dropna(subset=["root", "soil"])
        sh_d = c_dep.loc[sh_r.index]
        for (lat, lon) in sh_r.index:
            coord_pairs_rows.append(
                {
                    "paper_ID": pid,
                    "cluster_001deg": str(pid_to_c_001[pid]),
                    "latitude": float(lat),
                    "longitude": float(lon),
                    "diff_rar1000": float(sh_r.loc[(lat, lon), "root"] - sh_r.loc[(lat, lon), "soil"]),
                    "diff_log10_depth": float(sh_d.loc[(lat, lon), "root"] - sh_d.loc[(lat, lon), "soil"]),
                }
            )
    coord_pairs_df = pd.DataFrame(coord_pairs_rows)
    coord_pairs_df["diff_log10_depth_c"] = coord_pairs_df["diff_log10_depth"] - coord_pairs_df["diff_log10_depth"].mean()

    lmm_warnings: list[str] = []
    lmm_rows: list[dict[str, Any]] = []

    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        md_pair = MixedLM.from_formula(
            "diff_rar1000 ~ diff_log10_depth_c",
            groups="cluster_001deg",
            re_formula="1",
            vc_formula={"paper_ID": "0 + C(paper_ID)"},
            data=coord_pairs_df,
        )
        fit_pair = md_pair.fit(reml=True, method="lbfgs")
        for w in wrec:
            lmm_warnings.append(f"pair_lmm: {w.category.__name__}: {w.message}")

    # Map vcomp explicitly using exog_vc.names
    vc_names = list(md_pair.exog_vc.names) if md_pair.exog_vc is not None else []
    vcomp_map = {nm: float(val) for nm, val in zip(vc_names, fit_pair.vcomp)} if len(vc_names) > 0 else {}
    fe_int = float(fit_pair.fe_params["Intercept"])
    se_int = float(fit_pair.bse_fe["Intercept"])
    p_int = float(fit_pair.pvalues["Intercept"])
    fe_dep = float(fit_pair.fe_params["diff_log10_depth_c"])
    se_dep = float(fit_pair.bse_fe["diff_log10_depth_c"])
    p_dep = float(fit_pair.pvalues["diff_log10_depth_c"])

    lmm_rows.append(
        {
            "model": "coord_paired_depth_adjusted_lmm",
            "term": "Intercept (depth-adjusted root-soil rar1000 diff)",
            "estimate": fe_int,
            "se": se_int,
            "ci_low": fe_int - Z_975 * se_int,
            "ci_high": fe_int + Z_975 * se_int,
            "p_value": p_int,
            "n_obs": int(len(coord_pairs_df)),
            "n_groups": int(coord_pairs_df["cluster_001deg"].nunique()),
            "converged": bool(fit_pair.converged),
            "group_var": (float(fit_pair.cov_re.iloc[0, 0]) if fit_pair.cov_re.shape[0] > 0 else 0.0),
            "vcomp_json": json.dumps(vcomp_map, sort_keys=True),
            "resid_var": float(fit_pair.scale),
        }
    )
    lmm_rows.append(
        {
            "model": "coord_paired_depth_adjusted_lmm",
            "term": "diff_log10_depth_c",
            "estimate": fe_dep,
            "se": se_dep,
            "ci_low": fe_dep - Z_975 * se_dep,
            "ci_high": fe_dep + Z_975 * se_dep,
            "p_value": p_dep,
            "n_obs": int(len(coord_pairs_df)),
            "n_groups": int(coord_pairs_df["cluster_001deg"].nunique()),
            "converged": bool(fit_pair.converged),
            "group_var": (float(fit_pair.cov_re.iloc[0, 0]) if fit_pair.cov_re.shape[0] > 0 else 0.0),
            "vcomp_json": json.dumps(vcomp_map, sort_keys=True),
            "resid_var": float(fit_pair.scale),
        }
    )
    pd.DataFrame(lmm_rows).to_csv(out_dir / "lmm_summary.csv", index=False)

    tests_raw.append(
        make_test_entry(
            name="standing_depth_adjusted_lmm_intercept",
            hypothesis="Depth-adjusted coordinate-level root minus soil rarefied richness (LMM intercept nested paper_ID in 0.01-deg cluster, controlling for log10 depth difference) differs from 0.",
            effect_size=fe_int,
            effect_size_metric="lmm_genera_diff",
            ci_low=fe_int - Z_975 * se_int,
            ci_high=fe_int + Z_975 * se_int,
            p_value=p_int,
            method="mixedlm_reml_wald_z",
            n=int(len(coord_pairs_df)),
            family="primary_robustness",
            extra_notes=(
                f"n_studies={len(primary_pids)}; n_clusters_001deg={int(coord_pairs_df['cluster_001deg'].nunique())}; "
                f"converged={bool(fit_pair.converged)}; vcomp={json.dumps(vcomp_map, sort_keys=True)}"
            ),
        )
    )
    tests_raw.append(
        make_test_entry(
            name="standing_depth_adjusted_lmm_depth_slope",
            hypothesis="In the depth-adjusted LMM, coordinate-level log10(root/soil) sequencing depth difference predicts rarefied richness difference.",
            effect_size=fe_dep,
            effect_size_metric="lmm_genera_per_log10_depth",
            ci_low=fe_dep - Z_975 * se_dep,
            ci_high=fe_dep + Z_975 * se_dep,
            p_value=p_dep,
            method="mixedlm_reml_wald_z",
            n=int(len(coord_pairs_df)),
            family="primary_robustness",
            extra_notes=(
                f"n_studies={len(primary_pids)}; converged={bool(fit_pair.converged)}; "
                f"residual_depth_confounding_check"
            ),
        )
    )

    # =========================================================================
    # SENSITIVITY ANALYSES (primary_robustness family)
    # =========================================================================
    # 1. >=5 shared coordinates (expected 26)
    ge5_df = primary_df[primary_df["n_shared_coords"] >= 5].copy()
    assert len(ge5_df) == exp["n_studies_shared_ge5"]
    res_ge5 = wilcoxon_hl_test(ge5_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_shared_coords_ge5",
            hypothesis="Primary contrast restricted to studies with >=5 shared coordinates differs from 0.",
            effect_size=res_ge5["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_ge5["ci_low"],
            ci_high=res_ge5["ci_high"],
            p_value=res_ge5["p_value"],
            method=res_ge5["method"],
            n=res_ge5["n"],
            family="primary_robustness",
            extra_notes=(
                f"median={res_ge5['median']:.4f}; W={res_ge5['w_stat']:.1f}; "
                f"sign_split={res_ge5['n_neg']}neg/{res_ge5['n_pos']}pos; "
                f"min_attainable_p={res_ge5['min_attainable_p']:.3e}"
            ),
        )
    )

    # 2. Unpaired version: arm medians per study using all samples (all 58 studies)
    unp_rows = []
    for pid, grp in df.groupby("paper_ID", sort=True):
        rm = float(grp.loc[grp["arm"] == "root", "richness_rar1000"].median())
        sm = float(grp.loc[grp["arm"] == "soil", "richness_rar1000"].median())
        unp_rows.append({"paper_ID": str(pid), "contrast": rm - sm})
    unp_df = pd.DataFrame(unp_rows)
    res_unp = wilcoxon_hl_test(unp_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_unpaired_arm_medians",
            hypothesis="Unpaired within-study difference (median root minus median soil across all samples per study) differs from 0.",
            effect_size=res_unp["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_unp["ci_low"],
            ci_high=res_unp["ci_high"],
            p_value=res_unp["p_value"],
            method=res_unp["method"],
            n=res_unp["n"],
            family="primary_robustness",
            extra_notes=(
                f"all_eligible_studies={len(unp_df)}; median={res_unp['median']:.4f}; W={res_unp['w_stat']:.1f}; "
                f"sign_split={res_unp['n_neg']}neg/{res_unp['n_pos']}pos; "
                f"min_attainable_p={res_unp['min_attainable_p']:.3e}"
            ),
        )
    )

    # 3. Exclude samples overlapping Nodes 0001-0003 (full union including all 80 studies in 0003)
    df_no_ov = df[~df["sample_ID"].isin(ov_info["union80_sample_ids"])].copy()
    no_ov_df = compute_study_contrasts(df_no_ov, "richness_rar1000", min_arm_samples=5, min_shared_coords=1)
    res_no_ov = wilcoxon_hl_test(no_ov_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_exclude_overlap_0001_0003",
            hypothesis="Primary contrast after excluding all samples overlapping Nodes 0001-0003 (union using 80-study 0003 file) differs from 0.",
            effect_size=res_no_ov["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_no_ov["ci_low"],
            ci_high=res_no_ov["ci_high"],
            p_value=res_no_ov["p_value"],
            method=res_no_ov["method"],
            n=res_no_ov["n"],
            family="primary_robustness",
            extra_notes=(
                f"samples_excluded={len(ov_info['union80_sample_ids'])}; samples_remaining_in_eligible={int(no_ov_df['n_samples'].sum())}; "
                f"median={res_no_ov['median']:.4f}; W={res_no_ov['w_stat']:.1f}; "
                f"sign_split={res_no_ov['n_neg']}neg/{res_no_ov['n_pos']}pos; "
                f"min_attainable_p={res_no_ov['min_attainable_p']:.3e}"
            ),
        )
    )

    # 4. Forest only
    df_forest = df[df["environment_type"] == "forest"].copy()
    forest_df = compute_study_contrasts(df_forest, "richness_rar1000", min_arm_samples=5, min_shared_coords=1)
    res_forest = wilcoxon_hl_test(forest_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_forest_only",
            hypothesis="Primary contrast restricted to forest samples (environment_type == 'forest') differs from 0.",
            effect_size=res_forest["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_forest["ci_low"],
            ci_high=res_forest["ci_high"],
            p_value=res_forest["p_value"],
            method=res_forest["method"],
            n=res_forest["n"],
            family="primary_robustness",
            extra_notes=(
                f"forest_samples={int(forest_df['n_samples'].sum())}; median={res_forest['median']:.4f}; "
                f"W={res_forest['w_stat']:.1f}; sign_split={res_forest['n_neg']}neg/{res_forest['n_pos']}pos; "
                f"min_attainable_p={res_forest['min_attainable_p']:.3e}"
            ),
        )
    )

    # 5. Marker strata (ITS1, ITS2) + exclude mixed-marker studies
    marker_by_study = df.groupby("paper_ID")["barcoding_region"].nunique()
    mixed_marker_studies = sorted(marker_by_study[marker_by_study > 1].index.tolist())
    study_marker_label = {}
    for pid, grp in df.groupby("paper_ID"):
        regs = sorted(grp["barcoding_region"].dropna().unique().tolist())
        study_marker_label[str(pid)] = regs[0] if len(regs) == 1 else "mixed"

    primary_df["marker_stratum"] = primary_df["paper_ID"].map(study_marker_label)
    for m_lvl in ("ITS1", "ITS2"):
        sub_m = primary_df[primary_df["marker_stratum"] == m_lvl]
        if len(sub_m) > 0:
            rm = wilcoxon_hl_test(sub_m["contrast"].to_numpy(), rng)
            flag_txt = "; SMALL_N_NON_INTERPRETABLE" if rm["n"] <= 2 else ("; SMALL_N_CAUTION" if rm["n"] < 5 else "")
            tests_raw.append(
                make_test_entry(
                    name=f"sens_marker_{m_lvl.lower()}",
                    hypothesis=f"Primary contrast restricted to {m_lvl}-only studies differs from 0.",
                    effect_size=rm["hl"],
                    effect_size_metric="hodges_lehmann_genera_diff",
                    ci_low=rm["ci_low"],
                    ci_high=rm["ci_high"],
                    p_value=rm["p_value"],
                    method=rm["method"],
                    n=rm["n"],
                    family="primary_robustness",
                    extra_notes=(
                        f"median={rm['median']:.4f}; W={rm['w_stat']:.1f}; "
                        f"sign_split={rm['n_neg']}neg/{rm['n_pos']}pos; "
                        f"min_attainable_p={rm['min_attainable_p']:.3e}{flag_txt}"
                    ),
                )
            )

    sub_nomix = primary_df[~primary_df["paper_ID"].isin(mixed_marker_studies)]
    res_nomix = wilcoxon_hl_test(sub_nomix["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_exclude_mixed_marker",
            hypothesis="Primary contrast after excluding studies with >1 barcoding_region differs from 0.",
            effect_size=res_nomix["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_nomix["ci_low"],
            ci_high=res_nomix["ci_high"],
            p_value=res_nomix["p_value"],
            method=res_nomix["method"],
            n=res_nomix["n"],
            family="primary_robustness",
            extra_notes=(
                f"n_mixed_marker_studies_excluded={len(mixed_marker_studies)}; "
                f"median={res_nomix['median']:.4f}; W={res_nomix['w_stat']:.1f}; "
                f"sign_split={res_nomix['n_neg']}neg/{res_nomix['n_pos']}pos; "
                f"min_attainable_p={res_nomix['min_attainable_p']:.3e}"
            ),
        )
    )

    # 6. Platform strata
    study_plat_label = {}
    for pid, grp in df.groupby("paper_ID"):
        plats = sorted(grp["sequencing_platform"].dropna().unique().tolist())
        study_plat_label[str(pid)] = plats[0] if len(plats) == 1 else "mixed"
    primary_df["platform_stratum"] = primary_df["paper_ID"].map(study_plat_label)

    for plat in sorted(primary_df["platform_stratum"].unique().tolist()):
        sub_p = primary_df[primary_df["platform_stratum"] == plat]
        rp = wilcoxon_hl_test(sub_p["contrast"].to_numpy(), rng)
        slug = re.sub(r"[^a-z0-9]+", "_", plat.lower()).strip("_")
        flag_txt = "; NON_INTERPRETABLE_N_LE_2" if rp["n"] <= 2 else ("; SMALL_N_LT_5" if rp["n"] < 5 else "")
        uninf_txt = "; UNINFORMATIVE_MIN_P_GT_005" if rp["uninformative_alpha05"] else ""
        tests_raw.append(
            make_test_entry(
                name=f"sens_platform_{slug}",
                hypothesis=f"Primary contrast restricted to sequencing_platform == '{plat}' studies differs from 0.",
                effect_size=rp["hl"],
                effect_size_metric="hodges_lehmann_genera_diff",
                ci_low=rp["ci_low"],
                ci_high=rp["ci_high"],
                p_value=rp["p_value"],
                method=rp["method"],
                n=rp["n"],
                family="primary_robustness",
                extra_notes=(
                    f"median={rp['median']:.4f}; W={rp['w_stat']:.1f}; "
                    f"sign_split={rp['n_neg']}neg/{rp['n_pos']}pos; "
                    f"min_attainable_p={rp['min_attainable_p']:.3e}{flag_txt}{uninf_txt}"
                ),
            )
        )

    # 7. Drop largest study (by sample count)
    largest_row = primary_df.sort_values(["n_samples", "paper_ID"], ascending=[False, True]).iloc[0]
    largest_pid = str(largest_row["paper_ID"])
    largest_n = int(largest_row["n_samples"])
    sub_drop_lg = primary_df[primary_df["paper_ID"] != largest_pid]
    res_drop_lg = wilcoxon_hl_test(sub_drop_lg["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_drop_largest_study",
            hypothesis="Primary contrast after dropping the single largest study differs from 0.",
            effect_size=res_drop_lg["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_drop_lg["ci_low"],
            ci_high=res_drop_lg["ci_high"],
            p_value=res_drop_lg["p_value"],
            method=res_drop_lg["method"],
            n=res_drop_lg["n"],
            family="primary_robustness",
            extra_notes=(
                f"dropped_paper_ID={largest_pid} (n_samples={largest_n}); "
                f"median={res_drop_lg['median']:.4f}; W={res_drop_lg['w_stat']:.1f}; "
                f"sign_split={res_drop_lg['n_neg']}neg/{res_drop_lg['n_pos']}pos; "
                f"min_attainable_p={res_drop_lg['min_attainable_p']:.3e}"
            ),
        )
    )

    # 8. Observed (unrarefied) richness falsification check
    obs_df = compute_study_contrasts(df, "richness_observed", min_arm_samples=5, min_shared_coords=1)
    res_obs = wilcoxon_hl_test(obs_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_observed_richness",
            hypothesis="Coordinate-paired observed (unrarefied) genus richness difference differs from 0.",
            effect_size=res_obs["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_obs["ci_low"],
            ci_high=res_obs["ci_high"],
            p_value=res_obs["p_value"],
            method=res_obs["method"],
            n=res_obs["n"],
            family="primary_robustness",
            extra_notes=(
                f"median={res_obs['median']:.4f}; W={res_obs['w_stat']:.1f}; "
                f"sign_split={res_obs['n_neg']}neg/{res_obs['n_pos']}pos; "
                f"min_attainable_p={res_obs['min_attainable_p']:.3e}"
            ),
        )
    )

    # 9. Clean rarefaction (excluding incertae sedis BEFORE drawing 1,000 reads)
    clean_df = compute_study_contrasts(df, "richness_rar1000_clean", min_arm_samples=5, min_shared_coords=1)
    res_clean = wilcoxon_hl_test(clean_df["contrast"].to_numpy(), rng)
    tests_raw.append(
        make_test_entry(
            name="sens_clean_rar1000_excl_incertae_before",
            hypothesis="Primary contrast when incertae sedis reads are excluded BEFORE rarefaction to 1,000 reads differs from 0.",
            effect_size=res_clean["hl"],
            effect_size_metric="hodges_lehmann_genera_diff",
            ci_low=res_clean["ci_low"],
            ci_high=res_clean["ci_high"],
            p_value=res_clean["p_value"],
            method=res_clean["method"],
            n=res_clean["n"],
            family="primary_robustness",
            extra_notes=(
                f"samples_kept={int(clean_df['n_samples'].sum())}; median={res_clean['median']:.4f}; "
                f"W={res_clean['w_stat']:.1f}; sign_split={res_clean['n_neg']}neg/{res_clean['n_pos']}pos; "
                f"min_attainable_p={res_clean['min_attainable_p']:.3e}"
            ),
        )
    )

    # 10. LOSO (diagnostic ONLY — NOT added to tests_raw / FDR!)
    loso_rows = []
    for i in range(len(primary_df)):
        pid_drop = str(primary_df.iloc[i]["paper_ID"])
        sub_l = primary_df.drop(primary_df.index[i])["contrast"].to_numpy()
        rl = wilcoxon_hl_test(sub_l, rng, n_boot=500, n_perm=5000)
        loso_rows.append(
            {
                "dropped_paper_ID": pid_drop,
                "n_remaining": rl["n"],
                "hl": rl["hl"],
                "median": rl["median"],
                "p_value": rl["p_value"],
                "w_stat": rl["w_stat"],
                "method": rl["method"],
            }
        )
    loso_df = pd.DataFrame(loso_rows)
    loso_df.to_csv(out_dir / "loso_primary.csv", index=False)

    # =========================================================================
    # SECONDARY ANALYSIS A — MODERATORS (moderators family)
    # =========================================================================
    # Study-level moderator table
    study_meta_rows = []
    for pid in primary_pids:
        grp = df[df["paper_ID"] == pid]
        env_mode = grp["environment_type"].dropna().mode()
        env_lbl = str(env_mode.iloc[0]) if len(env_mode) > 0 else "missing"
        eco_mode = grp["ecosystem_classification"].dropna().mode()
        eco_lbl = str(eco_mode.iloc[0]) if len(eco_mode) > 0 else "missing"
        cont_mode = grp["continent"].dropna().mode()
        cont_lbl = str(cont_mode.iloc[0]) if len(cont_mode) > 0 else "missing"
        # Use unique shared coordinates for study-mean rasters so dense coordinates don't over-weight
        sh_coords = grp.dropna(subset=["latitude", "longitude"]).drop_duplicates(subset=["latitude", "longitude"])
        study_meta_rows.append(
            {
                "paper_ID": pid,
                "dominant_environment": env_lbl,
                "is_forest": 1.0 if env_lbl == "forest" else 0.0,
                "dominant_ecosystem": eco_lbl,
                "dominant_continent": cont_lbl,
                "mean_chelsa_bio1_c": float(sh_coords["chelsa_bio1_c"].mean()),
                "mean_chelsa_bio12_mm": float(sh_coords["chelsa_bio12_mm"].mean()),
                "mean_soilgrids_ph": float(sh_coords["soilgrids_ph_0_5cm"].mean()),
            }
        )
    study_meta_df = pd.DataFrame(study_meta_rows)
    primary_df = primary_df.merge(study_meta_df, on="paper_ID", how="left")

    within_var_map = compute_within_study_bootstrap_var(df, primary_pids, "richness_rar1000", rng)
    primary_df["within_study_var"] = primary_df["paper_ID"].map(within_var_map)
    primary_df.to_csv(out_dir / "primary_study_contrasts.csv", index=False)

    y_mod = primary_df["contrast"].to_numpy(dtype=np.float64)
    v_mod = primary_df["within_study_var"].to_numpy(dtype=np.float64)

    mod_csv_rows = []

    # Moderator 1: Forest vs non-forest
    mr_forest = dl_meta_regression_continuous(y_mod, v_mod, primary_df["is_forest"].to_numpy(dtype=np.float64))
    mod_csv_rows.append({"moderator": "forest_vs_nonforest", **{k: v for k, v in mr_forest.items()}})
    tests_raw.append(
        make_test_entry(
            name="mod_biome_forest_vs_nonforest",
            hypothesis="Between-study DL meta-regression: root-soil rarefied richness contrast differs between forest and non-forest studies.",
            effect_size=mr_forest["slope"],
            effect_size_metric="dl_meta_reg_genera_forest_minus_nonforest",
            ci_low=mr_forest["ci_low"],
            ci_high=mr_forest["ci_high"],
            p_value=mr_forest["p_value"],
            method="dl_random_effects_meta_regression_wald_z",
            n=mr_forest["n"],
            family="moderators",
            extra_notes=(
                f"n_forest={int(primary_df['is_forest'].sum())}; n_nonforest={int((primary_df['is_forest']==0).sum())}; "
                f"tau2={mr_forest['tau2']:.2f}; I2_resid={mr_forest['i2_resid_pct']:.1f}%; "
                f"R2_meta={mr_forest['r2_meta']:.3f}; ols_slope={mr_forest['ols_slope']:.3f} (p={mr_forest['ols_p']:.4g})"
            ),
        )
    )

    # Moderator 2: Omnibus environment_type (levels with >=5 studies)
    mr_env = dl_meta_regression_categorical(y_mod, v_mod, primary_df["dominant_environment"], min_group_n=5)
    mod_csv_rows.append(
        {
            "moderator": "environment_type_omnibus",
            "n": mr_env["n"],
            "slope": mr_env["q_m"],
            "p_value": mr_env["p_value"],
            "tau2": mr_env["tau2"],
            "r2_meta": mr_env["r2_meta"],
            "ols_p": mr_env["kw_p"],
        }
    )
    tests_raw.append(
        make_test_entry(
            name="mod_environment_omnibus",
            hypothesis="Between-study DL meta-regression omnibus Q_M test: root-soil richness contrast varies across dominant environment_type levels (>=5 studies per level).",
            effect_size=mr_env["q_m"],
            effect_size_metric="dl_meta_reg_Q_M_chi2",
            ci_low=0.0,
            ci_high=mr_env["q_m"],
            p_value=mr_env["p_value"],
            method="dl_random_effects_meta_regression_omnibus_chi2",
            n=mr_env["n"],
            family="moderators",
            extra_notes=(
                f"levels={mr_env['levels']}; df={mr_env['df_m']}; tau2={mr_env['tau2']:.2f}; "
                f"R2_meta={mr_env['r2_meta']:.3f}; kw_H={mr_env['kw_stat']:.3f} (p={mr_env['kw_p']:.4g}); "
                f"level_medians={json.dumps(mr_env['level_medians'], sort_keys=True)}"
            ),
        )
    )

    # Moderator 3: CHELSA bio1 (MAT, deg C)
    mr_bio1 = dl_meta_regression_continuous(y_mod, v_mod, primary_df["mean_chelsa_bio1_c"].to_numpy(dtype=np.float64))
    mod_csv_rows.append({"moderator": "chelsa_bio1_c", **mr_bio1})
    tests_raw.append(
        make_test_entry(
            name="mod_chelsa_bio1",
            hypothesis="Between-study DL meta-regression: study-mean CHELSA bio1 (MAT, deg C) moderates the root-soil richness contrast.",
            effect_size=mr_bio1["slope"],
            effect_size_metric="dl_meta_reg_genera_per_degC",
            ci_low=mr_bio1["ci_low"],
            ci_high=mr_bio1["ci_high"],
            p_value=mr_bio1["p_value"],
            method="dl_random_effects_meta_regression_wald_z",
            n=mr_bio1["n"],
            family="moderators",
            extra_notes=(
                f"tau2={mr_bio1['tau2']:.2f}; I2_resid={mr_bio1['i2_resid_pct']:.1f}%; "
                f"R2_meta={mr_bio1['r2_meta']:.3f}; ols_slope={mr_bio1['ols_slope']:.4f} (p={mr_bio1['ols_p']:.4g})"
            ),
        )
    )

    # Moderator 4: CHELSA bio12 (MAP, per 1,000 mm/yr)
    mr_bio12 = dl_meta_regression_continuous(
        y_mod, v_mod, primary_df["mean_chelsa_bio12_mm"].to_numpy(dtype=np.float64) / 1000.0
    )
    mod_csv_rows.append({"moderator": "chelsa_bio12_per_1000mm", **mr_bio12})
    tests_raw.append(
        make_test_entry(
            name="mod_chelsa_bio12",
            hypothesis="Between-study DL meta-regression: study-mean CHELSA bio12 (annual precipitation, per 1,000 mm/yr) moderates the root-soil richness contrast.",
            effect_size=mr_bio12["slope"],
            effect_size_metric="dl_meta_reg_genera_per_1000mm",
            ci_low=mr_bio12["ci_low"],
            ci_high=mr_bio12["ci_high"],
            p_value=mr_bio12["p_value"],
            method="dl_random_effects_meta_regression_wald_z",
            n=mr_bio12["n"],
            family="moderators",
            extra_notes=(
                f"tau2={mr_bio12['tau2']:.2f}; I2_resid={mr_bio12['i2_resid_pct']:.1f}%; "
                f"R2_meta={mr_bio12['r2_meta']:.3f}; ols_slope={mr_bio12['ols_slope']:.4f} (p={mr_bio12['ols_p']:.4g})"
            ),
        )
    )

    # Moderator 5: SoilGrids pH (0-5 cm)
    mr_ph = dl_meta_regression_continuous(y_mod, v_mod, primary_df["mean_soilgrids_ph"].to_numpy(dtype=np.float64))
    mod_csv_rows.append({"moderator": "soilgrids_ph_0_5cm", **mr_ph})
    tests_raw.append(
        make_test_entry(
            name="mod_soilgrids_ph",
            hypothesis="Between-study DL meta-regression: study-mean SoilGrids pH (0-5 cm) moderates the root-soil richness contrast.",
            effect_size=mr_ph["slope"],
            effect_size_metric="dl_meta_reg_genera_per_pH_unit",
            ci_low=mr_ph["ci_low"],
            ci_high=mr_ph["ci_high"],
            p_value=mr_ph["p_value"],
            method="dl_random_effects_meta_regression_wald_z",
            n=mr_ph["n"],
            family="moderators",
            extra_notes=(
                f"tau2={mr_ph['tau2']:.2f}; I2_resid={mr_ph['i2_resid_pct']:.1f}%; "
                f"R2_meta={mr_ph['r2_meta']:.3f}; ols_slope={mr_ph['ols_slope']:.4f} (p={mr_ph['ols_p']:.4g})"
            ),
        )
    )
    pd.DataFrame(mod_csv_rows).to_csv(out_dir / "moderator_meta_regression.csv", index=False)

    # =========================================================================
    # SECONDARY ANALYSIS B — GUILDS (guilds family)
    # =========================================================================
    guild_summary_rows = []
    # Also compute exact additive decomposition using mean coordinate-level diffs across studies
    total_mean_diff_across_studies = float(primary_df["mean_coord_diff"].mean())
    total_hl_diff = res_primary["hl"]

    guild_hl_sum = 0.0
    guild_mean_sum = 0.0
    guild_rich_results: dict[str, dict[str, Any]] = {}

    for gname in GUILD_ORDER:
        gdf_r = compute_study_contrasts(df, f"richness_rar1000_{gname}", min_arm_samples=5, min_shared_coords=1)
        res_gr = wilcoxon_hl_test(gdf_r["contrast"].to_numpy(), rng)
        mean_coord_g = float(gdf_r["mean_coord_diff"].mean())
        guild_hl_sum += res_gr["hl"]
        guild_mean_sum += mean_coord_g
        guild_rich_results[gname] = {"res": res_gr, "mean_coord_diff": mean_coord_g}

    for gname in GUILD_ORDER:
        res_gr = guild_rich_results[gname]["res"]
        mean_coord_g = guild_rich_results[gname]["mean_coord_diff"]
        # Share of total richness loss (positive % means this guild contributes to the negative root-soil gap)
        pct_of_mean_loss = float(100.0 * mean_coord_g / total_mean_diff_across_studies) if total_mean_diff_across_studies != 0 else 0.0
        pct_of_hl_sum = float(100.0 * res_gr["hl"] / guild_hl_sum) if guild_hl_sum != 0 else 0.0

        tests_raw.append(
            make_test_entry(
                name=f"guild_richness_{gname}",
                hypothesis=f"Within studies, coordinate-paired rarefied genus richness difference (root minus soil at 1,000 reads) for {gname} differs from 0.",
                effect_size=res_gr["hl"],
                effect_size_metric="hodges_lehmann_genera_diff",
                ci_low=res_gr["ci_low"],
                ci_high=res_gr["ci_high"],
                p_value=res_gr["p_value"],
                method=res_gr["method"],
                n=res_gr["n"],
                family="guilds",
                extra_notes=(
                    f"median={res_gr['median']:.4f}; mean_coord_diff={mean_coord_g:.4f}; "
                    f"share_of_total_mean_loss_pct={pct_of_mean_loss:.2f}%; "
                    f"share_of_hl_sum_pct={pct_of_hl_sum:.2f}%; "
                    f"sign_split={res_gr['n_neg']}neg/{res_gr['n_pos']}pos/{res_gr['n_zero']}zero; "
                    f"min_attainable_p={res_gr['min_attainable_p']:.3e}"
                ),
            )
        )

        gdf_s = compute_study_contrasts(df, f"share_{gname}", min_arm_samples=5, min_shared_coords=1)
        res_gs = wilcoxon_hl_test(gdf_s["contrast"].to_numpy(), rng)
        tests_raw.append(
            make_test_entry(
                name=f"guild_share_{gname}",
                hypothesis=f"Within studies, coordinate-paired read share difference (root minus soil) for {gname} differs from 0.",
                effect_size=res_gs["hl"],
                effect_size_metric="hodges_lehmann_read_share_diff",
                ci_low=res_gs["ci_low"],
                ci_high=res_gs["ci_high"],
                p_value=res_gs["p_value"],
                method=res_gs["method"],
                n=res_gs["n"],
                family="guilds",
                extra_notes=(
                    f"median={res_gs['median']:.5f}; "
                    f"sign_split={res_gs['n_neg']}neg/{res_gs['n_pos']}pos/{res_gs['n_zero']}zero; "
                    f"min_attainable_p={res_gs['min_attainable_p']:.3e}"
                ),
            )
        )

        guild_summary_rows.append(
            {
                "guild": gname,
                "n_studies": res_gr["n"],
                "richness_hl": res_gr["hl"],
                "richness_ci_low": res_gr["ci_low"],
                "richness_ci_high": res_gr["ci_high"],
                "richness_median": res_gr["median"],
                "richness_mean_coord_diff": mean_coord_g,
                "richness_p": res_gr["p_value"],
                "share_of_total_mean_loss_pct": pct_of_mean_loss,
                "share_of_hl_sum_pct": pct_of_hl_sum,
                "read_share_hl": res_gs["hl"],
                "read_share_ci_low": res_gs["ci_low"],
                "read_share_ci_high": res_gs["ci_high"],
                "read_share_median": res_gs["median"],
                "read_share_p": res_gs["p_value"],
            }
        )

    guild_summary_df = pd.DataFrame(guild_summary_rows)
    guild_summary_df.to_csv(out_dir / "guild_contrasts_summary.csv", index=False)

    # =========================================================================
    # MULTIPLE TESTING: FULL-FAMILY BH + WITHIN-FAMILY BH
    # =========================================================================
    p_all = np.array([t["p_value"] for t in tests_raw], dtype=np.float64)
    _, q_full_all, _, _ = multipletests(p_all, alpha=0.05, method="fdr_bh")

    families = sorted({t["_family"] for t in tests_raw})
    q_fam_all = np.zeros(len(tests_raw), dtype=np.float64)
    for fam in families:
        idxs = [i for i, t in enumerate(tests_raw) if t["_family"] == fam]
        _, qf, _, _ = multipletests(p_all[idxs], alpha=0.05, method="fdr_bh")
        for idx, qv in zip(idxs, qf):
            q_fam_all[idx] = float(qv)

    tests_final: list[dict[str, Any]] = []
    fdr_rows: list[dict[str, Any]] = []
    for i, t in enumerate(tests_raw):
        fam = t["_family"]
        qf_full = float(q_full_all[i])
        qf_fam = float(q_fam_all[i])
        extra = t["_extra_notes"]
        method = t["_method"]
        assert method, f"Missing method for {t['name']}"
        parts = extra.split("; ")
        existing = [part for part in parts if part.startswith("method=")]
        if existing:
            assert existing == [f"method={method}"], (t["name"], existing, method)
        else:
            extra = f"{extra}; method={method}"
        notes = f"family={fam}; q_full={qf_full:.4g}; q_family={qf_fam:.4g}; {extra}"
        tests_final.append(
            {
                "name": t["name"],
                "hypothesis": t["hypothesis"],
                "effect_size": t["effect_size"],
                "effect_size_metric": t["effect_size_metric"],
                "ci_low": t["ci_low"],
                "ci_high": t["ci_high"],
                "ci_level": t["ci_level"],
                "p_value": t["p_value"],
                "n": t["n"],
                "alternative": t["alternative"],
                "notes": notes,
            }
        )
        fdr_rows.append(
            {
                "name": t["name"],
                "family": fam,
                "n": t["n"],
                "effect_size": t["effect_size"],
                "effect_size_metric": t["effect_size_metric"],
                "ci_low": t["ci_low"],
                "ci_high": t["ci_high"],
                "p_value": t["p_value"],
                "q_full": qf_full,
                "q_family": qf_fam,
                "sig_full_005": bool(qf_full < 0.05),
                "sig_family_005": bool(qf_fam < 0.05),
                "method": method,
            }
        )
    fdr_df = pd.DataFrame(fdr_rows)
    fdr_df.to_csv(out_dir / "bh_fdr_summary.csv", index=False)

    # Save overlap CSV
    ov_csv_rows = [{"comparison": k, **v} for k, v in ov_sum.items()]
    pd.DataFrame(ov_csv_rows).to_csv(out_dir / "overlap_0001_0003_summary.csv", index=False)

    # =========================================================================
    # DIAGNOSTICS (all passed flags computed from real checks)
    # =========================================================================
    # Host mycorrhizal type coverage (dominant_plant_species ONLY — no unregistered dataset!)
    dps_raw = df["dominant_plant_species"]
    dps_clean = dps_raw.dropna().astype(str).str.strip()
    dps_clean = dps_clean[(dps_clean != "") & (dps_clean.str.upper() != "NA")]
    dps_samples_n = int(len(dps_clean))
    dps_studies_any = int(df.loc[dps_clean.index, "paper_ID"].nunique())
    def _nonempty_dps(series: pd.Series) -> pd.Series:
        s = series.fillna("").astype(str).str.strip()
        return (s != "") & (s.str.upper() != "NA")

    dps_studies_full = int(
        sum(1 for _, grp in df.groupby("paper_ID") if _nonempty_dps(grp["dominant_plant_species"]).all())
    )
    dps_primary = df[df["pass_primary_shared_coord"]]
    dps_p_clean = dps_primary["dominant_plant_species"].dropna().astype(str).str.strip()
    dps_p_clean = dps_p_clean[(dps_p_clean != "") & (dps_p_clean.str.upper() != "NA")]
    dps_top15 = dps_clean.value_counts().head(15).to_dict()

    host_cov = {
        "eligible_58_studies": {
            "non_missing_samples": dps_samples_n,
            "total_samples": live_n_samples,
            "sample_coverage_pct": round(100.0 * dps_samples_n / live_n_samples, 2),
            "studies_with_any_non_missing": dps_studies_any,
            "studies_with_100pct_coverage": dps_studies_full,
            "total_studies": live_n_studies,
            "unique_strings": int(dps_clean.nunique()),
        },
        "primary_57_studies": {
            "non_missing_samples": int(len(dps_p_clean)),
            "total_samples": int(len(dps_primary)),
            "sample_coverage_pct": round(100.0 * len(dps_p_clean) / len(dps_primary), 2),
            "studies_with_any_non_missing": int(dps_primary.loc[dps_p_clean.index, "paper_ID"].nunique()),
            "total_studies": live_n_shared_ge1,
            "unique_strings": int(dps_p_clean.nunique()),
        },
        "top_15_dominant_plant_species": {str(k): int(v) for k, v in dps_top15.items()},
        "can_derive_ecm_am_without_unregistered_dataset": False,
        "reason": "Approved dataset registry contains GlobalFungi 6, FungalTraits 1.2 (fungi only), CHELSA v2.1, and SoilGrids v2.0, with no plant mycorrhizal trait database (e.g., FungalRoot). Moderator not run; escalated to PI/owner.",
    }

    # Missingness & metadata coverage
    key_meta_cols = [
        "latitude", "longitude", "continent", "country", "environment_type",
        "ecosystem_classification", "dominant_plant_species", "barcoding_region",
        "sequencing_platform", "year_of_sampling_from", "year_of_sampling_to",
        "chelsa_bio1_c", "chelsa_bio12_mm", "soilgrids_ph_0_5cm",
    ]
    missingness = {
        col: {
            "missing_count": int(df[col].isna().sum()),
            "missing_pct": round(100.0 * float(df[col].isna().mean()), 2),
        }
        for col in key_meta_cols
    }

    # Geographic share (continent counts)
    cont_samples = {str(k): int(v) for k, v in df["continent"].fillna("missing").value_counts().items()}
    multi_cont_studies = int((df.groupby("paper_ID")["continent"].nunique(dropna=True) > 1).sum())
    cont_studies = {
        str(k): int(v)
        for k, v in primary_df["dominant_continent"].value_counts().items()
    }

    # Year span from both year_of_sampling_from and year_of_sampling_to
    y_from = df["year_of_sampling_from"].dropna()
    y_to = df["year_of_sampling_to"].dropna()
    y_both = pd.concat([y_from, y_to], ignore_index=True)
    year_span = {
        "min_year_from": int(y_from.min()) if len(y_from) > 0 else None,
        "max_year_from": int(y_from.max()) if len(y_from) > 0 else None,
        "min_year_to": int(y_to.min()) if len(y_to) > 0 else None,
        "max_year_to": int(y_to.max()) if len(y_to) > 0 else None,
        "overall_min_year": int(y_both.min()) if len(y_both) > 0 else None,
        "overall_max_year": int(y_both.max()) if len(y_both) > 0 else None,
        "missing_from_count": int(df["year_of_sampling_from"].isna().sum()),
        "missing_to_count": int(df["year_of_sampling_to"].isna().sum()),
    }

    # Small-n / uninformative flags across all tests
    small_n_flags = []
    for t in tests_final:
        if t["n"] < 5 or "UNINFORMATIVE" in t["notes"] or "NON_INTERPRETABLE" in t["notes"]:
            small_n_flags.append({"name": t["name"], "n": t["n"], "p_value": t["p_value"], "notes": t["notes"]})

    # BH-FDR family summary
    fam_summary = {
        "full_family": {
            "n_tests": int(len(fdr_df)),
            "n_sig_q_lt_005": int(fdr_df["sig_full_005"].sum()),
        },
        "by_family": {
            fam: {
                "n_tests": int((fdr_df["family"] == fam).sum()),
                "n_sig_q_full_lt_005": int(((fdr_df["family"] == fam) & fdr_df["sig_full_005"]).sum()),
                "n_sig_q_family_lt_005": int(((fdr_df["family"] == fam) & fdr_df["sig_family_005"]).sum()),
            }
            for fam in families
        },
        "loso_excluded_from_fdr": True,
    }

    design_block = {
        "node_id": "hyphae-2026-0004",
        "random_seed": RANDOM_SEED,
        "scope": "GlobalFungi v6 (commit fca9c87d), manipulated==NO, sample_type in (root, soil), genus_assigned_reads>=1000 (excl. all_other_fungal_sequences), >=5 samples per arm within paper_ID, >=1 exact coordinate shared by both arms for primary.",
        "arm_mapping": {"root": "sample_type == 'root'", "soil": "sample_type == 'soil' (topsoil not pooled)"},
        "richness_definition": "Genus richness rarefied to 1,000 genus-assigned reads (mean of 10 deterministic draws, counting unique non-incertae-sedis genera; sensitivity also excludes incertae sedis before rarefaction).",
        "aggregation_rule": "Within each study, median rarefied richness per exact (latitude, longitude) x arm; study contrast = median across shared coordinates of (root - soil).",
        "primary_test": "Two-sided Wilcoxon signed-rank test of study contrasts vs 0, with Hodges-Lehmann estimate and 5,000-resample bootstrap 95% CI.",
        "screening_disclosure_from_candidates_md": scr,
    }

    # Computed diagnostic checks
    unmatched_input = pd.read_csv(in_dir / "unmatched_genera_summary.csv")
    design_block["primary_studies_by_shared_coords"] = {
        "primary_studies": int(len(primary_df)),
        "fewer_than_5_shared_coords": int((primary_df["n_shared_coords"] < 5).sum()),
        "at_least_5_shared_coords": int((primary_df["n_shared_coords"] >= 5).sum()),
    }

    diagnostics = [
        {
            "name": "declared_design_and_screening_disclosure",
            "passed": bool(
                (cand_path.is_file()) and
                (cand["candidates_md_sha256"] == sha256_file(cand_path)) and
                (len(reconcile_checks) > 0 and all(a == b for a, b in reconcile_checks.values())) and
                (all(scr.get(k) is not None and math.isfinite(float(scr[k])) for k in ("rar1000_studies", "rar1000_n_negative", "rar1000_n_positive", "rar1000_median_diff"))) and
                (scr["rar1000_studies"] == len(primary_df) == tests_final[0]["n"]) and
                (0 <= scr["rar1000_n_negative"] + scr["rar1000_n_positive"] <= scr["rar1000_studies"]) and
                (tests_final[0]["name"] == "primary_wilcoxon_richness_diff_rar1000" and tests_final[0]["alternative"] == "two-sided") and
                (set(df["arm"].unique()) == {"root", "soil"})
            ),
            "detail": json.dumps(design_block, sort_keys=True),
            "value": scr["rar1000_median_diff"],
        },
        {
            "name": "candidates_reconciliation",
            "passed": bool(len(mismatches) == 0),
            "detail": json.dumps({"checks_live_vs_expected": reconcile_checks, "mismatches": mismatches}, sort_keys=True),
            "value": len(mismatches),
        },
        {
            "name": "primary_precision_and_mde",
            "passed": bool(res_primary["ci_half_width"] > 0 and res_primary["mde_80"] > 0),
            "detail": json.dumps(
                {
                    "n_studies": res_primary["n"],
                    "hl": res_primary["hl"],
                    "ci_low": res_primary["ci_low"],
                    "ci_high": res_primary["ci_high"],
                    "ci_half_width": res_primary["ci_half_width"],
                    "se_boot": res_primary["se_boot"],
                    "mde_80pct_alpha05_two_sided": res_primary["mde_80"],
                    "min_attainable_p": res_primary["min_attainable_p"],
                },
                sort_keys=True,
            ),
            "value": round(res_primary["mde_80"], 4),
        },
        {
            "name": "rarefaction_depth_survival_and_depth_gap",
            "passed": bool(live_rar2000_st == exp["rar2000_studies"] and live_rar5000_st == exp["rar5000_studies"]),
            "detail": json.dumps(
                {
                    "depth_1000": {"eligible_studies": live_n_studies, "primary_shared_studies": len(primary_df), "samples": live_n_samples},
                    "depth_2000": {"eligible_studies": live_rar2000_st, "primary_shared_studies": len(c2000_df), "samples": live_rar2000_sa, "studies_dropped_from_primary": len(primary_df) - len(c2000_df), "samples_dropped": live_n_samples - live_rar2000_sa},
                    "depth_5000": {"eligible_studies": live_rar5000_st, "primary_shared_studies": len(c5000_df), "samples": live_rar5000_sa, "studies_dropped_from_primary": len(primary_df) - len(c5000_df), "samples_dropped": live_n_samples - live_rar5000_sa},
                    "root_median_assigned_reads": float(df.loc[df["arm"] == "root", "genus_assigned_reads"].median()),
                    "soil_median_assigned_reads": float(df.loc[df["arm"] == "soil", "genus_assigned_reads"].median()),
                    "paired_depth_gap_n_neg": res_depth_gap["n_neg"],
                    "paired_depth_gap_n_pos": res_depth_gap["n_pos"],
                    "paired_depth_gap_p": res_depth_gap["p_value"],
                },
                sort_keys=True,
            ),
            "value": res_depth_gap["p_value"],
        },
        {
            "name": "effective_independent_units_coord_clustering",
            "passed": bool(res_c_001["n"] > 0),
            "detail": json.dumps(
                {
                    "primary_studies": len(primary_df),
                    "exact_coord_clusters": res_c_exact["n"],
                    "cross_paper_exact_coords": live_cross_paper_exact_coords,
                    "deg001_clusters_effective_units": res_c_001["n"],
                    "deg001_multi_study_clusters": n_merged_001,
                },
                sort_keys=True,
            ),
            "value": res_c_001["n"],
        },
        {
            "name": "overlap_with_nodes_0001_0003",
            "passed": bool(ov_sum["union_0001_0003_primary67"]["samples"] == exp["overlap_union67_samples"]),
            "detail": json.dumps(ov_sum, sort_keys=True),
            "value": ov_sum["union_0001_0003_primary67"]["samples"],
        },
        {
            "name": "host_mycorrhizal_type_coverage",
            "passed": bool(
                (host_cov["eligible_58_studies"]["total_samples"] == len(df)) and
                (host_cov["eligible_58_studies"]["total_studies"] == df["paper_ID"].nunique()) and
                (host_cov["primary_57_studies"]["total_samples"] == int(df["pass_primary_shared_coord"].sum())) and
                (host_cov["primary_57_studies"]["total_studies"] == len(primary_df)) and
                (host_cov["eligible_58_studies"]["non_missing_samples"] == int(_nonempty_dps(df["dominant_plant_species"]).sum())) and
                (host_cov["primary_57_studies"]["non_missing_samples"] == int(_nonempty_dps(df.loc[df["pass_primary_shared_coord"], "dominant_plant_species"]).sum())) and
                (all(0 <= h["studies_with_any_non_missing"] <= h["total_studies"] and 0 <= h["non_missing_samples"] <= h["total_samples"] and abs(h["sample_coverage_pct"] - 100.0 * h["non_missing_samples"] / h["total_samples"]) <= 0.005 + 1e-12 for h in (host_cov["eligible_58_studies"], host_cov["primary_57_studies"]))) and
                (host_cov["eligible_58_studies"]["studies_with_100pct_coverage"] <= host_cov["eligible_58_studies"]["studies_with_any_non_missing"])
            ),
            "detail": json.dumps(host_cov, sort_keys=True),
            "value": host_cov["eligible_58_studies"]["sample_coverage_pct"],
        },
        {
            "name": "guild_richness_loss_decomposition",
            "passed": bool(float(np.max(np.abs(df[[f"richness_rar1000_{g}" for g in GUILD_ORDER]].sum(axis=1) - df["richness_rar1000"]))) < 1e-9),
            "detail": json.dumps(
                {
                    "sample_level_max_additivity_error": float(np.max(np.abs(df[[f"richness_rar1000_{g}" for g in GUILD_ORDER]].sum(axis=1) - df["richness_rar1000"]))),
                    "note": "Guild rarefied richness sums exactly to total rarefied richness per sample; coordinate-level medians are non-linear so sum of guild coordinate-median diffs differs slightly from total coordinate-median diff.",
                    "total_mean_coord_diff": total_mean_diff_across_studies,
                    "sum_guild_mean_coord_diff": guild_mean_sum,
                    "total_hl_diff": total_hl_diff,
                    "sum_guild_hl_diff": guild_hl_sum,
                    "guilds": guild_summary_rows,
                },
                sort_keys=True,
            ),
            "value": round(guild_mean_sum, 4),
        },
        {
            "name": "fungaltraits_unmatched_genera",
            "passed": bool(
                (build_meta["cohort_matched_genera_count"] + build_meta["cohort_unmatched_genera_count"] == build_meta["cohort_total_genera_observed"]) and
                (len(unmatched_input) == build_meta["cohort_unmatched_genera_count"]) and
                (int(unmatched_input["total_reads"].sum()) == build_meta["cohort_unmatched_reads"]) and
                (build_meta["cohort_total_genus_reads"] == int(df["genus_assigned_reads"].sum()) > 0) and
                (build_meta["cohort_incertae_sedis_reads"] == int(df["incertae_sedis_reads"].sum())) and
                (math.isclose(build_meta["cohort_unmatched_read_fraction"], int(unmatched_input["total_reads"].sum()) / int(df["genus_assigned_reads"].sum()), abs_tol=1e-9)) and
                (math.isclose(build_meta["cohort_incertae_sedis_read_fraction"], int(df["incertae_sedis_reads"].sum()) / int(df["genus_assigned_reads"].sum()), abs_tol=1e-9)) and
                ([g["genus"] for g in build_meta["top_15_unmatched_genera"]] == unmatched_input["genus"].head(15).tolist())
            ),
            "detail": json.dumps(
                {
                    "cohort_total_genera": build_meta["cohort_total_genera_observed"],
                    "matched_genera": build_meta["cohort_matched_genera_count"],
                    "unmatched_genera": build_meta["cohort_unmatched_genera_count"],
                    "unmatched_read_fraction": build_meta["cohort_unmatched_read_fraction"],
                    "incertae_sedis_read_fraction": build_meta["cohort_incertae_sedis_read_fraction"],
                    "top_15_unmatched_genera": build_meta["top_15_unmatched_genera"],
                },
                sort_keys=True,
            ),
            "value": round(build_meta["cohort_unmatched_read_fraction"], 6),
        },
        {
            "name": "loso_sensitivity_summary",
            "passed": bool((loso_df["hl"] < 0).all() and (loso_df["p_value"] < 0.05).all()),
            "detail": json.dumps(
                {
                    "n_loso_runs": int(len(loso_df)),
                    "excluded_from_fdr": True,
                    "hl_min": float(loso_df["hl"].min()),
                    "hl_max": float(loso_df["hl"].max()),
                    "p_min": float(loso_df["p_value"].min()),
                    "p_max": float(loso_df["p_value"].max()),
                    "all_negative_and_p_lt_005": bool((loso_df["hl"] < 0).all() and (loso_df["p_value"] < 0.05).all()),
                },
                sort_keys=True,
            ),
            "value": float(loso_df["p_value"].max()),
        },
        {
            "name": "lmm_convergence_and_warnings",
            "passed": bool(fit_pair.converged),
            "detail": json.dumps(
                {
                    "converged": bool(fit_pair.converged),
                    "vcomp_mapped_by_exog_vc_names": vcomp_map,
                    "group_var_cluster_001deg": (float(fit_pair.cov_re.iloc[0, 0]) if fit_pair.cov_re.shape[0] > 0 else 0.0),
                    "resid_var": float(fit_pair.scale),
                    "warnings": lmm_warnings,
                },
                sort_keys=True,
            ),
            "value": len(lmm_warnings),
        },
        {
            "name": "missingness_and_metadata_coverage",
            "passed": bool(missingness["latitude"]["missing_count"] == 0 and missingness["longitude"]["missing_count"] == 0),
            "detail": json.dumps(missingness, sort_keys=True),
            "value": missingness["soilgrids_ph_0_5cm"]["missing_count"],
        },
        {
            "name": "geographic_share_continent_counts",
            "passed": bool(
                (sum(cont_samples.values()) == len(df) > 0) and
                (sum(cont_studies.values()) == len(primary_df) > 0) and
                (set(primary_df["dominant_continent"].astype(str)) == set(cont_studies)) and
                (all(cont_studies[c] <= int(df.loc[df["paper_ID"].isin(set(primary_df["paper_ID"])), ["paper_ID", "continent"]].drop_duplicates()["continent"].astype(str).eq(c).sum()) for c in cont_studies)) and
                (multi_cont_studies == sum(1 for _, g in df.groupby("paper_ID") if len(set(g["continent"].dropna())) > 1)) and
                (0 <= multi_cont_studies <= live_n_studies)
            ),
            "detail": json.dumps(
                {
                    "rule": "Sample counts from GlobalFungi continent column; study counts assign each primary study to its modal continent (multi-continent studies count reported separately).",
                    "sample_counts_by_continent": cont_samples,
                    "primary_study_counts_by_modal_continent": cont_studies,
                    "multi_continent_studies_in_eligible": multi_cont_studies,
                },
                sort_keys=True,
            ),
            "value": len(cont_samples),
        },
        {
            "name": "sampling_year_span",
            "passed": bool(year_span["overall_min_year"] is not None),
            "detail": json.dumps(year_span, sort_keys=True),
            "value": f"{year_span['overall_min_year']}-{year_span['overall_max_year']}",
        },
        {
            "name": "min_attainable_p_and_small_study_flags",
            "passed": bool(
                (len({f["name"] for f in small_n_flags}) == len(small_n_flags)) and
                ({f["name"] for f in small_n_flags} == set(fdr_df.loc[fdr_df["n"] < 5, "name"]) | {t["name"] for t in tests_final if "UNINFORMATIVE" in t["notes"] or "NON_INTERPRETABLE" in t["notes"]}) and
                (all(bool((t["n"] < 5) == ("SMALL_N_LT_5" in t["notes"])) for t in tests_final)) and
                (all(0 <= float(m.group(1)) <= 1 and float(m.group(1)) <= t["p_value"] + 1e-3 and ((float(m.group(1)) > 0.05) == ("UNINFORMATIVE_MIN_P_GT_005" in t["notes"])) for t in tests_final for m in re.finditer(r"min_attainable_p=([0-9.eE+-]+)", t["notes"]))) and
                (sum(1 for t in tests_final if "min_attainable_p=" in t["notes"]) == int(fdr_df["method"].isin(["exact", "approx_tie_correction_continuity_correction"]).sum()))
            ),
            "detail": json.dumps({"flagged_tests": small_n_flags, "count": len(small_n_flags)}, sort_keys=True),
            "value": len(small_n_flags),
        },
        {
            "name": "bh_fdr_family_summary",
            "passed": bool(
                (list(fdr_df["name"]) == [t["name"] for t in tests_final]) and
                (fdr_df[["q_full", "q_family"]].apply(lambda col: col.between(0, 1).all()).all()) and
                ((fdr_df["q_full"] + 1e-12 >= fdr_df["p_value"]).all()) and
                ((fdr_df["q_family"] + 1e-12 >= fdr_df["p_value"]).all()) and
                (fam_summary["full_family"]["n_tests"] == sum(v["n_tests"] for v in fam_summary["by_family"].values()) == len(tests_final)) and
                (fam_summary["full_family"]["n_sig_q_lt_005"] == sum(v["n_sig_q_full_lt_005"] for v in fam_summary["by_family"].values()) == int((fdr_df["q_full"] < 0.05).sum())) and
                (all(v["n_sig_q_family_lt_005"] == int(((fdr_df["family"] == f) & (fdr_df["q_family"] < 0.05)).sum()) for f, v in fam_summary["by_family"].items())) and
                (not any(str(nm).startswith("loso") for nm in fdr_df["name"]))
            ),
            "detail": json.dumps(fam_summary, sort_keys=True),
            "value": fam_summary["full_family"]["n_sig_q_lt_005"],
        },
        {
            "name": "raw_input_sha256s",
            "passed": bool(
                (set(build_meta["raw_sha256s"]) == {"GlobalFungi_6_sample_metadata.txt.gz", "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz", "FungalTraits_1.2.csv", "CHELSA_bio1_1981-2010_V.2.1.tif", "CHELSA_bio12_1981-2010_V.2.1.tif", "phh2o_0-5cm_mean.vrt", "CANDIDATES.md"}) and
                (all(isinstance(h, str) and re.fullmatch(r"[0-9a-f]{64}", h) is not None for h in build_meta["raw_sha256s"].values())) and
                (build_meta["raw_sha256s"].get("CANDIDATES.md") == sha256_file(cand_path))
            ),
            "detail": json.dumps(build_meta["raw_sha256s"], sort_keys=True),
            "value": len(build_meta["raw_sha256s"]),
        },
        {
            "name": "runtime_package_versions",
            "passed": bool(
                (all(isinstance(v, str) and v not in ("", "unknown") for v in (sys.version, platform.python_version(), np.__version__, pd.__version__, pyarrow.__version__, scipy.__version__, statsmodels.__version__))) and
                (all(importlib.metadata.version(k) == mod.__version__ for k, mod in (("numpy", np), ("pandas", pd), ("pyarrow", pyarrow), ("scipy", scipy), ("statsmodels", statsmodels)))) and
                (bool(importlib.metadata.version("jsonschema").strip()) and importlib.metadata.version("jsonschema") not in ("unknown",))
            ),
            "detail": json.dumps(
                {
                    "python": platform.python_version(),
                    "packages_used": {
                        "numpy": np.__version__,
                        "pandas": pd.__version__,
                        "pyarrow": pyarrow.__version__,
                        "scipy": scipy.__version__,
                        "statsmodels": statsmodels.__version__,
                        "jsonschema": importlib.metadata.version("jsonschema"),
                    },
                },
                sort_keys=True,
            ),
            "value": platform.python_version(),
        },
    ]

    stats_obj = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "primary_wilcoxon_richness_diff_rar1000",
        "tests": tests_final,
        "diagnostics": diagnostics,
    }

    # Validate against schema/stats.schema.json BEFORE writing (fail-loud!)
    if not schema_path.is_file():
        raise SystemExit(f"ERROR: stats schema not found at {schema_path}")
    schema_obj = json.loads(schema_path.read_text(encoding="utf-8"))
    errs = list(jsonschema.Draft202012Validator(schema_obj).iter_errors(stats_obj))
    if errs:
        msgs = "; ".join(f"{list(e.path)}: {e.message}" for e in errs[:5])
        raise SystemExit(f"ERROR: stats.json failed schema validation ({len(errs)} errors): {msgs}")

    stats_out = out_dir / "stats.json"
    stats_out.write_text(json.dumps(stats_obj, indent=2) + "\n", encoding="utf-8")
    print(f"Done. Wrote {stats_out} ({len(tests_final)} tests, {len(diagnostics)} diagnostics, 0 schema errors).")


if __name__ == "__main__":
    main()
