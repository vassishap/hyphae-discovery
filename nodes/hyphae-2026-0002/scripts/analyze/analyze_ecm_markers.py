#!/usr/bin/env python3
"""Statistical analysis for Hyphae Node hyphae-2026-0002.

Tests whether ectomycorrhizal (ECM) fungal read share differs between ITS2 and
ITS1 within the same unmanipulated forest-soil samples in GlobalFungi v6, and
whether the magnitude of the difference varies by sequencing platform or PCR
primers.

Pre-registered primary test: study-level paired Wilcoxon signed-rank test on
per-study median (ECM_share_ITS2 - ECM_share_ITS1) across studies with >= 5
paired samples, with Hodges-Lehmann pseudomedian and bootstrap 95% CI.
The all-studies (n >= 1) version is also reported.

Reads only data/input/ (plus nodes/hyphae-2026-0001/data/input/ for the
cross-node overlap diagnostic) without modifying any input, and writes
data/output/ tables and data/output/stats.json conforming strictly to
schema/stats.schema.json. Zero hard-coded estimates or counts.
Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.mixed_linear_model import MixedLM

# Design constants (no hard-coded statistics or counts)
RANDOM_SEED = 20260002
BOOTSTRAP_N = 10000
CI_LEVEL = 0.95
PRIMARY_MIN_STUDY_N = 5
DEFAULT_LOGIT_EPS = 1e-4
LOGIT_EPS_GRID = (1e-5, 1e-4, 1e-3)
TOP_K_ECM_GENERA = 5
MIN_STRATUM_STUDIES = 4
MIN_INTERPRETABLE_LEVEL_STUDIES = 3


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def logit_clip(p: np.ndarray, eps: float) -> np.ndarray:
    c = np.clip(np.asarray(p, dtype=np.float64), eps, 1.0 - eps)
    return np.log(c / (1.0 - c))


def hodges_lehmann(x: np.ndarray) -> float:
    arr = np.asarray(x, dtype=np.float64)
    n = len(arr)
    if n == 0:
        return float("nan")
    i_idx, j_idx = np.triu_indices(n)
    walsh = 0.5 * (arr[i_idx] + arr[j_idx])
    return float(np.median(walsh))


def bootstrap_hl_ci(x: np.ndarray, seed: int, n_boot: int = BOOTSTRAP_N, level: float = CI_LEVEL) -> tuple[float, float]:
    arr = np.asarray(x, dtype=np.float64)
    n = len(arr)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    samples = arr[idx]
    i_idx, j_idx = np.triu_indices(n)
    hls = np.empty(n_boot, dtype=np.float64)
    chunk = 1000
    for start in range(0, n_boot, chunk):
        end = min(start + chunk, n_boot)
        sub = samples[start:end]
        walsh = 0.5 * (sub[:, i_idx] + sub[:, j_idx])
        hls[start:end] = np.median(walsh, axis=1)
    alpha = 1.0 - level
    lo, hi = np.quantile(hls, [alpha / 2.0, 1.0 - alpha / 2.0])
    return float(lo), float(hi)


def paired_wilcoxon_test(
    diffs: np.ndarray,
    seed: int,
    name: str,
    hypothesis: str,
    metric: str,
    extra_note: str = "",
) -> dict[str, Any]:
    arr = np.asarray(diffs, dtype=np.float64)
    arr = arr[~np.isnan(arr)]
    n = int(len(arr))
    hl = hodges_lehmann(arr)
    ci_lo, ci_hi = bootstrap_hl_ci(arr, seed=seed)
    n_pos = int((arr > 0).sum())
    n_neg = int((arr < 0).sum())
    n_zero = int((arr == 0).sum())
    if n_pos + n_neg == 0:
        w_stat, p_val = 0.0, 1.0
    else:
        res = stats.wilcoxon(arr, alternative="two-sided", method="auto")
        w_stat = float(res.statistic)
        p_val = float(res.pvalue)
    med = float(np.median(arr))
    mean = float(np.mean(arr))
    note = (
        f"Two-sided Wilcoxon signed-rank W={w_stat:.4g}; median_diff={med:.6f}, "
        f"mean_diff={mean:.6f}, positive={n_pos}/{n} (neg={n_neg}, zero={n_zero}); "
        f"bootstrap 95% CI ({BOOTSTRAP_N} resamples, seed={seed})."
    )
    if extra_note:
        note = f"{note} {extra_note}"
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": hl,
        "effect_size_metric": metric,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "ci_level": CI_LEVEL,
        "p_value": p_val,
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def paired_one_sample_ttest(
    vals: np.ndarray,
    name: str,
    hypothesis: str,
    metric: str,
    extra_note: str = "",
) -> dict[str, Any]:
    arr = np.asarray(vals, dtype=np.float64)
    arr = arr[~np.isnan(arr)]
    n = int(len(arr))
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    se = sd / math.sqrt(n)
    t_res = stats.ttest_1samp(arr, 0.0, alternative="two-sided")
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    ci_lo = mean - t_crit * se
    ci_hi = mean + t_crit * se
    note = (
        f"Two-sided one-sample t-test t={float(t_res.statistic):.4f} (df={n - 1}), "
        f"SE={se:.6f}, SD={sd:.6f}, exp(mean)={math.exp(mean):.4f} "
        f"(multiplicative change on logit-share scale)."
    )
    if extra_note:
        note = f"{note} {extra_note}"
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": mean,
        "effect_size_metric": metric,
        "ci_low": float(ci_lo),
        "ci_high": float(ci_hi),
        "ci_level": CI_LEVEL,
        "p_value": float(t_res.pvalue),
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def fit_nested_lmm(
    df: pd.DataFrame,
    y_col: str,
    group_col: str,
    vc_col: str,
    formula_rhs: str = "1",
) -> dict[str, Any]:
    """Fit statsmodels MixedLM (REML) with group random intercept + nested vc_col."""
    d = df.copy()
    d["_vc_nested"] = d[group_col].astype(str) + "__" + d[vc_col].astype(str)
    vc_formula = {"coord_001": "0 + C(_vc_nested)"}
    formula = f"{y_col} ~ {formula_rhs}"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mod = MixedLM.from_formula(formula, groups=group_col, re_formula="1", vc_formula=vc_formula, data=d)
        fit = None
        used_method = "lbfgs"
        for method in ("lbfgs", "powell", "nm"):
            try:
                cand = mod.fit(reml=True, method=method, maxiter=500)
                if cand.converged and np.all(np.isfinite(cand.bse_fe)):
                    fit = cand
                    used_method = method
                    break
                if fit is None:
                    fit = cand
                    used_method = method
            except Exception:
                continue
    if fit is None:
        raise RuntimeError(f"MixedLM failed for formula={formula}")

    resid = np.asarray(fit.resid, dtype=np.float64)
    kurt = float(stats.kurtosis(resid, fisher=True))
    skew = float(stats.skew(resid))
    tau2_group = float(fit.cov_re.iloc[0, 0])
    tau2_vc = float(fit.vcomp[0]) if len(fit.vcomp) > 0 else 0.0
    sigma2_resid = float(fit.scale)

    fe_rows = []
    conf = fit.conf_int()
    for term in fit.fe_params.index:
        b = float(fit.fe_params[term])
        se = float(fit.bse_fe[term])
        lo = float(conf.loc[term, 0])
        hi = float(conf.loc[term, 1])
        p = float(fit.pvalues[term])
        fe_rows.append(
            {
                "term": term,
                "beta": b,
                "se": se,
                "ci_low": lo,
                "ci_high": hi,
                "p_value": p,
                "exp_beta": float(math.exp(b)) if abs(b) < 50 else float("nan"),
            }
        )

    return {
        "fit": fit,
        "converged": bool(fit.converged),
        "optimizer": used_method,
        "n_obs": int(len(d)),
        "n_groups": int(d[group_col].nunique()),
        "n_vc_clusters": int(d["_vc_nested"].nunique()),
        "tau2_group": tau2_group,
        "tau_group": math.sqrt(max(tau2_group, 0.0)),
        "tau2_vc": tau2_vc,
        "sigma2_resid": sigma2_resid,
        "resid_excess_kurtosis": kurt,
        "resid_skewness": skew,
        "fe_rows": fe_rows,
    }


def wald_moderator_test(fit_obj: Any, prefix: str) -> dict[str, Any]:
    fe_names = list(fit_obj.fe_params.index)
    idx = [i for i, name in enumerate(fe_names) if name.startswith(prefix)]
    if not idx:
        raise ValueError(f"No terms found matching prefix {prefix} in {fe_names}")
    r_mat = np.zeros((len(idx), len(fe_names)), dtype=np.float64)
    for row_i, col_i in enumerate(idx):
        r_mat[row_i, col_i] = 1.0
    k_fe = len(fe_names)
    cov_fe = np.asarray(fit_obj.cov_params())[:k_fe, :k_fe]
    beta_fe = np.asarray(fit_obj.fe_params, dtype=np.float64)
    rb = r_mat @ beta_fe
    rcov = r_mat @ cov_fe @ r_mat.T
    chi2_val = float(rb.T @ np.linalg.pinv(rcov) @ rb)
    df_val = int(len(idx))
    p_val = float(stats.chi2.sf(chi2_val, df=df_val))
    return {"chi2": chi2_val, "df": df_val, "p_value": p_val, "terms": [fe_names[i] for i in idx]}


def dersimonian_laird_meta(yi: np.ndarray, vi: np.ndarray) -> dict[str, Any]:
    yi = np.asarray(yi, dtype=np.float64)
    vi = np.asarray(vi, dtype=np.float64)
    k = int(len(yi))
    wi = 1.0 / vi
    theta_fe = float(np.sum(wi * yi) / np.sum(wi))
    q_stat = float(np.sum(wi * (yi - theta_fe) ** 2))
    df = k - 1
    p_q = float(stats.chi2.sf(q_stat, df=df)) if df > 0 else 1.0
    c_val = float(np.sum(wi) - np.sum(wi ** 2) / np.sum(wi))
    tau2 = max(0.0, (q_stat - df) / c_val) if c_val > 0 else 0.0
    w_re = 1.0 / (vi + tau2)
    theta_re = float(np.sum(w_re * yi) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_val = theta_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_val)))
    ci_lo = theta_re - 1.959963984540054 * se_re
    ci_hi = theta_re + 1.959963984540054 * se_re
    i2 = max(0.0, (q_stat - df) / q_stat * 100.0) if q_stat > 0 else 0.0
    t_pi = float(stats.t.ppf(0.975, df=max(k - 2, 1)))
    pi_half = t_pi * math.sqrt(se_re ** 2 + tau2)
    return {
        "k": k,
        "beta": theta_re,
        "se": se_re,
        "ci_low": float(ci_lo),
        "ci_high": float(ci_hi),
        "z": float(z_val),
        "p_value": p_re,
        "tau2": float(tau2),
        "tau": float(math.sqrt(tau2)),
        "Q": q_stat,
        "Q_df": df,
        "Q_p": p_q,
        "I2_pct": float(i2),
        "pi_low": float(theta_re - pi_half),
        "pi_high": float(theta_re + pi_half),
        "theta_fe": theta_fe,
    }


def bh_fdr(p_values: list[float]) -> list[float]:
    m = len(p_values)
    order = np.argsort(p_values)
    ranked_p = np.asarray(p_values, dtype=np.float64)[order]
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        rank = i + 1
        val = min(prev, ranked_p[i] * m / rank)
        q[i] = val
        prev = val
    out = np.empty(m, dtype=np.float64)
    out[order] = np.clip(q, 0.0, 1.0)
    return [float(v) for v in out]


def build_connected_components(df: pd.DataFrame) -> tuple[set[str], dict[str, str], list[list[str]]]:
    c_papers = df.groupby("coord_exact")["paper_ID"].nunique()
    shared_coords = set(c_papers[c_papers > 1].index)
    adj: dict[str, set[str]] = defaultdict(set)
    for _, grp in df[df["coord_exact"].isin(shared_coords)].groupby("coord_exact"):
        ps = sorted(grp["paper_ID"].unique())
        for a in ps:
            for b in ps:
                if a != b:
                    adj[a].add(b)
    visited: set[str] = set()
    comps: list[list[str]] = []
    for p in sorted(df["paper_ID"].unique()):
        if p in visited:
            continue
        comp = []
        stack = [p]
        while stack:
            x = stack.pop()
            if x in visited:
                continue
            visited.add(x)
            comp.append(x)
            stack.extend(adj[x] - visited)
        comps.append(sorted(comp))
    paper_to_cluster: dict[str, str] = {}
    for comp in comps:
        cname = comp[0] if len(comp) == 1 else f"CLUSTER_{comp[0]}_plus_{len(comp) - 1}"
        for p in comp:
            paper_to_cluster[p] = cname
    return shared_coords, paper_to_cluster, comps


def format_level_counts(df: pd.DataFrame, col: str) -> tuple[str, list[str]]:
    parts = []
    low_levels = []
    for lvl, grp in df.groupby(col, sort=True):
        n_st = int(grp["paper_ID"].nunique())
        n_sa = int(len(grp))
        parts.append(f"{lvl}: {n_st} studies ({n_sa} samples)")
        if n_st < MIN_INTERPRETABLE_LEVEL_STUDIES:
            low_levels.append(f"{lvl} ({n_st} study/studies, {n_sa} samples)")
    return "; ".join(parts), low_levels


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze ITS1 vs ITS2 ECM share for hyphae-2026-0002")
    parser.add_argument("--node-dir", default="nodes/hyphae-2026-0002")
    args = parser.parse_args()

    node_dir = Path(args.node_dir)
    in_dir = node_dir / "data" / "input"
    out_dir = node_dir / "data" / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    samples = pd.read_parquet(in_dir / "paired_its1_its2_forest_samples.parquet")
    genera = pd.read_parquet(in_dir / "paired_ecm_genera.parquet")
    filtering = pd.read_parquet(in_dir / "cohort_filtering_summary.parquet")
    input_schema = json.loads((in_dir / "schema.json").read_text(encoding="utf-8"))

    samples = samples.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    n_samples = int(len(samples))
    n_studies = int(samples["paper_ID"].nunique())

    samples["logit_diff_ecm_primary"] = (
        logit_clip(samples["ecm_primary_share_its2"], DEFAULT_LOGIT_EPS)
        - logit_clip(samples["ecm_primary_share_its1"], DEFAULT_LOGIT_EPS)
    )
    samples["logit_diff_rarefied_1000"] = (
        logit_clip(samples["rarefied_ecm_primary_share_1000_its2"], DEFAULT_LOGIT_EPS)
        - logit_clip(samples["rarefied_ecm_primary_share_1000_its1"], DEFAULT_LOGIT_EPS)
    )
    samples["depth_diff_its2_minus_its1"] = (
        samples["genus_assigned_reads_its2"] - samples["genus_assigned_reads_its1"]
    )

    # Study-level summary table & cohort metadata CSV
    study_rows = []
    for pid, grp in samples.groupby("paper_ID", sort=True):
        plats = sorted(grp["sequencing_platform"].dropna().unique().tolist())
        prims = sorted(grp["PCR_primers"].dropna().unique().tolist())
        regs = sorted(grp["barcoding_region"].dropna().unique().tolist())
        stypes = sorted(grp["sample_type"].dropna().unique().tolist())
        conts = sorted([c for c in grp["continent"].dropna().unique().tolist() if c])
        ctrys = sorted([c for c in grp["country"].dropna().unique().tolist() if c])
        n_g = int(len(grp))
        y_vals = grp["logit_diff_ecm_primary"].to_numpy(dtype=np.float64)
        mean_y = float(np.mean(y_vals))
        sd_y = float(np.std(y_vals, ddof=1)) if n_g >= 2 else float("nan")
        se_y = float(sd_y / math.sqrt(n_g)) if n_g >= 2 else float("nan")
        study_rows.append(
            {
                "paper_ID": pid,
                "n_samples": n_g,
                "qualifies_primary_min5": n_g >= PRIMARY_MIN_STUDY_N,
                "barcoding_region": "|".join(regs),
                "n_regions": len(regs),
                "sequencing_platform": "|".join(plats),
                "platform_constant": len(plats) == 1,
                "PCR_primers": "|".join(prims),
                "primers_constant": len(prims) == 1,
                "sample_types": "|".join(stypes),
                "continents": "|".join(conts),
                "n_continents": len(conts),
                "countries": "|".join(ctrys),
                "n_countries": len(ctrys),
                "median_reads_its1": float(np.median(grp["genus_assigned_reads_its1"])),
                "median_reads_its2": float(np.median(grp["genus_assigned_reads_its2"])),
                "median_log_depth_ratio": float(np.median(grp["log_depth_ratio_its2_its1"])),
                "median_ecm_share_its1": float(np.median(grp["ecm_primary_share_its1"])),
                "median_ecm_share_its2": float(np.median(grp["ecm_primary_share_its2"])),
                "median_diff_ecm_primary_share": float(np.median(grp["diff_ecm_primary_share"])),
                "mean_diff_ecm_primary_share": float(np.mean(grp["diff_ecm_primary_share"])),
                "median_diff_rarefied_1000": float(np.median(grp["diff_rarefied_ecm_primary_share_1000"])),
                "median_diff_ecm_alt_share": float(np.median(grp["diff_ecm_alt_share"])),
                "median_diff_rarefied_alt_1000": float(np.median(grp["diff_rarefied_ecm_alt_share_1000"])),
                "median_diff_ecm_richness": float(np.median(grp["diff_ecm_primary_richness"])),
                "median_diff_rarefied_ecm_richness_1000": float(np.median(grp["diff_rarefied_ecm_primary_richness_1000"])),
                "median_diff_ecm_genus_prop": float(np.median(grp["diff_ecm_primary_genus_prop"])),
                "median_diff_rarefied_ecm_genus_prop_1000": float(np.median(grp["diff_rarefied_ecm_primary_genus_prop_1000"])),
                "median_depth_diff": float(np.median(grp["depth_diff_its2_minus_its1"])),
                "mean_logit_diff": mean_y,
                "sd_logit_diff": sd_y,
                "se_logit_diff": se_y,
                "mean_logit_diff_rarefied_1000": float(np.mean(grp["logit_diff_rarefied_1000"])),
            }
        )

    study_df = pd.DataFrame(study_rows).sort_values("paper_ID").reset_index(drop=True)
    study_df.to_parquet(out_dir / "study_paired_contrasts.parquet", index=False, engine="pyarrow", compression="snappy")

    study_min5 = study_df[study_df["n_samples"] >= PRIMARY_MIN_STUDY_N].copy()
    n_studies_min5 = int(len(study_min5))
    n_samples_min5 = int(study_min5["n_samples"].sum())
    excl_min5 = study_df[study_df["n_samples"] < PRIMARY_MIN_STUDY_N][["paper_ID", "n_samples"]].to_dict("records")
    excl_min5_str = ", ".join(f"{r['paper_ID']} (n={r['n_samples']})" for r in excl_min5)

    meta_cols = [
        "paper_ID",
        "n_samples",
        "qualifies_primary_min5",
        "barcoding_region",
        "sequencing_platform",
        "platform_constant",
        "PCR_primers",
        "primers_constant",
        "sample_types",
        "continents",
        "countries",
        "median_reads_its1",
        "median_reads_its2",
        "median_ecm_share_its1",
        "median_ecm_share_its2",
        "median_diff_ecm_primary_share",
        "mean_logit_diff",
    ]
    study_df[meta_cols].to_csv(out_dir / "study_cohort_metadata.csv", index=False)

    tests: list[dict[str, Any]] = []
    diagnostics: list[dict[str, Any]] = []
    seed_counter = RANDOM_SEED

    def next_seed() -> int:
        nonlocal seed_counter
        seed_counter += 1
        return seed_counter

    # =========================================================================
    # 1. PRIMARY ANALYSIS (PRE-REGISTERED: studies with >= 5 samples) + ALL-25
    # =========================================================================
    primary_name = "primary_study_paired_wilcoxon_ecm_share_min5"
    primary_test = paired_wilcoxon_test(
        study_min5["median_diff_ecm_primary_share"].to_numpy(),
        seed=next_seed(),
        name=primary_name,
        hypothesis=(
            f"Pre-registered primary test: across unmanipulated forest-soil studies with >= {PRIMARY_MIN_STUDY_N} "
            "paired ITS1/ITS2 samples, the study-median within-sample difference in primary ECM read share "
            "(ITS2 minus ITS1) differs from zero."
        ),
        metric="hodges_lehmann_pseudomedian_diff_proportion",
        extra_note=(
            f"Pre-registered primary analysis across {n_studies_min5} studies ({n_samples_min5} samples; "
            f"excluded n<{PRIMARY_MIN_STUDY_N}: {excl_min5_str}). "
            f"Median study-median ITS1 ECM share={float(np.median(study_min5['median_ecm_share_its1'])):.4f}, "
            f"ITS2 ECM share={float(np.median(study_min5['median_ecm_share_its2'])):.4f}."
        ),
    )
    tests.append(primary_test)

    # All-25-studies version
    tests.append(
        paired_wilcoxon_test(
            study_df["median_diff_ecm_primary_share"].to_numpy(),
            seed=next_seed(),
            name="sensitivity_all_studies_paired_wilcoxon_ecm_share",
            hypothesis=(
                "Across all qualifying unmanipulated forest-soil studies (including n<5 studies), "
                "the study-median within-sample primary ECM read share difference (ITS2 minus ITS1) differs from zero."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"All {n_studies} studies ({n_samples} paired samples). "
                f"Median study-median ITS1 ECM share={float(np.median(study_df['median_ecm_share_its1'])):.4f}, "
                f"ITS2 ECM share={float(np.median(study_df['median_ecm_share_its2'])):.4f}."
            ),
        )
    )

    # Companion study-level paired logit t-tests (min5 and all-25)
    tests.append(
        paired_one_sample_ttest(
            study_min5["mean_logit_diff"].to_numpy(),
            name="secondary_study_paired_logit_ttest_min5",
            hypothesis=(
                f"Across studies with >= {PRIMARY_MIN_STUDY_N} samples, the study-mean within-sample "
                "logit difference in primary ECM share (ITS2 minus ITS1, eps=1e-4) differs from zero."
            ),
            metric="mean_study_logit_diff_its2_minus_its1",
            extra_note=f"Unweighted across {n_studies_min5} studies ({n_samples_min5} samples); eps={DEFAULT_LOGIT_EPS}.",
        )
    )
    tests.append(
        paired_one_sample_ttest(
            study_df["mean_logit_diff"].to_numpy(),
            name="secondary_study_paired_logit_ttest_all",
            hypothesis=(
                "Across all qualifying studies, the study-mean within-sample logit difference in "
                "primary ECM share (ITS2 minus ITS1, eps=1e-4) differs from zero."
            ),
            metric="mean_study_logit_diff_its2_minus_its1",
            extra_note=f"Unweighted across {n_studies} studies ({n_samples} samples); eps={DEFAULT_LOGIT_EPS}.",
        )
    )

    # =========================================================================
    # 2. SECONDARY: SAMPLE-LEVEL LMMs + TWO-STAGE RANDOM-EFFECTS META-ANALYSIS
    # =========================================================================
    lmm_all_fe_rows: list[dict[str, Any]] = []

    lmm_unadj = fit_nested_lmm(samples, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1")
    for r in lmm_unadj["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_unadjusted", **r})
    b0 = lmm_unadj["fe_rows"][0]
    t_pi_lmm = float(stats.t.ppf(0.975, df=max(lmm_unadj["n_groups"] - 2, 1)))
    pi_half_lmm = t_pi_lmm * math.sqrt(b0["se"] ** 2 + lmm_unadj["tau2_group"])
    tests.append(
        {
            "name": "secondary_lmm_logit_diff_unadjusted",
            "hypothesis": (
                "In a sample-level linear mixed model with paper_ID random intercept and nested "
                "0.01-degree coordinate-cluster variance component, the within-sample logit "
                "difference in primary ECM share (ITS2 minus ITS1) differs from zero."
            ),
            "effect_size": b0["beta"],
            "effect_size_metric": "lmm_fixed_intercept_logit_diff",
            "ci_low": b0["ci_low"],
            "ci_high": b0["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": b0["p_value"],
            "n": lmm_unadj["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_unadj['optimizer']}, converged={lmm_unadj['converged']}); "
                f"SE={b0['se']:.6f}, exp(beta)={b0['exp_beta']:.4f} (multiplicative change on logit-share scale); "
                f"groups={lmm_unadj['n_groups']} studies, nested_0.01deg_clusters={lmm_unadj['n_vc_clusters']}; "
                f"tau2_study={lmm_unadj['tau2_group']:.4f} (tau={lmm_unadj['tau_group']:.4f}), "
                f"tau2_coord001={lmm_unadj['tau2_vc']:.4f}, sigma2_resid={lmm_unadj['sigma2_resid']:.4f}, "
                f"95% PI=[{b0['beta'] - pi_half_lmm:.4f}, {b0['beta'] + pi_half_lmm:.4f}], "
                f"resid_excess_kurtosis={lmm_unadj['resid_excess_kurtosis']:.3f}."
            ),
        }
    )

    # Two-stage random-effects meta-analysis (DerSimonian-Laird)
    meta_elig_mask = (study_df["n_samples"] >= 2) & (study_df["se_logit_diff"] > 0)
    meta_excl_df = study_df[~meta_elig_mask][["paper_ID", "n_samples", "se_logit_diff"]].copy()
    meta_excl = []
    for r in meta_excl_df.itertuples(index=False):
        reason = "n<2" if r.n_samples < 2 else "zero within-study SD (all paired logit diffs identical)"
        meta_excl.append({"paper_ID": r.paper_ID, "n_samples": int(r.n_samples), "reason": reason})
    meta_elig = study_df[meta_elig_mask].copy()
    meta_elig["var_logit_diff"] = meta_elig["se_logit_diff"] ** 2
    dl = dersimonian_laird_meta(meta_elig["mean_logit_diff"].to_numpy(), meta_elig["var_logit_diff"].to_numpy())
    meta_elig["weight_re"] = 1.0 / (meta_elig["var_logit_diff"] + dl["tau2"])
    meta_elig["weight_re_pct"] = 100.0 * meta_elig["weight_re"] / meta_elig["weight_re"].sum()
    meta_elig[
        [
            "paper_ID",
            "n_samples",
            "sequencing_platform",
            "PCR_primers",
            "mean_logit_diff",
            "sd_logit_diff",
            "se_logit_diff",
            "var_logit_diff",
            "weight_re_pct",
        ]
    ].to_csv(out_dir / "two_stage_meta_studies.csv", index=False)

    excl_desc = "; ".join(f"{r['paper_ID']} (n={r['n_samples']}, {r['reason']})" for r in meta_excl) if meta_excl else "none"
    tests.append(
        {
            "name": "secondary_two_stage_meta_dl_logit_diff",
            "hypothesis": (
                "In a two-stage DerSimonian-Laird random-effects meta-analysis of within-study "
                "mean logit differences (ITS2 minus ITS1), the pooled effect differs from zero."
            ),
            "effect_size": dl["beta"],
            "effect_size_metric": "pooled_logit_diff_dl_random_effects",
            "ci_low": dl["ci_low"],
            "ci_high": dl["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": dl["p_value"],
            "n": dl["k"],
            "alternative": "two-sided",
            "notes": (
                f"DerSimonian-Laird RE meta-analysis across k={dl['k']} studies (excluded {len(meta_excl)}: {excl_desc}); "
                f"SE={dl['se']:.6f}, z={dl['z']:.4f}, tau2={dl['tau2']:.4f} (tau={dl['tau']:.4f}), "
                f"I2={dl['I2_pct']:.1f}%, Cochran Q={dl['Q']:.2f} (df={dl['Q_df']}, p={dl['Q_p']:.3e}), "
                f"95% PI=[{dl['pi_low']:.4f}, {dl['pi_high']:.4f}]."
            ),
        }
    )

    # =========================================================================
    # 3(a). EQUAL-DEPTH HYPERGEOMETRIC RAREFACTION (1,000 READS/MARKER) ON PRIMARY
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_1000"].to_numpy(),
            seed=next_seed(),
            name="check_a_rarefied_1000_ecm_share_wilcoxon_min5",
            hypothesis=(
                f"After equal-depth hypergeometric rarefaction to 1,000 reads per marker, "
                f"study-median primary ECM share difference differs from zero (studies with >= {PRIMARY_MIN_STUDY_N} samples)."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Rarefied 1,000 reads/marker (seed={RANDOM_SEED}); 0 samples dropped ({n_studies_min5} studies, {n_samples_min5} samples).",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_df["median_diff_rarefied_1000"].to_numpy(),
            seed=next_seed(),
            name="check_a_rarefied_1000_ecm_share_wilcoxon_all",
            hypothesis=(
                "After equal-depth 1,000-read rarefaction per marker, study-median primary ECM "
                "share difference differs from zero across all qualifying studies."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Rarefied 1,000 reads/marker (seed={RANDOM_SEED}); all {n_studies} studies ({n_samples} samples).",
        )
    )
    tests.append(
        paired_one_sample_ttest(
            study_min5["mean_logit_diff_rarefied_1000"].to_numpy(),
            name="check_a_rarefied_1000_ecm_share_logit_ttest_min5",
            hypothesis=(
                f"After equal-depth 1,000-read rarefaction per marker, study-mean logit primary "
                f"ECM share difference differs from zero (studies with >= {PRIMARY_MIN_STUDY_N} samples)."
            ),
            metric="mean_study_logit_diff_its2_minus_its1",
            extra_note=f"Rarefied 1,000 reads/marker (seed={RANDOM_SEED}), eps={DEFAULT_LOGIT_EPS}.",
        )
    )

    # =========================================================================
    # 3(b). CROSS-STUDY DUPLICATE-COORDINATE SENSITIVITY
    # =========================================================================
    shared_coords, paper_to_cluster, comps = build_connected_components(samples)
    multi_comps = [c for c in comps if len(c) > 1]
    dedup_samples = samples[~samples["coord_exact"].isin(shared_coords)].copy()
    dedup_st = dedup_samples.groupby("paper_ID").agg(
        n=("sample_ID", "count"),
        med=("diff_ecm_primary_share", "median"),
    )
    dedup_min5 = dedup_st[dedup_st["n"] >= PRIMARY_MIN_STUDY_N]
    tests.append(
        paired_wilcoxon_test(
            dedup_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b1_coord_dedup_primary_wilcoxon_min5",
            hypothesis=(
                f"After excluding samples on exact (lat, lon) coordinates shared across >1 paper_ID, "
                f"study-median primary ECM share difference differs from zero (studies with >= {PRIMARY_MIN_STUDY_N} remaining samples)."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Excluded {int(len(samples) - len(dedup_samples))} samples on {len(shared_coords)} shared exact coords; "
                f"retained {int(dedup_min5['n'].sum())} samples across {int(len(dedup_min5))} studies with n>={PRIMARY_MIN_STUDY_N} "
                f"(all-studies dedup: {int(len(dedup_st))} studies, {int(len(dedup_samples))} samples)."
            ),
        )
    )
    tests.append(
        paired_wilcoxon_test(
            dedup_st["med"].to_numpy(),
            seed=next_seed(),
            name="check_b1_coord_dedup_primary_wilcoxon_all",
            hypothesis=(
                "After excluding samples on cross-study shared exact coordinates, study-median "
                "primary ECM share difference differs from zero across all remaining studies."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Retained {int(len(dedup_samples))} samples across {int(len(dedup_st))} studies.",
        )
    )

    lmm_dedup = fit_nested_lmm(dedup_samples, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1")
    for r in lmm_dedup["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_coord_dedup", **r})
    bd = lmm_dedup["fe_rows"][0]
    tests.append(
        {
            "name": "check_b1_coord_dedup_lmm",
            "hypothesis": (
                "After excluding samples on cross-study shared exact coordinates, the nested LMM "
                "intercept for logit ECM share difference (ITS2 minus ITS1) differs from zero."
            ),
            "effect_size": bd["beta"],
            "effect_size_metric": "lmm_fixed_intercept_logit_diff",
            "ci_low": bd["ci_low"],
            "ci_high": bd["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": bd["p_value"],
            "n": lmm_dedup["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_dedup['optimizer']}, converged={lmm_dedup['converged']}); "
                f"SE={bd['se']:.6f}, groups={lmm_dedup['n_groups']} studies, "
                f"nested_0.01deg_clusters={lmm_dedup['n_vc_clusters']}, tau2_study={lmm_dedup['tau2_group']:.4f}."
            ),
        }
    )

    samples["study_cluster"] = samples["paper_ID"].map(paper_to_cluster)
    clust_st = samples.groupby("study_cluster").agg(
        n=("sample_ID", "count"),
        med=("diff_ecm_primary_share", "median"),
    )
    clust_min5 = clust_st[clust_st["n"] >= PRIMARY_MIN_STUDY_N]
    tests.append(
        paired_wilcoxon_test(
            clust_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b2_merged_study_clusters_wilcoxon_min5",
            hypothesis=(
                f"After merging paper_IDs that share exact (lat, lon) coordinates into independent "
                f"connected-component clusters (with >= {PRIMARY_MIN_STUDY_N} samples), cluster-median ECM share difference differs from zero."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"{int(len(clust_min5))} clusters with n>={PRIMARY_MIN_STUDY_N} ({int(clust_min5['n'].sum())} samples); "
                f"all clusters={len(comps)}, multi-study clusters={multi_comps}."
            ),
        )
    )
    tests.append(
        paired_wilcoxon_test(
            clust_st["med"].to_numpy(),
            seed=next_seed(),
            name="check_b2_merged_study_clusters_wilcoxon_all",
            hypothesis=(
                "After merging overlapping paper_IDs into independent study clusters, cluster-median "
                "primary ECM share difference differs from zero across all clusters."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"All {len(comps)} independent study clusters ({n_samples} samples); multi-study clusters={multi_comps}.",
        )
    )

    lmm_clust = fit_nested_lmm(samples, "logit_diff_ecm_primary", "study_cluster", "coord_001", "1")
    for r in lmm_clust["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_merged_study_clusters", **r})
    bc = lmm_clust["fe_rows"][0]
    tests.append(
        {
            "name": "check_b2_merged_study_clusters_lmm",
            "hypothesis": (
                "In a nested LMM grouped by independent merged study clusters (connected components "
                "by shared exact coordinates), the logit ECM share difference differs from zero."
            ),
            "effect_size": bc["beta"],
            "effect_size_metric": "lmm_fixed_intercept_logit_diff",
            "ci_low": bc["ci_low"],
            "ci_high": bc["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": bc["p_value"],
            "n": lmm_clust["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_clust['optimizer']}, converged={lmm_clust['converged']}); "
                f"SE={bc['se']:.6f}, groups={lmm_clust['n_groups']} independent clusters, "
                f"nested_0.01deg_clusters={lmm_clust['n_vc_clusters']}, tau2_cluster={lmm_clust['tau2_group']:.4f}."
            ),
        }
    )

    # =========================================================================
    # 3(c). SEQUENCING DEPTH & DEPTH-RATIO COVARIATE / STRATA
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_log_depth_ratio"].to_numpy(),
            seed=next_seed(),
            name="check_c_marker_depth_difference_wilcoxon_min5",
            hypothesis=(
                f"Within studies with >= {PRIMARY_MIN_STUDY_N} samples, genus-assigned sequencing "
                "depth differs between ITS2 and ITS1 (study-median log(ITS2/ITS1))."
            ),
            metric="hodges_lehmann_pseudomedian_log_depth_ratio",
            extra_note=(
                f"Overall median ITS1 genus reads={float(np.median(samples['genus_assigned_reads_its1'])):.1f}, "
                f"ITS2={float(np.median(samples['genus_assigned_reads_its2'])):.1f}; "
                f"exp(HL)={math.exp(hodges_lehmann(study_min5['median_log_depth_ratio'].to_numpy())):.4f}."
            ),
        )
    )

    lmm_depth = fit_nested_lmm(
        samples, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1 + log_depth_ratio_its2_its1"
    )
    for r in lmm_depth["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_depth_ratio_adjusted", **r})
    d_int = next(r for r in lmm_depth["fe_rows"] if r["term"] == "Intercept")
    d_slp = next(r for r in lmm_depth["fe_rows"] if r["term"] == "log_depth_ratio_its2_its1")
    tests.append(
        {
            "name": "check_c_lmm_equal_depth_intercept",
            "hypothesis": (
                "Adjusted for log(ITS2_reads / ITS1_reads), the LMM intercept (logit ECM share "
                "difference at equal marker sequencing depth) differs from zero."
            ),
            "effect_size": d_int["beta"],
            "effect_size_metric": "lmm_intercept_logit_diff_at_equal_depth",
            "ci_low": d_int["ci_low"],
            "ci_high": d_int["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": d_int["p_value"],
            "n": lmm_depth["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_depth['optimizer']}, converged={lmm_depth['converged']}); "
                f"SE={d_int['se']:.6f}, tau2_study={lmm_depth['tau2_group']:.4f}."
            ),
        }
    )
    tests.append(
        {
            "name": "check_c_lmm_depth_ratio_slope",
            "hypothesis": (
                "Within-sample log(ITS2_reads / ITS1_reads) is associated with the logit ECM share "
                "difference (ITS2 minus ITS1) in the nested LMM."
            ),
            "effect_size": d_slp["beta"],
            "effect_size_metric": "lmm_slope_per_unit_log_depth_ratio",
            "ci_low": d_slp["ci_low"],
            "ci_high": d_slp["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": d_slp["p_value"],
            "n": lmm_depth["n_obs"],
            "alternative": "two-sided",
            "notes": f"REML MixedLM covariate slope; SE={d_slp['se']:.6f}.",
        }
    )

    for label, mask in (
        ("its2_deeper", samples["genus_assigned_reads_its2"] > samples["genus_assigned_reads_its1"]),
        ("its1_deeper_or_equal", samples["genus_assigned_reads_its1"] >= samples["genus_assigned_reads_its2"]),
    ):
        sub_d = samples[mask]
        st_med = sub_d.groupby("paper_ID")["diff_ecm_primary_share"].median()
        tests.append(
            paired_wilcoxon_test(
                st_med.to_numpy(),
                seed=next_seed(),
                name=f"check_c_depth_stratum_{label}_wilcoxon",
                hypothesis=(
                    f"Within the depth stratum '{label}', the study-median primary ECM share "
                    "difference (ITS2 minus ITS1) differs from zero."
                ),
                metric="hodges_lehmann_pseudomedian_diff_proportion",
                extra_note=f"Stratum {label}: {int(len(st_med))} studies, {int(len(sub_d))} samples.",
            )
        )

    # =========================================================================
    # 3(d). ECM GENUS RICHNESS & GENUS PROPORTION (PRIMARY >=5-SAMPLE STUDIES)
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_richness"].to_numpy(),
            seed=next_seed(),
            name="check_d_raw_ecm_richness_wilcoxon_min5",
            hypothesis=f"Across studies with >= {PRIMARY_MIN_STUDY_N} samples, raw primary ECM genus richness differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_genera",
            extra_note=f"Primary scope ({n_studies_min5} studies, {n_samples_min5} samples).",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_ecm_richness_1000"].to_numpy(),
            seed=next_seed(),
            name="check_d_rarefied_1000_ecm_richness_wilcoxon_min5",
            hypothesis=f"After 1,000-read rarefaction per marker, primary ECM genus richness differs between ITS2 and ITS1 (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_genera",
            extra_note=f"Rarefied 1,000 reads/marker ({n_studies_min5} studies, {n_samples_min5} samples).",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_genus_prop"].to_numpy(),
            seed=next_seed(),
            name="check_d_raw_ecm_genus_proportion_wilcoxon_min5",
            hypothesis=f"Across studies with >= {PRIMARY_MIN_STUDY_N} samples, the proportion of detected genera that are ECM differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            extra_note="Raw ECM richness / all-genus richness per sample.",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_ecm_genus_prop_1000"].to_numpy(),
            seed=next_seed(),
            name="check_d_rarefied_1000_ecm_genus_proportion_wilcoxon_min5",
            hypothesis=f"After 1,000-read rarefaction, the proportion of detected genera that are ECM differs between ITS2 and ITS1 (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            extra_note="Rarefied 1,000-read ECM richness / all-genus richness per sample.",
        )
    )

    # =========================================================================
    # 3(e). LOSO (ON PRIMARY >=5 STUDIES) + TOP-5 ECM GENERA + LOGO
    # =========================================================================
    loso_rows = []
    for pid in study_min5["paper_ID"]:
        sub_s = study_min5[study_min5["paper_ID"] != pid]["median_diff_ecm_primary_share"].to_numpy()
        hl_i = hodges_lehmann(sub_s)
        w_res = stats.wilcoxon(sub_s, alternative="two-sided", method="auto")
        loso_rows.append(
            {
                "dropped_paper_ID": pid,
                "n_remaining_studies": int(len(sub_s)),
                "hl_pseudomedian": hl_i,
                "wilcoxon_W": float(w_res.statistic),
                "p_value": float(w_res.pvalue),
            }
        )
    loso_df = pd.DataFrame(loso_rows).sort_values("dropped_paper_ID").reset_index(drop=True)
    loso_df.to_csv(out_dir / "loso_influence.csv", index=False)

    min_hl_val = float(loso_df["hl_pseudomedian"].min())
    max_hl_val = float(loso_df["hl_pseudomedian"].max())
    min_p_val = float(loso_df["p_value"].min())
    max_p_val = float(loso_df["p_value"].max())
    min_hl_ties = loso_df.loc[np.isclose(loso_df["hl_pseudomedian"], min_hl_val, rtol=0, atol=1e-12), "dropped_paper_ID"].tolist()
    max_hl_ties = loso_df.loc[np.isclose(loso_df["hl_pseudomedian"], max_hl_val, rtol=0, atol=1e-12), "dropped_paper_ID"].tolist()
    max_p_ties = loso_df.loc[np.isclose(loso_df["p_value"], max_p_val, rtol=0, atol=1e-12), "dropped_paper_ID"].tolist()
    min_p_ties = loso_df.loc[np.isclose(loso_df["p_value"], min_p_val, rtol=0, atol=1e-12), "dropped_paper_ID"].tolist()

    # Dynamic top-K ECM genera by total ITS1 + ITS2 reads across full cohort
    gen_totals = (
        genera.groupby("genus", as_index=False)
        .agg(
            total_reads_its1=("reads_its1", "sum"),
            total_reads_its2=("reads_its2", "sum"),
            n_samples_present=("sample_ID", "nunique"),
        )
    )
    gen_totals["total_reads_both"] = gen_totals["total_reads_its1"] + gen_totals["total_reads_its2"]
    gen_totals = gen_totals.sort_values(["total_reads_both", "genus"], ascending=[False, True]).reset_index(drop=True)
    top_genera = gen_totals.head(TOP_K_ECM_GENERA)["genus"].tolist()

    min5_pids = set(study_min5["paper_ID"])
    samples_min5 = samples[samples["paper_ID"].isin(min5_pids)].reset_index(drop=True)

    top_gen_sub = genera[genera["genus"].isin(top_genera)]
    piv1 = top_gen_sub.pivot(index="sample_ID", columns="genus", values="reads_its1").reindex(samples_min5["sample_ID"]).fillna(0).astype(np.int64)
    piv2 = top_gen_sub.pivot(index="sample_ID", columns="genus", values="reads_its2").reindex(samples_min5["sample_ID"]).fillna(0).astype(np.int64)

    top_gen_report = []
    for g in top_genera:
        s1_g = piv1[g].to_numpy() / samples_min5["genus_assigned_reads_its1"].to_numpy()
        s2_g = piv2[g].to_numpy() / samples_min5["genus_assigned_reads_its2"].to_numpy()
        st_med_g = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy(), "diff_g": s2_g - s1_g}).groupby("paper_ID")["diff_g"].median()
        t_g = paired_wilcoxon_test(
            st_med_g.to_numpy(),
            seed=next_seed(),
            name=f"check_e_genus_{g}_wilcoxon_min5",
            hypothesis=f"Across studies with >= {PRIMARY_MIN_STUDY_N} samples, the relative read share of ECM genus {g} differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Total cohort reads ITS1={int(gen_totals.loc[gen_totals['genus']==g, 'total_reads_its1'].iloc[0]):,}, "
                f"ITS2={int(gen_totals.loc[gen_totals['genus']==g, 'total_reads_its2'].iloc[0]):,}; "
                f"mean share in >=5-sample studies: ITS1={float(np.mean(s1_g)):.4f}, ITS2={float(np.mean(s2_g)):.4f}."
            ),
        )
        tests.append(t_g)

        logo_s1 = (samples_min5["ecm_primary_reads_its1"].to_numpy() - piv1[g].to_numpy()) / samples_min5["genus_assigned_reads_its1"].to_numpy()
        logo_s2 = (samples_min5["ecm_primary_reads_its2"].to_numpy() - piv2[g].to_numpy()) / samples_min5["genus_assigned_reads_its2"].to_numpy()
        st_logo = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy(), "d": logo_s2 - logo_s1}).groupby("paper_ID")["d"].median()
        t_logo = paired_wilcoxon_test(
            st_logo.to_numpy(),
            seed=next_seed(),
            name=f"check_e_logo_excl_{g}_wilcoxon_min5",
            hypothesis=f"Excluding {g} from the ECM numerator, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Leave-one-genus-out excluding {g} across {n_studies_min5} studies.",
        )
        tests.append(t_logo)

        row_meta = gen_totals[gen_totals["genus"] == g].iloc[0]
        top_gen_report.append(
            {
                "genus": g,
                "total_reads_its1": int(row_meta["total_reads_its1"]),
                "total_reads_its2": int(row_meta["total_reads_its2"]),
                "total_reads_both": int(row_meta["total_reads_both"]),
                "n_samples_present": int(row_meta["n_samples_present"]),
                "genus_hl_diff_min5": t_g["effect_size"],
                "genus_p_value_min5": t_g["p_value"],
                "logo_hl_diff_min5": t_logo["effect_size"],
                "logo_p_value_min5": t_logo["p_value"],
            }
        )

    all_top1 = piv1[top_genera].sum(axis=1).to_numpy()
    all_top2 = piv2[top_genera].sum(axis=1).to_numpy()
    logo_all_s1 = (samples_min5["ecm_primary_reads_its1"].to_numpy() - all_top1) / samples_min5["genus_assigned_reads_its1"].to_numpy()
    logo_all_s2 = (samples_min5["ecm_primary_reads_its2"].to_numpy() - all_top2) / samples_min5["genus_assigned_reads_its2"].to_numpy()
    st_logo_all = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy(), "d": logo_all_s2 - logo_all_s1}).groupby("paper_ID")["d"].median()
    tests.append(
        paired_wilcoxon_test(
            st_logo_all.to_numpy(),
            seed=next_seed(),
            name="check_e_logo_excl_all_top5_wilcoxon_min5",
            hypothesis=f"Excluding all top-{TOP_K_ECM_GENERA} ECM genera simultaneously, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Excluded top-{TOP_K_ECM_GENERA} ECM genera ({', '.join(top_genera)}) across {n_studies_min5} studies.",
        )
    )
    pd.DataFrame(top_gen_report).to_csv(out_dir / "top_ecm_genera.csv", index=False)

    # =========================================================================
    # 3(f). PLATFORM & PRIMER STRATIFICATION + FORMAL HETEROGENEITY TESTS
    # =========================================================================
    plat_counts_str, plat_low = format_level_counts(samples, "sequencing_platform")
    prim_counts_str, prim_low = format_level_counts(samples, "PCR_primers")
    plat_low_flag = (
        f" Levels with <{MIN_INTERPRETABLE_LEVEL_STUDIES} studies are not interpretable: {', '.join(plat_low)}."
        if plat_low
        else f" All platform levels have >= {MIN_INTERPRETABLE_LEVEL_STUDIES} studies, though sample counts are highly unbalanced."
    )
    prim_low_flag = (
        f" Levels with <{MIN_INTERPRETABLE_LEVEL_STUDIES} studies (1-2 studies) are NOT interpretable: {', '.join(prim_low)}."
        if prim_low
        else ""
    )

    # Stratified Wilcoxon by platform (using >=5-sample studies; note all-studies count too)
    for plat, grp in study_min5.groupby("sequencing_platform", sort=True):
        if len(grp) >= MIN_STRATUM_STUDIES:
            all_plat_n = int((study_df["sequencing_platform"] == plat).sum())
            tests.append(
                paired_wilcoxon_test(
                    grp["median_diff_ecm_primary_share"].to_numpy(),
                    seed=next_seed(),
                    name=f"check_f_stratum_platform_{plat}_wilcoxon_min5",
                    hypothesis=f"Within {plat} studies (>= {PRIMARY_MIN_STUDY_N} samples), study-median primary ECM share difference differs from zero.",
                    metric="hodges_lehmann_pseudomedian_diff_proportion",
                    extra_note=(
                        f"Platform stratum {plat}: {int(len(grp))} studies with n>={PRIMARY_MIN_STUDY_N} "
                        f"({int(grp['n_samples'].sum())} samples; {all_plat_n} studies total)."
                    ),
                )
            )

    # Stratified Wilcoxon by PCR_primers (multi-study primers with >= MIN_STRATUM_STUDIES in min5)
    for prim, grp in study_min5.groupby("PCR_primers", sort=True):
        if len(grp) >= MIN_STRATUM_STUDIES:
            safe_prim = prim.replace("/", "_").replace(" ", "_")
            all_prim_n = int((study_df["PCR_primers"] == prim).sum())
            tests.append(
                paired_wilcoxon_test(
                    grp["median_diff_ecm_primary_share"].to_numpy(),
                    seed=next_seed(),
                    name=f"check_f_stratum_primers_{safe_prim}_wilcoxon_min5",
                    hypothesis=f"Within {prim} studies (>= {PRIMARY_MIN_STUDY_N} samples), study-median primary ECM share difference differs from zero.",
                    metric="hodges_lehmann_pseudomedian_diff_proportion",
                    extra_note=(
                        f"Primer stratum {prim}: {int(len(grp))} studies with n>={PRIMARY_MIN_STUDY_N} "
                        f"({int(grp['n_samples'].sum())} samples; {all_prim_n} studies total)."
                    ),
                )
            )

    # Formal heterogeneity: sequencing_platform (all 25 studies; also report per-level study & sample counts)
    plat_groups_med = [g["median_diff_ecm_primary_share"].to_numpy() for _, g in study_df.groupby("sequencing_platform", sort=True)]
    plat_groups_logit = [g["mean_logit_diff"].to_numpy() for _, g in study_df.groupby("sequencing_platform", sort=True)]
    plat_names = sorted(study_df["sequencing_platform"].unique().tolist())
    kw_plat = stats.kruskal(*plat_groups_med)
    anova_plat = stats.f_oneway(*plat_groups_logit)

    tests.append(
        {
            "name": "check_f_heterogeneity_platform_kruskal_wallis",
            "hypothesis": "Study-median primary ECM share difference (ITS2 minus ITS1) varies across sequencing_platform strata.",
            "effect_size": float(kw_plat.statistic),
            "effect_size_metric": "kruskal_wallis_H_statistic",
            "ci_low": 0.0,
            "ci_high": float(kw_plat.statistic),
            "ci_level": CI_LEVEL,
            "p_value": float(kw_plat.pvalue),
            "n": n_studies,
            "alternative": "two-sided",
            "notes": f"Kruskal-Wallis across platforms [{plat_counts_str}]; df={len(plat_names) - 1}.{plat_low_flag} CI not defined for H.",
        }
    )
    tests.append(
        {
            "name": "check_f_heterogeneity_platform_anova",
            "hypothesis": "Study-mean logit primary ECM share difference (ITS2 minus ITS1) varies across sequencing_platform strata.",
            "effect_size": float(anova_plat.statistic),
            "effect_size_metric": "one_way_anova_F_statistic",
            "ci_low": 0.0,
            "ci_high": float(anova_plat.statistic),
            "ci_level": CI_LEVEL,
            "p_value": float(anova_plat.pvalue),
            "n": n_studies,
            "alternative": "two-sided",
            "notes": f"Unweighted one-way ANOVA across platforms [{plat_counts_str}]; df1={len(plat_names) - 1}, df2={n_studies - len(plat_names)}.{plat_low_flag} CI not defined for F.",
        }
    )

    lmm_plat = fit_nested_lmm(
        samples,
        "logit_diff_ecm_primary",
        "paper_ID",
        "coord_001",
        "1 + C(sequencing_platform, Treatment(reference='PacBio'))",
    )
    for r in lmm_plat["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_moderator_platform", **r})
    wald_plat = wald_moderator_test(lmm_plat["fit"], "C(sequencing_platform")
    tests.append(
        {
            "name": "check_f_heterogeneity_platform_lmm_wald",
            "hypothesis": "In the nested sample-level LMM, sequencing_platform moderates the within-sample logit ECM share difference.",
            "effect_size": wald_plat["chi2"],
            "effect_size_metric": "wald_chi2_statistic",
            "ci_low": 0.0,
            "ci_high": wald_plat["chi2"],
            "ci_level": CI_LEVEL,
            "p_value": wald_plat["p_value"],
            "n": lmm_plat["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"Joint Wald test (df={wald_plat['df']}) in REML MixedLM (converged={lmm_plat['converged']}); "
                f"per-level counts: [{plat_counts_str}].{plat_low_flag} CI not defined for chi2."
            ),
        }
    )

    # Formal heterogeneity: PCR_primers (multi-study primer groups >= 3 studies, and full LMM flagging 1-2 study levels)
    prim_study_counts = study_df["PCR_primers"].value_counts()
    interp_prims = sorted(prim_study_counts[prim_study_counts >= MIN_INTERPRETABLE_LEVEL_STUDIES].index.tolist())
    study_interp_prim = study_df[study_df["PCR_primers"].isin(interp_prims)]
    kw_prim_interp = stats.kruskal(*[g["median_diff_ecm_primary_share"].to_numpy() for _, g in study_interp_prim.groupby("PCR_primers", sort=True)])
    anova_prim_interp = stats.f_oneway(*[g["mean_logit_diff"].to_numpy() for _, g in study_interp_prim.groupby("PCR_primers", sort=True)])

    tests.append(
        {
            "name": "check_f_heterogeneity_primers_multistudy_kruskal_wallis",
            "hypothesis": "Study-median primary ECM share difference varies across interpretable (>=3-study) PCR_primers groups.",
            "effect_size": float(kw_prim_interp.statistic),
            "effect_size_metric": "kruskal_wallis_H_statistic",
            "ci_low": 0.0,
            "ci_high": float(kw_prim_interp.statistic),
            "ci_level": CI_LEVEL,
            "p_value": float(kw_prim_interp.pvalue),
            "n": int(len(study_interp_prim)),
            "alternative": "two-sided",
            "notes": (
                f"Kruskal-Wallis across interpretable primer groups ({', '.join(interp_prims)}; n={int(len(study_interp_prim))} studies). "
                f"All primer counts: [{prim_counts_str}].{prim_low_flag} CI not defined for H."
            ),
        }
    )
    tests.append(
        {
            "name": "check_f_heterogeneity_primers_multistudy_anova",
            "hypothesis": "Study-mean logit primary ECM share difference varies across interpretable (>=3-study) PCR_primers groups.",
            "effect_size": float(anova_prim_interp.statistic),
            "effect_size_metric": "one_way_anova_F_statistic",
            "ci_low": 0.0,
            "ci_high": float(anova_prim_interp.statistic),
            "ci_level": CI_LEVEL,
            "p_value": float(anova_prim_interp.pvalue),
            "n": int(len(study_interp_prim)),
            "alternative": "two-sided",
            "notes": (
                f"Unweighted one-way ANOVA across interpretable primer groups ({', '.join(interp_prims)}; "
                f"df1={len(interp_prims) - 1}, df2={int(len(study_interp_prim)) - len(interp_prims)}). "
                f"All primer counts: [{prim_counts_str}].{prim_low_flag} CI not defined for F."
            ),
        }
    )

    lmm_prim = fit_nested_lmm(
        samples,
        "logit_diff_ecm_primary",
        "paper_ID",
        "coord_001",
        "1 + C(PCR_primers, Treatment(reference='ITS9MUNngs/ITS4ngsUni'))",
    )
    for r in lmm_prim["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_moderator_primers_all", **r})
    wald_prim = wald_moderator_test(lmm_prim["fit"], "C(PCR_primers")
    tests.append(
        {
            "name": "check_f_heterogeneity_primers_lmm_wald",
            "hypothesis": "In the nested sample-level LMM, PCR_primers moderates the within-sample logit ECM share difference.",
            "effect_size": wald_prim["chi2"],
            "effect_size_metric": "wald_chi2_statistic",
            "ci_low": 0.0,
            "ci_high": wald_prim["chi2"],
            "ci_level": CI_LEVEL,
            "p_value": wald_prim["p_value"],
            "n": lmm_prim["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"Joint Wald test (df={wald_prim['df']}) in REML MixedLM (converged={lmm_prim['converged']}); "
                f"per-level counts: [{prim_counts_str}].{prim_low_flag} Collinear with sequencing_platform. CI not defined for chi2."
            ),
        }
    )

    # Disentangle platform within ITS1F/ITS4 (Illumina vs 454Roche)
    its1f_samples = samples[samples["PCR_primers"] == "ITS1F/ITS4"].copy()
    lmm_its1f_plat = fit_nested_lmm(
        its1f_samples,
        "logit_diff_ecm_primary",
        "paper_ID",
        "coord_001",
        "1 + C(sequencing_platform, Treatment(reference='Illumina'))",
    )
    for r in lmm_its1f_plat["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_within_ITS1F_ITS4_platform", **r})
    r_454 = next(r for r in lmm_its1f_plat["fe_rows"] if "454Roche" in r["term"])
    its1f_counts_str, _ = format_level_counts(its1f_samples, "sequencing_platform")
    tests.append(
        {
            "name": "check_f_within_ITS1F_ITS4_454_vs_Illumina_lmm",
            "hypothesis": "Holding PCR_primers fixed at ITS1F/ITS4, logit ECM share difference differs between 454Roche and Illumina.",
            "effect_size": r_454["beta"],
            "effect_size_metric": "lmm_contrast_454Roche_minus_Illumina_logit_diff",
            "ci_low": r_454["ci_low"],
            "ci_high": r_454["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": r_454["p_value"],
            "n": lmm_its1f_plat["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"Disentangles platform from primer within ITS1F/ITS4 [{its1f_counts_str}]; "
                f"converged={lmm_its1f_plat['converged']}."
            ),
        }
    )

    # =========================================================================
    # 3(g). ALTERNATIVE ECM DEFINITION (EXPLORATION TYPE OR LINEAGE NON-EMPTY)
    # =========================================================================
    ft_rec = input_schema["fungaltraits_reconciliation"]
    alt_note = (
        f"Alternative ECM ({ft_rec['n_ecm_alt_genera']} genera: non-empty Ectomycorrhiza_exploration_type_template "
        f"OR Ectomycorrhiza_lineage_template; adds {len(ft_rec['ecm_alt_added_vs_primary'])} and drops "
        f"{len(ft_rec['ecm_alt_dropped_vs_primary'])} vs {ft_rec['n_ecm_primary_genera']} primary ECM genera; "
        f"Secondary_lifestyle=='ectomycorrhizal' has {ft_rec['n_ecm_secondary_lifestyle_genera']} rows in FungalTraits 1.2)."
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_alt_share"].to_numpy(),
            seed=next_seed(),
            name="check_g_alt_ecm_exploration_or_lineage_wilcoxon_min5",
            hypothesis=f"Under the alternative FungalTraits ECM definition (non-empty exploration type or lineage), study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Primary >=5-sample scope ({n_studies_min5} studies). {alt_note}",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_df["median_diff_ecm_alt_share"].to_numpy(),
            seed=next_seed(),
            name="check_g_alt_ecm_exploration_or_lineage_wilcoxon_all",
            hypothesis="Under the alternative FungalTraits ECM definition, study-median ECM share difference differs from zero across all studies.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"All {n_studies} studies. {alt_note}",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_alt_1000"].to_numpy(),
            seed=next_seed(),
            name="check_g_rarefied_1000_alt_ecm_wilcoxon_min5",
            hypothesis=f"Under the alternative ECM definition after 1,000-read rarefaction, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Rarefied 1,000 reads/marker. {alt_note}",
        )
    )

    # =========================================================================
    # ADDITIONAL REQUIRED SENSITIVITIES: LOGIT_EPS GRID {1e-5, 1e-4, 1e-3}
    # =========================================================================
    for eps in LOGIT_EPS_GRID:
        if math.isclose(eps, DEFAULT_LOGIT_EPS):
            continue
        eps_tag = f"{eps:.0e}".replace("-", "m").replace("+", "p")
        col_e = f"logit_diff_eps_{eps_tag}"
        samples[col_e] = (
            logit_clip(samples["ecm_primary_share_its2"], eps)
            - logit_clip(samples["ecm_primary_share_its1"], eps)
        )
        st_e = samples[samples["paper_ID"].isin(min5_pids)].groupby("paper_ID")[col_e].mean().to_numpy()
        tests.append(
            paired_one_sample_ttest(
                st_e,
                name=f"sensitivity_logit_eps_{eps_tag}_study_ttest_min5",
                hypothesis=f"With logit clipping eps={eps}, study-mean logit ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
                metric="mean_study_logit_diff_its2_minus_its1",
                extra_note=f"LOGIT_EPS sensitivity at eps={eps} across {n_studies_min5} studies.",
            )
        )
        lmm_e = fit_nested_lmm(samples, col_e, "paper_ID", "coord_001", "1")
        for r in lmm_e["fe_rows"]:
            lmm_all_fe_rows.append({"model": f"lmm_eps_{eps_tag}", **r})
        be = lmm_e["fe_rows"][0]
        tests.append(
            {
                "name": f"sensitivity_logit_eps_{eps_tag}_lmm",
                "hypothesis": f"With logit clipping eps={eps}, the nested LMM intercept for logit ECM share difference differs from zero.",
                "effect_size": be["beta"],
                "effect_size_metric": "lmm_fixed_intercept_logit_diff",
                "ci_low": be["ci_low"],
                "ci_high": be["ci_high"],
                "ci_level": CI_LEVEL,
                "p_value": be["p_value"],
                "n": lmm_e["n_obs"],
                "alternative": "two-sided",
                "notes": f"LOGIT_EPS sensitivity at eps={eps}; REML MixedLM (converged={lmm_e['converged']}), SE={be['se']:.6f}.",
            }
        )

    # =========================================================================
    # 3(h). BENJAMINI-HOCHBERG FDR ACROSS ALL TESTS
    # =========================================================================
    p_vals = [float(t["p_value"]) for t in tests]
    q_vals = bh_fdr(p_vals)
    m_tests = len(tests)
    n_sig_q05 = int(sum(q < 0.05 for q in q_vals))
    fdr_rows = []
    for t, q in zip(tests, q_vals):
        t["notes"] = f"{t['notes']} BH-FDR q={q:.6g} (across {m_tests} tests)."
        fdr_rows.append(
            {
                "name": t["name"],
                "effect_size": t["effect_size"],
                "effect_size_metric": t["effect_size_metric"],
                "ci_low": t["ci_low"],
                "ci_high": t["ci_high"],
                "p_value": t["p_value"],
                "q_value_bh": q,
                "n": t["n"],
                "significant_q05": q < 0.05,
            }
        )
    pd.DataFrame(fdr_rows).to_csv(out_dir / "all_tests_fdr.csv", index=False)
    pd.DataFrame(lmm_all_fe_rows).to_csv(out_dir / "mixed_model_fixed_effects.csv", index=False)

    # =========================================================================
    # DIAGNOSTICS (ALL DYNAMICALLY COMPUTED; NOT IN BH-FDR)
    # =========================================================================
    max_regions_per_study = int(study_df["n_regions"].max())
    max_platforms_per_study = int(samples.groupby("paper_ID")["sequencing_platform"].nunique().max())
    max_primers_per_study = int(samples.groupby("paper_ID")["PCR_primers"].nunique().max())

    zero_its1 = int((samples["ecm_primary_reads_its1"] == 0).sum())
    zero_its2 = int((samples["ecm_primary_reads_its2"] == 0).sum())
    zero_both = int(((samples["ecm_primary_reads_its1"] == 0) & (samples["ecm_primary_reads_its2"] == 0)).sum())
    zero_either = int(((samples["ecm_primary_reads_its1"] == 0) | (samples["ecm_primary_reads_its2"] == 0)).sum())

    same_conclusion_loso = bool(
        np.all((loso_df["p_value"] < 0.05) == (primary_test["p_value"] < 0.05))
    )

    raw_sha_detail = "; ".join(
        f"{k}={v['sha256']}" for k, v in sorted(input_schema["raw_inputs"].items())
    )

    # Cross-node overlap with hyphae-2026-0001 (diagnostic only, not a test)
    node0001_path = node_dir.parent / "hyphae-2026-0001" / "data" / "input" / "paired_forest_cropland_samples.parquet"
    if node0001_path.is_file():
        n1_df = pd.read_parquet(node0001_path, columns=["sample_ID", "paper_ID", "latitude", "longitude"])
        n1_ids = set(n1_df["sample_ID"])
        ov_df = samples[samples["sample_ID"].isin(n1_ids)]
        ov_by_paper = ov_df.groupby("paper_ID").size().sort_index()
        ov_parts = ", ".join(f"{pid}={int(cnt)}" for pid, cnt in ov_by_paper.items())
        n1_coords = set(zip(n1_df["latitude"].round(6), n1_df["longitude"].round(6)))
        n2_coords = set(zip(samples["latitude"].round(6), samples["longitude"].round(6)))
        ov_coords = len(n1_coords & n2_coords)
        ov_detail = (
            f"Sample overlap with hyphae-2026-0001: {int(len(ov_df))}/{n_samples} samples across "
            f"{int(len(ov_by_paper))} studies ({ov_parts}); shared exact coordinate pairs={ov_coords}."
        )
        ov_val: int | None = int(len(ov_df))
        ov_ok = True
    else:
        ov_detail = f"Reference parquet not found at {node0001_path}."
        ov_val = None
        ov_ok = False

    diagnostics.extend(
        [
            {
                "name": "cohort_filtering_summary",
                "passed": True,
                "detail": " -> ".join(
                    f"{r.stage}: {int(r.n_samples)} samples ({int(r.n_studies)} studies)"
                    for r in filtering.itertuples(index=False)
                ),
                "value": n_samples,
            },
            {
                "name": "raw_input_sha256_provenance",
                "passed": True,
                "detail": raw_sha_detail,
                "value": len(input_schema["raw_inputs"]),
            },
            {
                "name": "fungaltraits_reconciliation",
                "passed": True,
                "detail": (
                    f"cp1252, {ft_rec['total_rows']} rows ({ft_rec['unique_genera']} unique genera); "
                    f"deduped exact duplicates={ft_rec['exact_duplicates_deduped']}; "
                    f"excluded conflicting homonyms={ft_rec['conflicting_homonyms_excluded']}; "
                    f"primary ECM={ft_rec['n_ecm_primary_genera']}, "
                    f"Secondary_lifestyle=='ectomycorrhizal'={ft_rec['n_ecm_secondary_lifestyle_genera']}, "
                    f"alternative ECM (exploration_type|lineage)={ft_rec['n_ecm_alt_genera']} "
                    f"(adds {len(ft_rec['ecm_alt_added_vs_primary'])}, drops {len(ft_rec['ecm_alt_dropped_vs_primary'])})."
                ),
                "value": int(ft_rec["n_ecm_primary_genera"]),
            },
            {
                "name": "within_study_protocol_consistency",
                "passed": bool(max_regions_per_study == 1 and max_platforms_per_study == 1 and max_primers_per_study == 1),
                "detail": (
                    f"Dynamically computed: max_regions_per_study={max_regions_per_study}, "
                    f"max_platforms_per_study={max_platforms_per_study}, "
                    f"max_primers_per_study={max_primers_per_study}; "
                    f"sample_types={sorted(samples['sample_type'].unique().tolist())}, "
                    f"barcoding_regions={sorted(samples['barcoding_region'].unique().tolist())}."
                ),
                "value": max_platforms_per_study,
            },
            {
                "name": "moderator_level_balance",
                "passed": True,
                "detail": (
                    f"Platform counts: [{plat_counts_str}]. "
                    f"Primer counts: [{prim_counts_str}].{prim_low_flag}"
                ),
                "value": int(samples["PCR_primers"].nunique()),
            },
            {
                "name": "zero_ecm_share_sample_counts",
                "passed": True,
                "detail": (
                    f"Primary ECM reads == 0: ITS1={zero_its1}/{n_samples} ({100*zero_its1/n_samples:.2f}%), "
                    f"ITS2={zero_its2}/{n_samples} ({100*zero_its2/n_samples:.2f}%), "
                    f"both={zero_both}/{n_samples} ({100*zero_both/n_samples:.2f}%), "
                    f"either={zero_either}/{n_samples} ({100*zero_either/n_samples:.2f}%)."
                ),
                "value": zero_either,
            },
            {
                "name": "cross_study_exact_coordinate_overlap",
                "passed": True,
                "detail": (
                    f"Shared exact (lat, lon) coordinates across >1 paper_ID: {len(shared_coords)} coords, "
                    f"{int(len(samples) - len(dedup_samples))} samples; "
                    f"connected-component independent study clusters={len(comps)}, "
                    f"multi-study clusters={multi_comps}."
                ),
                "value": len(shared_coords),
            },
            {
                "name": "overlap_with_node_hyphae_2026_0001",
                "passed": ov_ok,
                "detail": ov_detail,
                "value": ov_val,
            },
            {
                "name": "loso_influence_stability",
                "passed": same_conclusion_loso,
                "detail": (
                    f"Primary ({n_studies_min5}-study, n>={PRIMARY_MIN_STUDY_N}) LOSO: "
                    f"min_hl={min_hl_val:.6f} (tied: {min_hl_ties}), "
                    f"max_hl={max_hl_val:.6f} (tied: {max_hl_ties}), "
                    f"min_p={min_p_val:.6g} (tied: {min_p_ties}), "
                    f"max_p={max_p_val:.6g} (tied: {max_p_ties}), "
                    f"conclusion_invariant_at_alpha_0.05={same_conclusion_loso}."
                ),
                "value": max_p_val,
            },
            {
                "name": "lmm_convergence_and_residuals",
                "passed": bool(lmm_unadj["converged"] and lmm_depth["converged"] and lmm_plat["converged"] and lmm_prim["converged"]),
                "detail": (
                    f"Unadjusted LMM converged={lmm_unadj['converged']} ({lmm_unadj['optimizer']}, "
                    f"resid_kurtosis={lmm_unadj['resid_excess_kurtosis']:.3f}, skew={lmm_unadj['resid_skewness']:.3f}); "
                    f"depth LMM converged={lmm_depth['converged']}; "
                    f"platform LMM converged={lmm_plat['converged']}; "
                    f"primers LMM converged={lmm_prim['converged']}."
                ),
                "value": round(lmm_unadj["resid_excess_kurtosis"], 4),
            },
            {
                "name": "two_stage_meta_exclusions",
                "passed": True,
                "detail": (
                    f"Included k={dl['k']}/{n_studies} studies with n>=2 samples and positive within-study SD; "
                    f"excluded {len(meta_excl)} studies: {excl_desc}."
                ),
                "value": len(meta_excl),
            },
            {
                "name": "bh_fdr_summary",
                "passed": True,
                "detail": (
                    f"Benjamini-Hochberg FDR applied across all {m_tests} tests in stats.json; "
                    f"{n_sig_q05}/{m_tests} tests have q < 0.05."
                ),
                "value": n_sig_q05,
            },
        ]
    )

    stats_doc = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": primary_name,
        "tests": tests,
        "diagnostics": diagnostics,
    }

    stats_path = out_dir / "stats.json"
    stats_path.write_text(json.dumps(stats_doc, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {stats_path} with {m_tests} tests ({n_sig_q05} with q<0.05) and {len(diagnostics)} diagnostics.")
    print(f"Primary test ({primary_name}): HL={primary_test['effect_size']:.6f}, 95% CI=[{primary_test['ci_low']:.6f}, {primary_test['ci_high']:.6f}], p={primary_test['p_value']:.6g}, q={q_vals[0]:.6g}")


if __name__ == "__main__":
    main()
