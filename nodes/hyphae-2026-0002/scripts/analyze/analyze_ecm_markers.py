#!/usr/bin/env python3
"""Statistical analysis for Hyphae Node hyphae-2026-0002 (Round 1 revision).

Tests whether ectomycorrhizal (ECM) fungal read share differs between ITS2 and
ITS1 subregions within the same full-ITS (ITSboth) unmanipulated forest-soil
samples in GlobalFungi v6, and whether the magnitude of the difference varies
by sequencing platform or PCR primers.

Pre-specified primary test: study-level paired Wilcoxon signed-rank test on
per-study median (ECM_share_ITS2 - ECM_share_ITS1) across studies with >= 5
paired samples, with Hodges-Lehmann pseudomedian and bootstrap 95% CI.
The all-studies (n >= 1) version is also reported.

Reads only data/input/ (plus an optional --node0001-parquet path for the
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
PERM_RESAMPLES = 99999
CI_LEVEL = 0.95
ALPHA_FLOOR = 0.05  # significance level used to judge whether an exact Wilcoxon test can reject
PRIMARY_MIN_STUDY_N = 5
DEFAULT_LOGIT_EPS = 1e-4
LOGIT_EPS_GRID = (1e-5, 1e-4, 1e-3)
THRESHOLD_SENSITIVITY_GRID = (200, 500, 2000)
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


def wilcoxon_exact_or_perm(arr: np.ndarray, perm_seed: int, zero_method: str = "wilcox") -> tuple[float, float, str]:
    """Consistent exact signed-rank p-value when untied (wilcox), else permutation p-value."""
    nz = arr[arr != 0.0]
    if len(nz) == 0:
        return 0.0, 1.0, "degenerate_all_zero"
    has_ties = len(np.unique(np.abs(nz))) < len(nz)
    if zero_method == "wilcox" and not has_ties:
        res = stats.wilcoxon(arr, alternative="two-sided", zero_method="wilcox", method="exact")
        return float(res.statistic), float(res.pvalue), "exact"
    pm = stats.PermutationMethod(
        n_resamples=PERM_RESAMPLES,
        random_state=np.random.default_rng(perm_seed),
    )
    res = stats.wilcoxon(arr, alternative="two-sided", zero_method=zero_method, method=pm)
    return float(res.statistic), float(res.pvalue), f"permutation(n_resamples={PERM_RESAMPLES}, seed={perm_seed})"


def paired_wilcoxon_test(
    diffs: np.ndarray,
    seed: int,
    name: str,
    hypothesis: str,
    metric: str,
    extra_note: str = "",
    zero_method: str = "wilcox",
) -> dict[str, Any]:
    arr = np.asarray(diffs, dtype=np.float64)
    arr = arr[~np.isnan(arr)]
    n = int(len(arr))
    hl = hodges_lehmann(arr)
    ci_lo, ci_hi = bootstrap_hl_ci(arr, seed=seed)
    n_pos = int((arr > 0).sum())
    n_neg = int((arr < 0).sum())
    n_zero = int((arr == 0).sum())
    n_nz = n_pos + n_neg
    w_stat, p_val, meth_label = wilcoxon_exact_or_perm(arr, perm_seed=seed + 100000, zero_method=zero_method)
    med = float(np.median(arr))
    mean = float(np.mean(arr))
    note = (
        f"Two-sided Wilcoxon signed-rank (zero_method={zero_method}, method={meth_label}) "
        f"W={w_stat:.4g}; median_diff={med:.6f}, mean_diff={mean:.6f}, "
        f"nonzero={n_nz}/{n} (pos={n_pos}, neg={n_neg}, zero={n_zero}); "
        f"bootstrap 95% CI ({BOOTSTRAP_N} resamples, seed={seed})."
    )
    # Power floor: with the wilcox zero handling, zero units are dropped, so the
    # smallest attainable two-sided exact p is 2 / 2**n_nonzero (both one-sided extremes).
    if n_nz > 0:
        min_attain_p = min(1.0, 2.0 / (2.0 ** n_nz))
    else:
        min_attain_p = 1.0
    attain_005 = bool(min_attain_p <= ALPHA_FLOOR)
    floor_note = (
        f"Power floor: n_nonzero_units={n_nz}; minimum attainable two-sided exact p "
        f"(wilcox, zeros dropped, no ties) = {min_attain_p:.6g}; "
        f"p<0.05 attainable={'yes' if attain_005 else 'no'}"
        + ("" if attain_005 else " (test is uninformative at alpha=0.05: a non-significant result cannot be read as evidence of no difference)")
        + ("." if zero_method == "wilcox" else f"; zero_method={zero_method} ranks zeros, so this floor applies to the wilcox variant only.")
    )
    note = f"{note} {floor_note}"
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
        f"(odds ratio on the ECM share scale)."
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
    re_formula: str = "1",
) -> dict[str, Any]:
    """Fit statsmodels MixedLM (REML) with group RE + nested vc_col.

    When the grouping factor is coarser than paper_ID (e.g. study_cluster_001),
    paper_ID is added as a variance component nested within the group, and the
    coordinate cell is nested within paper_ID, so samples of one study are not
    treated as independent replicates of their cluster.
    """
    d = df.copy()
    nest_paper = group_col != "paper_ID"
    if nest_paper:
        d["_vc_nested"] = d["paper_ID"].astype(str) + "__" + d[vc_col].astype(str)
        vc_formula = {"paper_ID": "0 + C(paper_ID)", "coord_001": "0 + C(_vc_nested)"}
    else:
        d["_vc_nested"] = d[group_col].astype(str) + "__" + d[vc_col].astype(str)
        vc_formula = {"coord_001": "0 + C(_vc_nested)"}
    formula = f"{y_col} ~ {formula_rhs}"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mod = MixedLM.from_formula(formula, groups=group_col, re_formula=re_formula, vc_formula=vc_formula, data=d)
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
        raise RuntimeError(f"MixedLM failed for formula={formula}, re_formula={re_formula}")

    resid = np.asarray(fit.resid, dtype=np.float64)
    kurt = float(stats.kurtosis(resid, fisher=True))
    skew = float(stats.skew(resid))
    tau2_group = float(fit.cov_re.iloc[0, 0])
    tau2_slope = float(fit.cov_re.iloc[1, 1]) if fit.cov_re.shape[0] > 1 else float("nan")
    vcomp_names = list(vc_formula.keys())
    vcomp_map = {nm: float(fit.vcomp[i]) for i, nm in enumerate(vcomp_names) if i < len(fit.vcomp)}
    tau2_vc = vcomp_map.get("coord_001", 0.0)
    tau2_paper_vc = vcomp_map.get("paper_ID", float("nan"))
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
                "odds_ratio": float(math.exp(b)) if abs(b) < 50 else float("nan"),
            }
        )

    return {
        "fit": fit,
        "converged": bool(fit.converged),
        "optimizer": used_method,
        "re_formula": re_formula,
        "n_obs": int(len(d)),
        "n_groups": int(d[group_col].nunique()),
        "n_vc_clusters": int(d["_vc_nested"].nunique()),
        "tau2_group": tau2_group,
        "tau_group": math.sqrt(max(tau2_group, 0.0)),
        "tau2_slope": tau2_slope,
        "tau_slope": math.sqrt(max(tau2_slope, 0.0)) if not math.isnan(tau2_slope) else float("nan"),
        "tau2_vc": tau2_vc,
        "tau2_paper_vc": tau2_paper_vc,
        "nested_paper_vc": nest_paper,
        "n_papers": int(d["paper_ID"].nunique()),
        "sigma2_resid": sigma2_resid,
        "resid_excess_kurtosis": kurt,
        "resid_skewness": skew,
        "fe_rows": fe_rows,
    }


def fit_depth_within_between_lmm(
    df: pd.DataFrame,
    y_col: str,
    x_col: str,
    group_col: str = "paper_ID",
    vc_col: str = "coord_001",
) -> dict[str, Any]:
    """Within/between-study decomposition + by-study random slope for x_within."""
    d = df.dropna(subset=[y_col, x_col]).copy()
    st_means = d.groupby(group_col)[x_col].transform("mean")
    d["x_between"] = st_means
    d["x_within"] = d[x_col] - st_means
    res = fit_nested_lmm(
        d,
        y_col=y_col,
        group_col=group_col,
        vc_col=vc_col,
        formula_rhs="1 + x_within + x_between",
        re_formula="~x_within",
    )
    res["n_dropped_na"] = int(len(df) - len(d))
    return res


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


def build_connected_components(df: pd.DataFrame, coord_col: str) -> tuple[set[str], dict[str, str], list[list[str]]]:
    c_papers = df.groupby(coord_col)["paper_ID"].nunique()
    shared_coords = set(c_papers[c_papers > 1].index)
    adj: dict[str, set[str]] = defaultdict(set)
    for _, grp in df[df[coord_col].isin(shared_coords)].groupby(coord_col):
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


def format_level_counts(df: pd.DataFrame, col: str, unit_col: str = "paper_ID", unit_label: str = "studies") -> tuple[str, list[str]]:
    parts = []
    low_levels = []
    for lvl, grp in df.groupby(col, sort=True):
        n_u = int(grp[unit_col].nunique())
        n_sa = int(len(grp))
        parts.append(f"{lvl}: {n_u} {unit_label} ({n_sa} samples)")
        if n_u < MIN_INTERPRETABLE_LEVEL_STUDIES:
            low_levels.append(f"{lvl} ({n_u} {unit_label}, {n_sa} samples)")
    return "; ".join(parts), low_levels


def omnibus_test_entry(name: str, hypothesis: str, stat_val: float, metric: str, p_val: float, n: int, notes: str) -> dict[str, Any]:
    """Schema/stats.schema.json requires numeric ci_low/ci_high (not nullable), so repeat point stat and document."""
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": float(stat_val),
        "effect_size_metric": metric,
        "ci_low": float(stat_val),
        "ci_high": float(stat_val),
        "ci_level": CI_LEVEL,
        "p_value": float(p_val),
        "n": int(n),
        "alternative": "two-sided",
        "notes": f"{notes} CI undefined for omnibus test statistic; schema/stats.schema.json requires numeric ci_low/ci_high so point statistic is repeated.",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze ITS1 vs ITS2 ECM share for hyphae-2026-0002")
    parser.add_argument("--node-dir", default="nodes/hyphae-2026-0002")
    parser.add_argument(
        "--node0001-parquet",
        default="nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet",
        help="Optional path to hyphae-2026-0001 platinum sample table for cross-node overlap diagnostic",
    )
    args = parser.parse_args()

    node_dir = Path(args.node_dir)
    in_dir = node_dir / "data" / "input"
    out_dir = node_dir / "data" / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    samples = pd.read_parquet(in_dir / "paired_its1_its2_forest_samples.parquet")
    genera = pd.read_parquet(in_dir / "paired_ecm_genera.parquet")
    thresh_df = pd.read_parquet(in_dir / "threshold_sensitivity_samples_min200.parquet")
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
    samples["has_ecm_either"] = (samples["ecm_primary_reads_its1"] > 0) | (samples["ecm_primary_reads_its2"] > 0)
    samples["single_marker_zero_ecm"] = (samples["ecm_primary_reads_its1"] == 0) ^ (samples["ecm_primary_reads_its2"] == 0)

    # Study-level summary table & cohort metadata CSV (with ECM prevalence & unmatched shares)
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
        n_ecm_1 = int((grp["ecm_primary_reads_its1"] > 0).sum())
        n_ecm_2 = int((grp["ecm_primary_reads_its2"] > 0).sum())
        n_ecm_either = int(grp["has_ecm_either"].sum())
        study_rows.append(
            {
                "paper_ID": pid,
                "n_samples": n_g,
                "qualifies_primary_min5": n_g >= PRIMARY_MIN_STUDY_N,
                "n_ecm_bearing_samples": n_ecm_either,
                "ecm_prevalence_its1": float(n_ecm_1 / n_g),
                "ecm_prevalence_its2": float(n_ecm_2 / n_g),
                "ecm_prevalence_either": float(n_ecm_either / n_g),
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
                "median_unmatched_share_its1": float(np.median(grp["ft_unmatched_share_its1"])),
                "median_unmatched_share_its2": float(np.median(grp["ft_unmatched_share_its2"])),
                "median_diff_unmatched_share": float(np.median(grp["diff_ft_unmatched_share"])),
                "median_diff_ecm_share_of_ft_matched": float(np.nanmedian(grp["diff_ecm_share_of_ft_matched"])),
                "median_ecm_share_its1": float(np.median(grp["ecm_primary_share_its1"])),
                "median_ecm_share_its2": float(np.median(grp["ecm_primary_share_its2"])),
                "median_diff_ecm_primary_share": float(np.median(grp["diff_ecm_primary_share"])),
                "mean_diff_ecm_primary_share": float(np.mean(grp["diff_ecm_primary_share"])),
                "median_diff_rarefied_1000": float(np.median(grp["diff_rarefied_ecm_primary_share_1000"])),
                "median_diff_rarefied_10draw_mean": float(np.median(grp["diff_rarefied_10draw_mean_ecm_primary_share"])),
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
    min5_pids = set(study_min5["paper_ID"])
    samples_min5 = samples[samples["paper_ID"].isin(min5_pids)].reset_index(drop=True)

    meta_cols = [
        "paper_ID",
        "n_samples",
        "qualifies_primary_min5",
        "n_ecm_bearing_samples",
        "ecm_prevalence_its1",
        "ecm_prevalence_its2",
        "ecm_prevalence_either",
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
        "median_unmatched_share_its1",
        "median_unmatched_share_its2",
        "median_ecm_share_its1",
        "median_ecm_share_its2",
        "median_diff_ecm_primary_share",
        "mean_logit_diff",
    ]
    study_df[meta_cols].to_csv(out_dir / "study_cohort_metadata.csv", index=False)

    tests: list[dict[str, Any]] = []
    diagnostics: list[dict[str, Any]] = []
    lmm_all_fe_rows: list[dict[str, Any]] = []
    seed_counter = RANDOM_SEED

    def next_seed() -> int:
        nonlocal seed_counter
        seed_counter += 1
        return seed_counter

    # =========================================================================
    # 1. PRIMARY ANALYSIS (PRE-SPECIFIED: studies with >= 5 samples) + FLOOR/PRATT
    # =========================================================================
    primary_name = "primary_study_paired_wilcoxon_ecm_share_min5"
    primary_test = paired_wilcoxon_test(
        study_min5["median_diff_ecm_primary_share"].to_numpy(),
        seed=next_seed(),
        name=primary_name,
        hypothesis=(
            f"Pre-specified primary test: across unmanipulated forest-soil studies with >= {PRIMARY_MIN_STUDY_N} "
            "paired ITSboth samples, the study-median within-sample difference in primary ECM read share "
            "(ITS2 minus ITS1 subregion) differs from zero."
        ),
        metric="hodges_lehmann_pseudomedian_diff_proportion",
        extra_note=(
            f"Pre-specified primary analysis across {n_studies_min5} studies ({n_samples_min5} samples; "
            f"excluded n<{PRIMARY_MIN_STUDY_N}: {excl_min5_str}). "
            f"Median study-median ITS1 ECM share={float(np.median(study_min5['median_ecm_share_its1'])):.4f}, "
            f"ITS2={float(np.median(study_min5['median_ecm_share_its2'])):.4f}."
        ),
    )
    tests.append(primary_test)

    # Pratt zero-handling sensitivity on primary >=5 studies
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_primary_share"].to_numpy(),
            seed=next_seed(),
            name="check_floor_primary_pratt_zeros_wilcoxon_min5",
            hypothesis=(
                f"With Pratt zero-handling, study-median primary ECM share difference (ITS2 minus ITS1) "
                f"differs from zero across studies with >= {PRIMARY_MIN_STUDY_N} samples."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note="Pratt zero-handling sensitivity retaining zero-median studies in rank assignment.",
            zero_method="pratt",
        )
    )

    # Floor-effect sensitivity: restrict to ECM-bearing samples (>0 ECM reads in at least one marker)
    ecm_bearing = samples[samples["has_ecm_either"]].copy()
    eb_st = ecm_bearing.groupby("paper_ID").agg(
        n=("sample_ID", "count"),
        med=("diff_ecm_primary_share", "median"),
    )
    eb_min5 = eb_st[eb_st["n"] >= PRIMARY_MIN_STUDY_N]
    tests.append(
        paired_wilcoxon_test(
            eb_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_floor_ecm_bearing_samples_wilcoxon_min5",
            hypothesis=(
                f"Restricted to ECM-bearing samples (ECM reads >0 in at least one marker) and studies "
                f"with >= {PRIMARY_MIN_STUDY_N} such samples, study-median ECM share difference differs from zero."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Retained {int(eb_min5['n'].sum())}/{n_samples} ECM-bearing samples across "
                f"{int(len(eb_min5))}/{n_studies} studies (excluded {n_studies - int(len(eb_min5))} studies with <{PRIMARY_MIN_STUDY_N} ECM-bearing samples)."
            ),
        )
    )
    tests.append(
        paired_wilcoxon_test(
            eb_st["med"].to_numpy(),
            seed=next_seed(),
            name="check_floor_ecm_bearing_samples_wilcoxon_all",
            hypothesis=(
                "Restricted to ECM-bearing samples (ECM reads >0 in at least one marker) across all "
                "ECM-bearing studies, study-median ECM share difference differs from zero."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Retained {int(len(ecm_bearing))}/{n_samples} ECM-bearing samples across "
                f"{int(len(eb_st))}/{n_studies} studies."
            ),
        )
    )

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
            extra_note=f"All {n_studies} studies ({n_samples} paired samples).",
        )
    )

    # Companion study-level paired logit t-tests (min5 and all-25)
    tests.append(
        paired_one_sample_ttest(
            study_min5["mean_logit_diff"].to_numpy(),
            name="secondary_study_paired_logit_ttest_min5",
            hypothesis=(
                f"Across studies with >= {PRIMARY_MIN_STUDY_N} samples, study-mean within-sample "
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
                "Across all qualifying studies, study-mean within-sample logit difference in "
                "primary ECM share (ITS2 minus ITS1, eps=1e-4) differs from zero."
            ),
            metric="mean_study_logit_diff_its2_minus_its1",
            extra_note=f"Unweighted across {n_studies} studies ({n_samples} samples); eps={DEFAULT_LOGIT_EPS}.",
        )
    )

    # =========================================================================
    # 2. SECONDARY: SAMPLE-LEVEL LMMs (ALL-25 & MIN5 + n<5 LOO INFLUENCE) + META
    # =========================================================================
    lmm_unadj = fit_nested_lmm(samples, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1")
    for r in lmm_unadj["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_unadjusted_all25", **r})
    b0 = lmm_unadj["fe_rows"][0]
    t_pi_lmm = float(stats.t.ppf(0.975, df=max(lmm_unadj["n_groups"] - 2, 1)))
    pi_half_lmm = t_pi_lmm * math.sqrt(b0["se"] ** 2 + lmm_unadj["tau2_group"])
    tests.append(
        {
            "name": "secondary_lmm_logit_diff_unadjusted",
            "hypothesis": (
                "In a sample-level linear mixed model (all studies) with paper_ID random intercept and "
                "nested 0.01-degree coordinate-cluster variance component, logit ECM share difference differs from zero."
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
                f"SE={b0['se']:.6f}, exp(beta)={b0['odds_ratio']:.4f} (odds ratio on the ECM share scale); "
                f"groups={lmm_unadj['n_groups']} studies, nested_0.01deg_clusters={lmm_unadj['n_vc_clusters']}; "
                f"tau2_study={lmm_unadj['tau2_group']:.4f} (tau={lmm_unadj['tau_group']:.4f}), "
                f"tau2_coord001={lmm_unadj['tau2_vc']:.4f}, sigma2_resid={lmm_unadj['sigma2_resid']:.4f}, "
                f"95% PI=[{b0['beta'] - pi_half_lmm:.4f}, {b0['beta'] + pi_half_lmm:.4f}], "
                f"resid_excess_kurtosis={lmm_unadj['resid_excess_kurtosis']:.3f}."
            ),
        }
    )

    # Item 4: Refit LMM on studies with n >= 5 + LOO influence of each n < 5 study on tau2_study
    lmm_min5 = fit_nested_lmm(samples_min5, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1")
    for r in lmm_min5["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_unadjusted_min5", **r})
    bm5 = lmm_min5["fe_rows"][0]
    t_pi_m5 = float(stats.t.ppf(0.975, df=max(lmm_min5["n_groups"] - 2, 1)))
    pi_half_m5 = t_pi_m5 * math.sqrt(bm5["se"] ** 2 + lmm_min5["tau2_group"])
    tests.append(
        {
            "name": "secondary_lmm_logit_diff_min5",
            "hypothesis": (
                f"Restricted to studies with >= {PRIMARY_MIN_STUDY_N} samples, the nested LMM intercept "
                "for logit ECM share difference (ITS2 minus ITS1) differs from zero."
            ),
            "effect_size": bm5["beta"],
            "effect_size_metric": "lmm_fixed_intercept_logit_diff",
            "ci_low": bm5["ci_low"],
            "ci_high": bm5["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": bm5["p_value"],
            "n": lmm_min5["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_min5['optimizer']}, converged={lmm_min5['converged']}); "
                f"SE={bm5['se']:.6f}, exp(beta)={bm5['odds_ratio']:.4f} (odds ratio on the ECM share scale); "
                f"groups={lmm_min5['n_groups']} studies, tau2_study={lmm_min5['tau2_group']:.4f} "
                f"(vs {lmm_unadj['tau2_group']:.4f} across all {n_studies} studies), "
                f"95% PI=[{bm5['beta'] - pi_half_m5:.4f}, {bm5['beta'] + pi_half_m5:.4f}], "
                f"resid_excess_kurtosis={lmm_min5['resid_excess_kurtosis']:.3f}."
            ),
        }
    )

    small_study_loo = []
    for rec in excl_min5:
        spid = rec["paper_ID"]
        sub_loo = samples[samples["paper_ID"] != spid]
        lm_i = fit_nested_lmm(sub_loo, "logit_diff_ecm_primary", "paper_ID", "coord_001", "1")
        bi = lm_i["fe_rows"][0]
        small_study_loo.append(
            {
                "dropped_paper_ID": spid,
                "n_samples_dropped": int(rec["n_samples"]),
                "beta": bi["beta"],
                "se": bi["se"],
                "p_value": bi["p_value"],
                "tau2_study": lm_i["tau2_group"],
                "delta_tau2_vs_all25": lm_i["tau2_group"] - lmm_unadj["tau2_group"],
                "resid_excess_kurtosis": lm_i["resid_excess_kurtosis"],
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
                f"SE={dl['se']:.6f}, z={dl['z']:.4f}, exp(beta)={math.exp(dl['beta']):.4f} (odds ratio on ECM share scale), "
                f"tau2={dl['tau2']:.4f} (tau={dl['tau']:.4f}), I2={dl['I2_pct']:.1f}%, "
                f"Cochran Q={dl['Q']:.2f} (df={dl['Q_df']}, p={dl['Q_p']:.3e}), "
                f"95% PI=[{dl['pi_low']:.4f}, {dl['pi_high']:.4f}]."
            ),
        }
    )

    # =========================================================================
    # 3(a). EQUAL-DEPTH HYPERGEOMETRIC RAREFACTION (SINGLE & 10-DRAW MEAN)
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_1000"].to_numpy(),
            seed=next_seed(),
            name="check_a_rarefied_1000_ecm_share_wilcoxon_min5",
            hypothesis=f"After equal-depth 1,000-read rarefaction per marker, study-median primary ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Single draw to 1,000 reads/marker (seed={RANDOM_SEED}); 0 samples dropped.",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_df["median_diff_rarefied_1000"].to_numpy(),
            seed=next_seed(),
            name="check_a_rarefied_1000_ecm_share_wilcoxon_all",
            hypothesis="After equal-depth 1,000-read rarefaction per marker, study-median primary ECM share difference differs from zero across all studies.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Single draw to 1,000 reads/marker (seed={RANDOM_SEED}); all {n_studies} studies.",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_10draw_mean"].to_numpy(),
            seed=next_seed(),
            name="check_a_rarefied_10draw_mean_ecm_share_wilcoxon_min5",
            hypothesis=f"Averaged over 10 independent 1,000-read rarefaction draws per marker, study-median primary ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"10 deterministic hypergeometric draws (seeds {RANDOM_SEED}..{RANDOM_SEED + 9}) averaged per sample.",
        )
    )
    tests.append(
        paired_one_sample_ttest(
            study_min5["mean_logit_diff_rarefied_1000"].to_numpy(),
            name="check_a_rarefied_1000_ecm_share_logit_ttest_min5",
            hypothesis=f"After 1,000-read rarefaction per marker, study-mean logit primary ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="mean_study_logit_diff_its2_minus_its1",
            extra_note=f"Rarefied 1,000 reads/marker (seed={RANDOM_SEED}), eps={DEFAULT_LOGIT_EPS}.",
        )
    )

    # =========================================================================
    # 3(b) & ITEM 6. CROSS-STUDY OVERLAP AT EXACT COORDS AND coord_001 (~1 km)
    # =========================================================================
    shared_exact, paper_to_clust_exact, comps_exact = build_connected_components(samples, "coord_exact")
    multi_comps_exact = [c for c in comps_exact if len(c) > 1]
    dedup_exact = samples[~samples["coord_exact"].isin(shared_exact)].copy()
    dedup_ex_st = dedup_exact.groupby("paper_ID").agg(n=("sample_ID", "count"), med=("diff_ecm_primary_share", "median"))
    dedup_ex_min5 = dedup_ex_st[dedup_ex_st["n"] >= PRIMARY_MIN_STUDY_N]

    tests.append(
        paired_wilcoxon_test(
            dedup_ex_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b1_coord_exact_dedup_wilcoxon_min5",
            hypothesis=f"After excluding samples on cross-study shared exact (lat, lon) coordinates, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} remaining samples).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Excluded {int(len(samples) - len(dedup_exact))} samples on {len(shared_exact)} shared exact coords; retained {int(dedup_ex_min5['n'].sum())} samples across {int(len(dedup_ex_min5))} studies.",
        )
    )

    samples["study_cluster_exact"] = samples["paper_ID"].map(paper_to_clust_exact)
    cl_ex_st = samples.groupby("study_cluster_exact").agg(n=("sample_ID", "count"), med=("diff_ecm_primary_share", "median"))
    cl_ex_min5 = cl_ex_st[cl_ex_st["n"] >= PRIMARY_MIN_STUDY_N]
    tests.append(
        paired_wilcoxon_test(
            cl_ex_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b2_merged_exact_clusters_wilcoxon_min5",
            hypothesis=f"After merging paper_IDs sharing exact coordinates into independent clusters (>= {PRIMARY_MIN_STUDY_N} samples), cluster-median ECM share difference differs from zero.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"{int(len(cl_ex_min5))} clusters with n>={PRIMARY_MIN_STUDY_N} (all exact clusters={len(comps_exact)}); multi-study clusters={multi_comps_exact}.",
        )
    )

    # Item 6: coord_001 (~1 km) cross-study deduplication and connected-component merging
    shared_001, paper_to_clust_001, comps_001 = build_connected_components(samples, "coord_001")
    multi_comps_001 = [c for c in comps_001 if len(c) > 1]
    dedup_001 = samples[~samples["coord_001"].isin(shared_001)].copy()
    dedup_001_st = dedup_001.groupby("paper_ID").agg(n=("sample_ID", "count"), med=("diff_ecm_primary_share", "median"))
    dedup_001_min5 = dedup_001_st[dedup_001_st["n"] >= PRIMARY_MIN_STUDY_N]

    tests.append(
        paired_wilcoxon_test(
            dedup_001_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b3_coord_001_dedup_wilcoxon_min5",
            hypothesis=f"After excluding samples on cross-study shared 0.01-degree (~1 km) cells, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} remaining samples).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Excluded {int(len(samples) - len(dedup_001))} samples across {len(shared_001)} shared 0.01-deg cells; retained {int(dedup_001_min5['n'].sum())} samples across {int(len(dedup_001_min5))} studies.",
        )
    )

    samples["study_cluster_001"] = samples["paper_ID"].map(paper_to_clust_001)
    cl_001_st = samples.groupby("study_cluster_001").agg(
        n=("sample_ID", "count"),
        med=("diff_ecm_primary_share", "median"),
        mean_logit=("logit_diff_ecm_primary", "mean"),
        platform=("sequencing_platform", lambda s: "|".join(sorted(s.unique()))),
        primers=("PCR_primers", lambda s: "|".join(sorted(s.unique()))),
    ).reset_index()
    cl_001_min5 = cl_001_st[cl_001_st["n"] >= PRIMARY_MIN_STUDY_N]

    tests.append(
        paired_wilcoxon_test(
            cl_001_min5["med"].to_numpy(),
            seed=next_seed(),
            name="check_b4_merged_001_clusters_wilcoxon_min5",
            hypothesis=f"After merging paper_IDs sharing 0.01-degree (~1 km) cells into independent clusters (>= {PRIMARY_MIN_STUDY_N} samples), cluster-median ECM share difference differs from zero.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"{int(len(cl_001_min5))} clusters with n>={PRIMARY_MIN_STUDY_N} (all 0.01-deg clusters={len(comps_001)}); multi-study clusters={multi_comps_001}.",
        )
    )

    lmm_cl001 = fit_nested_lmm(samples, "logit_diff_ecm_primary", "study_cluster_001", "coord_001", "1")
    for r in lmm_cl001["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_merged_001_clusters", **r})
    bc001 = lmm_cl001["fe_rows"][0]
    tests.append(
        {
            "name": "check_b4_merged_001_clusters_lmm",
            "hypothesis": "In a nested LMM grouped by 0.01-degree (~1 km) connected-component study clusters, with paper_ID nested within cluster, logit ECM share difference differs from zero.",
            "effect_size": bc001["beta"],
            "effect_size_metric": "lmm_fixed_intercept_logit_diff",
            "ci_low": bc001["ci_low"],
            "ci_high": bc001["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": bc001["p_value"],
            "n": lmm_cl001["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM ({lmm_cl001['optimizer']}, converged={lmm_cl001['converged']}); SE={bc001['se']:.6f}, "
                f"groups={lmm_cl001['n_groups']} 0.01-deg clusters, paper_ID nested as variance component within cluster "
                f"(nested_paper_vc={lmm_cl001['nested_paper_vc']}, n_papers={lmm_cl001['n_papers']}), coord_001 nested within paper_ID; "
                f"tau2_cluster={lmm_cl001['tau2_group']:.4f}, tau2_paper={lmm_cl001['tau2_paper_vc']:.4f}, tau2_coord={lmm_cl001['tau2_vc']:.4f}, "
                f"resid_excess_kurtosis={lmm_cl001['resid_excess_kurtosis']:.3f}."
            ),
        }
    )

    # =========================================================================
    # ITEM 1. DEPTH-RATIO SLOPE (NON-COUPLED REFITS + RANDOM SLOPE + WITHIN/BETWEEN + STUDY-LEVEL)
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_log_depth_ratio"].to_numpy(),
            seed=next_seed(),
            name="check_c_marker_depth_difference_wilcoxon_min5",
            hypothesis=f"Within studies (>= {PRIMARY_MIN_STUDY_N} samples), genus-assigned sequencing depth differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_log_depth_ratio",
            extra_note=f"Overall median ITS1 genus reads={float(np.median(samples['genus_assigned_reads_its1'])):.1f}, ITS2={float(np.median(samples['genus_assigned_reads_its2'])):.1f}.",
        )
    )

    # Study-level test: Spearman & OLS across >=5-sample studies (median log depth ratio vs median ECM contrast)
    sp_r, sp_p = stats.spearmanr(study_min5["median_log_depth_ratio"], study_min5["median_diff_ecm_primary_share"])
    ols_res = stats.linregress(study_min5["median_log_depth_ratio"], study_min5["median_diff_ecm_primary_share"])
    t_ols_crit = float(stats.t.ppf(0.975, df=n_studies_min5 - 2))
    # Fisher z CI for Spearman rho
    z_sp = np.arctanh(np.clip(sp_r, -0.9999, 0.9999))
    se_z = 1.0 / math.sqrt(max(n_studies_min5 - 3, 1))
    sp_lo = float(np.tanh(z_sp - 1.959963984540054 * se_z))
    sp_hi = float(np.tanh(z_sp + 1.959963984540054 * se_z))
    tests.append(
        {
            "name": "check_c_study_level_depth_vs_ecm_spearman_min5",
            "hypothesis": f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), study-median log(ITS2/ITS1 depth) correlates with study-median ECM share contrast.",
            "effect_size": float(sp_r),
            "effect_size_metric": "spearman_rho",
            "ci_low": sp_lo,
            "ci_high": sp_hi,
            "ci_level": CI_LEVEL,
            "p_value": float(sp_p),
            "n": n_studies_min5,
            "alternative": "two-sided",
            "notes": (
                f"Study-level Spearman rho={float(sp_r):.4f} (p={float(sp_p):.4g}, Fisher-z 95% CI); "
                f"companion OLS slope={float(ols_res.slope):.5f} (SE={float(ols_res.stderr):.5f}, "
                f"95% CI=[{float(ols_res.slope - t_ols_crit * ols_res.stderr):.5f}, {float(ols_res.slope + t_ols_crit * ols_res.stderr):.5f}], "
                f"p={float(ols_res.pvalue):.4g}, R2={float(ols_res.rvalue**2):.4f})."
            ),
        }
    )

    # Depth random-slope within/between LMMs: total reads (check_c1), non-ECM reads (check_c2,
    # definitionally coupled, reported as a diagnostic only), rarefied outcome (check_c3, still
    # coupled through genus assignment), and single-marker-zero-excluded refit (check_c4).
    n_single_marker_zero = int(samples["single_marker_zero_ecm"].sum())
    depth_specs = [
        (
            "check_c1_depth_total_reads_lmm_within_slope",
            "lmm_depth_total_reads_rs",
            samples,
            "logit_diff_ecm_primary",
            "log_total_depth_ratio_its2_its1",
            "Using total_reads ratio (unconfounded by genus-assignment coupling), within-study log(total_ITS2/total_ITS1) is associated with logit ECM share difference (random-slope LMM).",
        ),
        (
            "check_c2_depth_non_ecm_reads_lmm_within_slope",
            "lmm_depth_non_ecm_reads_rs",
            samples,
            "logit_diff_ecm_primary",
            "log_non_ecm_depth_ratio_its2_its1",
            "Diagnostic only (not in the BH-FDR family): the non-ECM genus-read ratio is definitionally coupled to the outcome because logit(ECM share) = log(ECM reads) - log(non-ECM reads); a negative slope is expected by construction.",
        ),
        (
            "check_c3_depth_rarefied_1000_outcome_lmm_within_slope",
            "lmm_depth_rarefied_outcome_rs",
            samples,
            "logit_diff_rarefied_1000",
            "log_depth_ratio_its2_its1",
            "With equal-depth 1,000-read rarefied logit ECM share difference as outcome, within-study log(ITS2/ITS1 assigned depth) is associated with the rarefied contrast (random-slope LMM). Still coupled through genus assignment: the assigned-depth predictor and the rarefied outcome share the same genus-assigned reads.",
        ),
        (
            "check_c4_depth_excl_single_marker_zero_lmm_within_slope",
            "lmm_depth_excl_single_zero_rs",
            samples[~samples["single_marker_zero_ecm"]].copy(),
            "logit_diff_ecm_primary",
            "log_depth_ratio_its2_its1",
            "Excluding samples with zero ECM reads in only one marker, within-study log(ITS2/ITS1 assigned depth) is associated with logit ECM share difference (random-slope LMM).",
        ),
    ]

    depth_fits: dict[str, dict[str, Any]] = {}
    for tname, mlabel, df_in, ycol, xcol, hyp in depth_specs:
        dres = fit_depth_within_between_lmm(df_in, y_col=ycol, x_col=xcol)
        depth_fits[tname] = dres
        for r in dres["fe_rows"]:
            lmm_all_fe_rows.append({"model": mlabel, **r})
        rw = next(r for r in dres["fe_rows"] if r["term"] == "x_within")
        rb = next(r for r in dres["fe_rows"] if r["term"] == "x_between")
        ri = next(r for r in dres["fe_rows"] if r["term"] == "Intercept")
        depth_entry = (
            {
                "name": tname,
                "hypothesis": hyp,
                "effect_size": rw["beta"],
                "effect_size_metric": "lmm_within_study_random_slope",
                "ci_low": rw["ci_low"],
                "ci_high": rw["ci_high"],
                "ci_level": CI_LEVEL,
                "p_value": rw["p_value"],
                "n": dres["n_obs"],
                "alternative": "two-sided",
                "notes": (
                    f"REML MixedLM ({dres['optimizer']}, converged={dres['converged']}, re_formula='~x_within', "
                    f"n_obs={dres['n_obs']}, dropped_na={dres['n_dropped_na']}, groups={dres['n_groups']}); "
                    f"within-study slope={rw['beta']:.4f} (SE={rw['se']:.4f}, p={rw['p_value']:.4g}); "
                    f"between-study slope={rb['beta']:.4f} (SE={rb['se']:.4f}, p={rb['p_value']:.4g}); "
                    f"intercept={ri['beta']:.4f} (p={ri['p_value']:.4g}); "
                    f"tau2_intercept={dres['tau2_group']:.4f}, tau2_slope={dres['tau2_slope']:.4f} (tau_slope={dres['tau_slope']:.4f}), "
                    f"resid_excess_kurtosis={dres['resid_excess_kurtosis']:.3f}."
                ),
            }
        )
        if tname.startswith("check_c2_"):
            depth_c2_diag = depth_entry
        else:
            tests.append(depth_entry)

    def between_entry(name: str, hyp: str, dres: dict[str, Any], note_extra: str = "") -> dict[str, Any]:
        rb = next(r for r in dres["fe_rows"] if r["term"] == "x_between")
        rw = next(r for r in dres["fe_rows"] if r["term"] == "x_within")
        return {
            "name": name,
            "hypothesis": hyp,
            "effect_size": rb["beta"],
            "effect_size_metric": "lmm_between_study_slope",
            "ci_low": rb["ci_low"],
            "ci_high": rb["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": rb["p_value"],
            "n": dres["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"Between-study slope of the same REML random-slope MixedLM ({dres['optimizer']}, converged={dres['converged']}); "
                f"SE={rb['se']:.4f}; study groups={dres['n_groups']}; within-study slope of this model={rw['beta']:.4f} (p={rw['p_value']:.4g})."
                + (f" {note_extra}" if note_extra else "")
            ),
        }

    c1_all = depth_fits["check_c1_depth_total_reads_lmm_within_slope"]
    c4_all = depth_fits["check_c4_depth_excl_single_marker_zero_lmm_within_slope"]
    tests.append(between_entry(
        "check_c1_depth_total_reads_lmm_between_slope",
        "Between studies, the study-mean log(total_ITS2/total_ITS1) is associated with logit ECM share difference (random-slope LMM, all studies).",
        c1_all,
    ))
    tests.append(between_entry(
        "check_c4_depth_excl_single_marker_zero_lmm_between_slope",
        "Between studies, excluding samples with zero ECM reads in only one marker, the study-mean log(ITS2/ITS1 assigned depth) is associated with logit ECM share difference (random-slope LMM).",
        c4_all,
    ))

    # Refit check_c1 on studies with >= PRIMARY_MIN_STUDY_N samples
    min5_ids = set(study_min5["paper_ID"])
    samples_min5 = samples[samples["paper_ID"].isin(min5_ids)].copy()
    c1_min5 = fit_depth_within_between_lmm(samples_min5, y_col="logit_diff_ecm_primary", x_col="log_total_depth_ratio_its2_its1")
    for r in c1_min5["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_depth_total_reads_rs_min5", **r})
    rw5 = next(r for r in c1_min5["fe_rows"] if r["term"] == "x_within")
    tests.append({
        "name": "check_c1_depth_total_reads_lmm_within_slope_min5",
        "hypothesis": f"Restricting to studies with >= {PRIMARY_MIN_STUDY_N} samples, within-study log(total_ITS2/total_ITS1) is associated with logit ECM share difference (random-slope LMM).",
        "effect_size": rw5["beta"],
        "effect_size_metric": "lmm_within_study_random_slope",
        "ci_low": rw5["ci_low"],
        "ci_high": rw5["ci_high"],
        "ci_level": CI_LEVEL,
        "p_value": rw5["p_value"],
        "n": c1_min5["n_obs"],
        "alternative": "two-sided",
        "notes": f"REML MixedLM ({c1_min5['optimizer']}, converged={c1_min5['converged']}); SE={rw5['se']:.4f}; study groups={c1_min5['n_groups']}; samples={c1_min5['n_obs']}.",
    })
    tests.append(between_entry(
        "check_c1_depth_total_reads_lmm_between_slope_min5",
        f"Restricting to studies with >= {PRIMARY_MIN_STUDY_N} samples, the between-study log(total_ITS2/total_ITS1) slope of logit ECM share difference differs from zero.",
        c1_min5,
    ))

    # Study-level OLS: median log depth ratio vs median ECM contrast, n>=5 studies
    ols_ci_lo = float(ols_res.slope - t_ols_crit * ols_res.stderr)
    ols_ci_hi = float(ols_res.slope + t_ols_crit * ols_res.stderr)
    tests.append({
        "name": "check_c_study_level_depth_vs_ecm_ols_min5",
        "hypothesis": f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), the OLS slope of study-median ECM share contrast on study-median log(ITS2/ITS1 genus-assigned depth) differs from zero.",
        "effect_size": float(ols_res.slope),
        "effect_size_metric": "ols_slope_median_contrast_per_median_log_depth_ratio",
        "ci_low": ols_ci_lo,
        "ci_high": ols_ci_hi,
        "ci_level": CI_LEVEL,
        "p_value": float(ols_res.pvalue),
        "n": int(n_studies_min5),
        "alternative": "two-sided",
        "notes": f"Study-level OLS (scipy.stats.linregress), SE={float(ols_res.stderr):.5f}, intercept={float(ols_res.intercept):.5f}, R2={float(ols_res.rvalue**2):.4f}; outcome is the study-median proportion contrast (not logit).",
    })

    # Leverage of single studies on between-study depth slopes (diagnostics, not tests)
    lev_studies = ["Weissbecker_2019_6A75", "Bissett_AAAA_2016"]
    lev_parts = []
    lev_store = {}
    for lev in lev_studies:
        c1_drop = fit_depth_within_between_lmm(samples[samples["paper_ID"] != lev], "logit_diff_ecm_primary", "log_total_depth_ratio_its2_its1")
        c4_base_df = samples[~samples["single_marker_zero_ecm"]]
        c4_drop = fit_depth_within_between_lmm(c4_base_df[c4_base_df["paper_ID"] != lev], "logit_diff_ecm_primary", "log_depth_ratio_its2_its1")
        st_drop = study_min5[study_min5["paper_ID"] != lev]
        ols_drop = stats.linregress(st_drop["median_log_depth_ratio"], st_drop["median_diff_ecm_primary_share"])
        def _b(d):
            return next(r for r in d["fe_rows"] if r["term"] == "x_between")
        def _w(d):
            return next(r for r in d["fe_rows"] if r["term"] == "x_within")
        b1, b1d = _b(c1_all), _b(c1_drop)
        b4, b4d = _b(c4_all), _b(c4_drop)
        lev_store[lev] = (b1d, b4d, ols_drop)
        lev_parts.append(
            f"drop {lev} (n={int((samples['paper_ID'] == lev).sum())} samples): "
            f"c1 between {b1['beta']:.4f} (p={b1['p_value']:.4g}) -> {b1d['beta']:.4f} (p={b1d['p_value']:.4g}), change={b1d['beta'] - b1['beta']:+.4f}; "
            f"c1 within { _w(c1_all)['beta']:.4f} -> {_w(c1_drop)['beta']:.4f}; "
            f"c4 between {b4['beta']:.4f} (p={b4['p_value']:.4g}) -> {b4d['beta']:.4f} (p={b4d['p_value']:.4g}), change={b4d['beta'] - b4['beta']:+.4f}; "
            f"study-level OLS {float(ols_res.slope):.5f} (p={float(ols_res.pvalue):.4g}) -> {float(ols_drop.slope):.5f} (p={float(ols_drop.pvalue):.4g}, n={int(len(st_drop))} studies)"
        )
    both_drop_ids = set(lev_studies)
    c1_both = fit_depth_within_between_lmm(samples[~samples["paper_ID"].isin(both_drop_ids)], "logit_diff_ecm_primary", "log_total_depth_ratio_its2_its1")
    c4_both = fit_depth_within_between_lmm(c4_base_df[~c4_base_df["paper_ID"].isin(both_drop_ids)], "logit_diff_ecm_primary", "log_depth_ratio_its2_its1")
    st_both = study_min5[~study_min5["paper_ID"].isin(both_drop_ids)]
    ols_both = stats.linregress(st_both["median_log_depth_ratio"], st_both["median_diff_ecm_primary_share"])
    b1b = next(r for r in c1_both["fe_rows"] if r["term"] == "x_between")
    b4b = next(r for r in c4_both["fe_rows"] if r["term"] == "x_between")
    lev_parts.append(
        f"drop both: c1 between -> {b1b['beta']:.4f} (p={b1b['p_value']:.4g}); c4 between -> {b4b['beta']:.4f} (p={b4b['p_value']:.4g}); "
        f"study-level OLS -> {float(ols_both.slope):.5f} (p={float(ols_both.pvalue):.4g}, n={int(len(st_both))})"
    )
    depth_leverage_detail = "; ".join(lev_parts) + "."

    # Depth strata (ITS2 deeper vs ITS1 deeper/equal)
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
                hypothesis=f"Within depth stratum '{label}', study-median primary ECM share difference differs from zero.",
                metric="hodges_lehmann_pseudomedian_diff_proportion",
                extra_note=f"Stratum {label}: {int(len(st_med))} studies, {int(len(sub_d))} samples.",
            )
        )

    # =========================================================================
    # 3(d). ECM GENUS RICHNESS & GENUS PROPORTION (PRIMARY >=5 STUDIES)
    # =========================================================================
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_richness"].to_numpy(),
            seed=next_seed(),
            name="check_d_raw_ecm_richness_wilcoxon_min5",
            hypothesis=f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), raw primary ECM genus richness differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_genera",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_ecm_richness_1000"].to_numpy(),
            seed=next_seed(),
            name="check_d_rarefied_1000_ecm_richness_wilcoxon_min5",
            hypothesis=f"After 1,000-read rarefaction, primary ECM genus richness differs between ITS2 and ITS1 (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_genera",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_genus_prop"].to_numpy(),
            seed=next_seed(),
            name="check_d_raw_ecm_genus_proportion_wilcoxon_min5",
            hypothesis=f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), ECM proportion of detected genera differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_rarefied_ecm_genus_prop_1000"].to_numpy(),
            seed=next_seed(),
            name="check_d_rarefied_1000_ecm_genus_proportion_wilcoxon_min5",
            hypothesis=f"After 1,000-read rarefaction, ECM proportion of detected genera differs between ITS2 and ITS1 (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
        )
    )

    # =========================================================================
    # 3(e) & ITEM 2. LOSO + TOP-5 ECM GENERA + SUBCOMPOSITIONALLY RE-CLOSED LOGO
    # =========================================================================
    loso_rows = []
    for pid in study_min5["paper_ID"]:
        sub_s = study_min5[study_min5["paper_ID"] != pid]["median_diff_ecm_primary_share"].to_numpy()
        hl_i = hodges_lehmann(sub_s)
        w_i, p_i, m_i = wilcoxon_exact_or_perm(sub_s, perm_seed=next_seed())
        loso_rows.append(
            {
                "dropped_paper_ID": pid,
                "n_remaining_studies": int(len(sub_s)),
                "hl_pseudomedian": hl_i,
                "wilcoxon_W": w_i,
                "p_value": p_i,
                "method": m_i,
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

    top_gen_sub = genera[genera["genus"].isin(top_genera)]
    piv1_all = top_gen_sub.pivot(index="sample_ID", columns="genus", values="reads_its1").reindex(samples["sample_ID"]).fillna(0).astype(np.int64)
    piv2_all = top_gen_sub.pivot(index="sample_ID", columns="genus", values="reads_its2").reindex(samples["sample_ID"]).fillna(0).astype(np.int64)
    piv1 = piv1_all.reindex(samples_min5["sample_ID"])
    piv2 = piv2_all.reindex(samples_min5["sample_ID"])

    top_gen_report = []
    for g in top_genera:
        s1_g = piv1[g].to_numpy() / samples_min5["genus_assigned_reads_its1"].to_numpy()
        s2_g = piv2[g].to_numpy() / samples_min5["genus_assigned_reads_its2"].to_numpy()
        st_med_g = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy(), "diff_g": s2_g - s1_g}).groupby("paper_ID")["diff_g"].median()
        t_g = paired_wilcoxon_test(
            st_med_g.to_numpy(),
            seed=next_seed(),
            name=f"check_e_genus_{g}_wilcoxon_min5",
            hypothesis=f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), relative read share of ECM genus {g} differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Total cohort reads ITS1={int(gen_totals.loc[gen_totals['genus']==g, 'total_reads_its1'].iloc[0]):,}, "
                f"ITS2={int(gen_totals.loc[gen_totals['genus']==g, 'total_reads_its2'].iloc[0]):,}; "
                f"mean share in >=5-sample studies: ITS1={float(np.mean(s1_g)):.4f}, ITS2={float(np.mean(s2_g)):.4f}."
            ),
        )
        tests.append(t_g)

        # Item 2: Subcompositionally re-closed LOGO: (ecm - g) / (genus_assigned - g)
        den1 = samples_min5["genus_assigned_reads_its1"].to_numpy() - piv1[g].to_numpy()
        den2 = samples_min5["genus_assigned_reads_its2"].to_numpy() - piv2[g].to_numpy()
        valid_rc = (den1 > 0) & (den2 > 0)
        n_drop_rc = int((~valid_rc).sum())
        rc_s1 = (samples_min5["ecm_primary_reads_its1"].to_numpy()[valid_rc] - piv1[g].to_numpy()[valid_rc]) / den1[valid_rc]
        rc_s2 = (samples_min5["ecm_primary_reads_its2"].to_numpy()[valid_rc] - piv2[g].to_numpy()[valid_rc]) / den2[valid_rc]
        st_logo = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy()[valid_rc], "d": rc_s2 - rc_s1}).groupby("paper_ID")["d"].median()
        t_logo = paired_wilcoxon_test(
            st_logo.to_numpy(),
            seed=next_seed(),
            name=f"check_e_logo_reclosed_excl_{g}_wilcoxon_min5",
            hypothesis=f"With subcompositional re-closure (ecm-g)/(assigned-g) excluding {g}, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Subcompositionally re-closed LOGO excluding {g} (dropped {n_drop_rc} samples with zero denominator).",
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
                "logo_reclosed_hl_diff_min5": t_logo["effect_size"],
                "logo_reclosed_p_value_min5": t_logo["p_value"],
            }
        )

    # Item 2: Cortinarius re-closed exclusion under merged exact AND merged coord_001 clusters
    if "Cortinarius" in top_genera:
        den1_c = samples["genus_assigned_reads_its1"].to_numpy() - piv1_all["Cortinarius"].to_numpy()
        den2_c = samples["genus_assigned_reads_its2"].to_numpy() - piv2_all["Cortinarius"].to_numpy()
        v_c = (den1_c > 0) & (den2_c > 0)
        rc_diff_c = (
            (samples["ecm_primary_reads_its2"].to_numpy()[v_c] - piv2_all["Cortinarius"].to_numpy()[v_c]) / den2_c[v_c]
            - (samples["ecm_primary_reads_its1"].to_numpy()[v_c] - piv1_all["Cortinarius"].to_numpy()[v_c]) / den1_c[v_c]
        )
        for cl_col, cl_tag, cl_label in (
            ("study_cluster_exact", "exact_clusters", "exact-coordinate merged study clusters"),
            ("study_cluster_001", "coord001_clusters", "0.01-degree (~1 km) merged study clusters"),
        ):
            tmp_c = pd.DataFrame({"cl": samples[cl_col].to_numpy()[v_c], "d": rc_diff_c})
            grp_c = tmp_c.groupby("cl").agg(n=("d", "count"), med=("d", "median"))
            grp_c_m5 = grp_c[grp_c["n"] >= PRIMARY_MIN_STUDY_N]
            tests.append(
                paired_wilcoxon_test(
                    grp_c_m5["med"].to_numpy(),
                    seed=next_seed(),
                    name=f"check_e_logo_reclosed_excl_Cortinarius_{cl_tag}_min5",
                    hypothesis=f"Excluding Cortinarius with re-closure under {cl_label} (>= {PRIMARY_MIN_STUDY_N} samples), cluster-median ECM share difference differs from zero.",
                    metric="hodges_lehmann_pseudomedian_diff_proportion",
                    extra_note=f"Subcompositionally re-closed Cortinarius exclusion across {int(len(grp_c_m5))} {cl_label} (dropped {int((~v_c).sum())} zero-denom samples).",
                )
            )

    # Re-closed LOGO excluding all top-5 ECM genera simultaneously
    all_top1 = piv1[top_genera].sum(axis=1).to_numpy()
    all_top2 = piv2[top_genera].sum(axis=1).to_numpy()
    den1_all = samples_min5["genus_assigned_reads_its1"].to_numpy() - all_top1
    den2_all = samples_min5["genus_assigned_reads_its2"].to_numpy() - all_top2
    v_all = (den1_all > 0) & (den2_all > 0)
    rc_all1 = (samples_min5["ecm_primary_reads_its1"].to_numpy()[v_all] - all_top1[v_all]) / den1_all[v_all]
    rc_all2 = (samples_min5["ecm_primary_reads_its2"].to_numpy()[v_all] - all_top2[v_all]) / den2_all[v_all]
    st_logo_all = pd.DataFrame({"paper_ID": samples_min5["paper_ID"].to_numpy()[v_all], "d": rc_all2 - rc_all1}).groupby("paper_ID")["d"].median()
    tests.append(
        paired_wilcoxon_test(
            st_logo_all.to_numpy(),
            seed=next_seed(),
            name="check_e_logo_reclosed_excl_all_top5_wilcoxon_min5",
            hypothesis=f"With re-closure excluding all top-{TOP_K_ECM_GENERA} ECM genera simultaneously, study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=f"Excluded {', '.join(top_genera)} with denominator re-closure (dropped {int((~v_all).sum())} zero-denom samples).",
        )
    )
    pd.DataFrame(top_gen_report).to_csv(out_dir / "top_ecm_genera.csv", index=False)

    # =========================================================================
    # ITEM 5. READ-THRESHOLD SENSITIVITY (200, 500, 2,000 GENUS-ASSIGNED READS)
    # =========================================================================
    thresh_summary_rows = []
    for thr in (200, 500, 1000, 2000):
        sub_t = thresh_df[thresh_df[f"pass_{thr}"]].copy()
        st_t = sub_t.groupby("paper_ID").agg(
            n=("sample_ID", "count"),
            med=("diff_ecm_primary_share", "median"),
            platform=("sequencing_platform", lambda s: "|".join(sorted(s.unique()))),
        ).reset_index()
        st_t_m5 = st_t[st_t["n"] >= PRIMARY_MIN_STUDY_N]
        plat_bal, _ = format_level_counts(sub_t, "sequencing_platform")
        plat_bal_m5, _ = format_level_counts(sub_t[sub_t["paper_ID"].isin(set(st_t_m5["paper_ID"]))], "sequencing_platform")
        hl_t = hodges_lehmann(st_t_m5["med"].to_numpy())
        thresh_summary_rows.append(
            {
                "threshold_reads_per_marker": thr,
                "n_samples_all": int(len(sub_t)),
                "n_studies_all": int(len(st_t)),
                "n_samples_min5": int(st_t_m5["n"].sum()),
                "n_studies_min5": int(len(st_t_m5)),
                "hl_min5": hl_t,
                "platform_balance_all": plat_bal,
                "platform_balance_min5": plat_bal_m5,
            }
        )
        if thr in THRESHOLD_SENSITIVITY_GRID:
            tests.append(
                paired_wilcoxon_test(
                    st_t_m5["med"].to_numpy(),
                    seed=next_seed(),
                    name=f"check_threshold_{thr}_reads_primary_wilcoxon_min5",
                    hypothesis=f"At >= {thr} genus-assigned reads per marker, study-median primary ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
                    metric="hodges_lehmann_pseudomedian_diff_proportion",
                    extra_note=(
                        f"Threshold >= {thr} reads/marker: {int(len(st_t_m5))} studies ({int(st_t_m5['n'].sum())} samples) with n>={PRIMARY_MIN_STUDY_N} "
                        f"[{plat_bal_m5}]; all qualifying: {int(len(st_t))} studies ({int(len(sub_t))} samples) [{plat_bal}]."
                    ),
                )
            )
    pd.DataFrame(thresh_summary_rows).to_csv(out_dir / "threshold_sensitivity.csv", index=False)

    # =========================================================================
    # 3(f) & ITEM 6. PLATFORM & PRIMER STRATIFICATION + HETEROGENEITY (STUDY & 0.01° CLUSTERS)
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
                    extra_note=f"Platform stratum {plat}: {int(len(grp))} studies with n>={PRIMARY_MIN_STUDY_N} ({int(grp['n_samples'].sum())} samples; {all_plat_n} studies total).",
                )
            )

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
                    extra_note=f"Primer stratum {prim}: {int(len(grp))} studies with n>={PRIMARY_MIN_STUDY_N} ({int(grp['n_samples'].sum())} samples; {all_prim_n} studies total).",
                )
            )

    # Study-level heterogeneity: platform
    plat_groups_med = [g["median_diff_ecm_primary_share"].to_numpy() for _, g in study_df.groupby("sequencing_platform", sort=True)]
    plat_groups_logit = [g["mean_logit_diff"].to_numpy() for _, g in study_df.groupby("sequencing_platform", sort=True)]
    plat_names = sorted(study_df["sequencing_platform"].unique().tolist())
    kw_plat = stats.kruskal(*plat_groups_med)
    anova_plat = stats.f_oneway(*plat_groups_logit)
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_platform_kruskal_wallis",
            "Study-median primary ECM share difference varies across sequencing_platform strata.",
            float(kw_plat.statistic),
            "kruskal_wallis_H_statistic",
            float(kw_plat.pvalue),
            n_studies,
            f"Kruskal-Wallis across platforms [{plat_counts_str}]; df={len(plat_names) - 1}.{plat_low_flag}",
        )
    )
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_platform_anova",
            "Study-mean logit primary ECM share difference varies across sequencing_platform strata.",
            float(anova_plat.statistic),
            "one_way_anova_F_statistic",
            float(anova_plat.pvalue),
            n_studies,
            f"Unweighted one-way ANOVA across platforms [{plat_counts_str}]; df1={len(plat_names) - 1}, df2={n_studies - len(plat_names)}.{plat_low_flag}",
        )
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
        omnibus_test_entry(
            "check_f_heterogeneity_platform_lmm_wald",
            "In the nested sample-level LMM, sequencing_platform moderates within-sample logit ECM share difference.",
            wald_plat["chi2"],
            "wald_chi2_statistic",
            wald_plat["p_value"],
            lmm_plat["n_obs"],
            f"Joint Wald test (df={wald_plat['df']}) in REML MixedLM (converged={lmm_plat['converged']}); [{plat_counts_str}].{plat_low_flag}",
        )
    )

    # Study-level heterogeneity: primers (multi-study primer groups represented by >= 2 studies)
    prim_study_counts = study_df["PCR_primers"].value_counts()
    interp_prims = sorted(prim_study_counts[prim_study_counts >= MIN_INTERPRETABLE_LEVEL_STUDIES].index.tolist())
    study_interp_prim = study_df[study_df["PCR_primers"].isin(interp_prims)]
    samples_interp_prim = samples[samples["PCR_primers"].isin(interp_prims)].copy()
    kw_prim_interp = stats.kruskal(*[g["median_diff_ecm_primary_share"].to_numpy() for _, g in study_interp_prim.groupby("PCR_primers", sort=True)])
    anova_prim_interp = stats.f_oneway(*[g["mean_logit_diff"].to_numpy() for _, g in study_interp_prim.groupby("PCR_primers", sort=True)])

    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_primers_multistudy_kruskal_wallis",
            "Study-median primary ECM share difference varies across multi-study PCR_primers groups.",
            float(kw_prim_interp.statistic),
            "kruskal_wallis_H_statistic",
            float(kw_prim_interp.pvalue),
            int(len(study_interp_prim)),
            f"Kruskal-Wallis across multi-study primer groups ({', '.join(interp_prims)}; n={int(len(study_interp_prim))} studies). All primers: [{prim_counts_str}].{prim_low_flag}",
        )
    )
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_primers_multistudy_anova",
            "Study-mean logit primary ECM share difference varies across multi-study PCR_primers groups.",
            float(anova_prim_interp.statistic),
            "one_way_anova_F_statistic",
            float(anova_prim_interp.pvalue),
            int(len(study_interp_prim)),
            f"Unweighted one-way ANOVA across multi-study primer groups ({', '.join(interp_prims)}; df1={len(interp_prims) - 1}, df2={int(len(study_interp_prim)) - len(interp_prims)}).{prim_low_flag}",
        )
    )

    # LMM primer contrast restricted to multi-study primer levels
    lmm_prim = fit_nested_lmm(
        samples_interp_prim,
        "logit_diff_ecm_primary",
        "paper_ID",
        "coord_001",
        "1 + C(PCR_primers, Treatment(reference='ITS9MUNngs/ITS4ngsUni'))",
    )
    for r in lmm_prim["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_moderator_primers_multistudy", **r})
    wald_prim = wald_moderator_test(lmm_prim["fit"], "C(PCR_primers")
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_primers_multistudy_lmm_wald",
            "In the nested LMM restricted to multi-study primer pairs, PCR_primers moderates logit ECM share difference.",
            wald_prim["chi2"],
            "wald_chi2_statistic",
            wald_prim["p_value"],
            lmm_prim["n_obs"],
            f"Joint Wald test (df={wald_prim['df']}) in REML MixedLM (converged={lmm_prim['converged']}) restricted to {', '.join(interp_prims)} ({int(len(study_interp_prim))} studies, {lmm_prim['n_obs']} samples).{prim_low_flag}",
        )
    )

    # Item 6: Platform & primer heterogeneity on 0.01-degree merged clusters (pure-platform/pure-primer clusters with >1 cluster/level)
    pure_plat_cl = cl_001_st[~cl_001_st["platform"].str.contains("|", regex=False)].copy()
    plat_cl_counts = pure_plat_cl["platform"].value_counts()
    keep_plat_cl = sorted(plat_cl_counts[plat_cl_counts >= 2].index.tolist())
    pure_plat_cl = pure_plat_cl[pure_plat_cl["platform"].isin(keep_plat_cl)]
    kw_plat_cl = stats.kruskal(*[g["med"].to_numpy() for _, g in pure_plat_cl.groupby("platform", sort=True)])
    an_plat_cl = stats.f_oneway(*[g["mean_logit"].to_numpy() for _, g in pure_plat_cl.groupby("platform", sort=True)])
    mixed_plat_cl = cl_001_st[cl_001_st["platform"].str.contains("|", regex=False)]["study_cluster_001"].tolist()
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_platform_001clusters_kruskal_wallis",
            "Across independent 0.01-degree merged study clusters, cluster-median ECM share difference varies by sequencing_platform.",
            float(kw_plat_cl.statistic),
            "kruskal_wallis_H_statistic",
            float(kw_plat_cl.pvalue),
            int(len(pure_plat_cl)),
            f"Pure-platform 0.01-deg clusters with >1 cluster/level ({dict(plat_cl_counts[keep_plat_cl])}); excluded mixed-platform merged cluster(s): {mixed_plat_cl}.",
        )
    )
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_platform_001clusters_anova",
            "Across independent 0.01-degree merged study clusters, cluster-mean logit ECM share difference varies by sequencing_platform.",
            float(an_plat_cl.statistic),
            "one_way_anova_F_statistic",
            float(an_plat_cl.pvalue),
            int(len(pure_plat_cl)),
            f"Unweighted ANOVA across pure-platform 0.01-deg clusters ({dict(plat_cl_counts[keep_plat_cl])}); excluded mixed-platform merged cluster(s): {mixed_plat_cl}.",
        )
    )

    # LMM platform & multi-study primer heterogeneity grouped by study_cluster_001
    lmm_plat_cl = fit_nested_lmm(
        samples,
        "logit_diff_ecm_primary",
        "study_cluster_001",
        "coord_001",
        "1 + C(sequencing_platform, Treatment(reference='PacBio'))",
    )
    for r in lmm_plat_cl["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_moderator_platform_001clusters", **r})
    wald_plat_cl = wald_moderator_test(lmm_plat_cl["fit"], "C(sequencing_platform")
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_platform_001clusters_lmm_wald",
            "In a nested LMM grouped by 0.01-degree merged study clusters, with paper_ID nested within cluster, sequencing_platform moderates logit ECM share difference.",
            wald_plat_cl["chi2"],
            "wald_chi2_statistic",
            wald_plat_cl["p_value"],
            lmm_plat_cl["n_obs"],
            f"Joint Wald test (df={wald_plat_cl['df']}) in REML MixedLM grouped by {lmm_plat_cl['n_groups']} 0.01-deg clusters (converged={lmm_plat_cl['converged']}); paper_ID nested as variance component within cluster (nested_paper_vc={lmm_plat_cl['nested_paper_vc']}, n_papers={lmm_plat_cl['n_papers']}), coord_001 nested within paper_ID; tau2_cluster={lmm_plat_cl['tau2_group']:.4f}, tau2_paper={lmm_plat_cl['tau2_paper_vc']:.4f}, tau2_coord={lmm_plat_cl['tau2_vc']:.4f}.",
        )
    )

    pure_prim_cl = cl_001_st[~cl_001_st["primers"].str.contains("|", regex=False)].copy()
    prim_cl_counts = pure_prim_cl["primers"].value_counts()
    keep_prim_cl = sorted(prim_cl_counts[prim_cl_counts >= 2].index.tolist())
    mixed_prim_cl = cl_001_st[cl_001_st["primers"].str.contains("|", regex=False)]["study_cluster_001"].tolist()
    prim_cl_identifiable = len(keep_prim_cl) >= 2
    if prim_cl_identifiable:
        pure_prim_cl = pure_prim_cl[pure_prim_cl["primers"].isin(keep_prim_cl)]
        kw_prim_cl = stats.kruskal(*[g["med"].to_numpy() for _, g in pure_prim_cl.groupby("primers", sort=True)])
        an_prim_cl = stats.f_oneway(*[g["mean_logit"].to_numpy() for _, g in pure_prim_cl.groupby("primers", sort=True)])
        tests.append(
            omnibus_test_entry(
                "check_f_heterogeneity_primers_001clusters_kruskal_wallis",
                "Across independent 0.01-degree merged clusters (>1 cluster/primer), cluster-median ECM share difference varies by PCR_primers.",
                float(kw_prim_cl.statistic),
                "kruskal_wallis_H_statistic",
                float(kw_prim_cl.pvalue),
                int(len(pure_prim_cl)),
                f"Pure-primer 0.01-deg clusters with >1 cluster/level ({dict(prim_cl_counts[keep_prim_cl])}); excluded mixed-primer merged cluster(s): {mixed_prim_cl}.",
            )
        )
        tests.append(
            omnibus_test_entry(
                "check_f_heterogeneity_primers_001clusters_anova",
                "Across independent 0.01-degree merged clusters (>1 cluster/primer), cluster-mean logit ECM share difference varies by PCR_primers.",
                float(an_prim_cl.statistic),
                "one_way_anova_F_statistic",
                float(an_prim_cl.pvalue),
                int(len(pure_prim_cl)),
                f"Unweighted ANOVA across pure-primer 0.01-deg clusters ({dict(prim_cl_counts[keep_prim_cl])}); excluded mixed-primer cluster(s): {mixed_prim_cl}.",
            )
        )

    lmm_prim_cl = fit_nested_lmm(
        samples_interp_prim,
        "logit_diff_ecm_primary",
        "study_cluster_001",
        "coord_001",
        "1 + C(PCR_primers, Treatment(reference='ITS9MUNngs/ITS4ngsUni'))",
    )
    for r in lmm_prim_cl["fe_rows"]:
        lmm_all_fe_rows.append({"model": "lmm_moderator_primers_001clusters", **r})
    wald_prim_cl = wald_moderator_test(lmm_prim_cl["fit"], "C(PCR_primers")
    tests.append(
        omnibus_test_entry(
            "check_f_heterogeneity_primers_001clusters_lmm_wald",
            "In a nested LMM grouped by 0.01-degree merged clusters (multi-study primers only), with paper_ID nested within cluster, PCR_primers moderates logit ECM share difference.",
            wald_prim_cl["chi2"],
            "wald_chi2_statistic",
            wald_prim_cl["p_value"],
            lmm_prim_cl["n_obs"],
            f"Joint Wald test (df={wald_prim_cl['df']}) in REML MixedLM grouped by {lmm_prim_cl['n_groups']} 0.01-deg clusters (converged={lmm_prim_cl['converged']}); primers={interp_prims}; paper_ID nested as variance component within cluster (nested_paper_vc={lmm_prim_cl['nested_paper_vc']}, n_papers={lmm_prim_cl['n_papers']}), coord_001 nested within paper_ID; tau2_cluster={lmm_prim_cl['tau2_group']:.4f}, tau2_paper={lmm_prim_cl['tau2_paper_vc']:.4f}, tau2_coord={lmm_prim_cl['tau2_vc']:.4f}.",
        )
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
            "notes": f"Disentangles platform from primer within ITS1F/ITS4 [{its1f_counts_str}]; converged={lmm_its1f_plat['converged']}.",
        }
    )

    # =========================================================================
    # 3(g). ALTERNATIVE ECM DEFINITION + GROK UNMATCHED-READ FALSIFICATION TESTS
    # =========================================================================
    ft_rec = input_schema["fungaltraits_reconciliation"]
    alt_note = (
        f"Alternative ECM ({ft_rec['n_ecm_alt_genera']} genera: non-empty exploration type or lineage; "
        f"adds {len(ft_rec['ecm_alt_added_vs_primary'])}, drops {len(ft_rec['ecm_alt_dropped_vs_primary'])} vs {ft_rec['n_ecm_primary_genera']} primary)."
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_alt_share"].to_numpy(),
            seed=next_seed(),
            name="check_g_alt_ecm_exploration_or_lineage_wilcoxon_min5",
            hypothesis=f"Under the alternative ECM definition (exploration type or lineage non-empty), study-median ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=alt_note,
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

    # Falsification check: unmatched-read share difference & ECM share over FT-matched reads
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_unmatched_share"].to_numpy(),
            seed=next_seed(),
            name="check_unmatched_read_share_diff_wilcoxon_min5",
            hypothesis=f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), the FungalTraits-unmatched fraction of genus-assigned reads differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note=(
                f"Pooled FT unmatched fraction: ITS1={ft_rec['scope_ft_unmatched_read_fraction_its1']:.4%}, "
                f"ITS2={ft_rec['scope_ft_unmatched_read_fraction_its2']:.4%}."
            ),
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_min5["median_diff_ecm_share_of_ft_matched"].to_numpy(),
            seed=next_seed(),
            name="check_ecm_share_of_ft_matched_reads_wilcoxon_min5",
            hypothesis=f"Restricting the denominator to FungalTraits-matched reads only, study-median primary ECM share difference differs from zero (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            extra_note="Sensitivity removing unmatched genera (e.g., Podila, Incertae sedis) from the denominator.",
        )
    )

    # =========================================================================
    # LOGIT_EPS SENSITIVITY GRID {1e-5, 1e-4, 1e-3}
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
                "hypothesis": f"With logit clipping eps={eps}, nested LMM intercept for logit ECM share difference differs from zero.",
                "effect_size": be["beta"],
                "effect_size_metric": "lmm_fixed_intercept_logit_diff",
                "ci_low": be["ci_low"],
                "ci_high": be["ci_high"],
                "ci_level": CI_LEVEL,
                "p_value": be["p_value"],
                "n": lmm_e["n_obs"],
                "alternative": "two-sided",
                "notes": f"LOGIT_EPS sensitivity at eps={eps}; REML MixedLM (converged={lmm_e['converged']}), SE={be['se']:.6f}, exp(beta)={be['odds_ratio']:.4f} (odds ratio).",
            }
        )

    # Genus-proportion variants excluding placeholder 'Incertae sedis' labels from the richness denominator
    st_noinc = (
        samples.groupby("paper_ID")
        .agg(
            n=("sample_ID", "count"),
            med_raw=("diff_ecm_primary_genus_prop_excl_incertae", "median"),
            med_rar=("diff_rarefied_ecm_primary_genus_prop_1000_excl_incertae", "median"),
        )
        .reset_index()
    )
    st_noinc_min5 = st_noinc[st_noinc["n"] >= PRIMARY_MIN_STUDY_N]
    tests.append(
        paired_wilcoxon_test(
            st_noinc_min5["med_raw"].to_numpy(),
            seed=next_seed(),
            name="check_d_raw_ecm_genus_proportion_excl_incertae_wilcoxon_min5",
            hypothesis=f"Across studies (>= {PRIMARY_MIN_STUDY_N} samples), the proportion of genera that are primary ECM, with placeholder 'Incertae sedis' labels excluded from the genus count, differs between ITS2 and ITS1.",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            extra_note="Denominator excludes genus labels containing 'Incertae sedis'.",
        )
    )
    tests.append(
        paired_wilcoxon_test(
            st_noinc_min5["med_rar"].to_numpy(),
            seed=next_seed(),
            name="check_d_rarefied_1000_ecm_genus_proportion_excl_incertae_wilcoxon_min5",
            hypothesis=f"After 1,000-read rarefaction, the proportion of genera that are primary ECM, with placeholder 'Incertae sedis' labels excluded, differs between ITS2 and ITS1 (>= {PRIMARY_MIN_STUDY_N} samples/study).",
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            extra_note="Rarefied 1,000 reads/marker; denominator excludes genus labels containing 'Incertae sedis'.",
        )
    )

    # =========================================================================
    # BH-FDR ACROSS ALL TESTS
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
    # DIAGNOSTICS (ALL DYNAMICALLY COMPUTED; ZERO HARD-CODING; NOT IN BH-FDR)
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
    raw_sha_detail = "; ".join(f"{k}={v['sha256']}" for k, v in sorted(input_schema["raw_inputs"].items()))

    # Item 7: Study contrast descriptives (mean, range, top Illumina outlier, descriptive platform sign split)
    mean_min5 = float(study_min5["median_diff_ecm_primary_share"].mean())
    min_row_m5 = study_min5.loc[study_min5["median_diff_ecm_primary_share"].idxmin()]
    max_row_m5 = study_min5.loc[study_min5["median_diff_ecm_primary_share"].idxmax()]
    min_row_all = study_df.loc[study_df["median_diff_ecm_primary_share"].idxmin()]
    max_row_all = study_df.loc[study_df["median_diff_ecm_primary_share"].idxmax()]
    illum_df = study_min5[study_min5["sequencing_platform"] == "Illumina"]
    illum_top = illum_df.loc[illum_df["median_diff_ecm_primary_share"].idxmax()]
    sign_split_parts = []
    for plat, g in study_min5.groupby("sequencing_platform", sort=True):
        arr_p = g["median_diff_ecm_primary_share"].to_numpy()
        sign_split_parts.append(
            f"{plat}: pos={int((arr_p > 0).sum())}, neg={int((arr_p < 0).sum())}, zero={int((arr_p == 0).sum())} (n={len(arr_p)})"
        )

    # Item 8: Soil pH coverage, continent & year counts, FT match & unmatched
    ph_nonnull = int(samples["pH"].notna().sum())
    ph_meth_counts = samples.loc[samples["pH"].notna(), "pH_method"].replace("", "NA").value_counts().to_dict()
    cont_counts = samples["continent"].replace("", "NA").value_counts().to_dict()
    yr_from_valid = samples[samples["year_of_sampling_from"] > 0]["year_of_sampling_from"]
    yr_to_valid = samples[samples["year_of_sampling_to"] > 0]["year_of_sampling_to"]
    yr_span_min = int(min(yr_from_valid.min(), yr_to_valid.min()))
    yr_span_max = int(max(yr_from_valid.max(), yr_to_valid.max()))
    # Modal continent per study (ties broken alphabetically), then count studies per modal continent
    modal_cont = (
        samples.assign(continent=samples["continent"].replace("", "NA"))
        .groupby(["paper_ID", "continent"]).size().rename("n").reset_index()
        .sort_values(["paper_ID", "n", "continent"], ascending=[True, False, True])
        .drop_duplicates("paper_ID")
    )
    modal_cont_counts = modal_cont["continent"].value_counts().sort_index().to_dict()
    modal_cont_min5 = modal_cont[modal_cont["paper_ID"].isin(set(study_min5["paper_ID"]))]
    modal_cont_counts_min5 = modal_cont_min5["continent"].value_counts().sort_index().to_dict()
    pyr_valid = samples[samples["paper_year"] > 0]["paper_year"]
    top_unm_str = ", ".join(
        f"{r['genus']} (ITS1={r['reads_its1']:,}, ITS2={r['reads_its2']:,})"
        for r in ft_rec["top_unmatched_genera_in_scope"][:5]
    )

    # Item 3: Per-study ECM prevalence summary
    zero_prev_studies = study_df[study_df["n_ecm_bearing_samples"] == 0]["paper_ID"].tolist()
    low_prev_studies = study_min5[study_min5["ecm_prevalence_either"] < 0.5][["paper_ID", "ecm_prevalence_either"]].to_dict("records")
    low_prev_str = ", ".join(f"{r['paper_ID']} ({100*r['ecm_prevalence_either']:.1f}%)" for r in low_prev_studies)

    # Item 4: Small-study LOO summary
    loo_str = "; ".join(
        f"drop {r['dropped_paper_ID']} (n={r['n_samples_dropped']}): tau2={r['tau2_study']:.4f} "
        f"(delta={r['delta_tau2_vs_all25']:+.4f}), beta={r['beta']:.4f}, p={r['p_value']:.4g}, kurt={r['resid_excess_kurtosis']:.2f}"
        for r in small_study_loo
    )

    # Cross-node overlap with hyphae-2026-0001 (CLI flag)
    node0001_path = Path(args.node0001_parquet)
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
            f"Sample overlap with hyphae-2026-0001 ({node0001_path}): {int(len(ov_df))}/{n_samples} samples across "
            f"{int(len(ov_by_paper))} studies ({ov_parts}); shared exact coordinate pairs={ov_coords}."
        )
        ov_val: int | None = int(len(ov_df))
        ov_ok = True
    else:
        ov_detail = f"Reference parquet not found at {node0001_path}."
        ov_val = None
        ov_ok = False

    # Read origin: GF6 metadata has no field recording whether ITS1 and ITS2 counts come from the same reads.
    meta_cols_available = sorted(input_schema.get("columns", []) and [c["name"] for c in input_schema["columns"]])
    origin_parts = []
    for plat, g in samples.groupby("sequencing_platform", sort=True):
        studies_p = sorted(g["paper_ID"].unique())
        prim_p = sorted(g["PCR_primers"].unique())
        if plat == "PacBio":
            inferred = "inferred from platform: PacBio long reads can contain both ITS1 and ITS2 of the same molecule, so the two counts are expected to come from the same reads"
        elif plat in ("454Roche", "Illumina"):
            inferred = "inferred from platform: short-read sequencing of a full-ITS amplicon; ITS1 and ITS2 are expected to come from separate reads or opposite read ends"
        else:
            inferred = "unknown"
        gp = g[g["paper_ID"].isin(set(study_min5["paper_ID"]))]
        origin_parts.append(
            f"{plat}: {int(len(g))} samples, {len(studies_p)} studies ({int(gp['paper_ID'].nunique())} primary >= {PRIMARY_MIN_STUDY_N}-sample studies, {int(len(gp))} samples); "
            f"primers={prim_p}; read origin unknown in GF6 metadata, {inferred}"
        )
    read_origin_detail = (
        "No GlobalFungi 6 metadata field records read layout or whether ITS1 and ITS2 were extracted from the same read; "
        "ITS1_extracted, ITS2_extracted and ITS_total are read counts, not origin flags. Status: unknown/inferred from platform. "
        + " | ".join(origin_parts)
        + ". Consequence: the pooled study-level contrast mixes measurement regimes, and a near-zero pooled pseudomedian can average platform-specific regimes."
    )

    # Secondary tests that include studies with fewer than PRIMARY_MIN_STUDY_N samples
    small_study_ids = sorted(study_df.loc[study_df["n_samples"] < PRIMARY_MIN_STUDY_N, "paper_ID"].tolist())
    small_desc = ", ".join(
        f"{r.paper_ID} (n={int(r.n_samples)})" for r in study_df[study_df["paper_ID"].isin(small_study_ids)].sort_values("paper_ID").itertuples()
    )
    lt5_names = []
    for t in tests:
        nm = t["name"]
        if nm.endswith("_all") or "all_studies" in nm:
            lt5_names.append(nm)
        elif nm.startswith("secondary_lmm_logit_diff_unadjusted") or nm.startswith("secondary_two_stage_meta"):
            lt5_names.append(nm)
        elif nm.startswith("check_c_depth_stratum_"):
            lt5_names.append(nm)
        elif nm.startswith("check_f_heterogeneity_"):
            lt5_names.append(nm)
        elif nm.startswith("check_b4_merged_001_clusters_lmm"):
            lt5_names.append(nm)
        elif nm.startswith("check_c1_") and not nm.endswith("_min5"):
            lt5_names.append(nm)
        elif nm.startswith("check_c3_") or nm.startswith("check_c4_"):
            lt5_names.append(nm)
        elif nm.startswith("sensitivity_logit_eps") and nm.endswith("_lmm"):
            lt5_names.append(nm)
        elif nm.startswith("check_f_within_ITS1F_ITS4"):
            lt5_names.append(nm)
    n_lt5_detail = (
        f"Studies with n<{PRIMARY_MIN_STUDY_N} samples in the primary cohort: {small_desc}. "
        f"Secondary/sensitivity tests that include at least one of these studies (sample-level models on the full cohort, all-study summaries, depth strata, and platform/primer heterogeneity): "
        + ", ".join(lt5_names)
        + f". Threshold-sensitivity tests use their own cohorts and are not classified here. Tests with '_min5' in the name are restricted to studies with >= {PRIMARY_MIN_STUDY_N} samples, except merged-cluster tests where the unit is a cluster."
    )
    for t in tests:
        if t["name"] in lt5_names:
            t["notes"] = t["notes"] + f" Includes studies with n<{PRIMARY_MIN_STUDY_N} samples."

    inc_reads1 = int(samples["incertae_sedis_reads_its1"].sum())
    inc_reads2 = int(samples["incertae_sedis_reads_its2"].sum())
    ga1 = int(samples["genus_assigned_reads_its1"].sum())
    ga2 = int(samples["genus_assigned_reads_its2"].sum())
    inc_frac1 = inc_reads1 / ga1
    inc_frac2 = inc_reads2 / ga2
    incertae_detail = (
        f"Primary cohort ({n_samples} samples, {n_studies} studies): genus labels containing 'Incertae sedis' account for "
        f"{inc_reads1}/{ga1} genus-assigned reads in ITS1 ({100 * inc_frac1:.2f}%) and {inc_reads2}/{ga2} in ITS2 ({100 * inc_frac2:.2f}%). "
        f"Median sample all-genus richness ITS1={float(samples['all_genus_richness_its1'].median()):.1f} including placeholders vs "
        f"{float(samples['all_genus_richness_excl_incertae_its1'].median()):.1f} excluding them; ITS2={float(samples['all_genus_richness_its2'].median()):.1f} vs "
        f"{float(samples['all_genus_richness_excl_incertae_its2'].median()):.1f}. "
        "Placeholder labels are included in genus-assigned denominators of ECM shares and in all_genus_richness; "
        "genus-proportion variants excluding them are reported as tests check_d_*_excl_incertae_*."
    )

    floor_parts = []
    n_uninformative_floor = 0
    for t in tests:
        if "Power floor:" not in t.get("notes", ""):
            continue
        seg = t["notes"].split("Power floor:", 1)[1].split("BH-FDR", 1)[0].strip()
        uninf = "attainable=no" in seg
        n_uninformative_floor += int(uninf)
        floor_parts.append(f"{t['name']}: {seg}")
    power_floor_detail = (
        f"Exact Wilcoxon power floors for {len(floor_parts)} signed-rank tests; {n_uninformative_floor} cannot attain p<0.05 and are uninformative rather than null. "
        + " | ".join(floor_parts)
    )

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
                "name": "fungaltraits_match_and_unmatched",
                "passed": True,
                "detail": (
                    f"cp1252, {ft_rec['total_rows']} rows ({ft_rec['unique_genera']} unique genera); "
                    f"primary ECM={ft_rec['n_ecm_primary_genera']}, alt ECM={ft_rec['n_ecm_alt_genera']}, "
                    f"Secondary_lifestyle=='ectomycorrhizal'={ft_rec['n_ecm_secondary_lifestyle_genera']}. "
                    f"Scope FT match rate: ITS1={100*ft_rec['scope_ft_matched_read_fraction_its1']:.2f}% "
                    f"(unmatched={100*ft_rec['scope_ft_unmatched_read_fraction_its1']:.2f}%), "
                    f"ITS2={100*ft_rec['scope_ft_matched_read_fraction_its2']:.2f}% "
                    f"(unmatched={100*ft_rec['scope_ft_unmatched_read_fraction_its2']:.2f}%). "
                    f"Top unmatched: {top_unm_str}."
                ),
                "value": round(100.0 * ft_rec["scope_ft_matched_read_fraction_its1"], 2),
            },
            {
                "name": "study_contrast_descriptives",
                "passed": True,
                "detail": (
                    f"Primary >=5 studies (n={n_studies_min5}): mean study-median diff={mean_min5:+.6f}, "
                    f"range=[{float(min_row_m5['median_diff_ecm_primary_share']):+.6f} ({min_row_m5['paper_ID']}), "
                    f"{float(max_row_m5['median_diff_ecm_primary_share']):+.6f} ({max_row_m5['paper_ID']})]. "
                    f"All {n_studies} studies range=[{float(min_row_all['median_diff_ecm_primary_share']):+.6f} ({min_row_all['paper_ID']}), "
                    f"{float(max_row_all['median_diff_ecm_primary_share']):+.6f} ({max_row_all['paper_ID']})]. "
                    f"Largest Illumina shift: {illum_top['paper_ID']} (n={int(illum_top['n_samples'])}, {illum_top['PCR_primers']}, "
                    f"ITS1 med={float(illum_top['median_ecm_share_its1']):.4f}, ITS2 med={float(illum_top['median_ecm_share_its2']):.4f}, "
                    f"median_diff={float(illum_top['median_diff_ecm_primary_share']):+.4f}, "
                    f"median reads ITS1={float(illum_top['median_reads_its1']):.0f} vs ITS2={float(illum_top['median_reads_its2']):.0f}). "
                    f"Descriptive platform sign split (>=5 studies, NOT a test): {'; '.join(sign_split_parts)}."
                ),
                "value": round(mean_min5, 6),
            },
            {
                "name": "study_ecm_prevalence_and_zeros",
                "passed": True,
                "detail": (
                    f"Sample-level zero ECM reads: ITS1={zero_its1}/{n_samples} ({100*zero_its1/n_samples:.2f}%), "
                    f"ITS2={zero_its2}/{n_samples} ({100*zero_its2/n_samples:.2f}%), "
                    f"both={zero_both} ({100*zero_both/n_samples:.2f}%), "
                    f"single-marker-only zero={n_single_marker_zero} ({100*n_single_marker_zero/n_samples:.2f}%), "
                    f"either={zero_either} ({100*zero_either/n_samples:.2f}%). "
                    f"Studies with 0 ECM-bearing samples: {zero_prev_studies if zero_prev_studies else 'none'}; "
                    f"primary studies with <50% ECM prevalence: {low_prev_str if low_prev_str else 'none'}."
                ),
                "value": n_single_marker_zero,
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
                "detail": f"Platform counts: [{plat_counts_str}]. Primer counts: [{prim_counts_str}].{prim_low_flag}",
                "value": int(samples["PCR_primers"].nunique()),
            },
            {
                "name": "soil_ph_and_spatiotemporal_coverage",
                "passed": True,
                "detail": (
                    f"Soil pH available: {ph_nonnull}/{n_samples} ({100*ph_nonnull/n_samples:.2f}%), "
                    f"methods={ph_meth_counts}. Continents (samples)={cont_counts}. Modal continent per study, study counts (all {int(len(modal_cont))} studies)={modal_cont_counts}; primary >= {PRIMARY_MIN_STUDY_N}-sample studies (n={int(len(modal_cont_min5))})={modal_cont_counts_min5}. "
                    f"Sampling years spanning year_of_sampling_from and year_of_sampling_to (non-missing from n={int(len(yr_from_valid))}, to n={int(len(yr_to_valid))}): {yr_span_min}-{yr_span_max} (from-field only: {int(yr_from_valid.min())}-{int(yr_from_valid.max())}; to-field only: {int(yr_to_valid.min())}-{int(yr_to_valid.max())}); "
                    f"paper publication years: {int(pyr_valid.min())}-{int(pyr_valid.max())}."
                ),
                "value": ph_nonnull,
            },
            {
                "name": "cross_study_coordinate_overlap_exact_and_001",
                "passed": True,
                "detail": (
                    f"Exact coords: {len(shared_exact)} shared coords ({int(len(samples) - len(dedup_exact))} samples), "
                    f"{len(comps_exact)} independent clusters, multi-study={multi_comps_exact}. "
                    f"0.01-deg (~1 km) cells: {len(shared_001)} shared cells ({int(len(samples) - len(dedup_001))} samples), "
                    f"{len(comps_001)} independent clusters, multi-study={multi_comps_001}. "
                    f"Pure-primer 0.01-deg cluster counts={dict(prim_cl_counts)} (mixed={mixed_prim_cl}; "
                    f"cluster-level primer KW/ANOVA identifiable={prim_cl_identifiable}; sample-level LMM grouped by 001-clusters still run)."
                ),
                "value": len(shared_001),
            },
            {
                "name": "overlap_with_node_hyphae_2026_0001",
                "passed": ov_ok,
                "detail": ov_detail,
                "value": ov_val,
            },
            {
                "name": "lmm_small_study_influence_and_kurtosis",
                "passed": bool(lmm_unadj["converged"] and lmm_min5["converged"]),
                "detail": (
                    f"All-25 LMM: tau2_study={lmm_unadj['tau2_group']:.4f}, beta={b0['beta']:.4f}, p={b0['p_value']:.4g}, "
                    f"resid_excess_kurtosis={lmm_unadj['resid_excess_kurtosis']:.3f}. "
                    f"Min5 (21-study) LMM: tau2_study={lmm_min5['tau2_group']:.4f}, beta={bm5['beta']:.4f}, p={bm5['p_value']:.4g}, "
                    f"resid_excess_kurtosis={lmm_min5['resid_excess_kurtosis']:.3f}. "
                    f"LOO of each n<5 study: {loo_str}."
                ),
                "value": round(lmm_unadj["resid_excess_kurtosis"], 3),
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
                "name": "wilcoxon_p_value_method_policy",
                "passed": True,
                "detail": (
                    f"All Wilcoxon signed-rank tests use exact p-values (method='exact') when zero_method='wilcox' "
                    f"and non-zero |diffs| have no ties, and permutation p-values (PermutationMethod, "
                    f"n_resamples={PERM_RESAMPLES}, deterministic pinned seeds; exact enumeration when 2^n <= {PERM_RESAMPLES}) "
                    f"whenever ties occur or zero_method='pratt'."
                ),
                "value": PERM_RESAMPLES,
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
                "name": "depth_non_ecm_ratio_definitional_coupling",
                "passed": True,
                "detail": (
                    "Moved out of the BH-FDR test family because it is definitionally coupled: "
                    "logit(ECM share) = log(ECM reads) - log(non-ECM reads), so the non-ECM depth ratio enters the outcome algebraically. "
                    + depth_c2_diag["hypothesis"] + " "
                    f"within-study slope={depth_c2_diag['effect_size']:.4f} "
                    f"[{depth_c2_diag['ci_low']:.4f}, {depth_c2_diag['ci_high']:.4f}], p={depth_c2_diag['p_value']:.4g}, n={depth_c2_diag['n']}. "
                    + depth_c2_diag["notes"]
                ),
                "value": float(depth_c2_diag["effect_size"]),
            },
            {
                "name": "depth_between_study_slope_leverage",
                "passed": True,
                "detail": "Leave-one-study-out leverage on between-study depth slopes (diagnostics, not tests): " + depth_leverage_detail,
                "value": float(next(r for r in c1_all["fe_rows"] if r["term"] == "x_between")["beta"]),
            },
            {
                "name": "effective_independent_units_001_merging",
                "passed": True,
                "detail": (
                    f"Primary study-level test uses n={int(len(study_min5))} studies (>= {PRIMARY_MIN_STUDY_N} samples) of {n_studies} studies. "
                    f"After merging paper_IDs that share 0.01-degree (~1 km) cells, there are {int(len(cl_001_st))} connected-component clusters, "
                    f"of which {int(len(cl_001_min5))} have >= {PRIMARY_MIN_STUDY_N} samples; multi-study clusters={multi_comps_001}. "
                    f"Largest cluster contains {int(samples.groupby('study_cluster_001')['paper_ID'].nunique().max())} studies."
                ),
                "value": int(len(cl_001_min5)),
            },
            {
                "name": "read_origin_by_platform",
                "passed": True,
                "detail": read_origin_detail,
                "value": "unknown/inferred from platform",
            },
            {
                "name": "secondary_tests_including_studies_below_min5",
                "passed": True,
                "detail": n_lt5_detail,
                "value": int(len(small_study_ids)),
            },
            {
                "name": "incertae_sedis_placeholder_fractions",
                "passed": True,
                "detail": incertae_detail,
                "value": float(inc_frac1),
            },
            {
                "name": "wilcoxon_power_floors",
                "passed": True,
                "detail": power_floor_detail,
                "value": int(n_uninformative_floor),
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
    print(f"Primary ({primary_name}): HL={primary_test['effect_size']:.6f}, 95% CI=[{primary_test['ci_low']:.6f}, {primary_test['ci_high']:.6f}], p={primary_test['p_value']:.6g}, q={q_vals[0]:.6g}")


if __name__ == "__main__":
    main()
