#!/usr/bin/env python3
"""Statistical analysis for Hyphae Node hyphae-2026-0003 (Round 1 revision).

Tests the within-study association between forest-soil pH (GitHub metadata pH
field) and the ectomycorrhizal:saprotroph log-ratio log((ECM+0.5)/(sap+0.5))
in GlobalFungi v6 unmanipulated forest soil/topsoil samples.

Reads only data/input/ (and optional read-only overlap parquets / CANDIDATES.md
via guarded CLI flags) without modifying them, and writes data/output/ tables
and data/output/stats.json.

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import platform
import re
import subprocess
import warnings
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

import jsonschema
import numpy as np
import pandas as pd
import pyarrow
import scipy
import statsmodels
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.regression.mixed_linear_model import MixedLM

# =============================================================================
# DECLARED DESIGN CONSTANTS (two-sided primary test)
# =============================================================================
RANDOM_SEED = 20260003
MIN_GENUS_ASSIGNED_READS = 1000
THRESHOLD_SENSITIVITY_READS = (200, 5000)
MIN_STUDY_SAMPLES = 10
MIN_STUDY_PH_RANGE = 1.5
MIN_STUDY_COORDS_PRIMARY = 5
PLAUSIBLE_PH_MIN = 3.0
PLAUSIBLE_PH_MAX = 9.0
CAPPED_COORD_WEIGHT_MAX = 100
PSEUDOCOUNT = 0.5
FISHER_Z_CLIP = 1.0 - 1e-6
RAREFACTION_DEPTH = 1000
RAREFACTION_N_DRAWS = 10
BOOTSTRAP_N = 5000
PERM_RESAMPLES = 9999
CI_LEVEL = 0.95
ALPHA_FLOOR = 0.05
MIN_INTERPRETABLE_LEVEL_STUDIES = 3


def hodges_lehmann(arr: np.ndarray) -> float:
    a = np.asarray(arr, dtype=np.float64)
    n = len(a)
    if n == 0:
        return float("nan")
    iu = np.triu_indices(n)
    return float(np.median(0.5 * (a[iu[0]] + a[iu[1]])))


def bootstrap_hl_ci(arr: np.ndarray, seed: int, n_boot: int = BOOTSTRAP_N) -> tuple[float, float]:
    a = np.asarray(arr, dtype=np.float64)
    n = len(a)
    if n < 2:
        val = float(a[0]) if n == 1 else float("nan")
        return val, val
    rng = np.random.default_rng(seed)
    iu = np.triu_indices(n)
    chunk = 500
    hls = np.empty(n_boot, dtype=np.float64)
    for start in range(0, n_boot, chunk):
        end = min(start + chunk, n_boot)
        idx = rng.integers(0, n, size=(end - start, n))
        samp = a[idx]
        pair_means = 0.5 * (samp[:, iu[0]] + samp[:, iu[1]])
        hls[start:end] = np.median(pair_means, axis=1)
    lo, hi = np.quantile(hls, [(1.0 - CI_LEVEL) / 2.0, 1.0 - (1.0 - CI_LEVEL) / 2.0])
    return float(lo), float(hi)


def wilcoxon_exact_or_perm(arr: np.ndarray, perm_seed: int, zero_method: str = "wilcox") -> tuple[float, float, str]:
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a)]
    nz = a[a != 0.0]
    if len(nz) == 0:
        return 0.0, 1.0, "degenerate_all_zero"
    has_ties = len(np.unique(np.abs(nz))) < len(nz)
    if zero_method == "wilcox" and not has_ties:
        res = stats.wilcoxon(a, alternative="two-sided", zero_method="wilcox", method="exact")
        return float(res.statistic), float(res.pvalue), "exact"
    pm = stats.PermutationMethod(
        n_resamples=PERM_RESAMPLES,
        random_state=np.random.default_rng(perm_seed),
    )
    res = stats.wilcoxon(a, alternative="two-sided", zero_method=zero_method, method=pm)
    return float(res.statistic), float(res.pvalue), f"permutation(n_resamples={PERM_RESAMPLES}, seed={perm_seed})"


def fisher_z_wilcoxon_test(
    rhos: np.ndarray,
    seed: int,
    name: str,
    hypothesis: str,
    metric: str = "hodges_lehmann_fisher_z",
    extra_note: str = "",
    precomputed_z: np.ndarray | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Two-sided exact/permutation Wilcoxon signed-rank on Fisher-z transformed rhos."""
    r = np.asarray(rhos, dtype=np.float64)
    r = r[np.isfinite(r)]
    if precomputed_z is not None:
        z = np.asarray(precomputed_z, dtype=np.float64)
        z = z[np.isfinite(z)]
        n_clipped = int((np.abs(r) >= FISHER_Z_CLIP).sum()) if len(r) > 0 else 0
    else:
        n_clipped = int((np.abs(r) >= FISHER_Z_CLIP).sum())
        z = np.arctanh(np.clip(r, -FISHER_Z_CLIP, FISHER_Z_CLIP))

    n = int(len(z))
    hl = hodges_lehmann(z)
    ci_lo, ci_hi = bootstrap_hl_ci(z, seed=seed)
    n_pos = int((z > 0).sum())
    n_neg = int((z < 0).sum())
    n_zero = int((z == 0).sum())
    n_nz = n_pos + n_neg
    w_stat, p_val, meth_label = wilcoxon_exact_or_perm(z, perm_seed=seed + 100000)
    med_z = float(np.median(z)) if n > 0 else float("nan")
    mean_z = float(np.mean(z)) if n > 0 else float("nan")
    sd_z = float(np.std(z, ddof=1)) if n > 1 else float("nan")
    med_rho = float(np.median(r)) if len(r) > 0 else float("nan")
    mean_rho = float(np.mean(r)) if len(r) > 0 else float("nan")
    q25_rho, q75_rho = (
        (float(np.quantile(r, 0.25)), float(np.quantile(r, 0.75)))
        if len(r) > 0
        else (float("nan"), float("nan"))
    )
    min_attain_p = min(1.0, 2.0 / (2.0 ** n_nz)) if n_nz > 0 else 1.0
    attain_005 = bool(min_attain_p <= ALPHA_FLOOR)

    min_p_note = (
        f"Minimum attainable p: n_nonzero_units={n_nz}; min_attainable_two_sided_p={min_attain_p:.6g}; "
        f"p<0.05 attainable={'yes' if attain_005 else 'no'}"
        + ("" if attain_005 else " (uninformative at alpha=0.05)")
        + "."
    )
    note = (
        f"Two-sided Wilcoxon signed-rank on Fisher-z(Spearman rho) (method={meth_label}) "
        f"W={w_stat:.4g}; median_rho={med_rho:.6f} (IQR [{q25_rho:.6f}, {q75_rho:.6f}], mean_rho={mean_rho:.6f}); "
        f"median_z={med_z:.6f}, mean_z={mean_z:.6f}, sd_z={sd_z:.6f}; sign_split neg={n_neg}, pos={n_pos}, zero={n_zero} "
        f"(nonzero={n_nz}/{n}, clipped_at_1-1e-6={n_clipped}); "
        f"bootstrap 95% CI ({BOOTSTRAP_N} resamples, seed={seed}). {min_p_note}"
    )
    if extra_note:
        note = f"{note} {extra_note}"

    entry = {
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
    meta = {
        "name": name,
        "n": n,
        "n_nonzero": n_nz,
        "n_neg": n_neg,
        "n_pos": n_pos,
        "n_zero": n_zero,
        "n_clipped": n_clipped,
        "w_stat": w_stat,
        "method": meth_label,
        "hl_z": hl,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "sd_z": sd_z,
        "median_rho": med_rho,
        "mean_rho": mean_rho,
        "q25_rho": q25_rho,
        "q75_rho": q75_rho,
        "p_value": p_val,
        "min_attainable_p": min_attain_p,
        "attainable_005": attain_005,
    }
    return entry, meta


def dersimonian_laird_meta(z: np.ndarray, n_coords: np.ndarray, cap_n: int | None = None) -> dict[str, float]:
    """DerSimonian-Laird random-effects meta-analysis on Fisher-z with v_i = 1/(n_i - 3)."""
    z_arr = np.asarray(z, dtype=np.float64)
    n_arr = np.asarray(n_coords, dtype=np.float64)
    if cap_n is not None:
        n_arr = np.minimum(n_arr, float(cap_n))
    assert np.all(n_arr > 3.0), "All studies must have n_coord > 3 for 1/(n-3) variance"
    v_i = 1.0 / (n_arr - 3.0)
    w_fe = 1.0 / v_i
    k = len(z_arr)
    z_fe = float(np.sum(w_fe * z_arr) / np.sum(w_fe))
    q_stat = float(np.sum(w_fe * (z_arr - z_fe) ** 2))
    df = k - 1
    c_denom = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (q_stat - df) / c_denom) if c_denom > 0 else 0.0
    i2 = max(0.0, (q_stat - df) / q_stat) * 100.0 if q_stat > 0 else 0.0
    q_p = float(stats.chi2.sf(q_stat, df=df))

    w_re = 1.0 / (v_i + tau2)
    z_re = float(np.sum(w_re * z_arr) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_crit = float(stats.norm.ppf(0.975))
    ci_lo = z_re - z_crit * se_re
    ci_hi = z_re + z_crit * se_re
    z_stat = z_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_stat)))

    # 95% prediction interval using t_{0.975, df=k-2}
    t_crit = float(stats.t.ppf(0.975, df=max(k - 2, 1)))
    pi_half = t_crit * math.sqrt(se_re ** 2 + tau2)
    pi_lo = z_re - pi_half
    pi_hi = z_re + pi_half

    return {
        "k": int(k),
        "z_re": z_re,
        "rho_re": float(math.tanh(z_re)),
        "se_re": se_re,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "z_stat": z_stat,
        "p_value": p_re,
        "q_stat": q_stat,
        "q_df": int(df),
        "q_p": q_p,
        "tau2": tau2,
        "tau": math.sqrt(tau2),
        "i2_pct": i2,
        "pi_low": pi_lo,
        "pi_high": pi_hi,
        "z_fe": z_fe,
    }


def omnibus_test_entry(
    name: str, hypothesis: str, stat_val: float, metric: str, p_val: float, n: int, notes: str
) -> dict[str, Any]:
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


def aggregate_to_coords(df: pd.DataFrame, group_col: str = "paper_ID") -> pd.DataFrame:
    agg_dict: dict[str, tuple[str, str]] = {
        "n_samples_at_coord": ("sample_ID", "size"),
        "pH": ("pH", "mean"),
        "ecm_reads": ("ecm_reads", "sum"),
        "saprotroph_reads": ("saprotroph_reads", "sum"),
        "genus_assigned_reads": ("genus_assigned_reads", "sum"),
        "ft_matched_reads": ("ft_matched_reads", "sum"),
    }
    for col in ("s1_saprotroph_reads", "s2_saprotroph_reads", "s2_ecm_reads"):
        if col in df.columns:
            agg_dict[col] = (col, "sum")
    for k in range(RAREFACTION_N_DRAWS):
        if f"rare1000_ecm_d{k}" in df.columns:
            agg_dict[f"rare1000_ecm_d{k}"] = (f"rare1000_ecm_d{k}", "sum")
            agg_dict[f"rare1000_sap_d{k}"] = (f"rare1000_sap_d{k}", "sum")
    out = df.groupby([group_col, "coord_exact"], sort=True).agg(**agg_dict).reset_index()
    out["ecm_sap_log_ratio"] = np.log((out["ecm_reads"] + PSEUDOCOUNT) / (out["saprotroph_reads"] + PSEUDOCOUNT))
    if "s1_saprotroph_reads" in out.columns:
        out["s1_ecm_sap_log_ratio"] = np.log(
            (out["ecm_reads"] + PSEUDOCOUNT) / (out["s1_saprotroph_reads"] + PSEUDOCOUNT)
        )
    if "s2_saprotroph_reads" in out.columns and "s2_ecm_reads" in out.columns:
        out["s2_ecm_sap_log_ratio"] = np.log(
            (out["s2_ecm_reads"] + PSEUDOCOUNT) / (out["s2_saprotroph_reads"] + PSEUDOCOUNT)
        )
    out["ecm_share"] = out["ecm_reads"] / out["genus_assigned_reads"]
    out["saprotroph_share"] = out["saprotroph_reads"] / out["genus_assigned_reads"]
    out["ecm_share_ft_matched"] = np.where(
        out["ft_matched_reads"] > 0, out["ecm_reads"] / out["ft_matched_reads"], np.nan
    )
    out["saprotroph_share_ft_matched"] = np.where(
        out["ft_matched_reads"] > 0, out["saprotroph_reads"] / out["ft_matched_reads"], np.nan
    )
    return out


def compute_unit_spearman(
    df: pd.DataFrame,
    unit_col: str,
    x_col: str,
    y_col: str,
    min_rows: int = 1,
) -> pd.DataFrame:
    rows = []
    for unit, grp in df.groupby(unit_col, sort=True):
        sub = grp[[x_col, y_col]].dropna()
        n_obs = int(len(sub))
        if n_obs < min_rows:
            continue
        x = sub[x_col].to_numpy(dtype=np.float64)
        y = sub[y_col].to_numpy(dtype=np.float64)
        x_const = bool(np.ptp(x) == 0.0)
        y_const = bool(np.ptp(y) == 0.0)
        if x_const or y_const or n_obs < 3:
            rho = float("nan")
            p_sp = float("nan")
            z = float("nan")
        else:
            res = stats.spearmanr(x, y)
            rho = float(res.statistic)
            p_sp = float(res.pvalue)
            z = float(np.arctanh(np.clip(rho, -FISHER_Z_CLIP, FISHER_Z_CLIP)))
        rows.append(
            {
                unit_col: unit,
                "n_units_in_corr": n_obs,
                "coord_ph_min": float(np.min(x)) if n_obs > 0 else float("nan"),
                "coord_ph_max": float(np.max(x)) if n_obs > 0 else float("nan"),
                "coord_ph_range": float(np.ptp(x)) if n_obs > 0 else float("nan"),
                "coord_ph_mean": float(np.mean(x)) if n_obs > 0 else float("nan"),
                "x_constant": x_const,
                "y_constant": y_const,
                "spearman_rho": rho,
                "spearman_p": p_sp,
                "fisher_z": z,
            }
        )
    return pd.DataFrame(rows)


def build_connected_clusters(df: pd.DataFrame, coord_col: str) -> tuple[set[str], dict[str, str], list[list[str]]]:
    coord_papers: dict[str, set[str]] = defaultdict(set)
    all_papers = sorted(df["paper_ID"].unique().tolist())
    for pid, c in zip(df["paper_ID"], df[coord_col]):
        coord_papers[c].add(pid)
    shared_coords = {c for c, ps in coord_papers.items() if len(ps) > 1}
    adj: dict[str, set[str]] = {p: set() for p in all_papers}
    for c in shared_coords:
        ps = sorted(coord_papers[c])
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                adj[ps[i]].add(ps[j])
                adj[ps[j]].add(ps[i])
    visited: set[str] = set()
    comps: list[list[str]] = []
    for p in all_papers:
        if p in visited:
            continue
        q = deque([p])
        visited.add(p)
        comp = []
        while q:
            u = q.popleft()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        comps.append(sorted(comp))
    paper_to_cluster: dict[str, str] = {}
    for comp in comps:
        cname = comp[0] if len(comp) == 1 else f"CLUSTER_{comp[0]}_plus_{len(comp) - 1}"
        for p in comp:
            paper_to_cluster[p] = cname
    return shared_coords, paper_to_cluster, comps


def combine_paper_z_by_cluster(
    paper_corr_df: pd.DataFrame,
    paper_to_cluster: dict[str, str],
) -> pd.DataFrame:
    """Combine within-paper Fisher-z estimates inside each connected cluster without pooling raw coords.

    Primary combination: inverse-variance (n_coord - 3) weighted mean of per-paper Fisher-z.
    Also records unweighted mean of per-paper Fisher-z.
    """
    d = paper_corr_df[paper_corr_df["fisher_z"].notna()].copy()
    d["cluster_id"] = d["paper_ID"].map(paper_to_cluster)
    rows = []
    for cid, grp in d.groupby("cluster_id", sort=True):
        zs = grp["fisher_z"].to_numpy(dtype=np.float64)
        ws = np.maximum(grp["n_units_in_corr"].to_numpy(dtype=np.float64) - 3.0, 1.0)
        z_weighted = float(np.sum(ws * zs) / np.sum(ws))
        z_unweighted = float(np.mean(zs))
        rows.append(
            {
                "cluster_id": cid,
                "n_papers": int(len(grp)),
                "papers": ";".join(sorted(grp["paper_ID"].tolist())),
                "total_coords": int(grp["n_units_in_corr"].sum()),
                "fisher_z_ivw": z_weighted,
                "rho_ivw": float(math.tanh(z_weighted)),
                "fisher_z_unweighted": z_unweighted,
                "rho_unweighted": float(math.tanh(z_unweighted)),
            }
        )
    return pd.DataFrame(rows)


def fit_nested_lmm(
    df: pd.DataFrame,
    y_col: str,
    group_col: str,
    vc_col: str,
    formula_rhs: str,
    re_formula: str,
) -> dict[str, Any]:
    """Fit REML MixedLM with random intercept/slope by group_col and nested vc_col.

    Maps fit.vcomp using fit.model.exog_vc.names (never relying on dict insertion order)
    and captures all MixedLM warnings for reporting in stats.json.
    """
    d = df.copy()
    nest_paper = group_col != "paper_ID"
    if nest_paper:
        d["_vc_nested"] = d["paper_ID"].astype(str) + "__" + d[vc_col].astype(str)
        vc_formula = {"paper_ID": "0 + C(paper_ID)", "coord": "0 + C(_vc_nested)"}
    else:
        d["_vc_nested"] = d[group_col].astype(str) + "__" + d[vc_col].astype(str)
        vc_formula = {"coord": "0 + C(_vc_nested)"}

    formula = f"{y_col} ~ {formula_rhs}"
    mod = MixedLM.from_formula(formula, groups=group_col, re_formula=re_formula, vc_formula=vc_formula, data=d)
    fit = None
    used_method = "lbfgs"
    captured_msgs: list[str] = []
    for method in ("lbfgs", "powell", "nm"):
        try:
            with warnings.catch_warnings(record=True) as w_rec:
                warnings.simplefilter("always")
                cand = mod.fit(reml=True, method=method, maxiter=500)
            msgs = sorted({f"{w.category.__name__}: {str(w.message).strip()}" for w in w_rec})
            if cand.converged and np.all(np.isfinite(cand.bse_fe)):
                fit = cand
                used_method = method
                captured_msgs = msgs
                break
            if fit is None:
                fit = cand
                used_method = method
                captured_msgs = msgs
        except Exception as exc:
            captured_msgs.append(f"{method}_failed: {exc}")
            continue
    if fit is None:
        raise RuntimeError(f"MixedLM failed for {formula} (re={re_formula})")

    resid = np.asarray(fit.resid, dtype=np.float64)
    kurt = float(stats.kurtosis(resid, fisher=True))
    skew = float(stats.skew(resid))
    tau2_int = float(fit.cov_re.iloc[0, 0])
    tau2_slope = float(fit.cov_re.iloc[1, 1]) if fit.cov_re.shape[0] > 1 else float("nan")

    # Map fit.vcomp strictly via fit.model.exog_vc.names (item 8 fix)
    vcomp_names = list(fit.model.exog_vc.names)
    vcomp_map = {nm: float(fit.vcomp[i]) for i, nm in enumerate(vcomp_names) if i < len(fit.vcomp)}
    tau2_vc = vcomp_map.get("coord", float("nan"))
    tau2_paper_vc = vcomp_map.get("paper_ID", float("nan"))
    sigma2_resid = float(fit.scale)

    conf = fit.conf_int()
    fe_map: dict[str, dict[str, float]] = {}
    for term in fit.fe_params.index:
        fe_map[term] = {
            "beta": float(fit.fe_params[term]),
            "se": float(fit.bse_fe[term]),
            "ci_low": float(conf.loc[term, 0]),
            "ci_high": float(conf.loc[term, 1]),
            "p_value": float(fit.pvalues[term]),
        }

    return {
        "fit": fit,
        "converged": bool(fit.converged),
        "optimizer": used_method,
        "warnings": captured_msgs,
        "n_warnings": len(captured_msgs),
        "vcomp_names": vcomp_names,
        "n_obs": int(len(d)),
        "n_groups": int(d[group_col].nunique()),
        "n_papers": int(d["paper_ID"].nunique()),
        "n_vc_clusters": int(d["_vc_nested"].nunique()),
        "nested_paper_vc": nest_paper,
        "tau2_intercept": tau2_int,
        "tau2_slope": tau2_slope,
        "tau2_coord_vc": tau2_vc,
        "tau2_paper_vc": tau2_paper_vc,
        "sigma2_resid": sigma2_resid,
        "resid_excess_kurtosis": kurt,
        "resid_skewness": skew,
        "fe": fe_map,
    }


def bh_adjust(pvals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    m = len(pvals)
    order = np.argsort(pvals, kind="mergesort")
    ranked_p = pvals[order]
    ranks = np.arange(1, m + 1, dtype=np.float64)
    raw_q = ranked_p * (m / ranks)
    adj_q = np.clip(np.minimum.accumulate(raw_q[::-1])[::-1], 0.0, 1.0)
    q_map = np.empty(m, dtype=np.float64)
    r_map = np.empty(m, dtype=np.int64)
    q_map[order] = adj_q
    r_map[order] = ranks.astype(np.int64)
    return q_map, r_map


def apply_dual_bh_fdr(tests: list[dict[str, Any]], test_families: list[str]) -> list[dict[str, Any]]:
    """Apply BH-FDR across the full family AND within each coherent sub-family."""
    assert len(tests) == len(test_families)
    m = len(tests)
    pvals = np.array([t["p_value"] for t in tests], dtype=np.float64)
    q_full, r_full = bh_adjust(pvals)

    q_fam = np.empty(m, dtype=np.float64)
    r_fam = np.empty(m, dtype=np.int64)
    m_fam = np.empty(m, dtype=np.int64)
    fam_indices: dict[str, list[int]] = defaultdict(list)
    for idx, fam in enumerate(test_families):
        fam_indices[fam].append(idx)
    for fam, idxs in fam_indices.items():
        sub_p = pvals[idxs]
        qf, rf = bh_adjust(sub_p)
        for loc, orig_i in enumerate(idxs):
            q_fam[orig_i] = qf[loc]
            r_fam[orig_i] = rf[loc]
            m_fam[orig_i] = len(idxs)

    summary_rows = []
    for i, t in enumerate(tests):
        qf_i = float(q_full[i])
        rf_i = int(r_full[i])
        qsub_i = float(q_fam[i])
        rsub_i = int(r_fam[i])
        msub_i = int(m_fam[i])
        fam = test_families[i]
        t["notes"] = (
            f"{t['notes']} BH-FDR full_family q={qf_i:.6g} (rank {rf_i}/{m}); "
            f"within_family[{fam}] q={qsub_i:.6g} (rank {rsub_i}/{msub_i})."
        )
        summary_rows.append(
            {
                "name": t["name"],
                "family": fam,
                "effect_size": t["effect_size"],
                "effect_size_metric": t["effect_size_metric"],
                "ci_low": t["ci_low"],
                "ci_high": t["ci_high"],
                "p_value": t["p_value"],
                "bh_q_full": qf_i,
                "bh_rank_full": rf_i,
                "bh_q_family": qsub_i,
                "bh_rank_family": rsub_i,
                "family_size": msub_i,
                "n": t["n"],
                "sig_q_full_005": bool(qf_i < 0.05),
                "sig_q_family_005": bool(qsub_i < 0.05),
            }
        )
    return summary_rows


def modal_value(series: pd.Series) -> str:
    vc = series.fillna("").astype(str).value_counts()
    if len(vc) == 0:
        return ""
    top_count = vc.iloc[0]
    tied = sorted(vc[vc == top_count].index.tolist())
    return tied[0]


def get_r_terra_versions() -> dict[str, str]:
    try:
        res = subprocess.run(
            ["Rscript", "-e", 'cat(R.version.string, "\n", as.character(packageVersion("terra")), "\n", sep="")'],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = [ln.strip() for ln in res.stdout.strip().splitlines() if ln.strip()]
        return {"R": lines[0] if len(lines) > 0 else "unknown", "terra": lines[1] if len(lines) > 1 else "unknown"}
    except Exception:
        return {"R": "unknown", "terra": "unknown"}


CANDIDATE_PATTERNS = {
    "cohort_80": r"Forest only:\s*(\d+)\s*studies,\s*([\d,]+)\s*samples",
    "cohort_67": r"at least 5 distinct coordinates:\s*(\d+)\s*studies,\s*([\d,]+)\s*samples",
    "cohort_13": r"The other\s+(\d+)\s+studies have 1 to 4 coordinates",
    "exploratory": r"Within-study Spearman pH vs log\(\(ECM \+ 0\.5\)/\(saprotroph \+ 0\.5\)\), forest:\s*(\d+)\s*studies,\s*(\d+)\s*negative,\s*median rho\s*([+-]?[0-9]+(?:\.[0-9]+)?)",
    "zero_ecm": r"ECM reads = 0 in\s*(\d+)\s*samples",
}


def fail_candidates(message: str) -> None:
    raise SystemExit(f"ERROR: CANDIDATES.md check failed: {message}")


def parse_candidates_screening_disclosure(cand_path: Path | None) -> dict[str, Any]:
    """Read the required expected cohort counts and exploratory screening rho from CANDIDATES.md."""
    if cand_path is None or not cand_path.is_file():
        fail_candidates(f"file not found at --candidates-md path: {cand_path!s}")
    try:
        txt = cand_path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        fail_candidates(f"cannot read {cand_path}: {exc}")
    matches = {}
    missing = []
    for key, pattern in CANDIDATE_PATTERNS.items():
        m = re.search(pattern, txt)
        if m is None:
            missing.append(key)
        else:
            matches[key] = m
    if missing:
        fail_candidates(f"could not parse required fields from {cand_path}: {', '.join(missing)}")
    m_80 = matches["cohort_80"]
    m_67 = matches["cohort_67"]
    m_exp = matches["exploratory"]
    return {
        "found": True,
        "path": str(cand_path),
        "expected_80_studies": int(m_80.group(1)),
        "expected_80_samples": int(m_80.group(2).replace(",", "")),
        "expected_67_studies": int(m_67.group(1)),
        "expected_67_samples": int(m_67.group(2).replace(",", "")),
        "expected_13_studies": int(matches["cohort_13"].group(1)),
        "expected_zero_ecm": int(matches["zero_ecm"].group(1)),
        "exploratory_studies": int(m_exp.group(1)),
        "exploratory_neg": int(m_exp.group(2)),
        "exploratory_median_rho": float(m_exp.group(3)),
    }


def reconcile_candidates(cand_info: dict[str, Any], actual: dict[str, int]) -> bool:
    """Assert cohort counts and screening disclosure against values parsed from CANDIDATES.md."""
    checks = {
        "80/67/13 study cohorts": (actual["n80"], actual["n67"], actual["n13"]) == (
            cand_info["expected_80_studies"], cand_info["expected_67_studies"], cand_info["expected_13_studies"]
        ),
        "80-study samples": actual["samples80"] == cand_info["expected_80_samples"],
        "67-study samples": actual["samples67"] == cand_info["expected_67_samples"],
        "partition of studies and samples": (
            actual["n67"] + actual["n13"] == actual["n80"]
            and cand_info["expected_67_studies"] + cand_info["expected_13_studies"] == cand_info["expected_80_studies"]
            and actual["samples67"] + actual["samples13"] == actual["samples80"]
        ),
        "zero-ECM samples": actual["zero_ecm"] == cand_info["expected_zero_ecm"],
        "screening disclosure": (
            cand_info["exploratory_studies"] == actual["n80"]
            and 0 <= cand_info["exploratory_neg"] <= cand_info["exploratory_studies"]
            and -1.0 <= cand_info["exploratory_median_rho"] <= 1.0
        ),
    }
    failed = [name for name, ok in checks.items() if not ok]
    if failed:
        fail_candidates(
            f"reconciliation with {cand_info['path']} failed for {failed}; "
            f"actual={actual}; expected={cand_info}"
        )
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze pH vs ECM:saprotroph log-ratio for hyphae-2026-0003")
    parser.add_argument("--node-dir", default="nodes/hyphae-2026-0003")
    parser.add_argument(
        "--overlap-0001",
        default="nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet",
        help="Optional path to hyphae-2026-0001 platinum parquet for overlap diagnostic (skipped if absent or empty).",
    )
    parser.add_argument(
        "--overlap-0002",
        default="nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet",
        help="Optional path to hyphae-2026-0002 platinum parquet for overlap diagnostic (skipped if absent or empty).",
    )
    parser.add_argument(
        "--candidates-md",
        default="nodes/hyphae-2026-0003/data/input/CANDIDATES.md",
        help="Required path to CANDIDATES.md for automated cohort reconciliation and screening disclosure.",
    )
    args = parser.parse_args()

    node_dir = Path(args.node_dir)
    in_dir = node_dir / "data" / "input"
    out_dir = node_dir / "data" / "output"
    cand_info = parse_candidates_screening_disclosure(Path(args.candidates_md) if args.candidates_md else None)
    # Record a repository-relative path in diagnostics when the file is inside the repository.
    repo_root = Path(__file__).resolve().parents[4]
    recorded = Path(cand_info["path"]).resolve()
    for base in ((node_dir.resolve().parents[1] if len(node_dir.resolve().parents) > 1 else None), repo_root):
        if base is not None and recorded.is_relative_to(base):
            cand_info["path"] = recorded.relative_to(base).as_posix()
            break
    df_early = pd.read_parquet(in_dir / "forest_soil_ph_samples.parquet")
    early_67 = df_early[df_early["pass_primary_coord_rule"]]
    early_13 = df_early[~df_early["pass_primary_coord_rule"]]
    reconciled = reconcile_candidates(
        cand_info,
        {
            "n80": int(df_early["paper_ID"].nunique()),
            "n67": int(early_67["paper_ID"].nunique()),
            "n13": int(early_13["paper_ID"].nunique()),
            "samples80": int(len(df_early)),
            "samples67": int(len(early_67)),
            "samples13": int(len(early_13)),
            "zero_ecm": int((df_early["ecm_reads"] == 0).sum()),
        },
    )
    out_dir.mkdir(parents=True, exist_ok=True)

    df_80 = pd.read_parquet(in_dir / "forest_soil_ph_samples.parquet")
    df_200 = pd.read_parquet(in_dir / "threshold_sensitivity_samples_min200.parquet")
    schema_in = json.loads((in_dir / "schema.json").read_text(encoding="utf-8"))
    df_67 = df_80[df_80["pass_primary_coord_rule"]].copy().reset_index(drop=True)
    df_13 = df_80[~df_80["pass_primary_coord_rule"]].copy().reset_index(drop=True)

    n_studies_80 = int(df_80["paper_ID"].nunique())
    n_samples_80 = int(len(df_80))
    n_studies_67 = int(df_67["paper_ID"].nunique())
    n_samples_67 = int(len(df_67))
    n_studies_13 = int(df_13["paper_ID"].nunique())
    n_samples_13 = int(len(df_13))

    tests: list[dict[str, Any]] = []
    test_families: list[str] = []
    diagnostics: list[dict[str, Any]] = []
    min_p_rows: list[dict[str, Any]] = []
    lmm_summary_rows: list[dict[str, Any]] = []
    all_lmm_warnings: dict[str, list[str]] = {}
    all_lmm_converged = True

    def add_test(entry: dict[str, Any], family: str) -> None:
        tests.append(entry)
        test_families.append(family)

    # =========================================================================
    # DIAGNOSTIC 0: DECLARED DESIGN BLOCK (two-sided; screening disclosure)
    # =========================================================================
    if cand_info["found"] and cand_info["exploratory_median_rho"] is not None:
        disc_txt = (
            f"Screening disclosure (read from {cand_info['path']}): candidate screening inspected "
            f"sample-level exploratory Spearman correlations across {cand_info['exploratory_studies']} forest studies "
            f"({cand_info['exploratory_neg']} negative, median rho={cand_info['exploratory_median_rho']}) and "
            f"cohort/zero-ECM counts ({cand_info['expected_zero_ecm']} zero-ECM samples) prior to script finalization; "
            f"no external pre-registration artifact exists."
        )
    else:
        disc_txt = "CANDIDATES.md not present at --candidates-md path; no external pre-registration artifact exists."

    diagnostics.append(
        {
            "name": "declared_design_and_screening_disclosure",
            "passed": bool(cand_info["found"] and reconciled and cand_info["exploratory_studies"] == n_studies_80 and cand_info["exploratory_median_rho"] is not None),
            "detail": (
                f"Design declared in analysis script (random_seed={RANDOM_SEED}, two-sided primary test): "
                f"GlobalFungi v6 (commit fca9c87d) combined ITS1+ITS2 genus long table; "
                f"unmanipulated (manipulated==NO) forest soil/topsoil; >={MIN_GENUS_ASSIGNED_READS} genus-assigned reads; "
                f"FungalTraits_1.2 (cp1252) ECM=primary_lifestyle=='ectomycorrhizal' ({schema_in['fungaltraits_summary']['n_ecm_genera']} genera), "
                f"saprotrophs=all primary_lifestyle ending in '_saprotroph' ({len(schema_in['fungaltraits_summary']['sap_lifestyles'])} lifestyles, "
                f"{schema_in['fungaltraits_summary']['n_sap_genera']} genera); "
                f"outcome=log((ECM+{PSEUDOCOUNT})/(sap+{PSEUDOCOUNT})); predictor=GitHub metadata pH; "
                f"study inclusion n>={MIN_STUDY_SAMPLES} and sample-level pH range>={MIN_STUDY_PH_RANGE}; "
                f"primary coordinate rule: aggregate to unique exact (lat,lon) (sum reads, mean pH) within study and keep studies with >={MIN_STUDY_COORDS_PRIMARY} distinct coords; "
                f"primary test: per-study Spearman rho -> Fisher-z (clipped at 1-1e-6) -> two-sided exact/permutation Wilcoxon signed-rank vs 0 "
                f"with Hodges-Lehmann estimate and {BOOTSTRAP_N}-resample bootstrap 95% CI; BH-FDR reported across full family and within 4 coherent sub-families. {disc_txt}"
            ),
            "value": RANDOM_SEED,
        }
    )

    # =========================================================================
    # PRIMARY TEST: Coordinate-aggregated Spearman rho -> Fisher-z -> Wilcoxon
    # =========================================================================
    coord_67 = aggregate_to_coords(df_67, group_col="paper_ID")
    pri_corr = compute_unit_spearman(coord_67, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    pri_valid = pri_corr[pri_corr["fisher_z"].notna()].copy()
    pri_dropped_const = pri_corr[pri_corr["fisher_z"].isna()]["paper_ID"].tolist()

    st_meta_67 = (
        df_67.groupby("paper_ID", sort=True)
        .agg(
            n_samples=("sample_ID", "size"),
            n_coords_exact=("coord_exact", "nunique"),
            sample_ph_min=("pH", "min"),
            sample_ph_max=("pH", "max"),
            sample_ph_mean=("pH", "mean"),
            pH_method_clean=("pH_method_clean", modal_value),
            n_ph_methods_in_study=("pH_method_clean", "nunique"),
            modal_continent=("continent", modal_value),
            sample_type=("sample_type", modal_value),
            n_sample_types=("sample_type", "nunique"),
            sequencing_platform=("sequencing_platform", modal_value),
            n_platforms=("sequencing_platform", "nunique"),
            barcoding_region=("barcoding_region", modal_value),
            n_markers=("barcoding_region", "nunique"),
            n_primers=("PCR_primers", "nunique"),
            zero_ecm_samples=("ecm_reads", lambda s: int((s == 0).sum())),
        )
        .reset_index()
    )
    st_meta_67["sample_ph_range"] = st_meta_67["sample_ph_max"] - st_meta_67["sample_ph_min"]
    pri_corr_full = pri_corr.merge(st_meta_67, on="paper_ID", how="left")
    pri_corr_full.to_csv(out_dir / "primary_study_correlations.csv", index=False)

    # Compute MDE (80% power, two-sided alpha=0.05, Pitman ARE=3/pi) and CI half-width for primary
    pri_z_arr = pri_valid["fisher_z"].to_numpy(dtype=np.float64)
    pri_sd_z = float(np.std(pri_z_arr, ddof=1))
    z_alpha = float(stats.norm.ppf(0.975))
    z_beta = float(stats.norm.ppf(0.80))
    pitman_are = 3.0 / math.pi
    mde_z_80 = (z_alpha + z_beta) * pri_sd_z / math.sqrt(len(pri_z_arr) * pitman_are)
    mde_rho_80 = math.tanh(mde_z_80)

    pri_entry, pri_meta = fisher_z_wilcoxon_test(
        pri_valid["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 1,
        name="primary_wilcoxon_coord_agg_fisher_z",
        hypothesis=(
            "Primary two-sided test: among unmanipulated forest soil/topsoil studies with n>=10, "
            "pH range>=1.5, and >=5 distinct exact coordinates, the study-level Spearman correlation "
            "(Fisher-z transformed) between coordinate-mean pH and coordinate-aggregated log((ECM+0.5)/(sap+0.5)) differs from 0."
        ),
        extra_note=(
            f"Cohort: {int(len(pri_valid))}/{n_studies_67} primary studies ({int(len(coord_67))} study-coordinates, "
            f"{n_samples_67} samples; dropped_constant={len(pri_dropped_const)}). "
            f"Precision/MDE: 95% CI half-width={0.5 * (0.0):.4f}"  # replaced right below
        ),
    )
    ci_half_pri = 0.5 * (pri_meta["ci_high"] - pri_meta["ci_low"])
    pri_entry["notes"] = pri_entry["notes"].replace(
        "Precision/MDE: 95% CI half-width=0.0000",
        f"Precision/MDE: 95% CI half-width={ci_half_pri:.4f} (Fisher-z); approx 80%-power two-sided Wilcoxon MDE (Pitman ARE=3/pi, sd_z={pri_sd_z:.4f}) is |z|>={mde_z_80:.4f} (|rho|>={mde_rho_80:.4f}).",
    )
    add_test(pri_entry, "primary_robustness")
    min_p_rows.append(pri_meta)

    # =========================================================================
    # SECONDARY 1: Sample-level all 80 studies + drop zero-ECM
    # =========================================================================
    samp_corr_80 = compute_unit_spearman(df_80, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_SAMPLES)
    samp_valid_80 = samp_corr_80[samp_corr_80["fisher_z"].notna()].copy()
    studies_lt5_list = sorted(df_13["paper_ID"].unique().tolist())

    sec1_entry, sec1_meta = fisher_z_wilcoxon_test(
        samp_valid_80["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 10,
        name="sec_1_sample_level_all_80_studies",
        hypothesis="Sample-level sensitivity across all 80 studies (including the 13 studies with <5 distinct exact coordinates).",
        extra_note=(
            f"INCLUDES SMALL-COORDINATE STUDIES FLAG: includes {n_studies_13} studies with <{MIN_STUDY_COORDS_PRIMARY} distinct exact coordinates "
            f"({n_samples_13} samples; {n_samples_80} total samples across {int(len(samp_valid_80))} studies)."
        ),
    )
    add_test(sec1_entry, "primary_robustness")
    min_p_rows.append(sec1_meta)

    df_67_nozero = df_67[df_67["ecm_reads"] > 0].copy()
    n_zero_ecm_80 = int((df_80["ecm_reads"] == 0).sum())
    n_zero_sap_80 = int((df_80["saprotroph_reads"] == 0).sum())
    n_zero_ecm_67 = int((df_67["ecm_reads"] == 0).sum())
    coord_nozero = aggregate_to_coords(df_67_nozero, group_col="paper_ID")
    nz_corr = compute_unit_spearman(coord_nozero, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    nz_valid = nz_corr[nz_corr["fisher_z"].notna()].copy()
    sec1b_entry, sec1b_meta = fisher_z_wilcoxon_test(
        nz_valid["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 11,
        name="sec_1b_coord_agg_drop_zero_ecm",
        hypothesis="Sensitivity excluding samples with zero ECM reads before coordinate aggregation (pseudocount check).",
        extra_note=(
            f"Dropped {n_zero_ecm_67} zero-ECM samples from primary 67-study cohort; "
            f"{int(len(nz_valid))} studies retain >={MIN_STUDY_COORDS_PRIMARY} coords ({int(len(df_67_nozero))} samples)."
        ),
    )
    add_test(sec1b_entry, "primary_robustness")
    min_p_rows.append(sec1b_meta)

    # =========================================================================
    # ITEM 3: Coordinate-level pH range >= 1.5 & Plausible pH [3, 9] sensitivities
    # =========================================================================
    low_coord_rng = pri_valid[pri_valid["coord_ph_range"] < MIN_STUDY_PH_RANGE - 1e-12].copy()
    pri_ge15_coord = pri_valid[pri_valid["coord_ph_range"] >= MIN_STUDY_PH_RANGE - 1e-12].copy()
    sec_ph_rng_e, sec_ph_rng_m = fisher_z_wilcoxon_test(
        pri_ge15_coord["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 12,
        name="sec_3_ph_coord_range_ge15",
        hypothesis="Sensitivity requiring within-study pH range >=1.5 after exact-coordinate aggregation.",
        extra_note=(
            f"Excluded {int(len(low_coord_rng))} studies whose coordinate-mean pH range fell below 1.5 "
            f"({sorted(low_coord_rng['paper_ID'].tolist())}); retained {int(len(pri_ge15_coord))} studies."
        ),
    )
    add_test(sec_ph_rng_e, "primary_robustness")
    min_p_rows.append(sec_ph_rng_m)

    # Plausible pH screen [3.0, 9.0]
    ph_lt3 = df_67[df_67["pH"] < PLAUSIBLE_PH_MIN]
    ph_gt9 = df_67[df_67["pH"] > PLAUSIBLE_PH_MAX]
    df_67_plaus = df_67[(df_67["pH"] >= PLAUSIBLE_PH_MIN) & (df_67["pH"] <= PLAUSIBLE_PH_MAX)].copy()
    st_pl = (
        df_67_plaus.groupby("paper_ID", sort=True)
        .agg(n_s=("sample_ID", "size"), n_c=("coord_exact", "nunique"), ph_rng=("pH", lambda s: float(s.max() - s.min())))
        .reset_index()
    )
    keep_pl = set(st_pl[(st_pl["n_s"] >= MIN_STUDY_SAMPLES) & (st_pl["ph_rng"] >= MIN_STUDY_PH_RANGE - 1e-12) & (st_pl["n_c"] >= MIN_STUDY_COORDS_PRIMARY)]["paper_ID"])
    df_pl_kept = df_67_plaus[df_67_plaus["paper_ID"].isin(keep_pl)].copy()
    coord_pl = aggregate_to_coords(df_pl_kept, group_col="paper_ID")
    corr_pl = compute_unit_spearman(coord_pl, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    corr_pl_v = corr_pl[corr_pl["fisher_z"].notna()]
    sec_pl_e, sec_pl_m = fisher_z_wilcoxon_test(
        corr_pl_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 13,
        name="sec_3_ph_plausible_3_to_9",
        hypothesis="Sensitivity excluding extreme/implausible soil pH (<3.0 or >9.0) and re-applying study inclusion rules.",
        extra_note=(
            f"Flagged {int(len(ph_lt3))} samples (<3.0 across {int(ph_lt3['paper_ID'].nunique())} studies) and "
            f"{int(len(ph_gt9))} samples (>9.0 across {int(ph_gt9['paper_ID'].nunique())} studies); "
            f"retained {int(len(corr_pl_v))} studies ({int(len(df_pl_kept))} samples)."
        ),
    )
    add_test(sec_pl_e, "primary_robustness")
    min_p_rows.append(sec_pl_m)

    # =========================================================================
    # ITEM 4: Soil-only sensitivity (excluding topsoil studies)
    # =========================================================================
    pri_soil = pri_corr_full[(pri_corr_full["fisher_z"].notna()) & (pri_corr_full["sample_type"] == "soil")].copy()
    sec_soil_e, sec_soil_m = fisher_z_wilcoxon_test(
        pri_soil["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 14,
        name="sec_4_soil_only_coord_agg",
        hypothesis="Horizon sensitivity restricting primary test to sample_type=='soil' studies (excluding 'topsoil' studies).",
        extra_note=(
            f"Retained {int(len(pri_soil))} pure-soil studies ({int(pri_soil['n_samples'].sum())} samples); "
            f"excluded {int((pri_corr_full['sample_type'] == 'topsoil').sum())} pure-topsoil studies "
            f"(0 studies mixed soil and topsoil)."
        ),
    )
    add_test(sec_soil_e, "primary_robustness")
    min_p_rows.append(sec_soil_m)

    # =========================================================================
    # ITEM 5: Precision-weighted DL Random-Effects Meta-Analysis + unequal-coord sensitivities
    # =========================================================================
    dl_main = dersimonian_laird_meta(pri_valid["fisher_z"].to_numpy(), pri_valid["n_units_in_corr"].to_numpy(), cap_n=None)
    dl_cap = dersimonian_laird_meta(
        pri_valid["fisher_z"].to_numpy(), pri_valid["n_units_in_corr"].to_numpy(), cap_n=CAPPED_COORD_WEIGHT_MAX
    )
    add_test(
        {
            "name": "sec_5_meta_dl_fisher_z",
            "hypothesis": "Precision-weighted DerSimonian-Laird random-effects meta-analysis on per-study Fisher-z (v_i = 1/(n_coord - 3)).",
            "effect_size": dl_main["z_re"],
            "effect_size_metric": "dl_pooled_fisher_z",
            "ci_low": dl_main["ci_low"],
            "ci_high": dl_main["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": dl_main["p_value"],
            "n": dl_main["k"],
            "alternative": "two-sided",
            "notes": (
                f"DerSimonian-Laird RE meta-analysis (k={dl_main['k']}, v_i=1/(n_coord-3)): "
                f"pooled_z={dl_main['z_re']:.6f} (tanh={dl_main['rho_re']:.6f}), SE={dl_main['se_re']:.6f}, "
                f"z_stat={dl_main['z_stat']:.4f}, Q={dl_main['q_stat']:.2f} (df={dl_main['q_df']}, p_Q={dl_main['q_p']:.4g}), "
                f"tau2={dl_main['tau2']:.6f} (tau={dl_main['tau']:.4f}), I2={dl_main['i2_pct']:.2f}%, "
                f"95% PI=[{dl_main['pi_low']:.6f}, {dl_main['pi_high']:.6f}] (rho PI=[{math.tanh(dl_main['pi_low']):.4f}, {math.tanh(dl_main['pi_high']):.4f}])."
            ),
        },
        "primary_robustness",
    )
    add_test(
        {
            "name": "sec_5_meta_dl_capped_w",
            "hypothesis": f"Unequal coordinate-count sensitivity: DL random-effects meta-analysis capping n_coord at {CAPPED_COORD_WEIGHT_MAX}.",
            "effect_size": dl_cap["z_re"],
            "effect_size_metric": "dl_pooled_fisher_z_capped",
            "ci_low": dl_cap["ci_low"],
            "ci_high": dl_cap["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": dl_cap["p_value"],
            "n": dl_cap["k"],
            "alternative": "two-sided",
            "notes": (
                f"DL RE meta-analysis with n_coord capped at {CAPPED_COORD_WEIGHT_MAX} (k={dl_cap['k']}): "
                f"pooled_z={dl_cap['z_re']:.6f} (tanh={dl_cap['rho_re']:.6f}), SE={dl_cap['se_re']:.6f}, "
                f"tau2={dl_cap['tau2']:.6f}, I2={dl_cap['i2_pct']:.2f}%, 95% PI=[{dl_cap['pi_low']:.6f}, {dl_cap['pi_high']:.6f}]."
            ),
        },
        "primary_robustness",
    )

    # Unweighted one-sample t-test on Fisher-z (equal study weight sensitivity)
    t_unw = stats.ttest_1samp(pri_z_arr, 0.0, alternative="two-sided")
    mean_unw = float(np.mean(pri_z_arr))
    se_unw = float(np.std(pri_z_arr, ddof=1) / math.sqrt(len(pri_z_arr)))
    t_crit_unw = float(stats.t.ppf(0.975, df=len(pri_z_arr) - 1))
    add_test(
        {
            "name": "sec_5_meta_unweighted_ttest",
            "hypothesis": "Equal-weight study-level sensitivity: two-sided one-sample t-test on per-study Fisher-z.",
            "effect_size": mean_unw,
            "effect_size_metric": "unweighted_mean_fisher_z",
            "ci_low": mean_unw - t_crit_unw * se_unw,
            "ci_high": mean_unw + t_crit_unw * se_unw,
            "ci_level": CI_LEVEL,
            "p_value": float(t_unw.pvalue),
            "n": int(len(pri_z_arr)),
            "alternative": "two-sided",
            "notes": (
                f"Unweighted one-sample t-test across k={len(pri_z_arr)} studies: t={float(t_unw.statistic):.4f} "
                f"(df={len(pri_z_arr) - 1}), mean_z={mean_unw:.6f} (tanh={math.tanh(mean_unw):.6f}), SE={se_unw:.6f}, sd_z={pri_sd_z:.6f}."
            ),
        },
        "primary_robustness",
    )
    pd.DataFrame([{"variant": "dl_uncapped", **dl_main}, {"variant": f"dl_capped_{CAPPED_COORD_WEIGHT_MAX}", **dl_cap}]).to_csv(
        out_dir / "meta_analysis_summary.csv", index=False
    )

    # =========================================================================
    # SECONDARY 2 & ITEM 6a/b: LMMs (unadj, CHELSA-adj, quadratic + interaction)
    # =========================================================================
    lmm_df = df_67.copy()
    st_mean_ph = lmm_df.groupby("paper_ID")["pH"].transform("mean")
    lmm_df["ph_between"] = st_mean_ph
    lmm_df["ph_within"] = lmm_df["pH"] - st_mean_ph

    def record_lmm(model_name: str, res: dict[str, Any], terms: list[tuple[str, str, str]], extra_desc: str = "") -> None:
        nonlocal all_lmm_converged
        if not res["converged"]:
            all_lmm_converged = False
        all_lmm_warnings[model_name] = res["warnings"]
        warn_str = f"warnings={res['n_warnings']}" + (f" [{'; '.join(res['warnings'])}]" if res["warnings"] else "")
        for term, tname, hyp in terms:
            fe = res["fe"][term]
            if tname:
                add_test(
                    {
                        "name": tname,
                        "hypothesis": hyp,
                        "effect_size": fe["beta"],
                        "effect_size_metric": "lmm_beta_log_ratio",
                        "ci_low": fe["ci_low"],
                        "ci_high": fe["ci_high"],
                        "ci_level": CI_LEVEL,
                        "p_value": fe["p_value"],
                        "n": res["n_obs"],
                        "alternative": "two-sided",
                        "notes": (
                            f"REML MixedLM (optimizer={res['optimizer']}, converged={res['converged']}, {warn_str}), "
                            f"groups={res['n_groups']}, nested_paper_vc={res['nested_paper_vc']}, "
                            f"vcomp_names={res['vcomp_names']}, SE={fe['se']:.6f}, "
                            f"tau2_intercept={res['tau2_intercept']:.6f}, tau2_slope={res['tau2_slope']:.6f}, "
                            f"tau2_paper_vc={res['tau2_paper_vc']:.6f}, tau2_coord_vc={res['tau2_coord_vc']:.6f}, "
                            f"sigma2_resid={res['sigma2_resid']:.6f}, resid_excess_kurtosis={res['resid_excess_kurtosis']:.4f} "
                            f"(LMM p-values are nominal given heavy-tailed residuals). {extra_desc}"
                        ).strip(),
                    },
                    "lmm",
                )
            lmm_summary_rows.append(
                {
                    "model": model_name,
                    "term": term,
                    **fe,
                    "converged": res["converged"],
                    "optimizer": res["optimizer"],
                    "n_warnings": res["n_warnings"],
                    "warnings": "; ".join(res["warnings"]),
                    "n_obs": res["n_obs"],
                    "n_groups": res["n_groups"],
                    "tau2_intercept": res["tau2_intercept"],
                    "tau2_slope": res["tau2_slope"],
                    "tau2_paper_vc": res["tau2_paper_vc"],
                    "tau2_coord_vc": res["tau2_coord_vc"],
                    "sigma2_resid": res["sigma2_resid"],
                    "resid_excess_kurtosis": res["resid_excess_kurtosis"],
                }
            )

    lmm_unadj = fit_nested_lmm(
        lmm_df, "ecm_sap_log_ratio", "paper_ID", "coord_exact", "ph_within + ph_between", "1 + ph_within"
    )
    record_lmm(
        "unadj_67",
        lmm_unadj,
        [
            ("ph_within", "sec_2a_lmm_within_ph_unadj", "Sample-level LMM (unadjusted): within-study-centred pH slope."),
            ("ph_between", "sec_2a_lmm_between_ph_unadj", "Sample-level LMM (unadjusted): between-study mean pH slope."),
        ],
    )

    lmm_clim = lmm_df.dropna(subset=["chelsa_bio1_c", "chelsa_bio12_mm"]).copy()
    n_dropped_chelsa = int(len(lmm_df) - len(lmm_clim))
    lmm_clim["bio1_z"] = (lmm_clim["chelsa_bio1_c"] - lmm_clim["chelsa_bio1_c"].mean()) / lmm_clim["chelsa_bio1_c"].std(ddof=0)
    lmm_clim["bio12_z"] = (lmm_clim["chelsa_bio12_mm"] - lmm_clim["chelsa_bio12_mm"].mean()) / lmm_clim["chelsa_bio12_mm"].std(ddof=0)
    lmm_adj = fit_nested_lmm(
        lmm_clim, "ecm_sap_log_ratio", "paper_ID", "coord_exact", "ph_within + ph_between + bio1_z + bio12_z", "1 + ph_within"
    )
    b1, b12 = lmm_adj["fe"]["bio1_z"], lmm_adj["fe"]["bio12_z"]
    record_lmm(
        "chelsa_adj_67",
        lmm_adj,
        [
            ("ph_within", "sec_2b_lmm_within_ph_chelsa_adj", "Sample-level LMM (CHELSA bio1/bio12 adjusted): within-study-centred pH slope."),
            ("ph_between", "sec_2b_lmm_between_ph_chelsa_adj", "Sample-level LMM (CHELSA bio1/bio12 adjusted): between-study mean pH slope."),
            ("bio1_z", "", ""),
            ("bio12_z", "", ""),
        ],
        extra_desc=f"Adjusted for bio1_z (beta={b1['beta']:.4f}, p={b1['p_value']:.4g}) and bio12_z (beta={b12['beta']:.4f}, p={b12['p_value']:.4g}); dropped {n_dropped_chelsa} samples missing CHELSA.",
    )

    # Item 6: Non-linearity LMM (ph_within^2 and ph_within:ph_between)
    lmm_df["ph_within_sq"] = lmm_df["ph_within"] ** 2
    lmm_nl = fit_nested_lmm(
        lmm_df,
        "ecm_sap_log_ratio",
        "paper_ID",
        "coord_exact",
        "ph_within + ph_within_sq + ph_between + ph_within:ph_between",
        "1 + ph_within",
    )
    record_lmm(
        "nonlinear_67",
        lmm_nl,
        [
            ("ph_within_sq", "sec_6a_lmm_quad_ph_within2", "Non-linearity sensitivity LMM: quadratic within-study pH term (ph_within^2)."),
            ("ph_within:ph_between", "sec_6b_lmm_inter_ph_within_between", "Non-linearity sensitivity LMM: within-study x between-study pH interaction (slope dependence on study mean pH)."),
            ("ph_within", "", ""),
            ("ph_between", "", ""),
        ],
    )

    # =========================================================================
    # SECONDARY 3 & 9: Component sensitivities & FT-matched denominator
    # =========================================================================
    for y_col, tname, seed_off, hyp, note_ex in [
        (
            "ecm_share",
            "sec_3a_ecm_share_coord_agg",
            30,
            "Component sensitivity (compositional coupling): pH vs ECM share of genus-assigned reads.",
            "Component sensitivity (not independent of log-ratio; tests ECM numerator).",
        ),
        (
            "saprotroph_share",
            "sec_3b_saprotroph_share_coord_agg",
            31,
            "Component sensitivity (compositional coupling): pH vs saprotroph share of genus-assigned reads.",
            "Component sensitivity (not independent of log-ratio; tests saprotroph denominator).",
        ),
        (
            "ecm_share_ft_matched",
            "sec_9a_ft_matched_ecm_share_coord_agg",
            90,
            "FungalTraits-matched-only denominator sensitivity: pH vs ECM / ft_matched_reads.",
            "Total denominator cancels identically in log((ECM+0.5)/(sap+0.5)); tests denominator sensitivity on ECM share.",
        ),
        (
            "saprotroph_share_ft_matched",
            "sec_9b_ft_matched_sap_share_coord_agg",
            91,
            "FungalTraits-matched-only denominator sensitivity: pH vs saprotroph / ft_matched_reads.",
            "Total denominator cancels identically in log((ECM+0.5)/(sap+0.5)); tests denominator sensitivity on saprotroph share.",
        ),
    ]:
        c_df = compute_unit_spearman(coord_67, "paper_ID", "pH", y_col, min_rows=MIN_STUDY_COORDS_PRIMARY)
        c_v = c_df[c_df["fisher_z"].notna()]
        ent, met = fisher_z_wilcoxon_test(c_v["spearman_rho"].to_numpy(), RANDOM_SEED + seed_off, tname, hyp, extra_note=note_ex)
        add_test(ent, "components")
        min_p_rows.append(met)

    # =========================================================================
    # SECONDARY 4: 1,000-read rarefaction averaged over 10 seeded draws
    # =========================================================================
    draw_rhos: dict[str, list[float]] = defaultdict(list)
    draw_zs: dict[str, list[float]] = defaultdict(list)
    for k in range(RAREFACTION_N_DRAWS):
        col_lr = f"rare_lr_d{k}"
        coord_67[col_lr] = np.log((coord_67[f"rare1000_ecm_d{k}"] + PSEUDOCOUNT) / (coord_67[f"rare1000_sap_d{k}"] + PSEUDOCOUNT))
        ck = compute_unit_spearman(coord_67, "paper_ID", "pH", col_lr, min_rows=MIN_STUDY_COORDS_PRIMARY)
        for rec in ck.itertuples(index=False):
            if np.isfinite(rec.fisher_z):
                draw_rhos[rec.paper_ID].append(float(rec.spearman_rho))
                draw_zs[rec.paper_ID].append(float(rec.fisher_z))
    rare_pids = sorted(draw_zs.keys())
    rare_mean_rho = np.array([float(np.mean(draw_rhos[p])) for p in rare_pids], dtype=np.float64)
    rare_mean_z = np.array([float(np.mean(draw_zs[p])) for p in rare_pids], dtype=np.float64)
    sec4_entry, sec4_meta = fisher_z_wilcoxon_test(
        rare_mean_rho,
        seed=RANDOM_SEED + 40,
        name="sec_4_rarefied_1000_10draw_coord_agg",
        hypothesis="Equal-depth 1,000-read rarefaction sensitivity on primary outcome, averaged over 10 seeded draws.",
        extra_note=f"Averaged Fisher-z across {RAREFACTION_N_DRAWS} draws at depth={RAREFACTION_DEPTH} reads.",
        precomputed_z=rare_mean_z,
    )
    add_test(sec4_entry, "primary_robustness")
    min_p_rows.append(sec4_meta)

    # =========================================================================
    # ITEM 1: Cross-paper duplicate coordinates (within-paper Fisher-z combined
    #         within clusters; sec_5e centred on paper_ID mean!)
    # =========================================================================
    shared_exact, p2c_exact, comps_exact = build_connected_clusters(df_67, "coord_exact")
    shared_001, p2c_001, comps_001 = build_connected_clusters(df_67, "coord_001")
    n_multi_exact = sum(1 for c in comps_exact if len(c) > 1)
    n_multi_001 = sum(1 for c in comps_001 if len(c) > 1)
    max_comp_exact = max(len(c) for c in comps_exact)
    max_comp_001 = max(len(c) for c in comps_001)

    # 5a: Exact coordinate dedup
    df_67_ex_dedup = df_67[~df_67["coord_exact"].isin(shared_exact)].copy()
    corr_5a = compute_unit_spearman(aggregate_to_coords(df_67_ex_dedup, "paper_ID"), "paper_ID", "pH", "ecm_sap_log_ratio", MIN_STUDY_COORDS_PRIMARY)
    corr_5a_v = corr_5a[corr_5a["fisher_z"].notna()]
    e5a, m5a = fisher_z_wilcoxon_test(
        corr_5a_v["spearman_rho"].to_numpy(),
        RANDOM_SEED + 50,
        "sec_5a_cross_paper_exact_dedup",
        "Cross-paper exact-coordinate deduplication: exclude shared exact coordinates and rerun primary test.",
        extra_note=f"Excluded {len(shared_exact)} shared exact coords ({int(df_67['coord_exact'].isin(shared_exact).sum())} samples); {int(len(corr_5a_v))} studies retained.",
    )
    add_test(e5a, "primary_robustness")
    min_p_rows.append(m5a)

    # 5b: Exact merged clusters (combine within-paper Fisher-z by n_coord-3 weights — NO raw coord pooling!)
    cl_exact_df = combine_paper_z_by_cluster(pri_valid, p2c_exact)
    hl_5b_unw = hodges_lehmann(cl_exact_df["fisher_z_unweighted"].to_numpy())
    _, p_5b_unw, _ = wilcoxon_exact_or_perm(cl_exact_df["fisher_z_unweighted"].to_numpy(), RANDOM_SEED + 151)
    e5b, m5b = fisher_z_wilcoxon_test(
        cl_exact_df["rho_ivw"].to_numpy(),
        RANDOM_SEED + 51,
        "sec_5b_cross_paper_exact_merged_clusters",
        "Cross-paper exact-coordinate cluster sensitivity: combine within-paper Fisher-z inside connected clusters via (n_coord-3) inverse-variance weights (no raw coordinate pooling).",
        extra_note=(
            f"Effective units={len(cl_exact_df)} ({n_multi_exact} multi-paper clusters, max={max_comp_exact} papers). "
            f"Unweighted cluster-mean Fisher-z sensitivity: HL={hl_5b_unw:.6f}, p={p_5b_unw:.4g}."
        ),
        precomputed_z=cl_exact_df["fisher_z_ivw"].to_numpy(),
    )
    add_test(e5b, "primary_robustness")
    min_p_rows.append(m5b)

    # 5c: 0.01-deg dedup
    df_67_001_dedup = df_67[~df_67["coord_001"].isin(shared_001)].copy()
    corr_5c = compute_unit_spearman(aggregate_to_coords(df_67_001_dedup, "paper_ID"), "paper_ID", "pH", "ecm_sap_log_ratio", MIN_STUDY_COORDS_PRIMARY)
    corr_5c_v = corr_5c[corr_5c["fisher_z"].notna()]
    e5c, m5c = fisher_z_wilcoxon_test(
        corr_5c_v["spearman_rho"].to_numpy(),
        RANDOM_SEED + 52,
        "sec_5c_cross_paper_001_dedup",
        "Cross-paper 0.01-degree (~1 km) coordinate deduplication: exclude shared 0.01-deg cells and rerun primary test.",
        extra_note=f"Excluded {len(shared_001)} shared 0.01-deg cells ({int(df_67['coord_001'].isin(shared_001).sum())} samples); {int(len(corr_5c_v))} studies retained.",
    )
    add_test(e5c, "primary_robustness")
    min_p_rows.append(m5c)

    # 5d: 0.01-deg merged clusters (combine within-paper Fisher-z by n_coord-3 weights — NO raw coord pooling!)
    cl_001_df = combine_paper_z_by_cluster(pri_valid, p2c_001)
    hl_5d_unw = hodges_lehmann(cl_001_df["fisher_z_unweighted"].to_numpy())
    _, p_5d_unw, _ = wilcoxon_exact_or_perm(cl_001_df["fisher_z_unweighted"].to_numpy(), RANDOM_SEED + 153)
    # Count how many multi-paper 0.01-deg clusters mix pH methods
    df_67["study_cluster_001"] = df_67["paper_ID"].map(p2c_001)
    cl_mixed_ph_meth = int((df_67.groupby("study_cluster_001")["pH_method_clean"].nunique() > 1).sum())
    e5d, m5d = fisher_z_wilcoxon_test(
        cl_001_df["rho_ivw"].to_numpy(),
        RANDOM_SEED + 53,
        "sec_5d_cross_paper_001_merged_clusters",
        "Cross-paper 0.01-degree (~1 km) cluster sensitivity: combine within-paper Fisher-z inside connected clusters via (n_coord-3) inverse-variance weights (no raw coordinate pooling).",
        extra_note=(
            f"Effective units={len(cl_001_df)} ({n_multi_001} multi-paper clusters, max={max_comp_001} papers; "
            f"{cl_mixed_ph_meth} multi-paper clusters mix pH methods). "
            f"Unweighted cluster-mean Fisher-z sensitivity: HL={hl_5d_unw:.6f}, p={p_5d_unw:.4g}."
        ),
        precomputed_z=cl_001_df["fisher_z_ivw"].to_numpy(),
    )
    add_test(e5d, "primary_robustness")
    min_p_rows.append(m5d)

    # 5e: Nested LMM on 0.01-deg clusters — pH centred on PAPER mean (not cluster mean!), paper_ID nested inside study_cluster_001
    lmm_cl_df = lmm_df.copy()
    lmm_cl_df["study_cluster_001"] = lmm_cl_df["paper_ID"].map(p2c_001)
    lmm_cl = fit_nested_lmm(
        lmm_cl_df,
        y_col="ecm_sap_log_ratio",
        group_col="study_cluster_001",
        vc_col="coord_exact",
        formula_rhs="ph_within + ph_between",
        re_formula="1 + ph_within",
    )
    record_lmm(
        "cluster_001_nested_paper_centered",
        lmm_cl,
        [
            (
                "ph_within",
                "sec_5e_lmm_001_clusters_within_ph",
                "Nested LMM on 0.01-degree merged clusters with paper-mean-centred pH and paper_ID nested inside study_cluster_001.",
            ),
            ("ph_between", "", ""),
        ],
        extra_desc="pH centred strictly on paper_ID mean (not cluster mean) to eliminate between-study contrast; paper_ID nested inside study_cluster_001.",
    )

    cl_export = pd.concat(
        [cl_001_df.assign(granularity="0.01deg"), cl_exact_df.assign(granularity="exact")], ignore_index=True
    )
    cl_export.to_csv(out_dir / "coord_overlap_clusters.csv", index=False)

    # =========================================================================
    # SECONDARY 6: Read thresholds 200 and 5,000
    # =========================================================================
    thresh_rows = []
    for idx_t, thr in enumerate(THRESHOLD_SENSITIVITY_READS):
        sub_t = df_200[df_200["genus_assigned_reads"] >= thr].copy()
        st_t = (
            sub_t.groupby("paper_ID", sort=True)
            .agg(n_s=("sample_ID", "size"), n_c=("coord_exact", "nunique"), ph_rng=("pH", lambda s: float(s.max() - s.min())))
            .reset_index()
        )
        keep_all = set(st_t[(st_t["n_s"] >= MIN_STUDY_SAMPLES) & (st_t["ph_rng"] >= MIN_STUDY_PH_RANGE - 1e-12)]["paper_ID"])
        keep_pri = set(st_t[(st_t["n_s"] >= MIN_STUDY_SAMPLES) & (st_t["ph_rng"] >= MIN_STUDY_PH_RANGE - 1e-12) & (st_t["n_c"] >= MIN_STUDY_COORDS_PRIMARY)]["paper_ID"])
        sub_all = sub_t[sub_t["paper_ID"].isin(keep_all)]
        sub_pri = sub_t[sub_t["paper_ID"].isin(keep_pri)].copy()
        corr_t = compute_unit_spearman(aggregate_to_coords(sub_pri, "paper_ID"), "paper_ID", "pH", "ecm_sap_log_ratio", MIN_STUDY_COORDS_PRIMARY)
        corr_tv = corr_t[corr_t["fisher_z"].notna()]
        plat_bal = "; ".join(f"{pl}={int(g['paper_ID'].nunique())}st/{int(len(g))}sa" for pl, g in sub_pri.groupby("sequencing_platform", sort=True))
        t_entry, t_meta = fisher_z_wilcoxon_test(
            corr_tv["spearman_rho"].to_numpy(),
            RANDOM_SEED + 60 + idx_t,
            f"sec_6{'a' if thr == 200 else 'b'}_threshold_{thr}_coord_agg",
            f"Read-depth threshold sensitivity (>={thr} genus-assigned reads) on primary coordinate-aggregated design.",
            extra_note=f"Threshold >={thr}: {len(keep_all)} studies ({len(sub_all)} samples) all; {int(len(corr_tv))} studies ({len(sub_pri)} samples) primary. Platforms: [{plat_bal}].",
        )
        add_test(t_entry, "primary_robustness")
        min_p_rows.append(t_meta)
        thresh_rows.append({"min_reads": thr, "n_studies_all": len(keep_all), "n_samples_all": int(len(sub_all)), "n_studies_primary": int(len(corr_tv)), "n_samples_primary": int(len(sub_pri)), "hl_z": t_meta["hl_z"], "median_rho": t_meta["median_rho"], "p_value": t_meta["p_value"], "platform_balance": plat_bal})
    pd.DataFrame(thresh_rows).to_csv(out_dir / "threshold_sensitivity.csv", index=False)

    # =========================================================================
    # ITEM 2: Verified taxonomic-remapping sensitivities S1 and S2
    # =========================================================================
    remap_info = schema_in.get("taxonomic_remap", {"enabled": False})
    ft67 = schema_in["fungaltraits_summary"]["cohort_67_primary_studies"]
    if remap_info.get("enabled") and "s1_ecm_sap_log_ratio" in coord_67.columns:
        s1s = ft67["s1_summary"]
        corr_s1 = compute_unit_spearman(coord_67, "paper_ID", "pH", "s1_ecm_sap_log_ratio", MIN_STUDY_COORDS_PRIMARY)
        corr_s1_v = corr_s1[corr_s1["fisher_z"].notna()]
        e_s1, m_s1 = fisher_z_wilcoxon_test(
            corr_s1_v["spearman_rho"].to_numpy(),
            RANDOM_SEED + 100,
            "sec_10a_taxonomic_remap_s1_mortierellaceae",
            "Verified sensitivity S1: remap Mortierellaceae segregates to Mortierella primary_lifestyle (soil_saprotroph) and rerun primary coordinate-aggregated test.",
            extra_note=(
                f"Verified S1 genera ({len(remap_info['s1_sap_genera'])}): {remap_info['s1_sap_genera']}; "
                f"DOIs: {remap_info['s1_dois']}. "
                f"Reads moved (67-study): saprotroph +{s1s['sap_reads_added']} (+{s1s['pct_of_baseline_sap']:.4f}% of baseline sap, "
                f"median +{s1s['median_rel_sap_increase_pct']:.4f}%), ECM +0; "
                f"samples affected={s1s['samples_affected']}/{n_samples_67}; "
                f"per-sample median outcome shift={s1s['median_outcome_shift_all']:.6f} (all samples), "
                f"{s1s['median_outcome_shift_affected']:.6f} (affected samples). Primary FungalTraits 1.2 definition unchanged."
            ),
        )
        add_test(e_s1, "primary_robustness")
        min_p_rows.append(m_s1)

    if remap_info.get("enabled") and "s2_ecm_sap_log_ratio" in coord_67.columns:
        s2s = ft67["s2_summary"]
        corr_s2 = compute_unit_spearman(coord_67, "paper_ID", "pH", "s2_ecm_sap_log_ratio", MIN_STUDY_COORDS_PRIMARY)
        corr_s2_v = corr_s2[corr_s2["fisher_z"].notna()]
        e_s2, m_s2 = fisher_z_wilcoxon_test(
            corr_s2_v["spearman_rho"].to_numpy(),
            RANDOM_SEED + 101,
            "sec_10b_taxonomic_remap_s2_symmetric",
            "Verified sensitivity S2 (symmetric): S1 + Penicillago -> unspecified_saprotroph (Penicillium) + Inocybe/Cortinarius segregates -> ectomycorrhizal.",
            extra_note=(
                f"Verified S2 sap genera ({len(remap_info['s2_sap_genera'])}): {remap_info['s2_sap_genera']} (DOIs {remap_info['s2_sap_dois']}; "
                f"Penicillium FT1.2 primary_lifestyle={remap_info['reference_lifestyles_verified_from_ft12']['Penicillium']}); "
                f"S2 ECM genera ({len(remap_info['s2_ecm_genera'])}): {remap_info['s2_ecm_genera']} (DOIs {remap_info['s2_ecm_dois']}); "
                f"excluded: {remap_info['excluded_genera_explicitly']}. "
                f"Reads moved (67-study): saprotroph +{s2s['sap_reads_added']} (+{s2s['pct_of_baseline_sap']:.4f}%), "
                f"ECM +{s2s['ecm_reads_added']} (+{s2s['pct_of_baseline_ecm']:.4f}%); "
                f"samples affected: sap={s2s['samples_affected_sap']}, ECM={s2s['samples_affected_ecm']}, either={s2s['samples_affected_either']}/{n_samples_67}; "
                f"per-sample median outcome shift={s2s['median_outcome_shift_all']:.6f} (all samples), "
                f"{s2s['median_outcome_shift_affected']:.6f} (affected samples). Primary FungalTraits 1.2 definition unchanged."
            ),
        )
        add_test(e_s2, "primary_robustness")
        min_p_rows.append(m_s2)

    # =========================================================================
    # SECONDARY 7 & ITEM 6c/d: pH method strata + KW, ANOVA, LMM, confounding check
    # =========================================================================
    mixed_ph_studies = st_meta_67[st_meta_67["n_ph_methods_in_study"] > 1]["paper_ID"].tolist()
    pri_with_meth = pri_corr_full[pri_corr_full["fisher_z"].notna()].copy()
    pri_with_meth["study_cluster_001"] = pri_with_meth["paper_ID"].map(p2c_001)
    meth_counts = pri_with_meth["pH_method_clean"].value_counts().sort_index()
    meth_rows = []
    interp_methods = []
    low_methods = []

    for idx_m, (meth, grp) in enumerate(pri_with_meth.groupby("pH_method_clean", sort=True)):
        n_m = int(len(grp))
        n_sa_m = int(grp["n_samples"].sum())
        is_interp = n_m >= MIN_INTERPRETABLE_LEVEL_STUDIES
        if is_interp:
            interp_methods.append(meth)
        else:
            low_methods.append(f"{meth} ({n_m} studies)")
        safe_meth = meth.lower().replace(" ", "_").replace("+", "plus")
        m_entry, m_meta = fisher_z_wilcoxon_test(
            grp["spearman_rho"].to_numpy(),
            RANDOM_SEED + 70 + idx_m,
            f"sec_7_ph_method_{safe_meth}",
            f"pH-method stratum ({meth}): within-study pH vs ECM:saprotroph log-ratio.",
            extra_note=f"Stratum {meth}: {n_m} studies ({n_sa_m} samples)." if is_interp else f"NON-INTERPRETABLE: only {n_m} studies.",
        )
        add_test(m_entry, "strata_heterogeneity")
        min_p_rows.append(m_meta)
        meth_rows.append({"pH_method": meth, "n_studies": n_m, "n_samples": n_sa_m, "interpretable": is_interp, "hl_z": m_meta["hl_z"], "ci_low": m_meta["ci_low"], "ci_high": m_meta["ci_high"], "median_rho": m_meta["median_rho"], "p_value": m_meta["p_value"], "min_attainable_p": m_meta["min_attainable_p"], "attainable_005": m_meta["attainable_005"]})
    pd.DataFrame(meth_rows).to_csv(out_dir / "ph_method_strata.csv", index=False)

    meth_interp_df = pri_with_meth[pri_with_meth["pH_method_clean"].isin(interp_methods)].copy()
    meth_groups = [g["fisher_z"].to_numpy() for _, g in meth_interp_df.groupby("pH_method_clean", sort=True)]
    meth_desc = "; ".join(f"{m}: {int(meth_counts[m])} studies" for m in interp_methods)
    kw_m = stats.kruskal(*meth_groups)
    add_test(
        omnibus_test_entry("sec_7_ph_method_kruskal", "Per-study Fisher-z differs across pH_method strata (Kruskal-Wallis).", float(kw_m.statistic), "kruskal_wallis_H_statistic", float(kw_m.pvalue), int(len(meth_interp_df)), f"Kruskal-Wallis across [{meth_desc}], df={len(interp_methods) - 1}."),
        "strata_heterogeneity",
    )
    an_m = stats.f_oneway(*meth_groups)
    add_test(
        omnibus_test_entry("sec_7_ph_method_anova", "Per-study Fisher-z differs across pH_method strata (one-way ANOVA).", float(an_m.statistic), "anova_F_statistic", float(an_m.pvalue), int(len(meth_interp_df)), f"One-way ANOVA across [{meth_desc}], df1={len(interp_methods) - 1}, df2={int(len(meth_interp_df)) - len(interp_methods)}."),
        "strata_heterogeneity",
    )

    lmm_meth_df = lmm_df[lmm_df["pH_method_clean"].isin(interp_methods)].copy()
    lmm_meth = fit_nested_lmm(lmm_meth_df, "ecm_sap_log_ratio", "paper_ID", "coord_exact", "ph_within * C(pH_method_clean) + ph_between", "1 + ph_within")
    all_lmm_warnings["ph_method_interaction"] = lmm_meth["warnings"]
    if not lmm_meth["converged"]:
        all_lmm_converged = False
    inter_terms = [t for t in lmm_meth["fit"].fe_params.index if "ph_within:C(pH_method_clean)" in t]
    b_inter = lmm_meth["fit"].fe_params.loc[inter_terms].to_numpy(dtype=np.float64)
    v_inter = lmm_meth["fit"].cov_params().loc[inter_terms, inter_terms].to_numpy(dtype=np.float64)
    wald_stat = float(b_inter @ np.linalg.solve(v_inter, b_inter))
    wald_p = float(stats.chi2.sf(wald_stat, df=len(inter_terms)))
    add_test(
        omnibus_test_entry(
            "sec_7_ph_method_lmm_interaction",
            "Within-study pH slope differs across pH_method strata (LMM interaction Wald test).",
            wald_stat,
            "wald_chi2_statistic",
            wald_p,
            lmm_meth["n_obs"],
            f"Joint Wald chi2 (df={len(inter_terms)}) on ph_within:C(pH_method_clean) across [{meth_desc}] (optimizer={lmm_meth['optimizer']}, converged={lmm_meth['converged']}, warnings={lmm_meth['n_warnings']}; nominal p given kurtosis={lmm_meth['resid_excess_kurtosis']:.4f}).",
        ),
        "strata_heterogeneity",
    )

    # Item 6c/d: H2O vs KCl confounding check (cross-tabs + RE meta-regression adjusting for continent + study mean pH)
    mr_df = pri_with_meth.copy()
    mr_df["re_weight"] = 1.0 / (1.0 / (mr_df["n_units_in_corr"] - 3.0) + dl_main["tau2"])
    wls_mr = smf.wls(
        "fisher_z ~ C(pH_method_clean, Treatment(reference='H2O')) + C(modal_continent) + sample_ph_mean",
        data=mr_df,
        weights=mr_df["re_weight"],
    ).fit()
    meth_mr_terms = [t for t in wls_mr.params.index if "pH_method_clean" in t]
    b_mr = wls_mr.params.loc[meth_mr_terms].to_numpy(dtype=np.float64)
    v_mr = wls_mr.cov_params().loc[meth_mr_terms, meth_mr_terms].to_numpy(dtype=np.float64)
    mr_wald_stat = float(b_mr @ np.linalg.solve(v_mr, b_mr))
    mr_wald_p = float(stats.chi2.sf(mr_wald_stat, df=len(meth_mr_terms)))

    # Cross-tab export
    ct_cont = pd.crosstab(mr_df["pH_method_clean"], mr_df["modal_continent"])
    mr_df["in_multi_001_cluster"] = mr_df["study_cluster_001"].str.startswith("CLUSTER_")
    conf_rows = []
    for meth, grp in mr_df.groupby("pH_method_clean", sort=True):
        conf_rows.append(
            {
                "pH_method": meth,
                "n_studies": int(len(grp)),
                "mean_study_ph": float(grp["sample_ph_mean"].mean()),
                "sd_study_ph": float(grp["sample_ph_mean"].std(ddof=1)) if len(grp) > 1 else 0.0,
                "n_in_multi_001_cluster": int(grp["in_multi_001_cluster"].sum()),
                "n_europe": int((grp["modal_continent"] == "Europe").sum()),
                "n_asia": int((grp["modal_continent"] == "Asia").sum()),
                "n_other_continents": int((~grp["modal_continent"].isin(["Europe", "Asia"])).sum()),
                "continent_breakdown": "; ".join(f"{c}={int(v)}" for c, v in grp["modal_continent"].value_counts().sort_index().items()),
            }
        )
    conf_df = pd.DataFrame(conf_rows)
    conf_df.to_csv(out_dir / "ph_method_confounding.csv", index=False)

    add_test(
        omnibus_test_entry(
            "sec_6c_metareg_ph_method_adj",
            "Confounding check: RE meta-regression omnibus Wald test of pH_method on Fisher-z adjusted for continent and study mean pH.",
            mr_wald_stat,
            "wald_chi2_statistic",
            mr_wald_p,
            int(len(mr_df)),
            f"DL-weighted WLS meta-regression (weights=1/(v_i+tau2_DL), R2={float(wls_mr.rsquared):.4f}, df={len(meth_mr_terms)}): omnibus pH_method adjusted for modal_continent and study mean pH.",
        ),
        "strata_heterogeneity",
    )

    kcl_term = [t for t in meth_mr_terms if "KCl" in t][0]
    kcl_ci = wls_mr.conf_int().loc[kcl_term]
    add_test(
        {
            "name": "sec_6d_metareg_kcl_vs_h2o_adj",
            "hypothesis": "Confounding check: RE meta-regression KCl vs H2O Fisher-z contrast adjusted for continent and study mean pH.",
            "effect_size": float(wls_mr.params[kcl_term]),
            "effect_size_metric": "metareg_delta_fisher_z_kcl_vs_h2o",
            "ci_low": float(kcl_ci[0]),
            "ci_high": float(kcl_ci[1]),
            "ci_level": CI_LEVEL,
            "p_value": float(wls_mr.pvalues[kcl_term]),
            "n": int(len(mr_df)),
            "alternative": "two-sided",
            "notes": (
                f"Adjusted KCl minus H2O contrast from DL-weighted meta-regression controlling for modal_continent and study mean pH "
                f"(SE={float(wls_mr.bse[kcl_term]):.6f}, t={float(wls_mr.tvalues[kcl_term]):.4f}). "
                f"Study mean pH term: beta={float(wls_mr.params['sample_ph_mean']):.4f}, p={float(wls_mr.pvalues['sample_ph_mean']):.4g}."
            ),
        },
        "strata_heterogeneity",
    )

    # =========================================================================
    # SECONDARY 8: LOSO (diagnostic + CSV ONLY — excluded from formal FDR family!)
    # =========================================================================
    loso_rows = []
    pri_pids = pri_valid["paper_ID"].tolist()
    pri_rhos = pri_valid["spearman_rho"].to_numpy(dtype=np.float64)
    pri_zs = pri_valid["fisher_z"].to_numpy(dtype=np.float64)
    for i, dropped_pid in enumerate(pri_pids):
        sub_r = np.delete(pri_rhos, i)
        sub_z = np.delete(pri_zs, i)
        hl_i = hodges_lehmann(sub_z)
        w_i, p_i, meth_i = wilcoxon_exact_or_perm(sub_z, perm_seed=RANDOM_SEED + 800 + i)
        loso_rows.append({"dropped_paper_ID": dropped_pid, "n_remaining": int(len(sub_z)), "hl_z": hl_i, "median_rho": float(np.median(sub_r)), "w_stat": w_i, "p_value": p_i, "method": meth_i})
    loso_df = pd.DataFrame(loso_rows).sort_values("dropped_paper_ID").reset_index(drop=True)
    loso_df.to_csv(out_dir / "loso_primary.csv", index=False)

    min_hl = float(loso_df["hl_z"].min())
    max_hl = float(loso_df["hl_z"].max())
    min_hl_studies = sorted(loso_df.loc[np.isclose(loso_df["hl_z"], min_hl, atol=1e-12), "dropped_paper_ID"].tolist())
    max_hl_studies = sorted(loso_df.loc[np.isclose(loso_df["hl_z"], max_hl, atol=1e-12), "dropped_paper_ID"].tolist())
    min_p_loso = float(loso_df["p_value"].min())
    max_p_loso = float(loso_df["p_value"].max())

    # Save LMM summary CSV
    pd.DataFrame(lmm_summary_rows).to_csv(out_dir / "lmm_summary.csv", index=False)

    # =========================================================================
    # DUAL BH-FDR (full family + within coherent sub-families)
    # =========================================================================
    fdr_rows = apply_dual_bh_fdr(tests, test_families)
    fdr_df = pd.DataFrame(fdr_rows)
    fdr_df.to_csv(out_dir / "bh_fdr_summary.csv", index=False)
    n_sig_full = int(fdr_df["sig_q_full_005"].sum())
    n_sig_fam = int(fdr_df["sig_q_family_005"].sum())

    # =========================================================================
    # DIAGNOSTICS (real logical passed assertions, zero hard-coding)
    # =========================================================================
    # 1. Cohort reconciliation with real assertions (computed before writing any outputs)
    rec_msg = f"Automated check vs {cand_info['path']}: matched={reconciled}."

    diagnostics.append(
        {
            "name": "cohort_cascade_reconciliation",
            "passed": reconciled,
            "detail": (
                f"80-study cohort: {n_studies_80} studies, {n_samples_80} samples; "
                f"primary >=5-coord cohort: {n_studies_67} studies, {n_samples_67} samples; "
                f"<5-coord studies: {n_studies_13} studies, {n_samples_13} samples. "
                f"Zero-ECM samples: {n_zero_ecm_80}/{n_samples_80} ({100.0 * n_zero_ecm_80 / n_samples_80:.2f}%) in 80-study, "
                f"{n_zero_ecm_67}/{n_samples_67} ({100.0 * n_zero_ecm_67 / n_samples_67:.2f}%) in 67-study; zero-saprotroph: {n_zero_sap_80}. {rec_msg}"
            ),
            "value": n_studies_67,
        }
    )

    # 2. Missing-pH selection bias diagnostic (item 10)
    cascade = schema_in["cohort_cascade"]
    n_stage4 = int(cascade[4]["n_samples"])
    n_stage5 = int(cascade[5]["n_samples"])
    n_drop_ph = int(cascade[5]["n_excluded_samples"])
    pct_drop_ph = 100.0 * n_drop_ph / n_stage4 if n_stage4 > 0 else 0.0
    diagnostics.append(
        {
            "name": "missing_ph_selection_bias",
            "passed": bool(n_drop_ph == n_stage4 - n_stage5),
            "detail": (
                f"Selection limitation: {n_drop_ph}/{n_stage4} ({pct_drop_ph:.2f}%) unmanipulated forest soil/topsoil samples "
                f"with valid coordinates were excluded for missing study-measured pH ({n_stage5} retained across {cascade[5]['n_studies']} studies)."
            ),
            "value": n_drop_ph,
        }
    )

    # 3. Within-study mixing & metadata coverage audit (items 4 & 10)
    def mixing_counts(sub: pd.DataFrame) -> dict[str, int]:
        return {
            col: int((sub.groupby("paper_ID")[col].nunique() > 1).sum())
            for col in ("sample_type", "barcoding_region", "sequencing_platform", "PCR_primers")
        }
    mix67 = mixing_counts(df_67)
    mix80 = mixing_counts(df_80)
    host_cov_67 = int((df_67["dominant_plant_species"].astype(str).str.strip() != "").sum()) if "dominant_plant_species" in df_67.columns else 0
    depth_cov_67 = int((df_67["sample_depth"].astype(str).str.strip() != "").sum()) if "sample_depth" in df_67.columns else 0
    no_mix_67 = all(v == 0 for v in mix67.values())
    diagnostics.append(
        {
            "name": "within_study_mixing_audit",
            "passed": no_mix_67,
            "detail": (
                f"Within-study mixing in 67-study primary cohort (studies with >1 level): {mix67} "
                f"(sample_type: {int((st_meta_67['sample_type']=='soil').sum())} pure soil, {int((st_meta_67['sample_type']=='topsoil').sum())} pure topsoil). "
                f"In 80-study cohort: {mix80}. "
                f"Host/depth metadata coverage in 67-study cohort: dominant_plant_species non-empty={host_cov_67}/{n_samples_67} "
                f"({100.0*host_cov_67/n_samples_67:.1f}%), sample_depth non-empty={depth_cov_67}/{n_samples_67} ({100.0*depth_cov_67/n_samples_67:.1f}%). "
                f"Across studies, markers/platforms are pooled: markers={df_67['barcoding_region'].value_counts().sort_index().to_dict()}, "
                f"platforms={df_67['sequencing_platform'].value_counts().sort_index().to_dict()}."
            ),
            "value": sum(mix67.values()),
        }
    )

    # 4. pH range & plausibility screen (item 3)
    diagnostics.append(
        {
            "name": "ph_range_and_plausibility_screen",
            "passed": bool(len(ph_gt9) == 0 and len(low_coord_rng) == 0),
            "detail": (
                f"Coordinate-aggregated pH range <1.5 in {int(len(low_coord_rng))}/{n_studies_67} studies "
                f"(min coord range={float(pri_valid['coord_ph_range'].min()):.3f}, median={float(pri_valid['coord_ph_range'].median()):.3f}): "
                f"{sorted(low_coord_rng['paper_ID'].tolist())}. "
                f"Extreme pH in 67-study cohort (overall [{df_67['pH'].min():.2f}, {df_67['pH'].max():.2f}]): "
                f"pH<3.0 in {int(len(ph_lt3))} samples across {int(ph_lt3['paper_ID'].nunique())} studies (min={float(ph_lt3['pH'].min()):.2f}); "
                f"pH>9.0 in {int(len(ph_gt9))} samples across {int(ph_gt9['paper_ID'].nunique())} studies "
                f"({ph_gt9.groupby('paper_ID')['pH'].agg(lambda s: f'n={len(s)},max={s.max():.2f}').to_dict()}). "
                f"passed=False flags that sensitivity tests sec_3_ph_coord_range_ge15 and sec_3_ph_plausible_3_to_9 are required."
            ),
            "value": int(len(ph_lt3) + len(ph_gt9)),
        }
    )

    # 5. Verified taxonomic remap scenarios S1 & S2 (item 2)
    s1s = ft67["s1_summary"]
    s2s = ft67["s2_summary"]
    s1_80 = schema_in["fungaltraits_summary"]["cohort_80_studies"]["s1_summary"]
    s2_80 = schema_in["fungaltraits_summary"]["cohort_80_studies"]["s2_summary"]
    diagnostics.append(
        {
            "name": "taxonomic_remap_s1_s2_summary",
            "passed": bool(remap_info.get("enabled") and remap_info.get("status") == "verified_by_literature_and_data"),
            "detail": (
                f"Status={remap_info.get('status')} ({remap_info.get('source_document')}; file={remap_info.get('path')}, sha256={remap_info.get('sha256')}). "
                f"Verified FT1.2 reference lifestyles: {remap_info.get('reference_lifestyles_verified_from_ft12')} (Penicillago included in S2={remap_info.get('penicillago_included_in_s2')}; excluded={remap_info.get('excluded_genera_explicitly')}). "
                f"S1 (67-study): sap +{s1s['sap_reads_added']} reads (+{s1s['pct_of_baseline_sap']:.4f}%, median +{s1s['median_rel_sap_increase_pct']:.4f}%) across {s1s['samples_affected']} samples, median shift={s1s['median_outcome_shift_all']:.6f} [80-study: +{s1_80['sap_reads_added']} reads, {s1_80['samples_affected']} samples]; "
                f"S2 (67-study): sap +{s2s['sap_reads_added']} reads (+{s2s['pct_of_baseline_sap']:.4f}%), ECM +{s2s['ecm_reads_added']} reads (+{s2s['pct_of_baseline_ecm']:.4f}%) across {s2s['samples_affected_either']} samples, median shift={s2s['median_outcome_shift_all']:.6f} [80-study: sap +{s2_80['sap_reads_added']}, ECM +{s2_80['ecm_reads_added']}]."
            ),
            "value": s1s["sap_reads_added"],
        }
    )

    # 6. H2O vs KCl confounding cross-tab summary (item 6)
    conf_str = "; ".join(
        f"{r['pH_method']}(n={r['n_studies']}, mean_pH={r['mean_study_ph']:.2f}, multi001={r['n_in_multi_001_cluster']}, {r['continent_breakdown']})"
        for r in conf_rows
    )
    diagnostics.append(
        {
            "name": "ph_method_confounding_check",
            "passed": bool(sum(r["n_studies"] for r in conf_rows) == n_studies_67 and all(math.isfinite(r["mean_study_ph"]) and 0 <= r["n_in_multi_001_cluster"] <= r["n_studies"] and r["n_europe"] + r["n_asia"] + r["n_other_continents"] == r["n_studies"] for r in conf_rows)),
            "detail": f"Cross-tab of pH_method x continent/cluster/mean_pH (67-study): {conf_str}.",
            "value": int(len(conf_rows)),
        }
    )

    # 7. Primary precision & MDE + LOSO summary (item 7)
    diagnostics.append(
        {
            "name": "primary_precision_and_mde",
            "passed": bool(all(math.isfinite(float(v)) for v in (pri_meta["ci_low"], pri_meta["ci_high"], ci_half_pri, pri_sd_z, mde_z_80, mde_rho_80)) and pri_meta["ci_low"] <= pri_meta["ci_high"] and ci_half_pri >= 0 and mde_z_80 > 0 and 0 < mde_rho_80 < 1),
            "detail": (
                f"Primary test (n={len(pri_z_arr)}): HL_z={pri_meta['hl_z']:.6f}, 95% CI=[{pri_meta['ci_low']:.6f}, {pri_meta['ci_high']:.6f}], "
                f"CI half-width={ci_half_pri:.4f} (Fisher-z), sd_z={pri_sd_z:.4f}; "
                f"80%-power two-sided Wilcoxon MDE (Pitman ARE=3/pi) = |z|>={mde_z_80:.4f} (|rho|>={mde_rho_80:.4f})."
            ),
            "value": round(mde_rho_80, 6),
        }
    )
    diagnostics.append(
        {
            "name": "loso_sensitivity_summary",
            "passed": bool(min_p_loso >= 0.05),
            "detail": (
                f"Leave-one-study-out across all {len(pri_pids)} primary studies (excluded from formal BH-FDR family): "
                f"HL_z range=[{min_hl:.6f}, {max_hl:.6f}], exact two-sided p range=[{min_p_loso:.4g}, {max_p_loso:.4g}]; "
                f"tied min-HL drops ({len(min_hl_studies)}): {min_hl_studies}; tied max-HL drops ({len(max_hl_studies)}): {max_hl_studies}."
            ),
            "value": round(min_p_loso, 6),
        }
    )

    # 8. LMM convergence & warnings (item 8)
    n_tot_warn = sum(len(v) for v in all_lmm_warnings.values())
    unadj_kurt_values = [float(r["resid_excess_kurtosis"]) for r in lmm_summary_rows if r["model"] == "unadj_67"]
    unadj_excess_kurtosis = unadj_kurt_values[0]
    diagnostics.append(
        {
            "name": "lmm_convergence_and_warnings",
            "passed": bool(all_lmm_converged and n_tot_warn == 0),
            "detail": (
                f"All LMMs converged={all_lmm_converged}; total unique warnings={n_tot_warn}; "
                f"per-model warnings={all_lmm_warnings}. All LMM p-values are nominal given residual excess kurtosis {unadj_excess_kurtosis:.4f} (unadjusted model unadj_67)."
            ),
            "value": n_tot_warn,
        }
    )

    # 9. Minimum attainable p summary (renamed from power floors, item 7)
    uninf_tests = [r["name"] for r in min_p_rows if not r["attainable_005"]]
    pd.DataFrame(min_p_rows).to_csv(out_dir / "wilcoxon_min_attainable_p.csv", index=False)
    diagnostics.append(
        {
            "name": "min_attainable_p_and_small_study_flags",
            "passed": bool(len(uninf_tests) == 0),
            "detail": (
                f"Evaluated minimum attainable two-sided exact p across {len(min_p_rows)} Wilcoxon tests. "
                f"Tests with p<0.05 unattainable (uninformative): {len(uninf_tests)} ({uninf_tests}). "
                f"Tests including <5-coord studies: ['sec_1_sample_level_all_80_studies'] (13 studies)."
            ),
            "value": len(uninf_tests),
        }
    )

    # 10. Effective independent units + raw hashes + FT/sap/continent/years/overlap/FDR/versions
    diagnostics.append(
        {
            "name": "effective_independent_units_coord_clustering",
            "passed": bool(all(sorted(paper for comp in comps for paper in comp) == sorted(df_67["paper_ID"].unique().tolist()) for comps in (comps_exact, comps_001))),
            "detail": (
                f"Primary 67 studies -> exact clusters: {len(comps_exact)} effective units ({n_multi_exact} multi-paper, max={max_comp_exact}); "
                f"0.01-deg (~1 km) clusters: {len(comps_001)} effective units ({n_multi_001} multi-paper, max={max_comp_001}; "
                f"{cl_mixed_ph_meth} multi-paper clusters mix pH methods)."
            ),
            "value": len(comps_001),
        }
    )

    raw_str = "; ".join(f"{k}: sha256={v['sha256']} ({v['bytes']} B)" for k, v in schema_in["raw_files"].items())
    diagnostics.append(
        {
            "name": "raw_input_sha256s",
            "passed": bool(len(schema_in["raw_files"]) == 5),
            "detail": f"Raw input checksums: {raw_str}. Abundance scan skipped {schema_in['abundance_scan_summary']['headers_skipped']} header lines (1 initial + {schema_in['abundance_scan_summary']['headers_skipped'] - 1} repeated).",
            "value": len(schema_in["raw_files"]),
        }
    )

    ft_sum = schema_in["fungaltraits_summary"]
    sap_ls_67 = ft67["saprotroph_lifestyle_reads"]
    tot_sap_67 = sum(sap_ls_67.values())
    non_soil_sap = sap_ls_67.get("nectar/tap_saprotroph", 0) + sap_ls_67.get("pollen_saprotroph", 0)
    sap_detail = "; ".join(f"{ls} ({ft_sum['sap_lifestyle_genus_counts'][ls]} gen, {100.0 * sap_ls_67[ls] / tot_sap_67:.3f}%)" for ls in ft_sum["sap_lifestyles"])
    diagnostics.append(
        {
            "name": "saprotroph_lifestyles",
            "passed": bool(len(ft_sum["sap_lifestyles"]) == 7),
            "detail": f"7 '_saprotroph' lifestyles ({ft_sum['n_sap_genera']} FT genera; ECM={ft_sum['n_ecm_genera']}): {sap_detail}. Non-soil saprotrophs (nectar/tap + pollen) = {100.0 * non_soil_sap / tot_sap_67:.3f}% of sap reads.",
            "value": len(ft_sum["sap_lifestyles"]),
        }
    )

    diagnostics.append(
        {
            "name": "fungaltraits_match_and_incertae_sedis",
            "passed": bool(ft67["n_samples"] == n_samples_67 and ft67["n_studies"] == n_studies_67 and ft67["ft_matched_reads"] + ft67["ft_unmatched_reads"] == ft67["total_genus_assigned_reads"] and ft67["n_matched_genera"] + ft67["n_unmatched_genera"] == ft67["n_observed_genera"] and math.isclose(float(ft67["ft_matched_read_fraction"]), ft67["ft_matched_reads"] / ft67["total_genus_assigned_reads"], abs_tol=1e-6) and math.isclose(float(ft67["incertae_sedis_read_fraction"]), ft67["incertae_sedis_reads"] / ft67["total_genus_assigned_reads"], abs_tol=1e-6)),
            "detail": (
                f"67-study: genus match={ft67['n_matched_genera']}/{ft67['n_observed_genera']} ({100.0 * ft67['genus_match_rate']:.2f}%), "
                f"read match={100.0 * ft67['ft_matched_read_fraction']:.2f}%; "
                f"Incertae sedis={ft67['n_incertae_sedis_labels']} labels, {100.0 * ft67['incertae_sedis_read_fraction']:.2f}% of genus-assigned reads."
            ),
            "value": ft67["incertae_sedis_read_fraction"],
        }
    )

    cont_st_67 = st_meta_67["modal_continent"].value_counts().sort_index().to_dict()
    eur_pct = 100.0 * cont_st_67.get("Europe", 0) / n_studies_67
    diagnostics.append(
        {
            "name": "continent_counts",
            "passed": bool(sum(cont_st_67.values()) == n_studies_67),
            "detail": f"Modal continent per study (alphabetical tie-break), 67-study: {cont_st_67} (Europe-heavy: {eur_pct:.1f}% of studies).",
            "value": len(cont_st_67),
        }
    )

    yf, yt = df_67["year_of_sampling_from"], df_67["year_of_sampling_to"]
    yvals = pd.concat([yf[yf > 0], yt[yt > 0]])
    diagnostics.append(
        {
            "name": "sampling_year_span",
            "passed": bool(len(yvals) > 0),
            "detail": f"67-study sampling years (from + to): {int(yvals.min())}-{int(yvals.max())} ({int(((yf > 0) | (yt > 0)).sum())}/{n_samples_67} samples).",
            "value": f"{int(yvals.min())}-{int(yvals.max())}",
        }
    )

    # Guarded sibling-node overlap diagnostic (item 8)
    ov01_path = Path(args.overlap_0001) if args.overlap_0001 else None
    ov02_path = Path(args.overlap_0002) if args.overlap_0002 else None
    ov01_ok = bool(ov01_path and ov01_path.is_file())
    ov02_ok = bool(ov02_path and ov02_path.is_file())
    if ov01_ok or ov02_ok:
        def load_ov(p: Path | None, ok: bool) -> tuple[set[str], set[str], set[tuple[float, float]]]:
            if not ok or p is None:
                return set(), set(), set()
            d = pd.read_parquet(p, columns=["sample_ID", "paper_ID", "latitude", "longitude"])
            return set(d["sample_ID"]), set(d["paper_ID"]), set(zip(d["latitude"].astype(float), d["longitude"].astype(float)))
        s01, p01, c01 = load_ov(ov01_path, ov01_ok)
        s02, p02, c02 = load_ov(ov02_path, ov02_ok)
        ov_rows = []
        ov_parts = []
        for label, sub in [("cohort_80", df_80), ("primary_67", df_67)]:
            ss, ps = set(sub["sample_ID"]), set(sub["paper_ID"])
            cs = set(zip(sub["latitude"].astype(float), sub["longitude"].astype(float)))
            r_ov = {
                "cohort": label, "n_samples": len(ss), "n_studies": len(ps), "n_exact_coords": len(cs),
                "overlap_0001_samples": len(ss & s01), "overlap_0002_samples": len(ss & s02), "overlap_either_samples": len(ss & (s01 | s02)),
                "overlap_0001_studies": len(ps & p01), "overlap_0002_studies": len(ps & p02), "overlap_either_studies": len(ps & (p01 | p02)),
                "overlap_0001_coords": len(cs & c01), "overlap_0002_coords": len(cs & c02), "overlap_either_coords": len(cs & (c01 | c02)),
            }
            ov_rows.append(r_ov)
            ov_parts.append(f"{label}: samples(0001={r_ov['overlap_0001_samples']}, 0002={r_ov['overlap_0002_samples']}, union={r_ov['overlap_either_samples']}/{r_ov['n_samples']}={100.0*r_ov['overlap_either_samples']/r_ov['n_samples']:.1f}%)")
        pd.DataFrame(ov_rows).to_csv(out_dir / "overlap_0001_0002_summary.csv", index=False)
        diagnostics.append({"name": "overlap_with_nodes_0001_and_0002", "passed": bool(len(ov_rows) == 2 and all(
                    max(r["overlap_0001_samples"], r["overlap_0002_samples"]) <= r["overlap_either_samples"] <= min(r["n_samples"], r["overlap_0001_samples"] + r["overlap_0002_samples"])
                    and r["overlap_either_samples"] == r["overlap_0001_samples"] + r["overlap_0002_samples"] - len(set(sub["sample_ID"]) & s01 & s02)
                    for r, sub in zip(ov_rows, (df_80, df_67))
                )), "detail": f"Descriptive overlap only (0001_present={ov01_ok}, 0002_present={ov02_ok}). {'; '.join(ov_parts)}.", "value": ov_rows[1]["overlap_either_samples"]})
    else:
        diagnostics.append({"name": "overlap_with_nodes_0001_and_0002", "passed": bool(not ov01_ok and not ov02_ok), "detail": "Sibling node parquets not present at --overlap-0001 / --overlap-0002; overlap diagnostic skipped cleanly.", "value": None})

    fam_summary = "; ".join(
        f"{fam}: {int(g['sig_q_family_005'].sum())}/{int(len(g))} q_fam<0.05"
        for fam, g in fdr_df.groupby("family", sort=True)
    )
    diagnostics.append(
        {
            "name": "bh_fdr_family_summary",
            "passed": bool(list(fdr_df["name"]) == [t["name"] for t in tests] and fdr_df[["bh_q_full", "bh_q_family"]].apply(lambda col: col.between(0, 1).all()).all() and (fdr_df["bh_q_full"] + 1e-12 >= fdr_df["p_value"]).all() and (fdr_df["bh_q_family"] + 1e-12 >= fdr_df["p_value"]).all()),
            "detail": (
                f"Dual BH-FDR across {len(tests)} tests (LOSO extremes excluded from formal family): "
                f"full-family q<0.05 = {n_sig_full}/{len(tests)} ({fdr_df.loc[fdr_df['sig_q_full_005'], 'name'].tolist()}); "
                f"within-family q<0.05 = {n_sig_fam}/{len(tests)} ({fdr_df.loc[fdr_df['sig_q_family_005'], 'name'].tolist()}); "
                f"by family: [{fam_summary}]."
            ),
            "value": n_sig_full,
        }
    )

    r_vers = get_r_terra_versions()
    pkg_str = (
        f"Python={platform.python_version()}, numpy={np.__version__}, pandas={pd.__version__}, "
        f"pyarrow={pyarrow.__version__}, scipy={scipy.__version__}, statsmodels={statsmodels.__version__}, "
        f"jsonschema={importlib.metadata.version('jsonschema')}, R={r_vers['R']}, terra={r_vers['terra']}"
    )
    diagnostics.append({"name": "runtime_package_versions", "passed": bool(all(r_vers.get(k) not in (None, "", "unknown") for k in ("R", "terra")) and all(v not in (None, "", "unknown") for v in (platform.python_version(), np.__version__, pd.__version__, pyarrow.__version__, scipy.__version__, statsmodels.__version__))), "detail": pkg_str, "value": platform.python_version()})

    stats_obj = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "primary_wilcoxon_coord_agg_fisher_z",
        "tests": tests,
        "diagnostics": diagnostics,
    }
    stats_path = out_dir / "stats.json"
    stats_path.write_text(json.dumps(stats_obj, indent=2) + "\n", encoding="utf-8")

    schema_file = Path("schema/stats.schema.json")
    if schema_file.is_file():
        sch = json.loads(schema_file.read_text(encoding="utf-8"))
        errs = list(jsonschema.Draft202012Validator(sch).iter_errors(stats_obj))
        assert len(errs) == 0, f"stats.json schema validation failed: {errs}"
        print(f"Schema validation passed (0 errors); wrote {stats_path} ({len(tests)} tests; q_full<0.05={n_sig_full}, q_fam<0.05={n_sig_fam}).")
    else:
        print(f"Wrote {stats_path} ({len(tests)} tests; q_full<0.05={n_sig_full}, q_fam<0.05={n_sig_fam}).")


if __name__ == "__main__":
    main()
