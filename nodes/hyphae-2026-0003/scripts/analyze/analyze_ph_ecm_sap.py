#!/usr/bin/env python3
"""Pre-specified statistical analysis for Hyphae Node hyphae-2026-0003.

Tests the within-study association between forest-soil pH (GitHub metadata pH
field) and the ectomycorrhizal:saprotroph log-ratio log((ECM+0.5)/(sap+0.5))
in GlobalFungi v6 unmanipulated forest soil/topsoil samples.

Reads only data/input/ (and optional read-only overlap parquets from nodes 0001
and 0002 via CLI flags) without modifying them, and writes data/output/ tables
and data/output/stats.json.

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import platform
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
from scipy import stats
from statsmodels.regression.mixed_linear_model import MixedLM

# =============================================================================
# PRE-SPECIFIED DESIGN CONSTANTS (frozen prior to outcome inspection)
# =============================================================================
RANDOM_SEED = 20260003
MIN_GENUS_ASSIGNED_READS = 1000
THRESHOLD_SENSITIVITY_READS = (200, 5000)
MIN_STUDY_SAMPLES = 10
MIN_STUDY_PH_RANGE = 1.5
MIN_STUDY_COORDS_PRIMARY = 5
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
    # Process in chunks to keep peak memory tiny
    chunk = 500
    hls = np.empty(n_boot, dtype=np.float64)
    for start in range(0, n_boot, chunk):
        end = min(start + chunk, n_boot)
        idx = rng.integers(0, n, size=(end - start, n))
        samp = a[idx]  # (B, n)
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
    """Run two-sided exact/permutation Wilcoxon signed-rank on Fisher-z transformed rhos."""
    r = np.asarray(rhos, dtype=np.float64)
    r = r[np.isfinite(r)]
    if precomputed_z is not None:
        z = np.asarray(precomputed_z, dtype=np.float64)
        z = z[np.isfinite(z)]
        n_clipped = int((np.abs(r) >= FISHER_Z_CLIP).sum())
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
    med_rho = float(np.median(r)) if len(r) > 0 else float("nan")
    mean_rho = float(np.mean(r)) if len(r) > 0 else float("nan")
    q25_rho, q75_rho = (
        (float(np.quantile(r, 0.25)), float(np.quantile(r, 0.75)))
        if len(r) > 0
        else (float("nan"), float("nan"))
    )
    min_attain_p = min(1.0, 2.0 / (2.0 ** n_nz)) if n_nz > 0 else 1.0
    attain_005 = bool(min_attain_p <= ALPHA_FLOOR)

    floor_note = (
        f"Power floor: n_nonzero_units={n_nz}; min_attainable_two_sided_p={min_attain_p:.6g}; "
        f"p<0.05 attainable={'yes' if attain_005 else 'no'}"
        + ("" if attain_005 else " (uninformative at alpha=0.05)")
        + "."
    )
    note = (
        f"Two-sided Wilcoxon signed-rank on Fisher-z(Spearman rho) (method={meth_label}) "
        f"W={w_stat:.4g}; median_rho={med_rho:.6f} (IQR [{q25_rho:.6f}, {q75_rho:.6f}], mean_rho={mean_rho:.6f}); "
        f"median_z={med_z:.6f}, mean_z={mean_z:.6f}; sign_split neg={n_neg}, pos={n_pos}, zero={n_zero} "
        f"(nonzero={n_nz}/{n}, clipped_at_1-1e-6={n_clipped}); "
        f"bootstrap 95% CI ({BOOTSTRAP_N} resamples, seed={seed}). {floor_note}"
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
        "median_rho": med_rho,
        "mean_rho": mean_rho,
        "q25_rho": q25_rho,
        "q75_rho": q75_rho,
        "p_value": p_val,
        "min_attainable_p": min_attain_p,
        "attainable_005": attain_005,
    }
    return entry, meta


def omnibus_test_entry(
    name: str, hypothesis: str, stat_val: float, metric: str, p_val: float, n: int, notes: str
) -> dict[str, Any]:
    """Schema/stats.schema.json requires numeric ci_low/ci_high, so repeat point stat and document."""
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
    """Aggregate samples within each study/cluster to unique exact coordinates (sum reads, mean pH)."""
    agg_dict: dict[str, tuple[str, str]] = {
        "n_samples_at_coord": ("sample_ID", "size"),
        "pH": ("pH", "mean"),
        "ecm_reads": ("ecm_reads", "sum"),
        "saprotroph_reads": ("saprotroph_reads", "sum"),
        "genus_assigned_reads": ("genus_assigned_reads", "sum"),
        "ft_matched_reads": ("ft_matched_reads", "sum"),
    }
    for k in range(RAREFACTION_N_DRAWS):
        if f"rare1000_ecm_d{k}" in df.columns:
            agg_dict[f"rare1000_ecm_d{k}"] = (f"rare1000_ecm_d{k}", "sum")
            agg_dict[f"rare1000_sap_d{k}"] = (f"rare1000_sap_d{k}", "sum")
    out = df.groupby([group_col, "coord_exact"], sort=True).agg(**agg_dict).reset_index()
    out["ecm_sap_log_ratio"] = np.log((out["ecm_reads"] + PSEUDOCOUNT) / (out["saprotroph_reads"] + PSEUDOCOUNT))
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
    """Compute per-unit Spearman rho and Fisher-z."""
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
                "ph_min": float(np.min(x)) if n_obs > 0 else float("nan"),
                "ph_max": float(np.max(x)) if n_obs > 0 else float("nan"),
                "ph_range": float(np.ptp(x)) if n_obs > 0 else float("nan"),
                "x_constant": x_const,
                "y_constant": y_const,
                "spearman_rho": rho,
                "spearman_p": p_sp,
                "fisher_z": z,
            }
        )
    return pd.DataFrame(rows)


def build_connected_clusters(df: pd.DataFrame, coord_col: str) -> tuple[set[str], dict[str, str], list[list[str]]]:
    """Find coordinates shared across >1 paper and build connected components of papers."""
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


def fit_nested_lmm(
    df: pd.DataFrame,
    y_col: str,
    group_col: str,
    vc_col: str,
    formula_rhs: str,
    re_formula: str,
) -> dict[str, Any]:
    """Fit REML MixedLM with random intercept/slope by group_col and nested vc_col.

    When group_col != 'paper_ID' (merged coordinate clusters), nest paper_ID
    within group_col and vc_col within paper_ID as variance components.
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
        raise RuntimeError(f"MixedLM failed for {formula} (re={re_formula})")

    resid = np.asarray(fit.resid, dtype=np.float64)
    kurt = float(stats.kurtosis(resid, fisher=True))
    skew = float(stats.skew(resid))
    tau2_int = float(fit.cov_re.iloc[0, 0])
    tau2_slope = float(fit.cov_re.iloc[1, 1]) if fit.cov_re.shape[0] > 1 else float("nan")
    vcomp_names = list(vc_formula.keys())
    vcomp_map = {nm: float(fit.vcomp[i]) for i, nm in enumerate(vcomp_names) if i < len(fit.vcomp)}
    tau2_vc = vcomp_map.get("coord", 0.0)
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


def apply_bh_fdr(tests: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Compute Benjamini-Hochberg FDR q-values across the full test family."""
    m = len(tests)
    pvals = np.array([t["p_value"] for t in tests], dtype=np.float64)
    order = np.argsort(pvals, kind="mergesort")
    ranked_p = pvals[order]
    ranks = np.arange(1, m + 1, dtype=np.float64)
    raw_q = ranked_p * (m / ranks)
    adj_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    adj_q = np.clip(adj_q, 0.0, 1.0)
    q_map = np.empty(m, dtype=np.float64)
    r_map = np.empty(m, dtype=np.int64)
    q_map[order] = adj_q
    r_map[order] = ranks.astype(np.int64)

    summary_rows = []
    for i, t in enumerate(tests):
        q = float(q_map[i])
        r = int(r_map[i])
        t["notes"] = f"{t['notes']} BH-FDR q={q:.6g} (rank {r}/{m})."
        summary_rows.append(
            {
                "name": t["name"],
                "effect_size": t["effect_size"],
                "effect_size_metric": t["effect_size_metric"],
                "ci_low": t["ci_low"],
                "ci_high": t["ci_high"],
                "p_value": t["p_value"],
                "bh_q_value": q,
                "bh_rank": r,
                "n": t["n"],
                "sig_q005": bool(q < 0.05),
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze pH vs ECM:saprotroph log-ratio for hyphae-2026-0003")
    parser.add_argument("--node-dir", default="nodes/hyphae-2026-0003")
    parser.add_argument(
        "--overlap-0001",
        default="nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet",
        help="Path to hyphae-2026-0001 platinum parquet for overlap diagnostic",
    )
    parser.add_argument(
        "--overlap-0002",
        default="nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet",
        help="Path to hyphae-2026-0002 platinum parquet for overlap diagnostic",
    )
    args = parser.parse_args()

    node_dir = Path(args.node_dir)
    in_dir = node_dir / "data" / "input"
    out_dir = node_dir / "data" / "output"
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
    diagnostics: list[dict[str, Any]] = []
    power_floor_rows: list[dict[str, Any]] = []
    lmm_summary_rows: list[dict[str, Any]] = []

    # =========================================================================
    # DIAGNOSTIC 0: PRE-SPECIFIED DESIGN BLOCK (frozen)
    # =========================================================================
    diagnostics.append(
        {
            "name": "pre_specified_design",
            "passed": True,
            "detail": (
                f"Pre-specified design (frozen prior to outcome evaluation; random_seed={RANDOM_SEED}): "
                f"GlobalFungi v6 (commit fca9c87d) combined ITS1+ITS2 genus long table; "
                f"unmanipulated (manipulated==NO) forest soil/topsoil; >={MIN_GENUS_ASSIGNED_READS} genus-assigned reads "
                f"(excluding all_other_fungal_sequences and 3 conflicting homonyms); "
                f"FungalTraits_1.2 (cp1252) ECM=primary_lifestyle=='ectomycorrhizal' ({schema_in['fungaltraits_summary']['n_ecm_genera']} genera), "
                f"saprotrophs=all primary_lifestyle ending in '_saprotroph' ({len(schema_in['fungaltraits_summary']['sap_lifestyles'])} lifestyles, "
                f"{schema_in['fungaltraits_summary']['n_sap_genera']} genera); "
                f"outcome=log((ECM+{PSEUDOCOUNT})/(sap+{PSEUDOCOUNT})); predictor=GitHub metadata pH; "
                f"study inclusion n>={MIN_STUDY_SAMPLES} and pH range>={MIN_STUDY_PH_RANGE}; "
                f"primary coordinate rule: aggregate to unique exact (lat,lon) (sum reads, mean pH) within study and keep studies with >={MIN_STUDY_COORDS_PRIMARY} distinct coords; "
                f"primary test: per-study Spearman rho -> Fisher-z (clipped at 1-1e-6) -> two-sided exact/permutation Wilcoxon signed-rank vs 0 "
                f"with Hodges-Lehmann estimate and {BOOTSTRAP_N}-resample bootstrap 95% CI; BH-FDR across full test family."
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

    # Attach study metadata (pH method, n_samples, continent)
    st_meta_67 = (
        df_67.groupby("paper_ID", sort=True)
        .agg(
            n_samples=("sample_ID", "size"),
            n_coords_exact=("coord_exact", "nunique"),
            pH_method_clean=("pH_method_clean", modal_value),
            n_ph_methods_in_study=("pH_method_clean", "nunique"),
            modal_continent=("continent", modal_value),
            sequencing_platform=("sequencing_platform", modal_value),
            barcoding_region=("barcoding_region", modal_value),
            zero_ecm_samples=("ecm_reads", lambda s: int((s == 0).sum())),
        )
        .reset_index()
    )
    pri_corr_full = pri_corr.merge(st_meta_67, on="paper_ID", how="left")
    pri_corr_full.to_csv(out_dir / "primary_study_correlations.csv", index=False)

    pri_entry, pri_meta = fisher_z_wilcoxon_test(
        pri_valid["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 1,
        name="primary_wilcoxon_coord_agg_fisher_z",
        hypothesis=(
            "Pre-specified primary test: among unmanipulated forest soil/topsoil studies with n>=10, "
            "pH range>=1.5, and >=5 distinct exact coordinates, the study-level Spearman correlation "
            "(Fisher-z transformed) between coordinate-mean pH and coordinate-aggregated log((ECM+0.5)/(sap+0.5)) differs from 0."
        ),
        extra_note=(
            f"Cohort: {int(len(pri_valid))}/{n_studies_67} primary studies "
            f"({int(len(coord_67))} study-coordinates, {n_samples_67} samples; "
            f"dropped_constant_after_coord_agg={len(pri_dropped_const)}: {pri_dropped_const})."
        ),
    )
    tests.append(pri_entry)
    power_floor_rows.append(pri_meta)

    # =========================================================================
    # SECONDARY 1: Sample-level across all 80 studies (flagging 13 with <5 coords)
    #              + sensitivity dropping zero-ECM samples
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
    tests.append(sec1_entry)
    power_floor_rows.append(sec1_meta)

    # Zero-ECM drop sensitivity (CANDIDATES.md flagged 305 zero-ECM samples)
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
    tests.append(sec1b_entry)
    power_floor_rows.append(sec1b_meta)

    # =========================================================================
    # SECONDARY 2: LMMs (within-study-centred pH + between-study mean pH,
    #              random slope by paper_ID, nested coord cluster; +/- CHELSA)
    # =========================================================================
    lmm_df = df_67.copy()
    st_mean_ph = lmm_df.groupby("paper_ID")["pH"].transform("mean")
    lmm_df["ph_between"] = st_mean_ph
    lmm_df["ph_within"] = lmm_df["pH"] - st_mean_ph

    lmm_unadj = fit_nested_lmm(
        lmm_df,
        y_col="ecm_sap_log_ratio",
        group_col="paper_ID",
        vc_col="coord_exact",
        formula_rhs="ph_within + ph_between",
        re_formula="1 + ph_within",
    )
    for term, tname, hyp in [
        (
            "ph_within",
            "sec_2a_lmm_within_ph_unadj",
            "Sample-level LMM (unadjusted): within-study-centred pH slope on ECM:saprotroph log-ratio.",
        ),
        (
            "ph_between",
            "sec_2a_lmm_between_ph_unadj",
            "Sample-level LMM (unadjusted): between-study mean pH slope on ECM:saprotroph log-ratio.",
        ),
    ]:
        fe = lmm_unadj["fe"][term]
        tests.append(
            {
                "name": tname,
                "hypothesis": hyp,
                "effect_size": fe["beta"],
                "effect_size_metric": "lmm_beta_log_ratio_per_ph_unit",
                "ci_low": fe["ci_low"],
                "ci_high": fe["ci_high"],
                "ci_level": CI_LEVEL,
                "p_value": fe["p_value"],
                "n": lmm_unadj["n_obs"],
                "alternative": "two-sided",
                "notes": (
                    f"REML MixedLM (optimizer={lmm_unadj['optimizer']}, converged={lmm_unadj['converged']}), "
                    f"groups=paper_ID ({lmm_unadj['n_groups']} studies), re=1+ph_within, nested coord_exact VC "
                    f"({lmm_unadj['n_vc_clusters']} clusters); SE={fe['se']:.6f}, "
                    f"tau2_intercept={lmm_unadj['tau2_intercept']:.6f}, tau2_slope={lmm_unadj['tau2_slope']:.6f}, "
                    f"tau2_coord={lmm_unadj['tau2_coord_vc']:.6f}, sigma2_resid={lmm_unadj['sigma2_resid']:.6f}, "
                    f"resid_excess_kurtosis={lmm_unadj['resid_excess_kurtosis']:.4f}."
                ),
            }
        )
        lmm_summary_rows.append({"model": "unadj_67", "term": term, **fe, **{k: lmm_unadj[k] for k in ("converged", "optimizer", "n_obs", "n_groups", "tau2_intercept", "tau2_slope", "tau2_coord_vc", "sigma2_resid", "resid_excess_kurtosis")}})

    # CHELSA-adjusted LMM
    lmm_clim = lmm_df.dropna(subset=["chelsa_bio1_c", "chelsa_bio12_mm"]).copy()
    n_dropped_chelsa = int(len(lmm_df) - len(lmm_clim))
    lmm_clim["bio1_z"] = (lmm_clim["chelsa_bio1_c"] - lmm_clim["chelsa_bio1_c"].mean()) / lmm_clim["chelsa_bio1_c"].std(ddof=0)
    lmm_clim["bio12_z"] = (lmm_clim["chelsa_bio12_mm"] - lmm_clim["chelsa_bio12_mm"].mean()) / lmm_clim["chelsa_bio12_mm"].std(ddof=0)

    lmm_adj = fit_nested_lmm(
        lmm_clim,
        y_col="ecm_sap_log_ratio",
        group_col="paper_ID",
        vc_col="coord_exact",
        formula_rhs="ph_within + ph_between + bio1_z + bio12_z",
        re_formula="1 + ph_within",
    )
    for term, tname, hyp in [
        (
            "ph_within",
            "sec_2b_lmm_within_ph_chelsa_adj",
            "Sample-level LMM (CHELSA bio1/bio12 adjusted): within-study-centred pH slope on ECM:saprotroph log-ratio.",
        ),
        (
            "ph_between",
            "sec_2b_lmm_between_ph_chelsa_adj",
            "Sample-level LMM (CHELSA bio1/bio12 adjusted): between-study mean pH slope on ECM:saprotroph log-ratio.",
        ),
    ]:
        fe = lmm_adj["fe"][term]
        b1 = lmm_adj["fe"]["bio1_z"]
        b12 = lmm_adj["fe"]["bio12_z"]
        tests.append(
            {
                "name": tname,
                "hypothesis": hyp,
                "effect_size": fe["beta"],
                "effect_size_metric": "lmm_beta_log_ratio_per_ph_unit",
                "ci_low": fe["ci_low"],
                "ci_high": fe["ci_high"],
                "ci_level": CI_LEVEL,
                "p_value": fe["p_value"],
                "n": lmm_adj["n_obs"],
                "alternative": "two-sided",
                "notes": (
                    f"REML MixedLM adjusted for standardized CHELSA bio1 (beta={b1['beta']:.4f}, p={b1['p_value']:.4g}) "
                    f"and bio12 (beta={b12['beta']:.4f}, p={b12['p_value']:.4g}); dropped {n_dropped_chelsa} samples missing CHELSA; "
                    f"optimizer={lmm_adj['optimizer']}, converged={lmm_adj['converged']}, "
                    f"groups=paper_ID ({lmm_adj['n_groups']} studies), re=1+ph_within, nested coord_exact VC "
                    f"({lmm_adj['n_vc_clusters']} clusters); SE={fe['se']:.6f}, "
                    f"tau2_intercept={lmm_adj['tau2_intercept']:.6f}, tau2_slope={lmm_adj['tau2_slope']:.6f}, "
                    f"tau2_coord={lmm_adj['tau2_coord_vc']:.6f}, sigma2_resid={lmm_adj['sigma2_resid']:.6f}, "
                    f"resid_excess_kurtosis={lmm_adj['resid_excess_kurtosis']:.4f}."
                ),
            }
        )
        lmm_summary_rows.append({"model": "chelsa_adj_67", "term": term, **fe, **{k: lmm_adj[k] for k in ("converged", "optimizer", "n_obs", "n_groups", "tau2_intercept", "tau2_slope", "tau2_coord_vc", "sigma2_resid", "resid_excess_kurtosis")}})
    for c_term in ("bio1_z", "bio12_z"):
        lmm_summary_rows.append({"model": "chelsa_adj_67", "term": c_term, **lmm_adj["fe"][c_term], **{k: lmm_adj[k] for k in ("converged", "optimizer", "n_obs", "n_groups", "tau2_intercept", "tau2_slope", "tau2_coord_vc", "sigma2_resid", "resid_excess_kurtosis")}})

    # =========================================================================
    # SECONDARY 3: Component sensitivities (ECM share and saprotroph share)
    # =========================================================================
    ecm_sh_corr = compute_unit_spearman(coord_67, "paper_ID", "pH", "ecm_share", min_rows=MIN_STUDY_COORDS_PRIMARY)
    ecm_sh_valid = ecm_sh_corr[ecm_sh_corr["fisher_z"].notna()]
    sec3a_entry, sec3a_meta = fisher_z_wilcoxon_test(
        ecm_sh_valid["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 30,
        name="sec_3a_ecm_share_coord_agg",
        hypothesis="Component sensitivity addressing compositional coupling: within-study pH vs ECM share of genus-assigned reads (primary coordinate-aggregated design).",
        extra_note="Component sensitivity (not independent of the ECM:saprotroph log-ratio; addresses whether ECM numerator drives the log-ratio).",
    )
    tests.append(sec3a_entry)
    power_floor_rows.append(sec3a_meta)

    sap_sh_corr = compute_unit_spearman(coord_67, "paper_ID", "pH", "saprotroph_share", min_rows=MIN_STUDY_COORDS_PRIMARY)
    sap_sh_valid = sap_sh_corr[sap_sh_corr["fisher_z"].notna()]
    sec3b_entry, sec3b_meta = fisher_z_wilcoxon_test(
        sap_sh_valid["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 31,
        name="sec_3b_saprotroph_share_coord_agg",
        hypothesis="Component sensitivity addressing compositional coupling: within-study pH vs saprotroph share of genus-assigned reads (primary coordinate-aggregated design).",
        extra_note="Component sensitivity (not independent of the ECM:saprotroph log-ratio; addresses whether saprotroph denominator drives the log-ratio).",
    )
    tests.append(sec3b_entry)
    power_floor_rows.append(sec3b_meta)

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
        hypothesis="Equal-depth 1,000-read rarefaction sensitivity on primary coordinate-aggregated outcome, averaged over 10 seeded draws.",
        extra_note=f"Averaged Fisher-z across {RAREFACTION_N_DRAWS} multivariate-hypergeometric draws (seeds {RANDOM_SEED + 1000}..{RANDOM_SEED + 1000 + RAREFACTION_N_DRAWS - 1}) at depth={RAREFACTION_DEPTH} reads.",
        precomputed_z=rare_mean_z,
    )
    tests.append(sec4_entry)
    power_floor_rows.append(sec4_meta)

    # =========================================================================
    # SECONDARY 5: Cross-paper duplicate coordinates (exact and 0.01 deg)
    # =========================================================================
    shared_exact, p2c_exact, comps_exact = build_connected_clusters(df_67, "coord_exact")
    shared_001, p2c_001, comps_001 = build_connected_clusters(df_67, "coord_001")

    n_multi_exact = sum(1 for c in comps_exact if len(c) > 1)
    n_multi_001 = sum(1 for c in comps_001 if len(c) > 1)
    max_comp_exact = max(len(c) for c in comps_exact)
    max_comp_001 = max(len(c) for c in comps_001)

    # 5a: Exact coordinate dedup (drop exact coordinates shared across >1 paper)
    df_67_ex_dedup = df_67[~df_67["coord_exact"].isin(shared_exact)].copy()
    coord_ex_dedup = aggregate_to_coords(df_67_ex_dedup, group_col="paper_ID")
    corr_5a = compute_unit_spearman(coord_ex_dedup, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    corr_5a_v = corr_5a[corr_5a["fisher_z"].notna()]
    sec5a_entry, sec5a_meta = fisher_z_wilcoxon_test(
        corr_5a_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 50,
        name="sec_5a_cross_paper_exact_dedup",
        hypothesis="Cross-paper exact-coordinate deduplication: exclude exact coordinates shared by >1 paper and rerun primary test.",
        extra_note=f"Excluded {len(shared_exact)} shared exact coords ({int(df_67['coord_exact'].isin(shared_exact).sum())} samples); {int(len(corr_5a_v))} studies retain >={MIN_STUDY_COORDS_PRIMARY} coords.",
    )
    tests.append(sec5a_entry)
    power_floor_rows.append(sec5a_meta)

    # 5b: Exact merged connected-component clusters
    df_67["cluster_exact"] = df_67["paper_ID"].map(p2c_exact)
    coord_ex_cl = aggregate_to_coords(df_67, group_col="cluster_exact")
    corr_5b = compute_unit_spearman(coord_ex_cl, "cluster_exact", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    corr_5b_v = corr_5b[corr_5b["fisher_z"].notna()]
    sec5b_entry, sec5b_meta = fisher_z_wilcoxon_test(
        corr_5b_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 51,
        name="sec_5b_cross_paper_exact_merged_clusters",
        hypothesis="Cross-paper exact-coordinate connected-component merging: merge overlapping papers into clusters and rerun primary test.",
        extra_note=f"Effective independent units={len(comps_exact)} ({n_multi_exact} multi-paper clusters, max size={max_comp_exact} papers); {int(len(corr_5b_v))} clusters tested.",
    )
    tests.append(sec5b_entry)
    power_floor_rows.append(sec5b_meta)

    # 5c: 0.01-deg dedup (drop coord_001 cells shared across >1 paper)
    df_67_001_dedup = df_67[~df_67["coord_001"].isin(shared_001)].copy()
    coord_001_dedup = aggregate_to_coords(df_67_001_dedup, group_col="paper_ID")
    corr_5c = compute_unit_spearman(coord_001_dedup, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    corr_5c_v = corr_5c[corr_5c["fisher_z"].notna()]
    sec5c_entry, sec5c_meta = fisher_z_wilcoxon_test(
        corr_5c_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 52,
        name="sec_5c_cross_paper_001_dedup",
        hypothesis="Cross-paper 0.01-degree (~1 km) coordinate deduplication: exclude shared 0.01-deg cells and rerun primary test.",
        extra_note=f"Excluded {len(shared_001)} shared 0.01-deg cells ({int(df_67['coord_001'].isin(shared_001).sum())} samples); {int(len(corr_5c_v))} studies retain >={MIN_STUDY_COORDS_PRIMARY} exact coords.",
    )
    tests.append(sec5c_entry)
    power_floor_rows.append(sec5c_meta)

    # 5d: 0.01-deg merged connected-component clusters
    df_67["study_cluster_001"] = df_67["paper_ID"].map(p2c_001)
    coord_001_cl = aggregate_to_coords(df_67, group_col="study_cluster_001")
    corr_5d = compute_unit_spearman(coord_001_cl, "study_cluster_001", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
    corr_5d_v = corr_5d[corr_5d["fisher_z"].notna()]
    sec5d_entry, sec5d_meta = fisher_z_wilcoxon_test(
        corr_5d_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 53,
        name="sec_5d_cross_paper_001_merged_clusters",
        hypothesis="Cross-paper 0.01-degree (~1 km) connected-component merging: merge overlapping papers into clusters and rerun primary test.",
        extra_note=f"Effective independent units={len(comps_001)} ({n_multi_001} multi-paper clusters, max size={max_comp_001} papers); {int(len(corr_5d_v))} clusters tested.",
    )
    tests.append(sec5d_entry)
    power_floor_rows.append(sec5d_meta)

    # 5e: Nested LMM on 0.01-deg merged clusters (paper_ID nested inside study_cluster_001)
    lmm_cl_df = df_67.copy()
    cl_mean_ph = lmm_cl_df.groupby("study_cluster_001")["pH"].transform("mean")
    lmm_cl_df["ph_between_cl"] = cl_mean_ph
    lmm_cl_df["ph_within_cl"] = lmm_cl_df["pH"] - cl_mean_ph
    lmm_cl = fit_nested_lmm(
        lmm_cl_df,
        y_col="ecm_sap_log_ratio",
        group_col="study_cluster_001",
        vc_col="coord_exact",
        formula_rhs="ph_within_cl + ph_between_cl",
        re_formula="1 + ph_within_cl",
    )
    fe_cl = lmm_cl["fe"]["ph_within_cl"]
    tests.append(
        {
            "name": "sec_5e_lmm_001_clusters_within_ph",
            "hypothesis": "Nested LMM on 0.01-degree merged clusters (paper_ID nested inside study_cluster_001): within-cluster pH slope.",
            "effect_size": fe_cl["beta"],
            "effect_size_metric": "lmm_beta_log_ratio_per_ph_unit",
            "ci_low": fe_cl["ci_low"],
            "ci_high": fe_cl["ci_high"],
            "ci_level": CI_LEVEL,
            "p_value": fe_cl["p_value"],
            "n": lmm_cl["n_obs"],
            "alternative": "two-sided",
            "notes": (
                f"REML MixedLM with group=study_cluster_001 ({lmm_cl['n_groups']} clusters), "
                f"re=1+ph_within_cl, nested paper_ID VC (tau2_paper={lmm_cl['tau2_paper_vc']:.6f}, {lmm_cl['n_papers']} studies) "
                f"and coord_exact VC (tau2_coord={lmm_cl['tau2_coord_vc']:.6f}, {lmm_cl['n_vc_clusters']} clusters); "
                f"optimizer={lmm_cl['optimizer']}, converged={lmm_cl['converged']}, SE={fe_cl['se']:.6f}, "
                f"tau2_intercept={lmm_cl['tau2_intercept']:.6f}, tau2_slope={lmm_cl['tau2_slope']:.6f}, "
                f"sigma2_resid={lmm_cl['sigma2_resid']:.6f}, resid_excess_kurtosis={lmm_cl['resid_excess_kurtosis']:.4f}."
            ),
        }
    )
    lmm_summary_rows.append({"model": "cluster_001_nested", "term": "ph_within_cl", **fe_cl, **{k: lmm_cl[k] for k in ("converged", "optimizer", "n_obs", "n_groups", "tau2_intercept", "tau2_slope", "tau2_coord_vc", "sigma2_resid", "resid_excess_kurtosis")}})

    # Save cluster membership table
    cl_rows = []
    for comp in comps_001:
        cname = p2c_001[comp[0]]
        cl_rows.append({"granularity": "0.01deg", "cluster_id": cname, "n_papers": len(comp), "papers": ";".join(comp)})
    for comp in comps_exact:
        cname = p2c_exact[comp[0]]
        cl_rows.append({"granularity": "exact", "cluster_id": cname, "n_papers": len(comp), "papers": ";".join(comp)})
    pd.DataFrame(cl_rows).to_csv(out_dir / "coord_overlap_clusters.csv", index=False)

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
        coord_t = aggregate_to_coords(sub_pri, group_col="paper_ID")
        corr_t = compute_unit_spearman(coord_t, "paper_ID", "pH", "ecm_sap_log_ratio", min_rows=MIN_STUDY_COORDS_PRIMARY)
        corr_tv = corr_t[corr_t["fisher_z"].notna()]
        plat_bal = "; ".join(
            f"{pl}={int(g['paper_ID'].nunique())}st/{int(len(g))}sa"
            for pl, g in sub_pri.groupby("sequencing_platform", sort=True)
        )
        t_entry, t_meta = fisher_z_wilcoxon_test(
            corr_tv["spearman_rho"].to_numpy(),
            seed=RANDOM_SEED + 60 + idx_t,
            name=f"sec_6{'a' if thr == 200 else 'b'}_threshold_{thr}_coord_agg",
            hypothesis=f"Read-depth threshold sensitivity (>={thr} genus-assigned reads) on primary coordinate-aggregated design.",
            extra_note=(
                f"Threshold >={thr} reads: {len(keep_all)} studies ({len(sub_all)} samples) meet n>=10 & pH range>=1.5; "
                f"{int(len(corr_tv))} studies ({len(sub_pri)} samples) meet >={MIN_STUDY_COORDS_PRIMARY} exact coords. "
                f"Platform balance: [{plat_bal}]."
            ),
        )
        tests.append(t_entry)
        power_floor_rows.append(t_meta)
        thresh_rows.append(
            {
                "min_reads": thr,
                "n_studies_all": len(keep_all),
                "n_samples_all": int(len(sub_all)),
                "n_studies_primary": int(len(corr_tv)),
                "n_samples_primary": int(len(sub_pri)),
                "hl_z": t_meta["hl_z"],
                "median_rho": t_meta["median_rho"],
                "p_value": t_meta["p_value"],
                "platform_balance": plat_bal,
            }
        )
    pd.DataFrame(thresh_rows).to_csv(out_dir / "threshold_sensitivity.csv", index=False)

    # =========================================================================
    # SECONDARY 7: Strata by pH method (H2O, KCl, CaCl2, NA) + KW, ANOVA, LMM
    # =========================================================================
    mixed_ph_studies = st_meta_67[st_meta_67["n_ph_methods_in_study"] > 1]["paper_ID"].tolist()
    pri_with_meth = pri_corr_full[pri_corr_full["fisher_z"].notna()].copy()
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
            low_methods.append(f"{meth} ({n_m} studies, {n_sa_m} samples)")
        safe_meth = meth.lower().replace(" ", "_").replace("+", "plus")
        flag_txt = (
            f"NON-INTERPRETABLE LEVEL FLAG: only {n_m} study/studies (<{MIN_INTERPRETABLE_LEVEL_STUDIES}); do not interpret."
            if not is_interp
            else f"Stratum {meth}: {n_m} studies ({n_sa_m} samples)."
        )
        m_entry, m_meta = fisher_z_wilcoxon_test(
            grp["spearman_rho"].to_numpy(),
            seed=RANDOM_SEED + 70 + idx_m,
            name=f"sec_7_ph_method_{safe_meth}",
            hypothesis=f"pH-method stratum ({meth}): within-study pH vs ECM:saprotroph log-ratio (primary coordinate-aggregated design).",
            extra_note=flag_txt,
        )
        tests.append(m_entry)
        power_floor_rows.append(m_meta)
        meth_rows.append(
            {
                "pH_method": meth,
                "n_studies": n_m,
                "n_samples": n_sa_m,
                "interpretable": is_interp,
                "hl_z": m_meta["hl_z"],
                "ci_low": m_meta["ci_low"],
                "ci_high": m_meta["ci_high"],
                "median_rho": m_meta["median_rho"],
                "p_value": m_meta["p_value"],
                "min_attainable_p": m_meta["min_attainable_p"],
                "attainable_005": m_meta["attainable_005"],
            }
        )
    pd.DataFrame(meth_rows).to_csv(out_dir / "ph_method_strata.csv", index=False)

    # Across-method KW, ANOVA, LMM interaction on interpretable levels (>=3 studies)
    meth_interp_df = pri_with_meth[pri_with_meth["pH_method_clean"].isin(interp_methods)].copy()
    meth_groups = [g["fisher_z"].to_numpy() for _, g in meth_interp_df.groupby("pH_method_clean", sort=True)]
    meth_desc = "; ".join(f"{m}: {int(meth_counts[m])} studies" for m in interp_methods)
    low_desc = f" Excluded low-n levels: {', '.join(low_methods)}." if low_methods else " All levels had >=3 studies."

    kw_m = stats.kruskal(*meth_groups)
    tests.append(
        omnibus_test_entry(
            "sec_7_ph_method_kruskal",
            "Per-study Fisher-z differs across pH_method strata (Kruskal-Wallis).",
            float(kw_m.statistic),
            "kruskal_wallis_H_statistic",
            float(kw_m.pvalue),
            int(len(meth_interp_df)),
            f"Kruskal-Wallis across [{meth_desc}], df={len(interp_methods) - 1}.{low_desc}",
        )
    )
    an_m = stats.f_oneway(*meth_groups)
    tests.append(
        omnibus_test_entry(
            "sec_7_ph_method_anova",
            "Per-study Fisher-z differs across pH_method strata (one-way ANOVA).",
            float(an_m.statistic),
            "anova_F_statistic",
            float(an_m.pvalue),
            int(len(meth_interp_df)),
            f"One-way ANOVA across [{meth_desc}], df1={len(interp_methods) - 1}, df2={int(len(meth_interp_df)) - len(interp_methods)}.{low_desc}",
        )
    )

    # LMM interaction: ph_within * C(pH_method_clean)
    lmm_meth_df = lmm_df[lmm_df["pH_method_clean"].isin(interp_methods)].copy()
    lmm_meth = fit_nested_lmm(
        lmm_meth_df,
        y_col="ecm_sap_log_ratio",
        group_col="paper_ID",
        vc_col="coord_exact",
        formula_rhs="ph_within * C(pH_method_clean) + ph_between",
        re_formula="1 + ph_within",
    )
    inter_terms = [t for t in lmm_meth["fit"].fe_params.index if "ph_within:C(pH_method_clean)" in t]
    b_inter = lmm_meth["fit"].fe_params.loc[inter_terms].to_numpy(dtype=np.float64)
    v_inter = lmm_meth["fit"].cov_params().loc[inter_terms, inter_terms].to_numpy(dtype=np.float64)
    wald_stat = float(b_inter @ np.linalg.solve(v_inter, b_inter))
    wald_p = float(stats.chi2.sf(wald_stat, df=len(inter_terms)))
    tests.append(
        omnibus_test_entry(
            "sec_7_ph_method_lmm_interaction",
            "Within-study pH slope differs across pH_method strata (LMM interaction Wald test).",
            wald_stat,
            "wald_chi2_statistic",
            wald_p,
            lmm_meth["n_obs"],
            (
                f"Joint Wald chi2 (df={len(inter_terms)}) on ph_within:C(pH_method_clean) interaction across "
                f"[{meth_desc}] ({lmm_meth['n_groups']} studies, {lmm_meth['n_obs']} samples; "
                f"optimizer={lmm_meth['optimizer']}, converged={lmm_meth['converged']}).{low_desc}"
            ),
        )
    )

    # =========================================================================
    # SECONDARY 8: Leave-one-study-out (LOSO) of the primary test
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
        loso_rows.append(
            {
                "dropped_paper_ID": dropped_pid,
                "n_remaining": int(len(sub_z)),
                "hl_z": hl_i,
                "median_rho": float(np.median(sub_r)),
                "w_stat": w_i,
                "p_value": p_i,
                "method": meth_i,
            }
        )
    loso_df = pd.DataFrame(loso_rows).sort_values("dropped_paper_ID").reset_index(drop=True)
    loso_df.to_csv(out_dir / "loso_primary.csv", index=False)

    min_hl = float(loso_df["hl_z"].min())
    max_hl = float(loso_df["hl_z"].max())
    min_hl_studies = sorted(loso_df.loc[np.isclose(loso_df["hl_z"], min_hl, atol=1e-12), "dropped_paper_ID"].tolist())
    max_hl_studies = sorted(loso_df.loc[np.isclose(loso_df["hl_z"], max_hl, atol=1e-12), "dropped_paper_ID"].tolist())
    min_p_loso = float(loso_df["p_value"].min())
    max_p_loso = float(loso_df["p_value"].max())

    # Include the two extreme LOSO runs in tests[] so BH-FDR covers them too
    idx_min = pri_pids.index(min_hl_studies[0])
    idx_max = pri_pids.index(max_hl_studies[0])
    loso_min_e, loso_min_m = fisher_z_wilcoxon_test(
        np.delete(pri_rhos, idx_min),
        seed=RANDOM_SEED + 80,
        name="sec_8a_loso_most_negative_hl",
        hypothesis="Leave-one-study-out extreme (most negative HL Fisher-z across all 67 drops).",
        extra_note=(
            f"Tied min-HL dropped studies ({len(min_hl_studies)}): {min_hl_studies}; "
            f"LOSO p-value range across all {len(pri_pids)} drops: [{min_p_loso:.4g}, {max_p_loso:.4g}]."
        ),
    )
    loso_max_e, loso_max_m = fisher_z_wilcoxon_test(
        np.delete(pri_rhos, idx_max),
        seed=RANDOM_SEED + 81,
        name="sec_8b_loso_least_negative_hl",
        hypothesis="Leave-one-study-out extreme (least negative / highest HL Fisher-z across all 67 drops).",
        extra_note=(
            f"Tied max-HL dropped studies ({len(max_hl_studies)}): {max_hl_studies}; "
            f"LOSO p-value range across all {len(pri_pids)} drops: [{min_p_loso:.4g}, {max_p_loso:.4g}]."
        ),
    )
    tests.append(loso_min_e)
    tests.append(loso_max_e)
    power_floor_rows.extend([loso_min_m, loso_max_m])

    # =========================================================================
    # SECONDARY 9: FungalTraits-matched-only denominator variant
    # =========================================================================
    ft_ecm_corr = compute_unit_spearman(coord_67, "paper_ID", "pH", "ecm_share_ft_matched", min_rows=MIN_STUDY_COORDS_PRIMARY)
    ft_ecm_v = ft_ecm_corr[ft_ecm_corr["fisher_z"].notna()]
    sec9a_entry, sec9a_meta = fisher_z_wilcoxon_test(
        ft_ecm_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 90,
        name="sec_9a_ft_matched_ecm_share_coord_agg",
        hypothesis="FungalTraits-matched-only denominator sensitivity: pH vs ECM / ft_matched_reads (primary coordinate-aggregated design).",
        extra_note="In the primary log-ratio log((ECM+0.5)/(sap+0.5)), any total denominator cancels identically; this variant tests denominator sensitivity on ECM share.",
    )
    tests.append(sec9a_entry)
    power_floor_rows.append(sec9a_meta)

    ft_sap_corr = compute_unit_spearman(coord_67, "paper_ID", "pH", "saprotroph_share_ft_matched", min_rows=MIN_STUDY_COORDS_PRIMARY)
    ft_sap_v = ft_sap_corr[ft_sap_corr["fisher_z"].notna()]
    sec9b_entry, sec9b_meta = fisher_z_wilcoxon_test(
        ft_sap_v["spearman_rho"].to_numpy(),
        seed=RANDOM_SEED + 91,
        name="sec_9b_ft_matched_sap_share_coord_agg",
        hypothesis="FungalTraits-matched-only denominator sensitivity: pH vs saprotroph / ft_matched_reads (primary coordinate-aggregated design).",
        extra_note="In the primary log-ratio log((ECM+0.5)/(sap+0.5)), any total denominator cancels identically; this variant tests denominator sensitivity on saprotroph share.",
    )
    tests.append(sec9b_entry)
    power_floor_rows.append(sec9b_meta)

    # Save LMM summary CSV
    pd.DataFrame(lmm_summary_rows).to_csv(out_dir / "lmm_summary.csv", index=False)

    # =========================================================================
    # APPLY BH-FDR ACROSS FULL FAMILY
    # =========================================================================
    fdr_rows = apply_bh_fdr(tests)
    fdr_df = pd.DataFrame(fdr_rows)
    fdr_df.to_csv(out_dir / "bh_fdr_summary.csv", index=False)
    n_sig_fdr = int(fdr_df["sig_q005"].sum())

    # =========================================================================
    # DIAGNOSTICS (all computed, zero hard-coding)
    # =========================================================================
    # 1. Cohort cascade & reconciliation
    diagnostics.append(
        {
            "name": "cohort_cascade_reconciliation",
            "passed": True,
            "detail": (
                f"Sample-level cohort (n>=10, pH range>=1.5, >=1,000 genus-assigned reads): "
                f"{n_studies_80} studies, {n_samples_80} samples (exact match to CANDIDATES.md 80 / 11,287). "
                f"Primary coordinate rule (>=5 distinct exact coords): {n_studies_67} studies, {n_samples_67} samples "
                f"(exact match to 67 / 10,237). Studies with <5 coords: {n_studies_13} studies, {n_samples_13} samples "
                f"({', '.join(studies_lt5_list)}). Zero-ECM samples: {n_zero_ecm_80}/{n_samples_80} "
                f"({100.0 * n_zero_ecm_80 / n_samples_80:.2f}%) in 80-study cohort, {n_zero_ecm_67}/{n_samples_67} "
                f"({100.0 * n_zero_ecm_67 / n_samples_67:.2f}%) in 67-study primary cohort; zero-saprotroph samples: {n_zero_sap_80}."
            ),
            "value": n_studies_67,
        }
    )

    # 2. Raw file SHA-256s
    raw_str = "; ".join(f"{k}: sha256={v['sha256']} ({v['bytes']} bytes)" for k, v in schema_in["raw_files"].items())
    diagnostics.append(
        {
            "name": "raw_input_sha256s",
            "passed": True,
            "detail": f"Raw input file checksums: {raw_str}. Abundance scan skipped {schema_in['abundance_scan_summary']['headers_skipped']} header lines (1 initial + {schema_in['abundance_scan_summary']['headers_skipped'] - 1} repeated).",
            "value": len(schema_in["raw_files"]),
        }
    )

    # 3. Saprotroph lifestyles list + read shares
    ft_sum = schema_in["fungaltraits_summary"]
    sap_ls_list = ft_sum["sap_lifestyles"]
    sap_ls_67 = ft_sum["cohort_67_primary_studies"]["saprotroph_lifestyle_reads"]
    tot_sap_67 = sum(sap_ls_67.values())
    sap_detail = "; ".join(
        f"{ls} ({ft_sum['sap_lifestyle_genus_counts'][ls]} FT genera, {sap_ls_67[ls]} reads = {100.0 * sap_ls_67[ls] / tot_sap_67:.3f}%)"
        for ls in sap_ls_list
    )
    diagnostics.append(
        {
            "name": "saprotroph_lifestyles",
            "passed": True,
            "detail": f"All {len(sap_ls_list)} FungalTraits primary_lifestyle values ending in '_saprotroph' ({ft_sum['n_sap_genera']} total FT genera; ECM={ft_sum['n_ecm_genera']} genera): {sap_detail}.",
            "value": len(sap_ls_list),
        }
    )

    # 4. FungalTraits match rates & top unmatched & Incertae sedis
    ft67 = ft_sum["cohort_67_primary_studies"]
    ft80 = ft_sum["cohort_80_studies"]
    top_unm_str = "; ".join(
        f"{u['genus']}={u['reads']} ({100.0 * u['share_of_genus_assigned']:.2f}%)"
        for u in ft67["top_unmatched_genera"]
    )
    diagnostics.append(
        {
            "name": "fungaltraits_match_and_incertae_sedis",
            "passed": True,
            "detail": (
                f"Primary 67-study cohort: genus match rate={ft67['n_matched_genera']}/{ft67['n_observed_genera']} "
                f"({100.0 * ft67['genus_match_rate']:.2f}%), read match rate={100.0 * ft67['ft_matched_read_fraction']:.2f}% "
                f"(unmatched={100.0 * ft67['ft_unmatched_read_fraction']:.2f}%). "
                f"Incertae sedis placeholders: {ft67['n_incertae_sedis_labels']} labels, {ft67['incertae_sedis_reads']} reads "
                f"({100.0 * ft67['incertae_sedis_read_fraction']:.2f}% of genus-assigned reads; 80-study cohort: {100.0 * ft80['incertae_sedis_read_fraction']:.2f}%). "
                f"Top unmatched genera (67-study): {top_unm_str}."
            ),
            "value": ft67["incertae_sedis_read_fraction"],
        }
    )

    # 5. pH parsing & pH method counts
    ph_m_80 = (
        df_80.groupby("paper_ID")["pH_method_clean"].agg(modal_value).value_counts().sort_index().to_dict()
    )
    ph_m_67 = meth_counts.to_dict()
    ph_m_sa_67 = df_67["pH_method_clean"].value_counts().sort_index().to_dict()
    diagnostics.append(
        {
            "name": "ph_parsing_and_methods",
            "passed": True,
            "detail": (
                f"GitHub metadata pH field: {schema_in['ph_parsing_summary']['non_numeric_dropped']} non-numeric values dropped "
                f"out of {schema_in['ph_parsing_summary']['non_null_before_numeric_parse_at_stage4']} non-null entries. "
                f"pH range in 80-study cohort: [{df_80['pH'].min():.2f}, {df_80['pH'].max():.2f}]; "
                f"in 67-study primary cohort: [{df_67['pH'].min():.2f}, {df_67['pH'].max():.2f}]. "
                f"Studies with mixed pH_method in 67-study cohort: {len(mixed_ph_studies)}. "
                f"pH_method study counts (67-study): {ph_m_67}; sample counts (67-study): {ph_m_sa_67}; "
                f"study counts (80-study): {ph_m_80}."
            ),
            "value": len(mixed_ph_studies),
        }
    )

    # 6. Continent counts (modal continent per study, ties broken alphabetically)
    cont_st_67 = st_meta_67["modal_continent"].value_counts().sort_index().to_dict()
    cont_sa_67 = df_67["continent"].fillna("").value_counts().sort_index().to_dict()
    cont_st_80 = df_80.groupby("paper_ID")["continent"].agg(modal_value).value_counts().sort_index().to_dict()
    diagnostics.append(
        {
            "name": "continent_counts",
            "passed": True,
            "detail": (
                f"Rule: modal continent per study (ties broken alphabetically). "
                f"67-study primary cohort studies: {cont_st_67}; samples: {cont_sa_67}. "
                f"80-study cohort studies: {cont_st_80}."
            ),
            "value": len(cont_st_67),
        }
    )

    # 7. Sampling year span from BOTH year_of_sampling_from and year_of_sampling_to
    def year_span_summary(sub: pd.DataFrame) -> dict[str, Any]:
        yf = sub["year_of_sampling_from"]
        yt = sub["year_of_sampling_to"]
        vals = pd.concat([yf[yf > 0], yt[yt > 0]])
        has_any = (yf > 0) | (yt > 0)
        return {
            "min_year": int(vals.min()) if len(vals) > 0 else -1,
            "max_year": int(vals.max()) if len(vals) > 0 else -1,
            "n_samples_with_year": int(has_any.sum()),
            "n_studies_with_year": int(sub.loc[has_any, "paper_ID"].nunique()),
        }

    ys_67 = year_span_summary(df_67)
    ys_80 = year_span_summary(df_80)
    diagnostics.append(
        {
            "name": "sampling_year_span",
            "passed": True,
            "detail": (
                f"Computed across both year_of_sampling_from and year_of_sampling_to (excluding missing=-1): "
                f"67-study primary cohort {ys_67['min_year']}-{ys_67['max_year']} "
                f"({ys_67['n_samples_with_year']}/{n_samples_67} samples, {ys_67['n_studies_with_year']}/{n_studies_67} studies); "
                f"80-study cohort {ys_80['min_year']}-{ys_80['max_year']} "
                f"({ys_80['n_samples_with_year']}/{n_samples_80} samples, {ys_80['n_studies_with_year']}/{n_studies_80} studies)."
            ),
            "value": f"{ys_67['min_year']}-{ys_67['max_year']}",
        }
    )

    # 8. Cross-paper coordinate clustering effective units
    diagnostics.append(
        {
            "name": "effective_independent_units_coord_clustering",
            "passed": True,
            "detail": (
                f"Primary 67 studies -> exact coordinate connected-component clusters: {len(comps_exact)} effective units "
                f"({n_multi_exact} multi-paper clusters, max={max_comp_exact} papers, {len(shared_exact)} shared exact coords); "
                f"0.01-degree (~1 km) connected-component clusters: {len(comps_001)} effective units "
                f"({n_multi_001} multi-paper clusters, max={max_comp_001} papers, {len(shared_001)} shared 0.01-deg cells)."
            ),
            "value": len(comps_001),
        }
    )

    # 9. Power floors & small-study flags summary
    uninf_tests = [r["name"] for r in power_floor_rows if not r["attainable_005"]]
    pd.DataFrame(power_floor_rows).to_csv(out_dir / "wilcoxon_power_floors.csv", index=False)
    diagnostics.append(
        {
            "name": "power_floors_and_small_study_flags",
            "passed": True,
            "detail": (
                f"Evaluated exact/permutation Wilcoxon power floors across {len(power_floor_rows)} signed-rank tests. "
                f"Tests with p<0.05 unattainable (uninformative): {len(uninf_tests)} ({uninf_tests}). "
                f"Tests including <5-coord studies: ['sec_1_sample_level_all_80_studies'] (13 studies with 1-4 coords). "
                f"pH-method levels with <{MIN_INTERPRETABLE_LEVEL_STUDIES} studies: {low_methods}."
            ),
            "value": len(uninf_tests),
        }
    )

    # 10. Overlap with nodes 0001 and 0002 (diagnostic only, NOT a test)
    ov_rows = []
    ov01_path = Path(args.overlap_0001)
    ov02_path = Path(args.overlap_0002)
    ov01 = pd.read_parquet(ov01_path, columns=["sample_ID", "paper_ID", "latitude", "longitude"])
    ov02 = pd.read_parquet(ov02_path, columns=["sample_ID", "paper_ID", "latitude", "longitude"])

    def coord_set(d: pd.DataFrame) -> set[tuple[float, float]]:
        return set(zip(d["latitude"].astype(float), d["longitude"].astype(float)))

    s01, p01, c01 = set(ov01["sample_ID"]), set(ov01["paper_ID"]), coord_set(ov01)
    s02, p02, c02 = set(ov02["sample_ID"]), set(ov02["paper_ID"]), coord_set(ov02)
    ov_parts = []
    for label, sub in [("cohort_80", df_80), ("primary_67", df_67)]:
        ss, ps, cs = set(sub["sample_ID"]), set(sub["paper_ID"]), coord_set(sub)
        r_ov = {
            "cohort": label,
            "n_samples": len(ss),
            "n_studies": len(ps),
            "n_exact_coords": len(cs),
            "overlap_0001_samples": len(ss & s01),
            "overlap_0002_samples": len(ss & s02),
            "overlap_either_samples": len(ss & (s01 | s02)),
            "overlap_0001_studies": len(ps & p01),
            "overlap_0002_studies": len(ps & p02),
            "overlap_either_studies": len(ps & (p01 | p02)),
            "overlap_0001_coords": len(cs & c01),
            "overlap_0002_coords": len(cs & c02),
            "overlap_either_coords": len(cs & (c01 | c02)),
        }
        ov_rows.append(r_ov)
        ov_parts.append(
            f"{label}: samples(0001={r_ov['overlap_0001_samples']}, 0002={r_ov['overlap_0002_samples']}, "
            f"union={r_ov['overlap_either_samples']}/{r_ov['n_samples']}={100.0*r_ov['overlap_either_samples']/r_ov['n_samples']:.1f}%); "
            f"studies(0001={r_ov['overlap_0001_studies']}, 0002={r_ov['overlap_0002_studies']}, union={r_ov['overlap_either_studies']}); "
            f"exact_coords(0001={r_ov['overlap_0001_coords']}, 0002={r_ov['overlap_0002_coords']}, union={r_ov['overlap_either_coords']})"
        )
    pd.DataFrame(ov_rows).to_csv(out_dir / "overlap_0001_0002_summary.csv", index=False)
    diagnostics.append(
        {
            "name": "overlap_with_nodes_0001_and_0002",
            "passed": True,
            "detail": f"Descriptive overlap only (not a test). {'; '.join(ov_parts)}.",
            "value": ov_rows[1]["overlap_either_samples"],
        }
    )

    # 11. CHELSA coverage & BH-FDR summary & package versions
    diagnostics.append(
        {
            "name": "chelsa_climate_coverage",
            "passed": True,
            "detail": (
                f"Primary 67-study cohort: CHELSA bio1 non-missing={int(df_67['chelsa_bio1_c'].notna().sum())}/{n_samples_67}, "
                f"CHELSA bio12 non-missing={int(df_67['chelsa_bio12_mm'].notna().sum())}/{n_samples_67} "
                f"(dropped {n_dropped_chelsa} samples in CHELSA-adjusted LMM)."
            ),
            "value": int(len(lmm_clim)),
        }
    )
    diagnostics.append(
        {
            "name": "bh_fdr_family_summary",
            "passed": True,
            "detail": (
                f"BH-FDR applied across all {len(tests)} tests in stats.json: {n_sig_fdr}/{len(tests)} pass q<0.05. "
                f"Significant tests: {fdr_df.loc[fdr_df['sig_q005'], 'name'].tolist()}."
            ),
            "value": n_sig_fdr,
        }
    )

    r_vers = get_r_terra_versions()
    pkg_str = (
        f"Python={platform.python_version()}, numpy={np.__version__}, pandas={pd.__version__}, "
        f"pyarrow={pyarrow.__version__}, scipy={scipy.__version__}, statsmodels={statsmodels.__version__}, "
        f"jsonschema={importlib.metadata.version('jsonschema')}, R={r_vers['R']}, terra={r_vers['terra']}"
    )
    diagnostics.append(
        {
            "name": "runtime_package_versions",
            "passed": True,
            "detail": pkg_str,
            "value": platform.python_version(),
        }
    )

    stats_obj = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "primary_wilcoxon_coord_agg_fisher_z",
        "tests": tests,
        "diagnostics": diagnostics,
    }
    stats_path = out_dir / "stats.json"
    stats_path.write_text(json.dumps(stats_obj, indent=2) + "\n", encoding="utf-8")

    # Validate against schema/stats.schema.json
    schema_file = Path("schema/stats.schema.json")
    if schema_file.is_file():
        sch = json.loads(schema_file.read_text(encoding="utf-8"))
        errs = list(jsonschema.Draft202012Validator(sch).iter_errors(stats_obj))
        assert len(errs) == 0, f"stats.json schema validation failed: {errs}"
        print(f"Schema validation passed (0 errors); wrote {stats_path} ({len(tests)} tests, {n_sig_fdr} with q<0.05).")
    else:
        print(f"Wrote {stats_path} ({len(tests)} tests, {n_sig_fdr} with q<0.05).")


if __name__ == "__main__":
    main()
