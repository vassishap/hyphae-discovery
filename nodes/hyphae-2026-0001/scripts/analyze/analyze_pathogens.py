#!/usr/bin/env python3
"""Statistical analysis and sensitivity checks for Hyphae Node hyphae-2026-0001.

Reads ONLY from nodes/hyphae-2026-0001/data/input/ without modifying it, and writes:
  - nodes/hyphae-2026-0001/data/output/study_paired_contrasts.parquet
  - nodes/hyphae-2026-0001/data/output/study_cohort_metadata.csv
  - nodes/hyphae-2026-0001/data/output/mixed_model_fixed_effects.csv
  - nodes/hyphae-2026-0001/data/output/two_stage_meta_studies.csv
  - nodes/hyphae-2026-0001/data/output/loso_influence.csv
  - nodes/hyphae-2026-0001/data/output/top_pathogen_genera.csv
  - nodes/hyphae-2026-0001/data/output/stats.json

Deterministic (pinned random_seed=20260001). Uses only packages pinned in
hyphae-runtime:v1 (numpy, pandas, pyarrow, scipy, statsmodels).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

RANDOM_SEED = 20260001
N_BOOT = 10000
LOGIT_EPS = 1e-4
LOGIT_EPS_GRID = (1e-5, 1e-4, 1e-3)
TOP5_GENERA = (
    "Fusarium",
    "Alternaria",
    "Gibellulopsis",
    "Dactylonectria",
    "Ilyonectria",
)


def logit_eps(p: np.ndarray, eps: float = LOGIT_EPS) -> np.ndarray:
    p_clip = np.clip(np.asarray(p, dtype=np.float64), eps, 1.0 - eps)
    return np.log(p_clip / (1.0 - p_clip))


def hodges_lehmann(diffs: np.ndarray) -> float:
    x = np.asarray(diffs, dtype=np.float64)
    n = len(x)
    idx_i, idx_j = np.triu_indices(n)
    walsh = 0.5 * (x[idx_i] + x[idx_j])
    return float(np.median(walsh))


def bootstrap_hl_ci(
    diffs: np.ndarray, seed: int, n_boot: int = N_BOOT, ci_level: float = 0.95
) -> tuple[float, float]:
    x = np.asarray(diffs, dtype=np.float64)
    n = len(x)
    rng = np.random.default_rng(seed)
    idx_i, idx_j = np.triu_indices(n)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        samp = x[rng.integers(0, n, size=n)]
        boots[b] = np.median(0.5 * (samp[idx_i] + samp[idx_j]))
    alpha = 1.0 - ci_level
    lo, hi = np.quantile(boots, [alpha / 2.0, 1.0 - alpha / 2.0])
    return float(lo), float(hi)


def paired_wilcoxon_test(
    name: str,
    hypothesis: str,
    diffs: np.ndarray,
    metric: str,
    seed: int,
    extra_note: str = "",
) -> dict[str, Any]:
    x = np.asarray(diffs, dtype=np.float64)
    x = x[np.isfinite(x)]
    n = int(len(x))
    hl = hodges_lehmann(x)
    ci_low, ci_high = bootstrap_hl_ci(x, seed=seed)
    n_pos = int(np.sum(x > 0))
    n_neg = int(np.sum(x < 0))
    n_zero = int(np.sum(x == 0))
    if np.all(x == 0):
        w_stat, p_val = 0.0, 1.0
    else:
        res = stats.wilcoxon(x, alternative="two-sided", zero_method="wilcox", method="auto")
        w_stat = float(res.statistic)
        p_val = float(res.pvalue)
    note = (
        f"Exact/auto two-sided Wilcoxon signed-rank W={w_stat:.1f}; "
        f"median_diff={float(np.median(x)):.6f}, mean_diff={float(np.mean(x)):.6f}, "
        f"positive={n_pos}/{n} (neg={n_neg}, zero={n_zero}); "
        f"bootstrap 95% CI ({N_BOOT} resamples, seed={seed})."
    )
    if extra_note:
        note = f"{note} {extra_note}"
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": hl,
        "effect_size_metric": metric,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "ci_level": 0.95,
        "p_value": p_val,
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def paired_ttest_diffs(
    name: str,
    hypothesis: str,
    diffs: np.ndarray,
    metric: str,
    extra_note: str = "",
    include_exp_mult: bool = True,
) -> dict[str, Any]:
    d = np.asarray(diffs, dtype=np.float64)
    d = d[np.isfinite(d)]
    n = int(len(d))
    mean_d = float(np.mean(d))
    sd_d = float(np.std(d, ddof=1))
    se_d = sd_d / math.sqrt(n)
    t_res = stats.ttest_1samp(d, popmean=0.0, alternative="two-sided")
    t_stat = float(t_res.statistic)
    p_val = float(t_res.pvalue)
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    ci_low = mean_d - t_crit * se_d
    ci_high = mean_d + t_crit * se_d
    mult_str = (
        f" exp(beta)={math.exp(mean_d):.3f} (95% CI [{math.exp(ci_low):.3f}, {math.exp(ci_high):.3f}], "
        "multiplicative change on the logit-share/ratio scale)."
        if include_exp_mult
        else ""
    )
    note = f"Paired two-sided t-test t({n - 1})={t_stat:.4f}, SD={sd_d:.4f}, SE={se_d:.4f}.{mult_str}"
    if extra_note:
        note = f"{note} {extra_note}"
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": mean_d,
        "effect_size_metric": metric,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "ci_level": 0.95,
        "p_value": p_val,
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def paired_ttest_logit(
    name: str,
    hypothesis: str,
    crop_vals: np.ndarray,
    forest_vals: np.ndarray,
    eps: float = LOGIT_EPS,
    extra_note: str = "",
) -> dict[str, Any]:
    d = logit_eps(crop_vals, eps=eps) - logit_eps(forest_vals, eps=eps)
    return paired_ttest_diffs(
        name=name,
        hypothesis=hypothesis,
        diffs=d,
        metric="mean_paired_logit_diff",
        extra_note=f"Pseudocount eps={eps:g}. {extra_note}".strip(),
        include_exp_mult=True,
    )


def bh_fdr(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = np.argsort(pvals)
    ranked = np.asarray(pvals, dtype=np.float64)[order]
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        rank = i + 1
        val = min(prev, ranked[i] * m / rank)
        q[i] = val
        prev = val
    out = np.empty(m, dtype=np.float64)
    out[order] = np.clip(q, 0.0, 1.0)
    return [float(v) for v in out]


def haversine_km_matrix(
    lat1: np.ndarray, lon1: np.ndarray, lat2: np.ndarray, lon2: np.ndarray
) -> np.ndarray:
    r_earth = 6371.0088
    lat1_r = np.radians(lat1)
    lon1_r = np.radians(lon1)
    lat2_r = np.radians(lat2)
    lon2_r = np.radians(lon2)
    dlat = lat1_r[:, None] - lat2_r[None, :]
    dlon = lon1_r[:, None] - lon2_r[None, :]
    a = (
        np.sin(dlat / 2.0) ** 2
        + np.cos(lat1_r[:, None]) * np.cos(lat2_r[None, :]) * np.sin(dlon / 2.0) ** 2
    )
    return 2.0 * r_earth * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def build_study_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for paper_id, grp in df.groupby("paper_ID", sort=True):
        f = grp[grp["environment_type"] == "forest"]
        c = grp[grp["environment_type"] == "cropland"]
        regions = sorted(grp["barcoding_region"].dropna().unique().tolist())
        continents = sorted(grp["continent"].dropna().unique().tolist())

        f_depth = f["genus_assigned_reads"].to_numpy(dtype=np.float64)
        c_depth = c["genus_assigned_reads"].to_numpy(dtype=np.float64)

        row: dict[str, Any] = {
            "paper_ID": paper_id,
            "paper_year": int(grp["paper_year"].dropna().iloc[0]) if grp["paper_year"].notna().any() else None,
            "barcoding_region": regions[0] if len(regions) == 1 else "|".join(regions),
            "n_barcoding_regions": len(regions),
            "continents": ";".join(continents),
            "n_forest": int(len(f)),
            "n_cropland": int(len(c)),
            "n_total": int(len(grp)),
            "forest_median_pp_primary": float(f["pp_primary_share"].median()),
            "cropland_median_pp_primary": float(c["pp_primary_share"].median()),
            "diff_pp_primary": float(c["pp_primary_share"].median() - f["pp_primary_share"].median()),
            "diff_logit_pp_primary": float(
                logit_eps(c["pp_primary_share"].median()) - logit_eps(f["pp_primary_share"].median())
            ),
            "forest_median_pp_all_fungal": float(f["pp_primary_share_all_fungal"].median()),
            "cropland_median_pp_all_fungal": float(c["pp_primary_share_all_fungal"].median()),
            "diff_pp_all_fungal": float(
                c["pp_primary_share_all_fungal"].median() - f["pp_primary_share_all_fungal"].median()
            ),
            "forest_median_pp_broad": float(f["pp_broad_share"].median()),
            "cropland_median_pp_broad": float(c["pp_broad_share"].median()),
            "diff_pp_broad": float(c["pp_broad_share"].median() - f["pp_broad_share"].median()),
            "forest_median_pp_non_ecm": float(f["pp_primary_non_ecm_share"].median()),
            "cropland_median_pp_non_ecm": float(c["pp_primary_non_ecm_share"].median()),
            "diff_pp_non_ecm": float(
                c["pp_primary_non_ecm_share"].median() - f["pp_primary_non_ecm_share"].median()
            ),
            "forest_median_pp_sap_logratio": float(f["pp_to_saprotroph_log_ratio"].median()),
            "cropland_median_pp_sap_logratio": float(c["pp_to_saprotroph_log_ratio"].median()),
            "diff_pp_sap_logratio": float(
                c["pp_to_saprotroph_log_ratio"].median() - f["pp_to_saprotroph_log_ratio"].median()
            ),
            "forest_median_depth": float(f["genus_assigned_reads"].median()),
            "cropland_median_depth": float(c["genus_assigned_reads"].median()),
            "diff_depth": float(
                c["genus_assigned_reads"].median() - f["genus_assigned_reads"].median()
            ),
            "forest_median_pp_richness": float(f["n_pp_primary_genera"].median()),
            "cropland_median_pp_richness": float(c["n_pp_primary_genera"].median()),
            "diff_pp_richness": float(
                c["n_pp_primary_genera"].median() - f["n_pp_primary_genera"].median()
            ),
            "forest_median_rare_pp_richness_1000": float(f["rarefied_pp_primary_richness_1000"].median()),
            "cropland_median_rare_pp_richness_1000": float(c["rarefied_pp_primary_richness_1000"].median()),
            "diff_rare_pp_richness_1000": float(
                c["rarefied_pp_primary_richness_1000"].median()
                - f["rarefied_pp_primary_richness_1000"].median()
            ),
            "n_forest_rarefied_1000": int(f["rarefied_pp_primary_share_1000"].notna().sum()),
            "n_cropland_rarefied_1000": int(c["rarefied_pp_primary_share_1000"].notna().sum()),
            "forest_median_rare_pp_share_1000": float(f["rarefied_pp_primary_share_1000"].median()),
            "cropland_median_rare_pp_share_1000": float(c["rarefied_pp_primary_share_1000"].median()),
            "diff_rare_pp_share_1000": float(
                c["rarefied_pp_primary_share_1000"].median()
                - f["rarefied_pp_primary_share_1000"].median()
            ),
            "forest_median_rare_genus_richness_1000": float(f["rarefied_genus_richness_1000"].median()),
            "cropland_median_rare_genus_richness_1000": float(c["rarefied_genus_richness_1000"].median()),
            "diff_rare_genus_richness_1000": float(
                c["rarefied_genus_richness_1000"].median()
                - f["rarefied_genus_richness_1000"].median()
            ),
            "forest_median_pp_genus_prop": float(f["pp_primary_genus_prop"].median()),
            "cropland_median_pp_genus_prop": float(c["pp_primary_genus_prop"].median()),
            "diff_pp_genus_prop": float(
                c["pp_primary_genus_prop"].median() - f["pp_primary_genus_prop"].median()
            ),
            "diff_bio1_c": float(c["chelsa_bio1_c"].median() - f["chelsa_bio1_c"].median()),
            "diff_bio12_mm": float(c["chelsa_bio12_mm"].median() - f["chelsa_bio12_mm"].median()),
            "diff_soilgrids_ph": float(
                c["soilgrids_ph_0_5cm"].median() - f["soilgrids_ph_0_5cm"].median()
            ),
        }

        for g in TOP5_GENERA:
            col = f"{g.lower()}_reads"
            f_sh = f[col].to_numpy(dtype=np.float64) / f_depth
            c_sh = c[col].to_numpy(dtype=np.float64) / c_depth
            row[f"diff_genus_{g.lower()}_share"] = float(np.median(c_sh) - np.median(f_sh))

        f_excl_fus = (f["pp_primary_reads"].to_numpy(dtype=np.float64) - f["fusarium_reads"].to_numpy(dtype=np.float64)) / f_depth
        c_excl_fus = (c["pp_primary_reads"].to_numpy(dtype=np.float64) - c["fusarium_reads"].to_numpy(dtype=np.float64)) / c_depth
        row["diff_logo_excl_fusarium"] = float(np.median(c_excl_fus) - np.median(f_excl_fus))

        f_excl_alt = (f["pp_primary_reads"].to_numpy(dtype=np.float64) - f["alternaria_reads"].to_numpy(dtype=np.float64)) / f_depth
        c_excl_alt = (c["pp_primary_reads"].to_numpy(dtype=np.float64) - c["alternaria_reads"].to_numpy(dtype=np.float64)) / c_depth
        row["diff_logo_excl_alternaria"] = float(np.median(c_excl_alt) - np.median(f_excl_alt))

        f_excl_both = (
            f["pp_primary_reads"].to_numpy(dtype=np.float64)
            - f["fusarium_reads"].to_numpy(dtype=np.float64)
            - f["alternaria_reads"].to_numpy(dtype=np.float64)
        ) / f_depth
        c_excl_both = (
            c["pp_primary_reads"].to_numpy(dtype=np.float64)
            - c["fusarium_reads"].to_numpy(dtype=np.float64)
            - c["alternaria_reads"].to_numpy(dtype=np.float64)
        ) / c_depth
        row["diff_logo_excl_fusarium_alternaria"] = float(np.median(c_excl_both) - np.median(f_excl_both))

        rows.append(row)
    return pd.DataFrame(rows).sort_values("paper_ID").reset_index(drop=True)


def build_study_cohort_metadata(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for paper_id, grp in df.groupby("paper_ID", sort=True):
        f = grp[grp["environment_type"] == "forest"]
        c = grp[grp["environment_type"] == "cropland"]
        f_cont = set(f["continent"].dropna().unique())
        c_cont = set(c["continent"].dropna().unique())
        f_ctry = set(f["country"].dropna().unique())
        c_ctry = set(c["country"].dropna().unique())
        platforms = sorted(grp["sequencing_platform"].dropna().unique().tolist())
        regions = sorted(grp["barcoding_region"].dropna().unique().tolist())
        stypes = sorted(grp["sample_type"].dropna().unique().tolist())

        f_ll = f.dropna(subset=["latitude", "longitude"])
        c_ll = c.dropna(subset=["latitude", "longitude"])
        if len(f_ll) > 0 and len(c_ll) > 0:
            dmat = haversine_km_matrix(
                f_ll["latitude"].to_numpy(dtype=np.float64),
                f_ll["longitude"].to_numpy(dtype=np.float64),
                c_ll["latitude"].to_numpy(dtype=np.float64),
                c_ll["longitude"].to_numpy(dtype=np.float64),
            )
            med_nearest_km = float(np.median(np.concatenate([dmat.min(axis=1), dmat.min(axis=0)])))
        else:
            med_nearest_km = float("nan")

        rows.append(
            {
                "paper_ID": paper_id,
                "barcoding_region": regions[0] if len(regions) == 1 else "|".join(regions),
                "n_forest": int(len(f)),
                "n_cropland": int(len(c)),
                "continents_spanned": ";".join(sorted(f_cont | c_cont)),
                "same_continent_pair": bool(len(f_cont & c_cont) >= 1),
                "same_country_pair": bool(len(f_ctry & c_ctry) >= 1),
                "n_shared_countries": int(len(f_ctry & c_ctry)),
                "median_nearest_opp_habitat_km": round(med_nearest_km, 3) if np.isfinite(med_nearest_km) else None,
                "sequencing_platforms": ";".join(platforms),
                "platform_constant_within_study": bool(len(platforms) <= 1),
                "n_soil_forest": int((f["sample_type"] == "soil").sum()),
                "n_topsoil_forest": int((f["sample_type"] == "topsoil").sum()),
                "n_soil_cropland": int((c["sample_type"] == "soil").sum()),
                "n_topsoil_cropland": int((c["sample_type"] == "topsoil").sum()),
                "sample_type_constant_within_study": bool(len(stypes) <= 1),
            }
        )
    return pd.DataFrame(rows).sort_values("paper_ID").reset_index(drop=True)


def prepare_lmm_frame(df: pd.DataFrame, eps: float = LOGIT_EPS) -> pd.DataFrame:
    sub = df.dropna(
        subset=["chelsa_bio1_c", "chelsa_bio12_mm", "soilgrids_ph_0_5cm", "barcoding_region"]
    ).copy()
    sub["logit_pp"] = logit_eps(sub["pp_primary_share"].to_numpy(dtype=np.float64), eps=eps)
    sub["is_cropland"] = (sub["environment_type"] == "cropland").astype(np.float64)
    for col, zcol in [
        ("chelsa_bio1_c", "z_bio1"),
        ("chelsa_bio12_mm", "z_bio12"),
        ("soilgrids_ph_0_5cm", "z_ph"),
    ]:
        mu = float(sub[col].mean())
        sd = float(sub[col].std(ddof=0))
        sub[zcol] = (sub[col] - mu) / sd
    return sub


def fit_random_slope_lmm(
    df: pd.DataFrame, eps: float = LOGIT_EPS
) -> tuple[dict[str, Any], pd.DataFrame, dict[str, Any]]:
    sub = prepare_lmm_frame(df, eps=eps)
    n_samples = int(len(sub))
    n_studies = int(sub["paper_ID"].nunique())
    n_clusters = int(sub["coord_cluster_id"].nunique())
    n_dropped = int(len(df) - n_samples)

    formula = (
        "logit_pp ~ is_cropland + C(barcoding_region, Treatment(reference='ITS2')) "
        "+ z_bio1 + z_bio12 + z_ph"
    )
    model = smf.mixedlm(
        formula=formula,
        data=sub,
        groups=sub["paper_ID"],
        re_formula="~is_cropland",
        vc_formula={"coord_cluster": "0 + C(coord_cluster_id)"},
    )
    fit = model.fit(reml=True, method="lbfgs")

    fe = fit.fe_params
    se = fit.bse_fe
    zvals = fe / se
    pvals = pd.Series(2.0 * stats.norm.sf(np.abs(zvals)), index=fe.index)
    ci = fit.conf_int().loc[fe.index]

    fe_table = pd.DataFrame(
        {
            "term": fe.index.tolist(),
            "estimate": fe.to_numpy(dtype=np.float64),
            "std_err": se.to_numpy(dtype=np.float64),
            "z_value": zvals.to_numpy(dtype=np.float64),
            "p_value": pvals.to_numpy(dtype=np.float64),
            "ci_low": ci[0].to_numpy(dtype=np.float64),
            "ci_high": ci[1].to_numpy(dtype=np.float64),
        }
    )

    beta = float(fe["is_cropland"])
    beta_se = float(se["is_cropland"])
    beta_z = float(zvals["is_cropland"])
    beta_p = float(pvals["is_cropland"])
    beta_lo = float(ci.loc["is_cropland", 0])
    beta_hi = float(ci.loc["is_cropland", 1])

    cov_re = fit.cov_re
    var_int = float(cov_re.iloc[0, 0])
    cov_int_slope = float(cov_re.iloc[0, 1])
    tau2_slope = float(cov_re.iloc[1, 1])
    tau_slope = math.sqrt(max(tau2_slope, 0.0))
    corr_int_slope = (
        cov_int_slope / math.sqrt(var_int * tau2_slope)
        if var_int > 0 and tau2_slope > 0
        else float("nan")
    )
    var_cluster = float(fit.vcomp[0]) if len(fit.vcomp) > 0 else 0.0
    var_resid = float(fit.scale)

    t_pi = float(stats.t.ppf(0.975, df=n_studies - 2))
    pi_half = t_pi * math.sqrt(tau2_slope + beta_se**2)
    pi_low = beta - pi_half
    pi_high = beta + pi_half

    resid = np.asarray(fit.resid, dtype=np.float64)
    resid_skew = float(stats.skew(resid))
    resid_kurt = float(stats.kurtosis(resid))

    test_entry = {
        "name": "mixed_effects_random_slope_logit_pathogen_share",
        "hypothesis": (
            "In a sample-level hierarchical REML linear mixed-effects model with by-study random "
            "intercepts and random slopes for cropland (paper_ID) plus nested 0.01-deg spatial-cluster "
            "random intercepts, cropland soils have a higher logit-transformed primary plant_pathogen "
            "read share than forest soils after adjusting for barcoding_region, CHELSA v2.1 bio1/bio12, "
            "and SoilGrids v2.0 pH."
        ),
        "effect_size": beta,
        "effect_size_metric": "logit_difference_cropland_vs_forest",
        "ci_low": beta_lo,
        "ci_high": beta_hi,
        "ci_level": 0.95,
        "p_value": beta_p,
        "n": n_samples,
        "alternative": "two-sided",
        "notes": (
            f"statsmodels MixedLM REML (lbfgs, converged={bool(fit.converged)}); "
            f"re_formula='~is_cropland', vc_formula=coord_cluster_id; "
            f"n={n_samples} complete-case samples ({n_dropped} dropped for missing covariates), "
            f"{n_studies} studies, {n_clusters} 0.01-deg coordinate clusters; eps={eps:g}; "
            f"SE={beta_se:.4f}, z={beta_z:.3f}; exp(beta)={math.exp(beta):.3f} "
            f"(95% CI [{math.exp(beta_lo):.3f}, {math.exp(beta_hi):.3f}], multiplicative change on the "
            f"logit-share scale, not pathogen odds); between-study slope tau2={tau2_slope:.4f} "
            f"(tau={tau_slope:.4f}, r_int_slope={corr_int_slope:.3f}), 95% PI (t_{n_studies-2}) "
            f"[{pi_low:.4f}, {pi_high:.4f}]; var_int={var_int:.4f}, var_cluster={var_cluster:.4f}, "
            f"var_resid={var_resid:.4f}; residual skew={resid_skew:.3f}, excess_kurtosis={resid_kurt:.3f}."
        ),
    }

    diag = {
        "converged": bool(fit.converged),
        "n_samples": n_samples,
        "n_dropped_missing_cov": n_dropped,
        "n_studies": n_studies,
        "n_clusters": n_clusters,
        "beta": beta,
        "se": beta_se,
        "ci_low": beta_lo,
        "ci_high": beta_hi,
        "p_value": beta_p,
        "exp_beta": math.exp(beta),
        "tau2_slope": tau2_slope,
        "tau_slope": tau_slope,
        "corr_int_slope": corr_int_slope,
        "pi_low": pi_low,
        "pi_high": pi_high,
        "var_int": var_int,
        "var_cluster": var_cluster,
        "var_resid": var_resid,
        "resid_skew": resid_skew,
        "resid_excess_kurtosis": resid_kurt,
    }
    return test_entry, fe_table, diag


def fit_lmm_marker_interaction(df: pd.DataFrame, eps: float = LOGIT_EPS) -> dict[str, Any]:
    sub = prepare_lmm_frame(df, eps=eps)
    formula = (
        "logit_pp ~ is_cropland * C(barcoding_region, Treatment(reference='ITS2')) "
        "+ z_bio1 + z_bio12 + z_ph"
    )
    model = smf.mixedlm(
        formula=formula,
        data=sub,
        groups=sub["paper_ID"],
        re_formula="~is_cropland",
        vc_formula={"coord_cluster": "0 + C(coord_cluster_id)"},
    )
    fit = model.fit(reml=True, method="lbfgs")
    fe = fit.fe_params
    se = fit.bse_fe
    pvals = pd.Series(2.0 * stats.norm.sf(np.abs(fe / se)), index=fe.index)
    int_terms = [k for k in fe.index if "is_cropland:" in k]
    b_int = fe.loc[int_terms].to_numpy(dtype=np.float64)
    cov_int = fit.cov_params().loc[int_terms, int_terms].to_numpy(dtype=np.float64)
    chi2 = float(b_int @ np.linalg.inv(cov_int) @ b_int)
    df_int = len(int_terms)
    p_wald = float(stats.chi2.sf(chi2, df=df_int))

    term_notes = "; ".join(
        f"{t}: beta={float(fe[t]):.4f} (SE={float(se[t]):.4f}, p={float(pvals[t]):.4g})"
        for t in int_terms
    )
    base_its2 = float(fe["is_cropland"])
    base_its2_se = float(se["is_cropland"])
    base_its2_p = float(pvals["is_cropland"])
    return {
        "converged": bool(fit.converged),
        "n_samples": int(len(sub)),
        "chi2": chi2,
        "df": df_int,
        "p_value": p_wald,
        "its2_slope": base_its2,
        "its2_se": base_its2_se,
        "its2_p": base_its2_p,
        "interaction_terms": {
            t: {
                "beta": float(fe[t]),
                "se": float(se[t]),
                "p": float(pvals[t]),
            }
            for t in int_terms
        },
        "note": (
            f"Random-slope LMM interaction is_cropland * C(barcoding_region, ref='ITS2') "
            f"(converged={bool(fit.converged)}, n={len(sub)}): "
            f"ITS2 slope={base_its2:.4f} (SE={base_its2_se:.4f}, p={base_its2_p:.4g}); "
            f"{term_notes}; joint Wald chi2({df_int})={chi2:.4f}, p={p_wald:.4g}."
        ),
    }


def dersimonian_laird(y: np.ndarray, v: np.ndarray) -> dict[str, float]:
    y = np.asarray(y, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    k = len(y)
    w_fe = 1.0 / v
    mu_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    q_stat = float(np.sum(w_fe * (y - mu_fe) ** 2))
    df_q = k - 1
    c_val = float(np.sum(w_fe) - np.sum(w_fe**2) / np.sum(w_fe))
    tau2 = max(0.0, (q_stat - df_q) / c_val) if c_val > 0 else 0.0
    i2 = max(0.0, (q_stat - df_q) / q_stat) * 100.0 if q_stat > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z_re = mu_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    ci_low = mu_re - 1.96 * se_re
    ci_high = mu_re + 1.96 * se_re
    t_pi = float(stats.t.ppf(0.975, df=k - 2)) if k > 2 else 1.96
    pi_half = t_pi * math.sqrt(tau2 + se_re**2)
    return {
        "k": k,
        "beta": mu_re,
        "se": se_re,
        "z": z_re,
        "p_value": p_re,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "tau2": tau2,
        "tau": math.sqrt(tau2),
        "I2": i2,
        "Q": q_stat,
        "Q_p": float(stats.chi2.sf(q_stat, df=df_q)) if df_q > 0 else 1.0,
        "pi_low": mu_re - pi_half,
        "pi_high": mu_re + pi_half,
    }


def run_two_stage_meta(
    df: pd.DataFrame, eps: float = LOGIT_EPS
) -> tuple[dict[str, Any], pd.DataFrame, dict[str, Any]]:
    sub = prepare_lmm_frame(df, eps=eps)
    rows = []
    for paper_id, grp in df.groupby("paper_ID", sort=True):
        gc = sub[sub["paper_ID"] == paper_id].copy()
        nf = int((gc["is_cropland"] == 0).sum())
        nc = int((gc["is_cropland"] == 1).sum())
        covs = [
            c
            for c in ("chelsa_bio1_c", "chelsa_bio12_mm", "soilgrids_ph_0_5cm")
            if len(gc) > 0 and gc[c].nunique() > 1 and float(gc[c].std(ddof=0)) > 1e-12
        ]
        x_cols = ["is_cropland"] + covs
        n_clusters = int(gc["coord_cluster_id"].nunique())
        status = "included"
        reason = ""
        beta = float("nan")
        se = float("nan")
        cov_type_used = ""

        if nf < 2 or nc < 2:
            status = "excluded"
            reason = f"fewer than 2 complete-case samples in a habitat (n_forest={nf}, n_cropland={nc})"
        elif len(gc) <= len(x_cols) + 2:
            status = "excluded"
            reason = f"insufficient residual df (n={len(gc)}, k_params={len(x_cols)+1})"
        else:
            x_mat = sm.add_constant(gc[x_cols].astype(np.float64), has_constant="add")
            if np.linalg.matrix_rank(x_mat.to_numpy()) < x_mat.shape[1]:
                status = "excluded"
                reason = "rank-deficient design matrix (covariates collinear with is_cropland or each other)"
            else:
                mod = sm.OLS(gc["logit_pp"].astype(np.float64), x_mat)
                if n_clusters >= len(x_cols) + 2:
                    fit = mod.fit(cov_type="cluster", cov_kwds={"groups": gc["coord_cluster_id"]})
                    cov_type_used = "cluster(coord_cluster_id)"
                else:
                    fit = mod.fit(cov_type="HC1")
                    cov_type_used = "HC1"
                beta = float(fit.params["is_cropland"])
                se = float(fit.bse["is_cropland"])
                if not np.isfinite(se) or se <= 0:
                    status = "excluded"
                    reason = "non-finite or zero SE"

        rows.append(
            {
                "paper_ID": paper_id,
                "barcoding_region": str(grp["barcoding_region"].dropna().iloc[0]),
                "n_complete": int(len(gc)),
                "n_forest_complete": nf,
                "n_cropland_complete": nc,
                "n_clusters": n_clusters,
                "n_varying_covariates": len(covs),
                "covariates_included": ";".join(covs) if covs else "none_constant_within_study",
                "cov_type": cov_type_used,
                "status": status,
                "exclusion_reason": reason,
                "beta": beta,
                "se": se,
            }
        )

    meta_df = pd.DataFrame(rows).sort_values("paper_ID").reset_index(drop=True)
    inc = meta_df[meta_df["status"] == "included"].copy()
    dl_all = dersimonian_laird(inc["beta"].to_numpy(), inc["se"].to_numpy() ** 2)

    inc_var = inc[inc["n_varying_covariates"] > 0]
    dl_var = dersimonian_laird(inc_var["beta"].to_numpy(), inc_var["se"].to_numpy() ** 2)

    exc = meta_df[meta_df["status"] == "excluded"]
    n_exc_rank = int(exc["exclusion_reason"].str.startswith("rank-deficient").sum())
    n_exc_small = int(exc["exclusion_reason"].str.startswith("fewer than 2").sum())
    n_const_inc = int((inc["n_varying_covariates"] == 0).sum())

    test_entry = {
        "name": "two_stage_random_effects_meta_analysis_logit",
        "hypothesis": (
            "Across studies with identifiable within-study covariate-adjusted logit contrasts, "
            "the DerSimonian-Laird random-effects pooled cropland-vs-forest logit effect is positive."
        ),
        "effect_size": dl_all["beta"],
        "effect_size_metric": "pooled_logit_difference_cropland_vs_forest",
        "ci_low": dl_all["ci_low"],
        "ci_high": dl_all["ci_high"],
        "ci_level": 0.95,
        "p_value": dl_all["p_value"],
        "n": int(dl_all["k"]),
        "alternative": "two-sided",
        "notes": (
            f"Two-stage DerSimonian-Laird random-effects meta-analysis of within-study covariate-adjusted "
            f"OLS logit contrasts (k={dl_all['k']}/{int(df['paper_ID'].nunique())} studies: {dl_var['k']} with all 3 varying raster "
            f"covariates + {n_const_inc} single-grid-cell studies where covariates are constant within study; "
            f"excluded: {n_exc_rank} rank-deficient/collinear with is_cropland, {n_exc_small} with <2 "
            f"complete-case samples in a habitat"
            + (f" [{', '.join(sorted(exc['paper_ID'].tolist()))}]" if len(exc) else "")
            + f"). SE={dl_all['se']:.4f}, z={dl_all['z']:.3f}; "
            f"exp(beta)={math.exp(dl_all['beta']):.3f} (multiplicative change on logit-share scale); "
            f"tau2={dl_all['tau2']:.4f} (tau={dl_all['tau']:.4f}), I2={dl_all['I2']:.1f}%, "
            f"Q={dl_all['Q']:.2f} (p={dl_all['Q_p']:.4g}), 95% PI [{dl_all['pi_low']:.4f}, {dl_all['pi_high']:.4f}]. "
            f"Strict >=1-varying-covariate subset (k={dl_var['k']}): beta={dl_var['beta']:.4f} "
            f"(95% CI [{dl_var['ci_low']:.4f}, {dl_var['ci_high']:.4f}], p={dl_var['p_value']:.4g}, "
            f"tau2={dl_var['tau2']:.4f}, I2={dl_var['I2']:.1f}%)."
        ),
    }
    return test_entry, meta_df, {"dl_all": dl_all, "dl_var": dl_var}


def fit_depth_controlled_richness_lmm(df: pd.DataFrame) -> dict[str, Any]:
    sub = df.copy()
    sub["is_cropland"] = (sub["environment_type"] == "cropland").astype(np.float64)
    sub["log10_reads"] = np.log10(sub["genus_assigned_reads"].to_numpy(dtype=np.float64))
    model = smf.mixedlm(
        formula="n_pp_primary_genera ~ is_cropland + log10_reads",
        data=sub,
        groups=sub["paper_ID"],
        re_formula="~is_cropland",
        vc_formula={"coord_cluster": "0 + C(coord_cluster_id)"},
    )
    fit = model.fit(reml=True, method="lbfgs")
    fe = fit.fe_params
    se = fit.bse_fe
    ci = fit.conf_int().loc[fe.index]
    pvals = pd.Series(2.0 * stats.norm.sf(np.abs(fe / se)), index=fe.index)
    beta = float(fe["is_cropland"])
    beta_se = float(se["is_cropland"])
    beta_lo = float(ci.loc["is_cropland", 0])
    beta_hi = float(ci.loc["is_cropland", 1])
    beta_p = float(pvals["is_cropland"])
    tau2 = float(fit.cov_re.iloc[1, 1])
    b_reads = float(fe["log10_reads"])
    p_reads = float(pvals["log10_reads"])
    return {
        "name": "sensitivity_depth_controlled_richness_lmm",
        "hypothesis": (
            "Adjusting for log10(genus_assigned_reads) and study-level random intercepts and slopes "
            "(plus 0.01-deg spatial cluster random intercepts), cropland soils differ in detected "
            "primary plant_pathogen genus richness from forest soils."
        ),
        "effect_size": beta,
        "effect_size_metric": "richness_difference_genera_depth_adjusted",
        "ci_low": beta_lo,
        "ci_high": beta_hi,
        "ci_level": 0.95,
        "p_value": beta_p,
        "n": int(len(sub)),
        "alternative": "two-sided",
        "notes": (
            f"statsmodels MixedLM REML (lbfgs, converged={bool(fit.converged)}); "
            f"n_pp_primary_genera ~ is_cropland + log10(genus_assigned_reads) with random intercept+slope "
            f"by paper_ID ({int(sub['paper_ID'].nunique())} studies) and coord_cluster_id VC; SE={beta_se:.4f}, tau2_slope={tau2:.4f}; "
            f"log10_reads beta={b_reads:.3f} genera/decade (p={p_reads:.3g})."
        ),
    }


def run_spatial_matched_checks(df: pd.DataFrame) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    same_country_diffs = []
    same_country_samples = 0
    same_country_pairs = []
    multi_country_studies = 0

    within100_diffs = []
    within100_samples = 0
    nearest_dists = []

    for paper_id, grp in df.groupby("paper_ID", sort=True):
        f = grp[grp["environment_type"] == "forest"]
        c = grp[grp["environment_type"] == "cropland"]
        shared_c = sorted(set(f["country"].dropna()) & set(c["country"].dropna()))
        if len(shared_c) >= 1:
            if len(shared_c) > 1:
                multi_country_studies += 1
            f_sc = f[f["country"].isin(shared_c)]
            c_sc = c[c["country"].isin(shared_c)]
            same_country_diffs.append(
                float(c_sc["pp_primary_share"].median() - f_sc["pp_primary_share"].median())
            )
            same_country_samples += int(len(f_sc) + len(c_sc))
            for ctry in shared_c:
                fc = f[f["country"] == ctry]
                cc = c[c["country"] == ctry]
                same_country_pairs.append(
                    float(cc["pp_primary_share"].median() - fc["pp_primary_share"].median())
                )

        f_ll = f.dropna(subset=["latitude", "longitude"])
        c_ll = c.dropna(subset=["latitude", "longitude"])
        if len(f_ll) > 0 and len(c_ll) > 0:
            dmat = haversine_km_matrix(
                f_ll["latitude"].to_numpy(dtype=np.float64),
                f_ll["longitude"].to_numpy(dtype=np.float64),
                c_ll["latitude"].to_numpy(dtype=np.float64),
                c_ll["longitude"].to_numpy(dtype=np.float64),
            )
            f_min = dmat.min(axis=1)
            c_min = dmat.min(axis=0)
            nearest_dists.append(float(np.median(np.concatenate([f_min, c_min]))))
            f_ok = f_ll.iloc[np.where(f_min <= 100.0)[0]]
            c_ok = c_ll.iloc[np.where(c_min <= 100.0)[0]]
            if len(f_ok) >= 1 and len(c_ok) >= 1:
                within100_diffs.append(
                    float(c_ok["pp_primary_share"].median() - f_ok["pp_primary_share"].median())
                )
                within100_samples += int(len(f_ok) + len(c_ok))

    sc_pairs_arr = np.asarray(same_country_pairs, dtype=np.float64)
    sc_pairs_hl = hodges_lehmann(sc_pairs_arr)
    sc_pairs_p = float(stats.wilcoxon(sc_pairs_arr, alternative="two-sided", method="auto").pvalue)

    t_same_country = paired_wilcoxon_test(
        name="sensitivity_spatially_matched_same_country_wilcoxon",
        hypothesis=(
            "Restricting each study to forest and cropland samples collected in the same country "
            "(pooling shared countries within study) preserves higher cropland plant_pathogen read share."
        ),
        diffs=np.asarray(same_country_diffs, dtype=np.float64),
        metric="hodges_lehmann_pseudomedian_diff_proportion",
        seed=RANDOM_SEED + 30,
        extra_note=(
            f"Qualifying samples={same_country_samples} across {len(same_country_diffs)}/{int(df['paper_ID'].nunique())} studies "
            f"({multi_country_studies} studies span >1 shared country). Alternative study-country pair "
            f"analysis ({len(sc_pairs_arr)} pairs): HL={sc_pairs_hl:.6f}, p={sc_pairs_p:.4g}."
        ),
    )
    t_within_100km = paired_wilcoxon_test(
        name="sensitivity_spatially_matched_within_100km_wilcoxon",
        hypothesis=(
            "Restricting each study to forest and cropland samples within 100 km (haversine) of an "
            "opposite-habitat sample in the same paper_ID preserves higher cropland plant_pathogen read share."
        ),
        diffs=np.asarray(within100_diffs, dtype=np.float64),
        metric="hodges_lehmann_pseudomedian_diff_proportion",
        seed=RANDOM_SEED + 31,
        extra_note=f"Qualifying samples={within100_samples} across {len(within100_diffs)}/{int(df['paper_ID'].nunique())} studies.",
    )
    meta_info = {
        "same_country_studies": len(same_country_diffs),
        "same_country_samples": same_country_samples,
        "multi_country_studies": multi_country_studies,
        "same_country_pairs": int(len(sc_pairs_arr)),
        "within100_studies": len(within100_diffs),
        "within100_samples": within100_samples,
        "median_study_nearest_km": float(np.median(nearest_dists)),
        "iqr_study_nearest_km": (
            float(np.quantile(nearest_dists, 0.25)),
            float(np.quantile(nearest_dists, 0.75)),
        ),
    }
    return t_same_country, t_within_100km, meta_info


def fit_random_intercept_lmm(df: pd.DataFrame, eps: float = LOGIT_EPS) -> dict[str, Any]:
    """Prior random-intercept-only REML MixedLM (re_formula='1') on the same
    complete-case frame, covariates, and spatial variance component as the
    random-slope model. Used only to explain the sample-weighting gap."""
    sub = prepare_lmm_frame(df, eps=eps)
    formula = (
        "logit_pp ~ is_cropland + C(barcoding_region, Treatment(reference='ITS2')) "
        "+ z_bio1 + z_bio12 + z_ph"
    )
    model = smf.mixedlm(
        formula=formula,
        data=sub,
        groups=sub["paper_ID"],
        re_formula="1",
        vc_formula={"coord_cluster": "0 + C(coord_cluster_id)"},
    )
    fit = model.fit(reml=True, method="lbfgs")
    beta = float(fit.fe_params["is_cropland"])
    se = float(fit.bse_fe["is_cropland"])
    ci = fit.conf_int().loc["is_cropland"]
    p_val = float(2.0 * stats.norm.sf(abs(beta / se)))
    return {
        "beta": beta,
        "se": se,
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p_value": p_val,
        "converged": bool(fit.converged),
        "n_samples": int(len(sub)),
        "n_studies": int(sub["paper_ID"].nunique()),
        "n_clusters": int(sub["coord_cluster_id"].nunique()),
        "var_study_intercept": float(fit.cov_re.iloc[0, 0]),
    }


def shared_coordinate_index(df: pd.DataFrame) -> pd.MultiIndex:
    """Exact (latitude, longitude) coordinates occurring in >1 distinct paper_ID."""
    counts = (
        df.dropna(subset=["latitude", "longitude"])
        .groupby(["latitude", "longitude"])["paper_ID"]
        .nunique()
    )
    return counts[counts > 1].index


def overlapping_study_components(df: pd.DataFrame) -> dict[str, list[str]]:
    """Connected components of paper_IDs linked by >=1 shared exact coordinate.

    Returns mapping paper_ID -> sorted list of paper_IDs in its component
    (singletons map to a one-element list).
    """
    papers = sorted(df["paper_ID"].unique().tolist())
    parent = {p: p for p in papers}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            # Deterministic: attach the lexicographically larger root to the smaller.
            lo, hi = sorted([ra, rb])
            parent[hi] = lo

    coord_papers = (
        df.dropna(subset=["latitude", "longitude"])
        .groupby(["latitude", "longitude"])["paper_ID"]
        .unique()
    )
    for plist in coord_papers:
        plist = sorted(str(x) for x in plist)
        for other in plist[1:]:
            union(plist[0], other)

    comps: dict[str, list[str]] = {}
    for p in papers:
        comps.setdefault(find(p), []).append(p)
    return {p: sorted(comps[find(p)]) for p in papers}


def habitat_median_diffs(
    df: pd.DataFrame, group_col: str, value_col: str = "pp_primary_share"
) -> tuple[pd.DataFrame, np.ndarray]:
    rows = []
    for gid, grp in df.groupby(group_col, sort=True):
        f = grp.loc[grp["environment_type"] == "forest", value_col].dropna()
        c = grp.loc[grp["environment_type"] == "cropland", value_col].dropna()
        if len(f) == 0 or len(c) == 0:
            continue
        rows.append(
            {
                group_col: gid,
                "n_forest": int(len(f)),
                "n_cropland": int(len(c)),
                "diff": float(c.median() - f.median()),
            }
        )
    out = pd.DataFrame(rows, columns=[group_col, "n_forest", "n_cropland", "diff"])
    return out, out["diff"].to_numpy(dtype=np.float64)


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze hyphae-2026-0001 platinum input")
    parser.add_argument(
        "--in-dir",
        type=Path,
        default=Path("nodes/hyphae-2026-0001/data/input"),
        help="Directory holding platinum parquet inputs",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("nodes/hyphae-2026-0001/data/output"),
        help="Directory to write derived outputs and stats.json",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    samples = pd.read_parquet(args.in_dir / "paired_forest_cropland_samples.parquet")
    genera = pd.read_parquet(args.in_dir / "paired_pathogen_genera.parquet")
    filtering = pd.read_parquet(args.in_dir / "cohort_filtering_summary.parquet")

    study_df = build_study_table(samples)
    study_df.to_parquet(args.out_dir / "study_paired_contrasts.parquet", index=False)

    cohort_meta = build_study_cohort_metadata(samples)
    cohort_meta.to_csv(args.out_dir / "study_cohort_metadata.csv", index=False)

    tests: list[dict[str, Any]] = []

    # 1. Primary paired Wilcoxon + parametric logit t-test
    tests.append(
        paired_wilcoxon_test(
            name="paired_wilcoxon_primary_share",
            hypothesis=(
                "Within GlobalFungi 6 paired studies, cropland soils have a higher study-median "
                "primary plant_pathogen share of genus-assigned fungal ITS reads than forest soils."
            ),
            diffs=study_df["diff_pp_primary"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED,
        )
    )
    tests.append(
        paired_ttest_logit(
            name="paired_ttest_logit_study_medians",
            hypothesis=(
                "Within GlobalFungi 6 paired studies, cropland soils have a higher logit-transformed "
                "study-median primary plant_pathogen read share than forest soils."
            ),
            crop_vals=study_df["cropland_median_pp_primary"].to_numpy(),
            forest_vals=study_df["forest_median_pp_primary"].to_numpy(),
            eps=LOGIT_EPS,
        )
    )

    # 2. Random-slope hierarchical LMM + Two-stage random-effects meta-analysis
    lmm_test, fe_table, lmm_diag = fit_random_slope_lmm(samples, eps=LOGIT_EPS)
    fe_table.to_csv(args.out_dir / "mixed_model_fixed_effects.csv", index=False)
    tests.append(lmm_test)

    meta_test, meta_studies_df, meta_info = run_two_stage_meta(samples, eps=LOGIT_EPS)
    meta_studies_df.to_csv(args.out_dir / "two_stage_meta_studies.csv", index=False)
    tests.append(meta_test)

    # 3. Minimum >= 5 samples per habitat
    min5 = study_df[(study_df["n_forest"] >= 5) & (study_df["n_cropland"] >= 5)]
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_min5_per_habitat_wilcoxon",
            hypothesis=(
                "Cropland > forest primary plant_pathogen share holds when restricting to studies "
                "with >=5 forest and >=5 cropland samples."
            ),
            diffs=min5["diff_pp_primary"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 1,
        )
    )
    tests.append(
        paired_ttest_logit(
            name="sensitivity_min5_per_habitat_ttest_logit",
            hypothesis=(
                "Parametric logit paired t-test holds when restricting to studies with >=5 forest "
                "and >=5 cropland samples."
            ),
            crop_vals=min5["cropland_median_pp_primary"].to_numpy(),
            forest_vals=min5["forest_median_pp_primary"].to_numpy(),
            eps=LOGIT_EPS,
        )
    )

    # 4. Barcoding region strata + formal heterogeneity & interaction tests
    region_groups_diff = []
    region_groups_logit = []
    for idx, region in enumerate(["ITS1", "ITS2", "ITSboth"]):
        sub_r = study_df[study_df["barcoding_region"] == region]
        region_groups_diff.append(sub_r["diff_pp_primary"].to_numpy(dtype=np.float64))
        region_groups_logit.append(sub_r["diff_logit_pp_primary"].to_numpy(dtype=np.float64))
        tests.append(
            paired_wilcoxon_test(
                name=f"sensitivity_region_{region}_wilcoxon",
                hypothesis=(
                    f"Within {region} paired studies, cropland soils have a higher study-median "
                    "primary plant_pathogen read share than forest soils."
                ),
                diffs=sub_r["diff_pp_primary"].to_numpy(),
                metric="hodges_lehmann_pseudomedian_diff_proportion",
                seed=RANDOM_SEED + 10 + idx,
                extra_note=(
                    f"Stratum {region}: {len(sub_r)} studies, "
                    f"{int(sub_r['n_total'].sum())} samples "
                    f"({int(sub_r['n_forest'].sum())} forest, {int(sub_r['n_cropland'].sum())} cropland)."
                ),
            )
        )

    kw_stat, kw_p = stats.kruskal(*region_groups_diff)
    kw_eps2 = float((kw_stat - 2.0) / (len(study_df) - 3.0))
    anova_f, anova_p = stats.f_oneway(*region_groups_logit)
    ols_reg = smf.ols(
        "diff_logit_pp_primary ~ C(barcoding_region, Treatment(reference='ITS2'))",
        data=study_df,
    ).fit()
    wls_weights = 1.0 / (1.0 / study_df["n_forest"] + 1.0 / study_df["n_cropland"])
    wls_reg = smf.wls(
        "diff_logit_pp_primary ~ C(barcoding_region, Treatment(reference='ITS2'))",
        data=study_df,
        weights=wls_weights,
    ).fit()
    lmm_int = fit_lmm_marker_interaction(samples, eps=LOGIT_EPS)

    tests.append(
        {
            "name": "marker_heterogeneity_kruskal_wallis",
            "hypothesis": (
                "Study-level cropland-minus-forest primary plant_pathogen read-share differences "
                "vary across ITS barcoding regions (ITS1, ITS2, ITSboth)."
            ),
            "effect_size": float(kw_stat),
            "effect_size_metric": "kruskal_wallis_H_statistic",
            "ci_low": float(kw_stat),
            "ci_high": float(kw_stat),
            "ci_level": 0.95,
            "p_value": float(kw_p),
            "n": int(len(study_df)),
            "alternative": "two-sided",
            "notes": (
                f"Kruskal-Wallis H={kw_stat:.4f} (df=2, p={kw_p:.4g}, epsilon2={kw_eps2:.4f}) on {len(study_df)} "
                f"study-level share diffs. Study-level logit contrast ANOVA F(2,{len(study_df) - 3})={anova_f:.4f} "
                f"(p={anova_p:.4g}, OLS R2={float(ols_reg.rsquared):.4f}); "
                f"effective-N WLS F(2,{len(study_df) - 3})={float(wls_reg.fvalue):.4f} (p={float(wls_reg.f_pvalue):.4g}, "
                f"R2={float(wls_reg.rsquared):.4f}). {lmm_int['note']}"
            ),
        }
    )

    # 5. Denominator & guild sensitivities (incl. ECM dilution falsification)
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_all_fungal_denominator_wilcoxon",
            hypothesis=(
                "Paired cropland > forest difference holds when denominator includes "
                "all_other_fungal_sequences."
            ),
            diffs=study_df["diff_pp_all_fungal"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 21,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_broad_guild_wilcoxon",
            hypothesis=(
                "Paired cropland > forest difference persists under broad guild definition "
                "(primary_lifestyle == plant_pathogen OR Secondary_lifestyle == plant_pathogen)."
            ),
            diffs=study_df["diff_pp_broad"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 22,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="falsification_non_ecm_denominator_wilcoxon",
            hypothesis=(
                "After removing ectomycorrhizal (ECM) fungal reads from the genus-assigned denominator, "
                "cropland soils still have a higher study-median primary plant_pathogen share than forest soils."
            ),
            diffs=study_df["diff_pp_non_ecm"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 26,
            extra_note=(
                f"Zero non-ECM-read samples={int((samples['genus_assigned_non_ecm_reads'] == 0).sum())}/"
                f"{len(samples)}."
            ),
        )
    )
    tests.append(
        paired_ttest_logit(
            name="falsification_non_ecm_denominator_ttest_logit",
            hypothesis=(
                "Parametric logit paired t-test on non-ECM-denominator primary plant_pathogen share "
                f"remains positive across the {len(study_df)} paired studies."
            ),
            crop_vals=study_df["cropland_median_pp_non_ecm"].to_numpy(),
            forest_vals=study_df["forest_median_pp_non_ecm"].to_numpy(),
            eps=LOGIT_EPS,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="falsification_pathogen_to_saprotroph_log_ratio_wilcoxon",
            hypothesis=(
                "The study-median log-ratio of primary plant_pathogen reads to saprotroph reads "
                "ln((pp+0.5)/(sap+0.5)) is higher in cropland than forest soils, ruling out ECM dilution."
            ),
            diffs=study_df["diff_pp_sap_logratio"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_log_ratio",
            seed=RANDOM_SEED + 27,
        )
    )
    tests.append(
        paired_ttest_diffs(
            name="falsification_pathogen_to_saprotroph_log_ratio_ttest",
            hypothesis=(
                "Parametric paired t-test on study-median ln((pp+0.5)/(sap+0.5)) log-ratio is positive "
                f"across the {len(study_df)} paired studies."
            ),
            diffs=study_df["diff_pp_sap_logratio"].to_numpy(),
            metric="mean_paired_log_ratio_diff",
            include_exp_mult=True,
        )
    )

    # 6. Sequencing depth, raw & depth-controlled richness, genus proportion
    tests.append(
        paired_wilcoxon_test(
            name="diagnostic_sequencing_depth_wilcoxon",
            hypothesis=(
                "Within paired studies, sequencing depth (study-median genus_assigned_reads) differs "
                "between cropland and forest soils."
            ),
            diffs=study_df["diff_depth"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_reads",
            seed=RANDOM_SEED + 28,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_pathogen_genus_richness_wilcoxon",
            hypothesis=(
                "Cropland soils have higher unrarefied study-median richness of detected primary "
                "plant_pathogen genera than forest soils within paired studies."
            ),
            diffs=study_df["diff_pp_richness"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_genera",
            seed=RANDOM_SEED + 23,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_rarefied_pathogen_richness_1000_wilcoxon",
            hypothesis=(
                "After hypergeometric rarefaction to 1,000 genus-assigned reads per sample, cropland "
                "soils have higher study-median primary plant_pathogen genus richness than forest soils."
            ),
            diffs=study_df["diff_rare_pp_richness_1000"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_genera",
            seed=RANDOM_SEED + 29,
            extra_note="Hypergeometric rarefaction without replacement to 1,000 reads (seed=20260001).",
        )
    )
    tests.append(fit_depth_controlled_richness_lmm(samples))
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_pathogen_genus_proportion_wilcoxon",
            hypothesis=(
                "Cropland soils have a higher proportion of detected genera classified as primary "
                "plant_pathogen than forest soils."
            ),
            diffs=study_df["diff_pp_genus_prop"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            seed=RANDOM_SEED + 24,
        )
    )

    # 7. Leave-one-genus-out (LOGO) & top-5 study-level genus Wilcoxon tests
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_logo_excl_fusarium_wilcoxon",
            hypothesis=(
                "Excluding Fusarium reads from primary plant_pathogen share preserves the positive "
                f"{len(study_df)}-study cropland-vs-forest contrast."
            ),
            diffs=study_df["diff_logo_excl_fusarium"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 40,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_logo_excl_alternaria_wilcoxon",
            hypothesis=(
                "Excluding Alternaria reads from primary plant_pathogen share preserves the positive "
                f"{len(study_df)}-study cropland-vs-forest contrast."
            ),
            diffs=study_df["diff_logo_excl_alternaria"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 41,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_logo_excl_fusarium_and_alternaria_wilcoxon",
            hypothesis=(
                "Excluding both Fusarium and Alternaria reads from primary plant_pathogen share "
                f"preserves the positive {len(study_df)}-study cropland-vs-forest contrast."
            ),
            diffs=study_df["diff_logo_excl_fusarium_alternaria"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 42,
        )
    )

    top5_stats_rows = {}
    for idx, g in enumerate(TOP5_GENERA):
        t_g = paired_wilcoxon_test(
            name=f"genus_paired_wilcoxon_{g.lower()}",
            hypothesis=(
                f"Within paired studies, cropland soils differ from forest soils in study-median "
                f"{g} read share."
            ),
            diffs=study_df[f"diff_genus_{g.lower()}_share"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 50 + idx,
        )
        tests.append(t_g)
        top5_stats_rows[g] = t_g

    # 8. Spatially matched paired sensitivities (same country & <= 100 km)
    t_same_country, t_within_100km, spatial_info = run_spatial_matched_checks(samples)
    tests.append(t_same_country)
    tests.append(t_within_100km)

    # 9. Equal-depth rarefaction of the PRIMARY outcome (1,000 genus-assigned reads)
    rare_ok = study_df[
        (study_df["n_forest_rarefied_1000"] >= 1) & (study_df["n_cropland_rarefied_1000"] >= 1)
    ]
    n_rare_samples = int(samples["rarefied_pp_primary_share_1000"].notna().sum())
    n_rare_missing = int(samples["rarefied_pp_primary_share_1000"].isna().sum())
    rare_note = (
        f"rarefied_pp_primary_share_1000 = primary plant_pathogen reads in the hypergeometric "
        f"rarefied draw to 1,000 genus-assigned reads / 1,000 (same draw and seed as "
        f"rarefied_pp_primary_richness_1000); {n_rare_samples}/{len(samples)} samples rarefied, "
        f"{n_rare_missing} samples with <1,000 genus-assigned reads excluded (NaN); "
        f"{len(rare_ok)} studies retain >=1 rarefied forest and >=1 rarefied cropland sample "
        f"({int(rare_ok['n_forest_rarefied_1000'].sum())} forest, "
        f"{int(rare_ok['n_cropland_rarefied_1000'].sum())} cropland samples); study medians."
    )
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_rarefied_primary_share_1000_wilcoxon",
            hypothesis=(
                "After equal-depth hypergeometric rarefaction to 1,000 genus-assigned reads per sample, "
                "cropland soils have a higher study-median primary plant_pathogen read share than forest soils."
            ),
            diffs=rare_ok["diff_rare_pp_share_1000"].to_numpy(),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 60,
            extra_note=rare_note,
        )
    )
    tests.append(
        paired_ttest_logit(
            name="sensitivity_rarefied_primary_share_1000_ttest_logit",
            hypothesis=(
                "After equal-depth hypergeometric rarefaction to 1,000 genus-assigned reads per sample, "
                "cropland soils have a higher logit-transformed study-median primary plant_pathogen read "
                "share than forest soils."
            ),
            crop_vals=rare_ok["cropland_median_rare_pp_share_1000"].to_numpy(),
            forest_vals=rare_ok["forest_median_rare_pp_share_1000"].to_numpy(),
            eps=LOGIT_EPS,
            extra_note=rare_note,
        )
    )

    # 10. Cross-study site-overlap sensitivities (exact coordinates shared across paper_IDs)
    shared_idx_t = shared_coordinate_index(samples)
    n_shared_coords_t = int(len(shared_idx_t))
    on_shared = pd.Series(
        pd.MultiIndex.from_frame(samples[["latitude", "longitude"]]).isin(shared_idx_t),
        index=samples.index,
    )
    dedup = samples[~on_shared]
    dedup_tbl, dedup_diffs = habitat_median_diffs(dedup, "paper_ID")
    excl_total = int(on_shared.sum())
    excl_forest = int((on_shared & (samples["environment_type"] == "forest")).sum())
    excl_crop = int((on_shared & (samples["environment_type"] == "cropland")).sum())
    dropped_studies_dedup = sorted(set(study_df["paper_ID"]) - set(dedup_tbl["paper_ID"]))
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_coord_dedup_across_papers_wilcoxon",
            hypothesis=(
                "After excluding every sample located on an exact (latitude, longitude) coordinate "
                "shared by more than one paper_ID, cropland soils have a higher study-median primary "
                "plant_pathogen read share than forest soils."
            ),
            diffs=dedup_diffs,
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 61,
            extra_note=(
                f"{n_shared_coords_t} exact coordinates shared across distinct paper_IDs; excluded "
                f"{excl_total} samples ({excl_forest} forest, {excl_crop} cropland); retained "
                f"{len(dedup)} samples ({int(dedup_tbl['n_forest'].sum())} forest, "
                f"{int(dedup_tbl['n_cropland'].sum())} cropland in qualifying studies); "
                f"{len(dedup_tbl)}/{len(study_df)} studies retain >=1 forest and >=1 cropland sample"
                + (f" (dropped: {', '.join(dropped_studies_dedup)})" if dropped_studies_dedup else "")
                + "."
            ),
        )
    )

    comp_map = overlapping_study_components(samples)
    merged = samples.copy()
    merged["overlap_cluster"] = merged["paper_ID"].map(lambda p: "+".join(comp_map[p]))
    clus_tbl, clus_diffs = habitat_median_diffs(merged, "overlap_cluster")
    multi_clusters = sorted(
        {"+".join(v) for v in comp_map.values() if len(v) > 1}
    )
    multi_desc = "; ".join(
        f"{{{c.replace('+', ', ')}}} ({int((merged['overlap_cluster'] == c).sum())} samples: "
        f"{int(((merged['overlap_cluster'] == c) & (merged['environment_type'] == 'forest')).sum())} forest, "
        f"{int(((merged['overlap_cluster'] == c) & (merged['environment_type'] == 'cropland')).sum())} cropland)"
        for c in multi_clusters
    ) or "none"
    n_clusters_total = int(merged["overlap_cluster"].nunique())
    dropped_clusters = sorted(set(merged["overlap_cluster"]) - set(clus_tbl["overlap_cluster"]))
    tests.append(
        paired_wilcoxon_test(
            name="sensitivity_merged_overlapping_study_clusters_wilcoxon",
            hypothesis=(
                "When paper_IDs linked by shared exact (latitude, longitude) coordinates are merged into "
                "independent study clusters, cropland soils have a higher cluster-median primary "
                "plant_pathogen read share than forest soils."
            ),
            diffs=clus_diffs,
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 62,
            extra_note=(
                f"Connected components of paper_IDs joined by >=1 shared exact coordinate: "
                f"{len(study_df)} studies -> {n_clusters_total} clusters, of which {len(clus_tbl)} have "
                f">=1 forest and >=1 cropland sample"
                + (f" (dropped: {', '.join(dropped_clusters)})" if dropped_clusters else "")
                + f"; {int(clus_tbl['n_forest'].sum())} forest and {int(clus_tbl['n_cropland'].sum())} "
                f"cropland samples in qualifying clusters. Merged multi-study clusters: {multi_desc}. "
                f"Cluster medians pool all samples of the component's studies within each habitat."
            ),
        )
    )

    # Note: Redundant 0-read Caudospora test is intentionally EXCLUDED from tests
    # and the BH-FDR family (0 reads in paired cohort; logged in diagnostics below).

    qvals = bh_fdr([t["p_value"] for t in tests])
    for t, q in zip(tests, qvals):
        t["notes"] = f"{t['notes']} BH-FDR q={q:.6g} (across {len(tests)} tests)."

    # Leave-one-study-out (LOSO) influence analysis (with full tie listing)
    loso_rows = []
    for drop_pid in study_df["paper_ID"]:
        sub_l = study_df[study_df["paper_ID"] != drop_pid]
        d = sub_l["diff_pp_primary"].to_numpy()
        hl = hodges_lehmann(d)
        w_res = stats.wilcoxon(d, alternative="two-sided", zero_method="wilcox", method="auto")
        loso_rows.append(
            {
                "dropped_paper_ID": drop_pid,
                "n_studies": int(len(sub_l)),
                "hl_pseudomedian": hl,
                "wilcoxon_W": float(w_res.statistic),
                "p_value": float(w_res.pvalue),
            }
        )
    loso_df = pd.DataFrame(loso_rows)
    loso_df.to_csv(args.out_dir / "loso_influence.csv", index=False)

    min_hl = float(loso_df["hl_pseudomedian"].min())
    max_hl = float(loso_df["hl_pseudomedian"].max())
    max_p = float(loso_df["p_value"].max())
    min_hl_tied = sorted(
        loso_df.loc[np.isclose(loso_df["hl_pseudomedian"], min_hl, atol=1e-12), "dropped_paper_ID"].tolist()
    )
    max_hl_tied = sorted(
        loso_df.loc[np.isclose(loso_df["hl_pseudomedian"], max_hl, atol=1e-12), "dropped_paper_ID"].tolist()
    )
    max_p_tied = sorted(
        loso_df.loc[np.isclose(loso_df["p_value"], max_p, atol=1e-12), "dropped_paper_ID"].tolist()
    )
    lab_row = loso_df[loso_df["dropped_paper_ID"] == "Labouyrie_2023_BBS"].iloc[0]

    top_gen = genera[genera["guild_category"] == "primary_plant_pathogen"].head(25).copy()
    top_gen["study_wilcoxon_hl_diff"] = top_gen["genus"].map(
        lambda g: top5_stats_rows[g]["effect_size"] if g in top5_stats_rows else np.nan
    )
    top_gen["study_wilcoxon_p"] = top_gen["genus"].map(
        lambda g: top5_stats_rows[g]["p_value"] if g in top5_stats_rows else np.nan
    )
    top_gen.to_csv(args.out_dir / "top_pathogen_genera.csv", index=False)

    # Sample-weighting explanation (random-intercept-only LMM refitted dynamically)
    ri_lmm = fit_random_intercept_lmm(samples, eps=LOGIT_EPS)
    n_studies_all = int(len(study_df))
    unweighted_logit = float(study_df["diff_logit_pp_primary"].mean())
    weighted_logit_n = float(
        np.average(study_df["diff_logit_pp_primary"], weights=study_df["n_total"])
    )
    eff_n = 1.0 / (1.0 / study_df["n_forest"] + 1.0 / study_df["n_cropland"])
    weighted_logit_effn = float(np.average(study_df["diff_logit_pp_primary"], weights=eff_n))
    itsboth_samples = int(study_df.loc[study_df["barcoding_region"] == "ITSboth", "n_total"].sum())
    itsboth_mean_logit = float(
        study_df.loc[study_df["barcoding_region"] == "ITSboth", "diff_logit_pp_primary"].mean()
    )
    non_itsboth_mean_logit = float(
        study_df.loc[study_df["barcoding_region"] != "ITSboth", "diff_logit_pp_primary"].mean()
    )
    top3_studies = study_df.nlargest(3, "n_total")
    top3_desc = "; ".join(
        f"{r['paper_ID']} ({r['barcoding_region']}, n={int(r['n_total'])}, diff_logit={r['diff_logit_pp_primary']:+.3f})"
        for _, r in top3_studies.iterrows()
    )

    # LOGIT_EPS sensitivity across {1e-5, 1e-4, 1e-3}
    zero_all = int((samples["pp_primary_reads"] == 0).sum())
    zero_forest = int(((samples["pp_primary_reads"] == 0) & (samples["environment_type"] == "forest")).sum())
    zero_crop = int(((samples["pp_primary_reads"] == 0) & (samples["environment_type"] == "cropland")).sum())
    eps_notes = []
    for eps_val in LOGIT_EPS_GRID:
        tt_e = paired_ttest_logit(
            name="tmp",
            hypothesis="tmp",
            crop_vals=study_df["cropland_median_pp_primary"].to_numpy(),
            forest_vals=study_df["forest_median_pp_primary"].to_numpy(),
            eps=eps_val,
        )
        _, _, lmm_e = fit_random_slope_lmm(samples, eps=eps_val)
        eps_notes.append(
            f"eps={eps_val:g}: study_ttest={tt_e['effect_size']:.4f} (p={tt_e['p_value']:.4g}), "
            f"rsLMM={lmm_e['beta']:.4f} (SE={lmm_e['se']:.4f}, p={lmm_e['p_value']:.4g}, "
            f"tau2={lmm_e['tau2_slope']:.4f}, conv={lmm_e['converged']})"
        )

    # Within-study paired differences in covariates
    cov_diff_notes = []
    for col, label in [
        ("diff_bio1_c", "bio1_C"),
        ("diff_bio12_mm", "bio12_mm"),
        ("diff_soilgrids_ph", "soilgrids_pH"),
    ]:
        arr = study_df[col].dropna().to_numpy(dtype=np.float64)
        w_c = stats.wilcoxon(arr, alternative="two-sided", method="auto") if not np.all(arr == 0) else None
        cov_diff_notes.append(
            f"{label} (n={len(arr)}): HL={hodges_lehmann(arr):+.3f}, "
            f"median={float(np.median(arr)):+.3f}, p={float(w_c.pvalue) if w_c else 1.0:.4g}"
        )

    n_soil_only_studies = int(
        ((cohort_meta["n_soil_forest"] > 0) & (cohort_meta["n_soil_cropland"] > 0)
         & (cohort_meta["n_topsoil_forest"] == 0) & (cohort_meta["n_topsoil_cropland"] == 0)).sum()
    )
    n_topsoil_studies = int(
        ((cohort_meta["n_topsoil_forest"] > 0) & (cohort_meta["n_topsoil_cropland"] > 0)).sum()
    )
    n_const_stype = int(cohort_meta["sample_type_constant_within_study"].sum())
    n_const_plat = int(cohort_meta["platform_constant_within_study"].sum())

    shared_sids = int((samples.groupby("sample_ID")["paper_ID"].nunique() > 1).sum())
    coord_paper_counts = (
        samples.dropna(subset=["latitude", "longitude"])
        .groupby(["latitude", "longitude"])["paper_ID"]
        .nunique()
    )
    shared_coords_idx = coord_paper_counts[coord_paper_counts > 1].index
    n_shared_coords = int(len(shared_coords_idx))
    pair_counts: dict[str, int] = {}
    if n_shared_coords > 0:
        shared_sub = samples.set_index(["latitude", "longitude"]).loc[shared_coords_idx].reset_index()
        for (_, _), g_ll in shared_sub.groupby(["latitude", "longitude"]):
            key = " & ".join(sorted(g_ll["paper_ID"].unique().tolist()))
            pair_counts[key] = pair_counts.get(key, 0) + 1
    pair_summary = "; ".join(f"{k}: {v} coords" for k, v in sorted(pair_counts.items(), key=lambda x: -x[1]))

    max_regions_per_study = int(study_df["n_barcoding_regions"].max())
    region_parts = []
    all_regions_pos = True
    for rname in ["ITS1", "ITS2", "ITSboth"]:
        sub_r = study_df[study_df["barcoding_region"] == rname]
        hl_r = hodges_lehmann(sub_r["diff_pp_primary"].to_numpy())
        p_r = float(stats.wilcoxon(sub_r["diff_pp_primary"].to_numpy(), alternative="two-sided", method="auto").pvalue)
        pos_r = int((sub_r["diff_pp_primary"] > 0).sum())
        if hl_r <= 0:
            all_regions_pos = False
        region_parts.append(
            f"{rname}: n={len(sub_r)} studies ({int(sub_r['n_total'].sum())} samples), "
            f"HL={hl_r:+.4f}, pos={pos_r}/{len(sub_r)}, p={p_r:.4g}"
        )

    cont_summary = (
        samples.groupby("continent", dropna=False)
        .agg(studies=("paper_ID", "nunique"), samples=("sample_ID", "count"))
        .reset_index()
        .sort_values("continent")
    )
    geo_parts = [
        f"{row['continent']}: {int(row['studies'])} studies ({int(row['samples'])} samples)"
        for _, row in cont_summary.iterrows()
    ]

    diacritic_row = filtering[filtering["stage"] == "diacritic_folded_matches"].iloc[0]
    unpaired_all = filtering[filtering["stage"] == "qualifying_unpaired_all"].iloc[0]
    unpaired_f = filtering[filtering["stage"] == "qualifying_unpaired_forest"].iloc[0]
    unpaired_c = filtering[filtering["stage"] == "qualifying_unpaired_cropland"].iloc[0]
    sap_row = filtering[filtering["stage"] == "saprotroph_primary_lifestyles"].iloc[0]

    diagnostics = [
        {
            "name": "paired_cohort_size",
            "passed": bool(len(study_df) >= 20),
            "value": int(len(study_df)),
            "detail": (
                f"{len(study_df)} paired studies ({len(samples)} samples: "
                f"{int((samples['environment_type'] == 'forest').sum())} forest, "
                f"{int((samples['environment_type'] == 'cropland').sum())} cropland); "
                f"unpaired qualifying context: {int(unpaired_all['samples'])} samples "
                f"({int(unpaired_f['samples'])} forest in {int(unpaired_f['studies'])} studies, "
                f"{int(unpaired_c['samples'])} cropland in {int(unpaired_c['studies'])} studies)."
            ),
        },
        {
            "name": "loso_influence_stability",
            "passed": bool(min_hl > 0 and max_p < 0.05),
            "value": max_p,
            "detail": (
                f"Leave-one-study-out across all {len(study_df)} paired studies: HL pseudomedian range "
                f"[{min_hl:.6f}, {max_hl:.6f}]; min_hl={min_hl:.6f} tied across {len(min_hl_tied)} "
                f"studies ({', '.join(min_hl_tied)}); max_hl={max_hl:.6f} ({', '.join(max_hl_tied)}); "
                f"max p-value={max_p:.8f} tied across {len(max_p_tied)} studies "
                f"({', '.join(max_p_tied)}). Exact Labouyrie_2023_BBS LOSO row: "
                f"hl={float(lab_row['hl_pseudomedian']):.6f}, W={float(lab_row['wilcoxon_W']):.1f}, "
                f"p={float(lab_row['p_value']):.8f}."
            ),
        },
        {
            "name": "mixed_model_convergence_and_clustering",
            "passed": bool(lmm_diag["converged"]),
            "value": round(lmm_diag["tau_slope"], 4),
            "detail": (
                f"Random-slope REML MixedLM (re_formula='~is_cropland', vc_formula=coord_cluster_id) "
                f"converged={lmm_diag['converged']} on {lmm_diag['n_samples']} complete-case samples "
                f"({lmm_diag['n_dropped_missing_cov']} dropped for missing CHELSA/SoilGrids covariates) "
                f"in {lmm_diag['n_studies']} studies and {lmm_diag['n_clusters']} 0.01-deg clusters. "
                f"beta={lmm_diag['beta']:.4f} (SE={lmm_diag['se']:.4f}, p={lmm_diag['p_value']:.4g}, "
                f"exp(beta)={lmm_diag['exp_beta']:.3f} on logit-share scale), "
                f"tau2_slope={lmm_diag['tau2_slope']:.4f} (tau={lmm_diag['tau_slope']:.4f}, "
                f"95% PI [{lmm_diag['pi_low']:.4f}, {lmm_diag['pi_high']:.4f}]), "
                f"residual skew={lmm_diag['resid_skew']:.3f}, "
                f"excess_kurtosis={lmm_diag['resid_excess_kurtosis']:.3f}."
            ),
        },
        {
            "name": "sample_weighting_gap_explanation",
            "passed": bool(ri_lmm["converged"]),
            "value": ri_lmm["beta"],
            "detail": (
                f"Why the prior random-intercept-only LMM ({ri_lmm['beta']:+.4f}) exceeded the unweighted "
                f"{n_studies_all}-study "
                f"logit contrast ({unweighted_logit:+.4f}): sample-size weighting heavily favors large "
                f"ITSboth studies ({itsboth_samples}/{len(samples)} = {100.0*itsboth_samples/len(samples):.1f}% "
                f"of samples; ITSboth mean study logit diff={itsboth_mean_logit:+.4f} vs ITS1/ITS2 "
                f"mean={non_itsboth_mean_logit:+.4f}). Study-level logit contrast weighted by total N="
                f"{weighted_logit_n:+.4f} and by effective N={weighted_logit_effn:+.4f}. Top 3 largest "
                f"studies: {top3_desc}. Adding a by-study random slope reduces the sample-level LMM "
                f"estimate to {lmm_diag['beta']:+.4f} (SE={lmm_diag['se']:.4f}, p={lmm_diag['p_value']:.4g}), "
                f"closely matching the unweighted study-level contrast ({unweighted_logit:+.4f}) and "
                f"two-stage meta-analysis ({meta_info['dl_all']['beta']:+.4f}). Random-intercept-only "
                f"REML MixedLM refitted here (re_formula='1', same complete-case n={ri_lmm['n_samples']} "
                f"dataset, {ri_lmm['n_studies']} studies, {ri_lmm['n_clusters']} coordinate clusters, "
                f"standardized covariates z_bio1/z_bio12/z_ph, barcoding_region, "
                f"vc_formula={{'coord_cluster': '0 + C(coord_cluster_id)'}}): beta={ri_lmm['beta']:.6f}, "
                f"SE={ri_lmm['se']:.6f}, 95% CI [{ri_lmm['ci_low']:.6f}, {ri_lmm['ci_high']:.6f}], "
                f"p={ri_lmm['p_value']:.6g}, converged={ri_lmm['converged']}, "
                f"study-intercept variance={ri_lmm['var_study_intercept']:.4f}."
            ),
        },
        {
            "name": "barcoding_region_consistency",
            "passed": bool(max_regions_per_study == 1 and all_regions_pos),
            "value": max_regions_per_study,
            "detail": (
                f"Dynamically computed: max_regions_per_study={max_regions_per_study} "
                f"({'every paired study uses a single barcoding region' if max_regions_per_study == 1 else 'multi-region studies present'}). "
                f"Strata: {'; '.join(region_parts)}. "
                f"Formal heterogeneity: Kruskal-Wallis H={kw_stat:.4f} (p={kw_p:.4g}); "
                f"logit ANOVA F(2,{len(study_df) - 3})={anova_f:.4f} (p={anova_p:.4g}); "
                f"WLS meta-regression F(2,{len(study_df) - 3})={float(wls_reg.fvalue):.4f} (p={float(wls_reg.f_pvalue):.4g}); "
                f"random-slope LMM interaction joint Wald chi2({lmm_int['df']})={lmm_int['chi2']:.4f} "
                f"(p={lmm_int['p_value']:.4g})."
            ),
        },
        {
            "name": "logit_eps_and_zero_share_sensitivity",
            "passed": True,
            "value": zero_all,
            "detail": (
                f"Zero primary plant_pathogen read samples: {zero_all}/{len(samples)} "
                f"({100.0*zero_all/len(samples):.2f}%) overall — forest {zero_forest}/"
                f"{int((samples['environment_type']=='forest').sum())} "
                f"({100.0*zero_forest/int((samples['environment_type']=='forest').sum()):.2f}%), "
                f"cropland {zero_crop}/{int((samples['environment_type']=='cropland').sum())} "
                f"({100.0*zero_crop/int((samples['environment_type']=='cropland').sum()):.2f}%). "
                f"LOGIT_EPS sensitivity: {'; '.join(eps_notes)}."
            ),
        },
        {
            "name": "ecm_and_saprotroph_guild_definitions",
            "passed": bool((samples["genus_assigned_non_ecm_reads"] == 0).sum() == 0),
            "value": int((samples["genus_assigned_non_ecm_reads"] == 0).sum()),
            "detail": (
                f"ECM defined as FungalTraits primary_lifestyle == 'ectomycorrhizal'; "
                f"samples with 0 non-ECM genus-assigned reads: "
                f"{int((samples['genus_assigned_non_ecm_reads'] == 0).sum())}/{len(samples)}. "
                f"Median ECM share: forest={float((samples.loc[samples['environment_type']=='forest','ecm_reads']/samples.loc[samples['environment_type']=='forest','genus_assigned_reads']).median()):.4f}, "
                f"cropland={float((samples.loc[samples['environment_type']=='cropland','ecm_reads']/samples.loc[samples['environment_type']=='cropland','genus_assigned_reads']).median()):.4f}. "
                f"Saprotroph defined as all {int(sap_row['studies'])} FungalTraits primary_lifestyle values "
                f"ending in 'saprotroph' ({sap_row['note']}; {int(sap_row['samples'])} canonical genera)."
            ),
        },
        {
            "name": "spatial_climate_protocol_matching",
            "passed": True,
            "value": round(spatial_info["median_study_nearest_km"], 2),
            "detail": (
                f"Within-study habitat overlap: same_continent_pair={int(cohort_meta['same_continent_pair'].sum())}/{len(study_df)}, "
                f"same_country_pair={spatial_info['same_country_studies']}/{len(study_df)} "
                f"({spatial_info['multi_country_studies']} multi-shared-country studies; "
                f"{spatial_info['same_country_pairs']} study-country pairs), "
                f"within_100km={spatial_info['within100_studies']}/{len(study_df)} ({spatial_info['within100_samples']} samples). "
                f"Median study-level nearest opposite-habitat distance={spatial_info['median_study_nearest_km']:.2f} km "
                f"(IQR [{spatial_info['iqr_study_nearest_km'][0]:.2f}, {spatial_info['iqr_study_nearest_km'][1]:.2f}] km). "
                f"Paired within-study covariate diffs (cropland-forest): {'; '.join(cov_diff_notes)}. "
                f"Protocol constancy: platform_constant_within_study={n_const_plat}/{len(study_df)}, "
                f"sample_type_constant_within_study={n_const_stype}/{len(study_df)} "
                f"(soil-only studies={n_soil_only_studies}/{len(study_df)}, topsoil studies={n_topsoil_studies}/{len(study_df)}; "
                f"{int((samples['sample_type'] == 'topsoil').sum())} topsoil samples occur in the "
                f"{len(study_df)} paired studies"
                + (", so soil-only and same-sample-type sensitivities are identical to the primary "
                   f"{len(study_df)}-study Wilcoxon" if int((samples['sample_type'] == 'topsoil').sum()) == 0 else "")
                + ")."
            ),
        },
        {
            "name": "cross_study_overlap_check",
            "passed": bool(shared_sids == 0),
            "value": n_shared_coords,
            "detail": (
                f"Shared sample_IDs across distinct paper_IDs: {shared_sids}. "
                f"Shared exact (latitude, longitude) coordinates across distinct paper_IDs: "
                f"{n_shared_coords} coordinates ({pair_summary if pair_summary else 'none'}). "
                f"Note: exact coordinate reuse across syntheses (e.g., Bissett/Mikryukov, "
                f"Mikryukov/Tedersoo) reflects overlapping sampling sites across papers and is "
                f"explicitly documented as a cross-study non-independence caveat."
            ),
        },
        {
            "name": "fungaltraits_homonyms_and_diacritics",
            "passed": bool(int((samples["caudospora_reads"] > 0).sum()) == 0),
            "value": int((samples["caudospora_reads"] > 0).sum()),
            "detail": (
                f"Official FungalTraits_1.2.csv (CP1252): exact duplicate genus rows deduplicated "
                "(Adelolecia, Echinoascotheca, Phialophoropsis); conflicting homonyms flagged "
                f"ambiguous (Campanulospora, Caudospora, Paranectriella) with "
                f"{int((samples['caudospora_reads'] > 0).sum())} Caudospora, "
                f"{int((samples['campanulospora_reads'] > 0).sum())} Campanulospora, and "
                f"{int((samples['paranectriella_reads'] > 0).sum())} Paranectriella nonzero samples "
                f"({int(samples[['caudospora_reads', 'campanulospora_reads', 'paranectriella_reads']].to_numpy().sum())} "
                "reads total) in the paired cohort (redundant Caudospora test excluded from BH-FDR family). "
                f"Diacritic/ASCII matches in paired cohort: {diacritic_row['note']}."
            ),
        },
        {
            "name": "geographic_distribution",
            "passed": bool(len(cont_summary) >= 4),
            "value": int(len(cont_summary)),
            "detail": f"Paired-cohort sample coverage across {len(cont_summary)} continents: " + "; ".join(geo_parts) + ".",
        },
        {
            "name": "top_contributing_pathogen_genera",
            "passed": True,
            "value": str(top_gen.iloc[0]["genus"]),
            "detail": (
                f"Top {len(TOP5_GENERA)} primary plant_pathogen genera by total reads (pooled mean share; "
                f"{len(study_df)}-study paired Wilcoxon): "
                + "; ".join(
                    f"{row['genus']} (crop={row['cropland_mean_share']*100:.2f}%, "
                    f"forest={row['forest_mean_share']*100:.2f}%, "
                    f"study_HL={top5_stats_rows[row['genus']]['effect_size']:+.5f}, "
                    f"p={top5_stats_rows[row['genus']]['p_value']:.4g})"
                    for _, row in top_gen.head(5).iterrows()
                )
                + "."
            ),
        },
        {
            "name": "multiple_testing_fdr_summary",
            "passed": bool(qvals[0] < 0.05),
            "value": round(qvals[0], 6),
            "detail": (
                f"BH-FDR across {len(tests)} tests (redundant 0-read Caudospora test excluded): "
                f"{sum(q < 0.05 for q in qvals)}/{len(tests)} tests have q < 0.05; "
                f"primary Wilcoxon q={qvals[0]:.6g}, random-slope LMM q={qvals[2]:.6g}, "
                f"two-stage meta-analysis q={qvals[3]:.6g}."
            ),
        },
    ]

    stats_payload = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "paired_wilcoxon_primary_share",
        "tests": tests,
        "diagnostics": diagnostics,
    }

    stats_path = args.out_dir / "stats.json"
    stats_path.write_text(json.dumps(stats_payload, indent=2) + "\n", encoding="utf-8")

    print("=== KEY RESULTS ===")
    for t in tests:
        print(
            f"  {t['name']}: est={t['effect_size']:.6f} [{t['ci_low']:.6f}, {t['ci_high']:.6f}], "
            f"p={t['p_value']:.4g}, n={t['n']}"
        )
    print("\n=== DIAGNOSTICS ===")
    for d in diagnostics:
        print(f"  [{d['passed']}] {d['name']}: {d['detail']}")


if __name__ == "__main__":
    main()
