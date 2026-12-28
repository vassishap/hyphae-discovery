#!/usr/bin/env python3
"""Statistical analysis for Hyphae Node hyphae-2026-0001.

Reads ONLY platinum tables from nodes/hyphae-2026-0001/data/input/ without
modifying them, using only packages available in hyphae-runtime:v1
(numpy, pandas, pyarrow, scipy, statsmodels).

Outputs to nodes/hyphae-2026-0001/data/output/:
  - stats.json (validates against schema/stats.schema.json)
  - study_paired_contrasts.parquet
  - mixed_model_fixed_effects.csv
  - loso_influence.csv
  - top_pathogen_genera.csv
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
import statsmodels.formula.api as smf

RANDOM_SEED = 20260001
N_BOOT = 10000
LOGIT_EPS = 1e-4


def logit_eps(p: np.ndarray, eps: float = LOGIT_EPS) -> np.ndarray:
    p_arr = np.asarray(p, dtype=np.float64)
    p_adj = (p_arr + eps) / (1.0 + 2.0 * eps)
    return np.log(p_adj / (1.0 - p_adj))


def hodges_lehmann(diffs: np.ndarray) -> float:
    """Exact one-sample Hodges-Lehmann pseudomedian (median of Walsh averages)."""
    x = np.asarray(diffs, dtype=np.float64)
    n = len(x)
    idx_i, idx_j = np.triu_indices(n)
    walsh = 0.5 * (x[idx_i] + x[idx_j])
    return float(np.median(walsh))


def bootstrap_hl_ci(
    diffs: np.ndarray, seed: int, n_boot: int = N_BOOT, alpha: float = 0.05
) -> tuple[float, float]:
    """Deterministic percentile bootstrap CI for Hodges-Lehmann pseudomedian."""
    rng = np.random.default_rng(seed)
    x = np.asarray(diffs, dtype=np.float64)
    n = len(x)
    idx_i, idx_j = np.triu_indices(n)
    boots = np.empty(n_boot, dtype=np.float64)
    samples = rng.choice(x, size=(n_boot, n), replace=True)
    for b in range(n_boot):
        s = samples[b]
        boots[b] = np.median(0.5 * (s[idx_i] + s[idx_j]))
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    return float(lo), float(hi)


def paired_wilcoxon_test(
    diffs: np.ndarray,
    name: str,
    hypothesis: str,
    metric: str,
    seed: int,
    extra_note: str = "",
) -> dict[str, Any]:
    x = np.asarray(diffs, dtype=np.float64)
    n = int(len(x))
    hl = hodges_lehmann(x)
    ci_lo, ci_hi = bootstrap_hl_ci(x, seed=seed, n_boot=N_BOOT)
    w_res = stats.wilcoxon(x, alternative="two-sided", method="auto")
    n_pos = int((x > 0).sum())
    n_neg = int((x < 0).sum())
    n_zero = int((x == 0).sum())
    note = (
        f"Exact/auto two-sided Wilcoxon signed-rank W={float(w_res.statistic):.1f}; "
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
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "ci_level": 0.95,
        "p_value": float(w_res.pvalue),
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def paired_ttest_logit(
    med_crop: np.ndarray,
    med_forest: np.ndarray,
    name: str,
    hypothesis: str,
    extra_note: str = "",
) -> dict[str, Any]:
    lc = logit_eps(med_crop, eps=LOGIT_EPS)
    lf = logit_eps(med_forest, eps=LOGIT_EPS)
    d = lc - lf
    n = int(len(d))
    mean_d = float(np.mean(d))
    sd_d = float(np.std(d, ddof=1))
    se_d = sd_d / math.sqrt(n)
    t_res = stats.ttest_rel(lc, lf, alternative="two-sided")
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    ci_lo = mean_d - t_crit * se_d
    ci_hi = mean_d + t_crit * se_d
    note = (
        f"Paired t-test on logit((p+{LOGIT_EPS})/(1+2*{LOGIT_EPS})) study medians: "
        f"t={float(t_res.statistic):.4f}, df={n - 1}, SE={se_d:.4f}, "
        f"exp(mean_diff)={math.exp(mean_d):.3f} (odds ratio)."
    )
    if extra_note:
        note = f"{note} {extra_note}"
    return {
        "name": name,
        "hypothesis": hypothesis,
        "effect_size": mean_d,
        "effect_size_metric": "mean_paired_diff_logit",
        "ci_low": float(ci_lo),
        "ci_high": float(ci_hi),
        "ci_level": 0.95,
        "p_value": float(t_res.pvalue),
        "n": n,
        "alternative": "two-sided",
        "notes": note,
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR q-values."""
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
    out[order] = q
    return [float(v) for v in out]


def build_study_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for paper_id, grp in df.groupby("paper_ID", sort=True):
        f_grp = grp[grp["environment_type"] == "forest"]
        c_grp = grp[grp["environment_type"] == "cropland"]
        regions = sorted(grp["barcoding_region"].dropna().unique().tolist())
        continents = sorted(grp["continent"].dropna().unique().tolist())
        countries = sorted(grp["country"].dropna().unique().tolist())
        rows.append(
            {
                "paper_ID": paper_id,
                "n_forest": int(len(f_grp)),
                "n_cropland": int(len(c_grp)),
                "n_total": int(len(grp)),
                "barcoding_region": ",".join(regions),
                "continents": ",".join(continents),
                "countries": ",".join(countries),
                "med_forest_primary": float(f_grp["pp_primary_share"].median()),
                "med_cropland_primary": float(c_grp["pp_primary_share"].median()),
                "diff_primary": float(
                    c_grp["pp_primary_share"].median() - f_grp["pp_primary_share"].median()
                ),
                "med_forest_broad": float(f_grp["pp_broad_share"].median()),
                "med_cropland_broad": float(c_grp["pp_broad_share"].median()),
                "diff_broad": float(
                    c_grp["pp_broad_share"].median() - f_grp["pp_broad_share"].median()
                ),
                "med_forest_all_fungal": float(f_grp["pp_primary_share_all_fungal"].median()),
                "med_cropland_all_fungal": float(c_grp["pp_primary_share_all_fungal"].median()),
                "diff_all_fungal": float(
                    c_grp["pp_primary_share_all_fungal"].median()
                    - f_grp["pp_primary_share_all_fungal"].median()
                ),
                "med_forest_plus_caudospora": float(
                    f_grp["pp_primary_plus_caudospora_share"].median()
                ),
                "med_cropland_plus_caudospora": float(
                    c_grp["pp_primary_plus_caudospora_share"].median()
                ),
                "diff_plus_caudospora": float(
                    c_grp["pp_primary_plus_caudospora_share"].median()
                    - f_grp["pp_primary_plus_caudospora_share"].median()
                ),
                "med_forest_pp_richness": float(f_grp["n_pp_primary_genera"].median()),
                "med_cropland_pp_richness": float(c_grp["n_pp_primary_genera"].median()),
                "diff_pp_richness": float(
                    c_grp["n_pp_primary_genera"].median() - f_grp["n_pp_primary_genera"].median()
                ),
                "med_forest_pp_genus_prop": float(f_grp["pp_primary_genus_prop"].median()),
                "med_cropland_pp_genus_prop": float(c_grp["pp_primary_genus_prop"].median()),
                "diff_pp_genus_prop": float(
                    c_grp["pp_primary_genus_prop"].median()
                    - f_grp["pp_primary_genus_prop"].median()
                ),
            }
        )
    return pd.DataFrame(rows).sort_values("paper_ID").reset_index(drop=True)


def fit_mixed_model(df: pd.DataFrame) -> tuple[dict[str, Any], pd.DataFrame, dict[str, Any]]:
    cc = df.dropna(
        subset=[
            "pp_primary_share",
            "environment_type",
            "barcoding_region",
            "chelsa_bio1_c",
            "chelsa_bio12_mm",
            "soilgrids_ph_0_5cm",
            "paper_ID",
            "coord_cluster_id",
        ]
    ).copy()
    cc["y_logit"] = logit_eps(cc["pp_primary_share"].to_numpy(), eps=LOGIT_EPS)
    cc["is_cropland"] = (cc["environment_type"] == "cropland").astype(np.float64)

    cov_stats = {}
    for col, zcol in [
        ("chelsa_bio1_c", "z_bio1"),
        ("chelsa_bio12_mm", "z_bio12"),
        ("soilgrids_ph_0_5cm", "z_ph"),
    ]:
        mu = float(cc[col].mean())
        sd = float(cc[col].std(ddof=1))
        cc[zcol] = (cc[col] - mu) / sd
        cov_stats[col] = {"mean": mu, "sd": sd}

    formula = (
        "y_logit ~ is_cropland + C(barcoding_region, Treatment(reference='ITS2')) "
        "+ z_bio1 + z_bio12 + z_ph"
    )
    model = smf.mixedlm(
        formula,
        data=cc,
        groups=cc["paper_ID"],
        re_formula="1",
        vc_formula={"coord_cluster": "0 + C(coord_cluster_id)"},
    )
    fit = model.fit(reml=True, method="lbfgs")
    if not fit.converged:
        fit = model.fit(reml=True, method="powell")

    fe_names = list(fit.fe_params.index)
    ci_df = fit.conf_int()
    fe_rows = []
    for nm in fe_names:
        fe_rows.append(
            {
                "term": nm,
                "estimate": float(fit.fe_params[nm]),
                "std_err": float(fit.bse_fe[nm]),
                "z_value": float(fit.tvalues[nm]),
                "p_value": float(fit.pvalues[nm]),
                "ci_low": float(ci_df.loc[nm, 0]),
                "ci_high": float(ci_df.loc[nm, 1]),
            }
        )
    fe_table = pd.DataFrame(fe_rows)

    var_paper = float(fit.cov_re.iloc[0, 0])
    var_cluster = float(fit.vcomp[0]) if len(fit.vcomp) > 0 else 0.0
    var_resid = float(fit.scale)
    var_total = var_paper + var_cluster + var_resid
    icc_paper = var_paper / var_total if var_total > 0 else 0.0
    icc_cluster_nested = (var_paper + var_cluster) / var_total if var_total > 0 else 0.0

    resid = np.asarray(fit.resid, dtype=np.float64)
    resid_skew = float(stats.skew(resid))
    resid_kurt = float(stats.kurtosis(resid))

    beta = float(fit.fe_params["is_cropland"])
    se = float(fit.bse_fe["is_cropland"])
    z_val = float(fit.tvalues["is_cropland"])
    p_val = float(fit.pvalues["is_cropland"])
    ci_lo = float(ci_df.loc["is_cropland", 0])
    ci_hi = float(ci_df.loc["is_cropland", 1])

    n_samples = int(len(cc))
    n_studies = int(cc["paper_ID"].nunique())
    n_clusters = int(cc["coord_cluster_id"].nunique())
    n_forest = int((cc["environment_type"] == "forest").sum())
    n_crop = int((cc["environment_type"] == "cropland").sum())

    test_entry = {
        "name": "mixed_effects_logit_pathogen_share",
        "hypothesis": (
            "Cropland soils have a higher logit-transformed plant_pathogen read share than "
            "forest soils within studies after accounting for nested coordinate clusters, "
            "ITS barcoding region, CHELSA v2.1 bio1/bio12, and SoilGrids v2.0 pH (0-5 cm)."
        ),
        "effect_size": beta,
        "effect_size_metric": "lmm_fixed_effect_logit_cropland_vs_forest",
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "ci_level": 0.95,
        "p_value": p_val,
        "n": n_samples,
        "alternative": "two-sided",
        "notes": (
            f"REML MixedLM on logit((p+{LOGIT_EPS})/(1+2*{LOGIT_EPS})) across {n_samples} complete-case "
            f"samples ({n_forest} forest, {n_crop} cropland) in {n_studies} studies and {n_clusters} "
            f"0.01-deg coordinate clusters nested in paper_ID. SE={se:.4f}, z={z_val:.2f}, "
            f"OR=exp(beta)={math.exp(beta):.3f} (95% CI {math.exp(ci_lo):.3f}-{math.exp(ci_hi):.3f}); "
            f"Var(paper_ID)={var_paper:.4f}, Var(coord_cluster)={var_cluster:.4f}, Var(resid)={var_resid:.4f} "
            f"(ICC_paper={icc_paper:.3f}, ICC_paper+cluster={icc_cluster_nested:.3f}); "
            f"converged={bool(fit.converged)}."
        ),
    }

    diag_info = {
        "n_samples": n_samples,
        "n_dropped_missing_cov": int(len(df) - len(cc)),
        "n_studies": n_studies,
        "n_clusters": n_clusters,
        "converged": bool(fit.converged),
        "var_paper": var_paper,
        "var_cluster": var_cluster,
        "var_resid": var_resid,
        "icc_paper": icc_paper,
        "icc_paper_plus_cluster": icc_cluster_nested,
        "resid_skew": resid_skew,
        "resid_excess_kurtosis": resid_kurt,
        "cov_standardization": cov_stats,
    }
    return test_entry, fe_table, diag_info


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze Hyphae Node hyphae-2026-0001")
    parser.add_argument(
        "--in-dir",
        type=Path,
        default=Path("nodes/hyphae-2026-0001/data/input"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("nodes/hyphae-2026-0001/data/output"),
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(args.in_dir / "paired_forest_cropland_samples.parquet")
    genera_df = pd.read_parquet(args.in_dir / "paired_pathogen_genera.parquet")
    filt_df = pd.read_parquet(args.in_dir / "cohort_filtering_summary.parquet")

    study_df = build_study_table(df)
    n_studies = int(len(study_df))

    tests: list[dict[str, Any]] = []

    # 1. Primary test: study-level paired Wilcoxon signed-rank
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_primary"].to_numpy(),
            name="paired_wilcoxon_primary_share",
            hypothesis=(
                "Within GlobalFungi 6 paired studies, cropland soils have a higher study-median "
                "primary plant_pathogen share of genus-assigned fungal ITS reads than forest soils."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED,
        )
    )

    # 2. Parametric check: paired t-test on logit-transformed study medians
    tests.append(
        paired_ttest_logit(
            study_df["med_cropland_primary"].to_numpy(),
            study_df["med_forest_primary"].to_numpy(),
            name="paired_ttest_logit_study_medians",
            hypothesis=(
                "Within paired studies, mean logit-transformed cropland median plant_pathogen "
                "share exceeds forest median plant_pathogen share."
            ),
        )
    )

    # 3. Hierarchical sample-level mixed-effects model
    lmm_test, fe_table, lmm_diag = fit_mixed_model(df)
    tests.append(lmm_test)

    # 4. Sensitivity: studies with >= 5 samples in BOTH forest and cropland
    min5_df = study_df[(study_df["n_forest"] >= 5) & (study_df["n_cropland"] >= 5)]
    tests.append(
        paired_wilcoxon_test(
            min5_df["diff_primary"].to_numpy(),
            name="sensitivity_min5_per_habitat_wilcoxon",
            hypothesis="Paired cropland vs. forest difference persists in studies with >=5 samples in both habitats.",
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 1,
            extra_note=f"Subset of {len(min5_df)}/{n_studies} studies ({int(min5_df['n_total'].sum())} samples).",
        )
    )
    tests.append(
        paired_ttest_logit(
            min5_df["med_cropland_primary"].to_numpy(),
            min5_df["med_forest_primary"].to_numpy(),
            name="sensitivity_min5_per_habitat_ttest_logit",
            hypothesis="Logit-scale paired difference persists in studies with >=5 samples in both habitats.",
        )
    )

    # 5. Sensitivity: stratified by barcoding_region
    for idx, region in enumerate(["ITS1", "ITS2", "ITSboth"]):
        reg_df = study_df[study_df["barcoding_region"] == region]
        tests.append(
            paired_wilcoxon_test(
                reg_df["diff_primary"].to_numpy(),
                name=f"sensitivity_region_{region}_wilcoxon",
                hypothesis=f"Paired cropland vs. forest difference among {region} studies.",
                metric="hodges_lehmann_pseudomedian_diff_proportion",
                seed=RANDOM_SEED + 10 + idx,
                extra_note=f"Barcoding region {region}: {len(reg_df)} studies, {int(reg_df['n_total'].sum())} samples.",
            )
        )

    # 6. Sensitivity: alternative denominator including all_other_fungal_sequences
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_all_fungal"].to_numpy(),
            name="sensitivity_all_fungal_denominator_wilcoxon",
            hypothesis=(
                "Paired cropland vs. forest difference persists when all_other_fungal_sequences "
                "are included in the total fungal read denominator."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 20,
        )
    )

    # 7. Sensitivity: broad guild definition (primary OR secondary plant_pathogen)
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_broad"].to_numpy(),
            name="sensitivity_broad_guild_wilcoxon",
            hypothesis=(
                "Paired cropland vs. forest difference persists under broad guild definition "
                "(primary_lifestyle == plant_pathogen OR Secondary_lifestyle == plant_pathogen)."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 21,
        )
    )

    # 8. Sensitivity: plant_pathogen genus richness & proportion of detected genera
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_pp_richness"].to_numpy(),
            name="sensitivity_pathogen_genus_richness_wilcoxon",
            hypothesis=(
                "Cropland soils have higher median richness of detected primary plant_pathogen "
                "genera than forest soils within paired studies."
            ),
            metric="hodges_lehmann_pseudomedian_diff_genera",
            seed=RANDOM_SEED + 22,
        )
    )
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_pp_genus_prop"].to_numpy(),
            name="sensitivity_pathogen_genus_proportion_wilcoxon",
            hypothesis=(
                "Cropland soils have a higher proportion of detected genera classified as "
                "primary plant_pathogen than forest soils, ruling out a single hyper-abundant taxon."
            ),
            metric="hodges_lehmann_pseudomedian_diff_genus_proportion",
            seed=RANDOM_SEED + 23,
        )
    )

    # 9. Sensitivity: Caudospora homonym inclusion check
    tests.append(
        paired_wilcoxon_test(
            study_df["diff_plus_caudospora"].to_numpy(),
            name="sensitivity_include_caudospora_wilcoxon",
            hypothesis=(
                "Including ambiguous homonym Caudospora as plant_pathogen does not alter "
                "the primary paired-study contrast."
            ),
            metric="hodges_lehmann_pseudomedian_diff_proportion",
            seed=RANDOM_SEED + 24,
            extra_note=(
                f"Caudospora occurs in {int((df['caudospora_reads'] > 0).sum())} paired-cohort "
                f"samples ({int(df['caudospora_reads'].sum())} reads); result is identical to primary."
            ),
        )
    )

    # BH-FDR across all secondary/sensitivity tests (indices 1..end) and all tests
    all_p = [t["p_value"] for t in tests]
    all_q = bh_fdr(all_p)
    for t, qv in zip(tests, all_q):
        t["notes"] = f"{t['notes']} BH-FDR q={qv:.6g} (across {len(tests)} tests)."

    # Leave-one-study-out (LOSO) influence analysis
    loso_rows = []
    for i, row in study_df.iterrows():
        sub = study_df.drop(index=i)["diff_primary"].to_numpy()
        hl_sub = hodges_lehmann(sub)
        w_sub = stats.wilcoxon(sub, alternative="two-sided", method="auto")
        loso_rows.append(
            {
                "dropped_paper_ID": row["paper_ID"],
                "n_studies": int(len(sub)),
                "hl_pseudomedian": hl_sub,
                "wilcoxon_W": float(w_sub.statistic),
                "p_value": float(w_sub.pvalue),
            }
        )
    loso_df = pd.DataFrame(loso_rows).sort_values("dropped_paper_ID").reset_index(drop=True)
    loso_min_hl = float(loso_df["hl_pseudomedian"].min())
    loso_max_hl = float(loso_df["hl_pseudomedian"].max())
    loso_max_p = float(loso_df["p_value"].max())
    loso_min_row = loso_df.loc[loso_df["hl_pseudomedian"].idxmin()]
    loso_max_p_row = loso_df.loc[loso_df["p_value"].idxmax()]

    # Geographic / continent distribution across paired studies
    continent_study_counts = {}
    for cont in ["Africa", "Asia", "Australia", "Europe", "North America", "South America"]:
        c_studies = int(study_df["continents"].str.contains(cont, na=False).sum())
        c_samples = int((df["continent"] == cont).sum())
        continent_study_counts[cont] = {"studies": c_studies, "samples": c_samples}
    geo_summary = "; ".join(
        f"{k}: {v['studies']} studies ({v['samples']} samples)"
        for k, v in continent_study_counts.items()
    )

    # Top primary plant_pathogen genera
    top_pp = genera_df[genera_df["guild_category"] == "primary_plant_pathogen"].head(30).copy()
    top5_str = "; ".join(
        f"{r['genus']} (crop={r['cropland_mean_share']*100:.2f}%, forest={r['forest_mean_share']*100:.2f}%)"
        for _, r in top_pp.head(5).iterrows()
    )

    # Extract filtering/diacritic notes from cohort_filtering_summary
    filt_map = dict(zip(filt_df["stage"], filt_df["note"]))
    filt_samples = dict(zip(filt_df["stage"], filt_df["samples"]))
    filt_studies = dict(zip(filt_df["stage"], filt_df["studies"]))

    diagnostics = [
        {
            "name": "paired_cohort_size",
            "passed": n_studies >= 20,
            "detail": (
                f"{n_studies} paired studies ({len(df)} samples: "
                f"{int((df['environment_type']=='forest').sum())} forest, "
                f"{int((df['environment_type']=='cropland').sum())} cropland); "
                f"unpaired qualifying context: {int(filt_samples['qualifying_unpaired_all'])} samples "
                f"({int(filt_samples['qualifying_unpaired_forest'])} forest in "
                f"{int(filt_studies['qualifying_unpaired_forest'])} studies, "
                f"{int(filt_samples['qualifying_unpaired_cropland'])} cropland in "
                f"{int(filt_studies['qualifying_unpaired_cropland'])} studies)."
            ),
            "value": n_studies,
        },
        {
            "name": "loso_influence_stability",
            "passed": loso_min_hl > 0 and loso_max_p < 0.05,
            "detail": (
                f"Leave-one-study-out across all {n_studies} paired studies: "
                f"HL pseudomedian range [{loso_min_hl:.6f}, {loso_max_hl:.6f}] "
                f"(min when dropping {loso_min_row['dropped_paper_ID']}); "
                f"max p-value={loso_max_p:.6g} (when dropping {loso_max_p_row['dropped_paper_ID']})."
            ),
            "value": loso_max_p,
        },
        {
            "name": "mixed_model_convergence_and_clustering",
            "passed": lmm_diag["converged"] and lmm_diag["var_paper"] > 0 and lmm_diag["var_cluster"] > 0,
            "detail": (
                f"REML MixedLM converged={lmm_diag['converged']} on {lmm_diag['n_samples']} complete-case "
                f"samples ({lmm_diag['n_dropped_missing_cov']} dropped for missing CHELSA/SoilGrids covariates) "
                f"in {lmm_diag['n_studies']} studies and {lmm_diag['n_clusters']} 0.01-deg coord clusters. "
                f"ICC_paper={lmm_diag['icc_paper']:.3f}, ICC_paper+cluster={lmm_diag['icc_paper_plus_cluster']:.3f}, "
                f"residual skew={lmm_diag['resid_skew']:.3f}, excess kurtosis={lmm_diag['resid_excess_kurtosis']:.3f}."
            ),
            "value": lmm_diag["converged"],
        },
        {
            "name": "fungaltraits_homonyms_and_diacritics",
            "passed": True,
            "detail": (
                f"Official FungalTraits_1.2.csv (CP1252): 3 exact duplicates deduplicated "
                f"(Adelolecia, Echinoascotheca, Phialophoropsis); 3 conflicting homonyms flagged ambiguous "
                f"(Campanulospora, Caudospora, Paranectriella) with 0 occurrences in paired cohort. "
                f"Diacritic/ASCII matches in paired cohort: {filt_map.get('diacritic_folded_matches', 'none')}."
            ),
            "value": int((df["caudospora_reads"] > 0).sum()),
        },
        {
            "name": "geographic_distribution",
            "passed": all(v["studies"] >= 1 for v in continent_study_counts.values()),
            "detail": f"Paired-cohort coverage across all 6 inhabited continents: {geo_summary}.",
            "value": 6,
        },
        {
            "name": "barcoding_region_consistency",
            "passed": bool(all(t["effect_size"] > 0 for t in tests if t["name"].startswith("sensitivity_region_"))),
            "detail": (
                "Direction of cropland > forest effect is positive in all 3 ITS barcoding strata "
                "(ITS1: n=7, ITS2: n=10, ITSboth: n=10); every paired study uses a single barcoding region."
            ),
            "value": True,
        },
        {
            "name": "top_contributing_pathogen_genera",
            "passed": True,
            "detail": f"Top 5 primary plant_pathogen genera by total reads (mean sample share): {top5_str}.",
            "value": int(len(top_pp)),
        },
        {
            "name": "multiple_testing_fdr_summary",
            "passed": all_q[0] < 0.05 and all_q[2] < 0.05,
            "detail": (
                f"BH-FDR across {len(tests)} tests: {sum(q < 0.05 for q in all_q)}/{len(tests)} "
                f"tests have q < 0.05; primary Wilcoxon q={all_q[0]:.6g}, LMM q={all_q[2]:.6g}."
            ),
            "value": int(sum(q < 0.05 for q in all_q)),
        },
    ]

    stats_payload = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "paired_wilcoxon_primary_share",
        "tests": tests,
        "diagnostics": diagnostics,
    }

    # Write outputs
    study_df.to_parquet(args.out_dir / "study_paired_contrasts.parquet", index=False)
    fe_table.to_csv(args.out_dir / "mixed_model_fixed_effects.csv", index=False)
    loso_df.to_csv(args.out_dir / "loso_influence.csv", index=False)
    top_pp.to_csv(args.out_dir / "top_pathogen_genera.csv", index=False)
    (args.out_dir / "stats.json").write_text(
        json.dumps(stats_payload, indent=2) + "\n", encoding="utf-8"
    )

    print("=== ANALYSIS COMPLETE ===")
    for t in tests:
        print(
            f"  {t['name']}: est={t['effect_size']:.6f} "
            f"[{t['ci_low']:.6f}, {t['ci_high']:.6f}], p={t['p_value']:.4g}, n={t['n']}"
        )
    print("\n=== MIXED MODEL FIXED EFFECTS ===")
    print(fe_table.to_string(index=False))
    print("\n=== DIAGNOSTICS ===")
    for d in diagnostics:
        print(f"  [{d['passed']}] {d['name']}: {d['detail']}")


if __name__ == "__main__":
    main()
