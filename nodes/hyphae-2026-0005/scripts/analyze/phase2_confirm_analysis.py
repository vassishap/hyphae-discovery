#!/usr/bin/env python3
"""Phase 2 (Confirmation Set Analysis) for Hyphae Node hyphae-2026-0005 (BS2).

Refuses to run (exits non-zero) unless:
  1. CANDIDATES.md exists and reconciles with live cohort counts;
  2. design_freeze.json exists and its split_file_sha256, discovery_set_sha256,
     and freeze_content_sha256 match live recomputation, and the full file
     matches the pinned SHA-256 embedded in this script.

Reads platinum inputs from nodes/hyphae-2026-0005/data/input/ and writes:
  - nodes/hyphae-2026-0005/data/output/stats.json
  - nodes/hyphae-2026-0005/data/output/bh_fdr_summary.csv
  - nodes/hyphae-2026-0005/data/output/confirmation_genus_breadth.csv
  - nodes/hyphae-2026-0005/data/output/pairwise_guild_comparisons.csv
  - nodes/hyphae-2026-0005/data/output/lmm_summary.csv
  - nodes/hyphae-2026-0005/data/output/descriptive_sets_summary.csv
  - nodes/hyphae-2026-0005/data/output/overlap_0001_0004_summary.csv

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import atexit
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path
from typing import Any

import jsonschema
import numpy as np
import pandas as pd
import pyarrow
import scipy
from scipy import stats
import statsmodels
import statsmodels.formula.api as smf
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels.stats.multitest import multipletests

RANDOM_SEED = 20260005
PINNED_DESIGN_FREEZE_SHA256 = "9e1f1a58632881174166dfbdcde7204a8eb516ee841a7067108a322ad524e424"
PINNED_CANDIDATES_SHA256 = "00c2d0833a8c04f31297a71af646b254725ad7e7271313bb729483f8e15a21d8"
RECONCILIATION_CANDIDATES_SHA256 = "00c2d0833a8c04f31297a71af646b254725ad7e7271313bb729483f8e15a21d8"
EXPECTED_DISCOVERY_OPTIONS = 24
THREAD_ENV_VARS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
PINNED_THREAD_COUNT = "1"
N_BOOT = 2000
PRIMARY_RAREFACTION_DEPTH = 1000
Z_975 = 1.959963984540054
Z_800 = 0.8416212335729143
MDE_MULT_80 = Z_975 + Z_800
TARGET_GUILDS = ("ectomycorrhizal", "soil_saprotroph", "plant_pathogen")
GUILD_PAIRS = (
    ("ectomycorrhizal", "soil_saprotroph", "ecm_vs_soil_sap"),
    ("ectomycorrhizal", "plant_pathogen", "ecm_vs_plant_pathogen"),
    ("soil_saprotroph", "plant_pathogen", "soil_sap_vs_plant_pathogen"),
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def seeded_rng(key: str) -> np.random.Generator:
    digest = hashlib.sha256(f"{RANDOM_SEED}:{key}".encode("utf-8")).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "big"))


def raw_breadth(arr: np.ndarray, metric: str) -> float:
    if metric == "q05_95":
        q05, q95 = np.percentile(arr, [5.0, 95.0])
        return float(q95 - q05)
    if metric == "sd":
        return float(np.std(arr, ddof=1)) if len(arr) >= 2 else 0.0
    raise ValueError(f"Unknown metric: {metric}")


def build_null_lookup(
    bg_ph: np.ndarray,
    unique_ns: list[int],
    metric: str,
    n_draws: int,
    namespace: str,
) -> dict[int, tuple[float, float]]:
    n_bg = len(bg_ph)
    lookup: dict[int, tuple[float, float]] = {}
    for k in sorted(unique_ns):
        rng = seeded_rng(f"{namespace}:null:{metric}:{k}")
        vals = np.empty(n_draws, dtype=np.float64)
        replace = k > n_bg
        for d in range(n_draws):
            idx = rng.choice(n_bg, size=k, replace=replace)
            vals[d] = raw_breadth(bg_ph[idx], metric)
        m = float(np.mean(vals))
        sd = float(np.std(vals, ddof=1))
        lookup[k] = (m, sd if sd > 1e-12 else 1e-12)
    return lookup


def compute_genus_breadth_df(
    samples_sub: pd.DataFrame,
    occ_df: pd.DataFrame,
    tax_df: pd.DataFrame,
    ph_col: str,
    presence_col: str,
    spatial_col: str,
    metric: str,
    correction: str,
    min_occ: int,
    n_null_draws: int,
    n_subsample_draws: int,
    namespace: str,
    dedup_by_study: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Compute genus-level standardized pH breadth and return (genus_df, occ_cells_df, bg_ph)."""
    valid = samples_sub[samples_sub[ph_col].notna()].copy()
    if len(valid) == 0:
        return pd.DataFrame(), pd.DataFrame(), np.array([], dtype=np.float64)

    group_cols = ["paper_ID", spatial_col] if dedup_by_study else [spatial_col]
    site_agg = (
        valid.groupby(group_cols, sort=True)
        .agg(
            site_ph=(ph_col, "mean"),
            site_log10_reads=("genus_assigned_reads", lambda s: float(np.mean(np.log10(s.astype(np.float64))))),
            site_year=("sampling_year_mid", "mean"),
        )
        .reset_index()
    )
    bg_ph = site_agg["site_ph"].to_numpy(dtype=np.float64)

    valid_sids = set(valid["sample_ID"].astype(str))
    occ_sub = occ_df[occ_df[presence_col] & occ_df["sample_ID"].astype(str).isin(valid_sids)][["sample_ID", "genus"]].copy()
    occ_sub["sample_ID"] = occ_sub["sample_ID"].astype(str)
    occ_sub["genus"] = occ_sub["genus"].astype(str)

    s_map = valid[["sample_ID"] + group_cols].copy()
    s_map["sample_ID"] = s_map["sample_ID"].astype(str)
    occ_cells = occ_sub.merge(s_map, on="sample_ID", how="inner")
    occ_cells = occ_cells[["genus"] + group_cols].drop_duplicates()
    occ_cells = occ_cells.merge(site_agg, on=group_cols, how="inner")
    occ_cells = occ_cells.sort_values(["genus"] + group_cols).reset_index(drop=True)

    tax_map = tax_df.set_index(tax_df["genus"].astype(str))
    genus_ph_map: dict[str, np.ndarray] = {}
    genus_meta_map: dict[str, tuple[float, float, int]] = {}
    for g, grp in occ_cells.groupby("genus", sort=True):
        arr = grp["site_ph"].to_numpy(dtype=np.float64)
        if len(arr) >= min_occ:
            genus_ph_map[str(g)] = arr
            n_st = int(grp["paper_ID"].nunique()) if "paper_ID" in grp.columns else 0
            genus_meta_map[str(g)] = (
                float(grp["site_log10_reads"].mean()),
                float(grp["site_year"].mean()) if grp["site_year"].notna().any() else float("nan"),
                n_st,
            )

    if not genus_ph_map:
        return pd.DataFrame(), occ_cells, bg_ph

    null_lut: dict[int, tuple[float, float]] = {}
    if correction in ("null_z", "null_diff"):
        unique_ns = sorted({len(arr) for arr in genus_ph_map.values()})
        null_lut = build_null_lookup(bg_ph, unique_ns, metric, n_null_draws, namespace)

    rows = []
    for g in sorted(genus_ph_map.keys()):
        arr = genus_ph_map[g]
        k = len(arr)
        obs = raw_breadth(arr, metric)
        if correction == "null_z":
            nm, nsd = null_lut[k]
            sb = (obs - nm) / nsd
        elif correction == "null_diff":
            nm, _ = null_lut[k]
            sb = obs - nm
        elif correction == "subsample_k":
            rng = seeded_rng(f"{namespace}:sub:{metric}:{min_occ}:{g}")
            sv = np.empty(n_subsample_draws, dtype=np.float64)
            for d in range(n_subsample_draws):
                sv[d] = raw_breadth(arr[rng.choice(k, size=min_occ, replace=False)], metric)
            sb = float(np.mean(sv))
        else:
            raise ValueError(f"Unknown correction: {correction}")
        trow = tax_map.loc[g]
        mean_log_r, mean_yr, n_st = genus_meta_map[g]
        rows.append(
            {
                "genus": g,
                "guild": str(trow["guild"]),
                "Family": str(trow["Family"]),
                "Order": str(trow["Order"]),
                "Phylum": str(trow["Phylum"]),
                "n_occ": int(k),
                "n_studies": int(n_st),
                "mean_ph": float(np.mean(arr)),
                "raw_breadth": float(obs),
                "std_breadth": float(sb),
                "mean_log10_reads": mean_log_r,
                "mean_sampling_year": mean_yr,
            }
        )
    return pd.DataFrame(rows), occ_cells, bg_ph


def kw_with_epsilon2_ci(df: pd.DataFrame, key: str, n_boot: int = N_BOOT) -> dict[str, Any]:
    groups = [df.loc[df["guild"] == g, "std_breadth"].to_numpy(dtype=np.float64) for g in TARGET_GUILDS]
    counts = {g: int(len(arr)) for g, arr in zip(TARGET_GUILDS, groups)}
    medians = {g: float(np.median(arr)) if len(arr) > 0 else float("nan") for g, arr in zip(TARGET_GUILDS, groups)}
    n_tot = int(sum(counts.values()))
    k = len(TARGET_GUILDS)
    assert all(c >= 2 for c in counts.values()), f"Insufficient genera per guild for {key}: {counts}"

    h_stat, p_val = stats.kruskal(*groups)
    h_stat = float(h_stat)
    p_val = float(p_val)
    eps2 = float(max(0.0, (h_stat - k + 1.0) / (n_tot - k)))

    rng = seeded_rng(f"kw_boot:{key}")
    boot_eps = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        bg = [arr[rng.integers(0, len(arr), size=len(arr))] for arr in groups]
        hb, _ = stats.kruskal(*bg)
        boot_eps[b] = max(0.0, (float(hb) - k + 1.0) / (n_tot - k))
    ci_low = float(np.percentile(boot_eps, 2.5))
    ci_high = float(np.percentile(boot_eps, 97.5))
    se_boot = float(np.std(boot_eps, ddof=1))

    return {
        "n": n_tot,
        "counts": counts,
        "medians": medians,
        "H": h_stat,
        "df": k - 1,
        "p_value": p_val,
        "epsilon2": eps2,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "ci_half_width": 0.5 * (ci_high - ci_low),
        "se_boot": se_boot,
        "mde_80": float(MDE_MULT_80 * se_boot),
        "method": "kruskal_wallis_chi2_approx",
    }


def mw_pairwise_hl(a: np.ndarray, b: np.ndarray, key: str, n_boot: int = N_BOOT) -> dict[str, Any]:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    n1, n2 = len(a), len(b)
    comb = np.concatenate([a, b])
    has_ties = len(np.unique(comb)) < len(comb)

    if not has_ties and n1 <= 60 and n2 <= 60:
        res = stats.mannwhitneyu(a, b, alternative="two-sided", method="exact")
        method_used = "mannwhitneyu_exact"
    else:
        res = stats.mannwhitneyu(a, b, alternative="two-sided", use_continuity=True, method="asymptotic")
        method_used = "mannwhitneyu_asymptotic_tie_continuity_correction"

    u_stat = float(res.statistic)
    p_val = float(res.pvalue)
    # Rank-biserial correlation: positive when a > b
    r_rb = float(2.0 * u_stat / (n1 * n2) - 1.0)
    # Two-sample Hodges-Lehmann shift: median(a_i - b_j)
    hl = float(np.median(a[:, None] - b[None, :]))

    rng = seeded_rng(f"mw_boot:{key}")
    boot_hl = np.empty(n_boot, dtype=np.float64)
    for bi in range(n_boot):
        ab = a[rng.integers(0, n1, size=n1)]
        bb = b[rng.integers(0, n2, size=n2)]
        boot_hl[bi] = float(np.median(ab[:, None] - bb[None, :]))
    ci_low = float(np.percentile(boot_hl, 2.5))
    ci_high = float(np.percentile(boot_hl, 97.5))

    return {
        "n1": int(n1),
        "n2": int(n2),
        "n_total": int(n1 + n2),
        "U": u_stat,
        "p_value": p_val,
        "hl_shift": hl,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "rank_biserial": r_rb,
        "has_ties": bool(has_ties),
        "method": method_used,
    }


def fit_guild_lmm(
    df: pd.DataFrame,
    outcome_col: str,
    group_col: str,
    model_name: str,
) -> dict[str, Any]:
    sub = df.dropna(subset=[outcome_col, "guild", group_col]).copy()
    sub[group_col] = sub[group_col].astype(str)
    wlist: list[str] = []
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        md = MixedLM.from_formula(
            f"{outcome_col} ~ C(guild, Treatment(reference='soil_saprotroph'))",
            groups=group_col,
            data=sub,
        )
        fit = md.fit(reml=True, method="powell")
        for w in wrec:
            wlist.append(f"{model_name}: {w.category.__name__}: {w.message}")

    fe_names = [nm for nm in fit.fe_params.index if "C(guild" in nm]
    assert len(fe_names) == 2, f"Expected 2 guild contrasts, got {fe_names}"
    b_vec = fit.fe_params.loc[fe_names].to_numpy(dtype=np.float64)
    cov_mat = fit.cov_params().loc[fe_names, fe_names].to_numpy(dtype=np.float64)
    wald_chi2 = float(b_vec.T @ np.linalg.inv(cov_mat) @ b_vec)
    p_omnibus = float(stats.chi2.sf(wald_chi2, df=2))

    contrasts = {}
    for nm in fe_names:
        est = float(fit.fe_params[nm])
        se = float(fit.bse_fe[nm])
        contrasts[nm] = {
            "estimate": est,
            "se": se,
            "ci_low": est - Z_975 * se,
            "ci_high": est + Z_975 * se,
            "p": float(fit.pvalues[nm]),
        }

    return {
        "model": model_name,
        "n_obs": int(len(sub)),
        "n_groups": int(sub[group_col].nunique()),
        "converged": bool(fit.converged),
        "wald_chi2": wald_chi2,
        "df": len(fe_names),
        "p_value": p_omnibus,
        "group_var": float(fit.cov_re.iloc[0, 0]) if fit.cov_re.shape[0] > 0 else 0.0,
        "resid_var": float(fit.scale),
        "contrasts": contrasts,
        "warnings": wlist,
        "method": "mixedlm_reml_omnibus_wald_chi2",
    }


def compute_morans_i_analytical(lats: np.ndarray, lons: np.ndarray, vals: np.ndarray) -> dict[str, Any]:
    """Analytical Moran's I under randomization variance with inverse-distance weights (km)."""
    mask = np.isfinite(lats) & np.isfinite(lons) & np.isfinite(vals)
    lat = np.radians(lats[mask].astype(np.float64))
    lon = np.radians(lons[mask].astype(np.float64))
    x = vals[mask].astype(np.float64)
    n = len(x)
    assert n >= 10

    # Great-circle distance matrix (km)
    dlat = lat[:, None] - lat[None, :]
    dlon = lon[:, None] - lon[None, :]
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin(dlon / 2.0) ** 2
    dist_km = 2.0 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

    # Inverse-distance weights with 10 km floor to prevent division by zero for near-coincident centroids
    W = 1.0 / (dist_km + 10.0)
    np.fill_diagonal(W, 0.0)
    W = 0.5 * (W + W.T)

    s0 = float(W.sum())
    z = x - np.mean(x)
    denom = float(np.sum(z ** 2))
    moran_i = float((n / s0) * (z @ W @ z) / denom)
    e_i = -1.0 / (n - 1.0)

    # Exact randomization variance of Moran's I (Cliff & Ord)
    s1 = 0.5 * float(np.sum((W + W.T) ** 2))
    row_sums = W.sum(axis=1)
    s2 = float(np.sum((2.0 * row_sums) ** 2))
    b2 = float((n * np.sum(z ** 4)) / (denom ** 2))
    num1 = n * ((n * n - 3.0 * n + 3.0) * s1 - n * s2 + 3.0 * s0 * s0)
    num2 = b2 * ((n * n - n) * s1 - 2.0 * n * s2 + 6.0 * s0 * s0)
    den = (n - 1.0) * (n - 2.0) * (n - 3.0) * s0 * s0
    var_i = float((num1 - num2) / den - e_i * e_i)
    se_i = math.sqrt(max(var_i, 1e-18))
    z_score = (moran_i - e_i) / se_i
    p_val = float(2.0 * stats.norm.sf(abs(z_score)))

    return {
        "n": int(n),
        "moran_i": moran_i,
        "expected_i": float(e_i),
        "se_i": float(se_i),
        "ci_low": float(moran_i - Z_975 * se_i),
        "ci_high": float(moran_i + Z_975 * se_i),
        "z": float(z_score),
        "p_value": p_val,
        "method": "morans_i_analytical_randomization_z",
    }


def parse_candidates_bs2(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise SystemExit(f"ERROR: CANDIDATES.md not found at {path}")
    text = path.read_text(encoding="utf-8")
    sec_m = re.search(
        r"###\s+Candidate BS2\..*?(?=\n###\s+Candidate BS3\.|\Z)",
        text,
        flags=re.DOTALL,
    )
    if not sec_m:
        raise SystemExit("ERROR: Could not locate Candidate BS2 section in CANDIDATES.md")
    sec = sec_m.group(0)

    def must(pat: str, label: str, target: str = sec) -> re.Match[str]:
        m = re.search(pat, target)
        if not m:
            raise SystemExit(f"ERROR: CANDIDATES.md regex failed for {label}: {pat}")
        return m

    m_feas = must(
        r"Feasibility,\s+natural soils:\s+([\d,]+)\s+samples,\s+(\d+)\s+studies,\s+([\d,]+)\s+coordinates",
        "bs2_feasibility",
    )
    m_split = must(
        r"Split:\s+discovery\s+(\d+)\s+studies,\s+([\d,]+)\s+samples;\s+confirmation\s+(\d+)\s+studies,\s+([\d,]+)\s+samples",
        "bs2_split",
    )
    m_ov = must(
        r"Overlap with 0001[–-]0004:\s+([\d,]+)\s+samples\s+\(([\d.]+)%\),\s+(\d+)\s+studies,\s+([\d,]+)\s+coordinates",
        "bs2_overlap",
    )
    m_sg = must(
        r"(\d+)\s+of\s+([\d,]+)\s+coordinates fall outside SoilGrids coverage",
        "soilgrids_gaps_all",
        target=text,
    )

    def ti(s: str) -> int:
        return int(s.replace(",", ""))

    return {
        "n_samples": ti(m_feas.group(1)),
        "n_studies": ti(m_feas.group(2)),
        "n_coords": ti(m_feas.group(3)),
        "n_disc_studies": ti(m_split.group(1)),
        "n_disc_samples": ti(m_split.group(2)),
        "n_conf_studies": ti(m_split.group(3)),
        "n_conf_samples": ti(m_split.group(4)),
        "ov_samples": ti(m_ov.group(1)),
        "ov_pct": float(m_ov.group(2)),
        "ov_studies": ti(m_ov.group(3)),
        "ov_coords": ti(m_ov.group(4)),
        "sg_missing_coords_bs1_ref": ti(m_sg.group(1)),
        "sg_total_coords_bs1_ref": ti(m_sg.group(2)),
    }


def require_pinned_freeze(freeze_path: Path) -> bytes:
    if not freeze_path.is_file():
        print(f"ERROR: design_freeze.json missing at {freeze_path}; run Phase 1 first.", file=sys.stderr)
        raise SystemExit(1)
    data = freeze_path.read_bytes()
    actual = hashlib.sha256(data).hexdigest()
    if actual != PINNED_DESIGN_FREEZE_SHA256:
        print(
            f"ERROR: design_freeze.json full-file SHA-256 mismatch: live={actual}, pinned={PINNED_DESIGN_FREEZE_SHA256}",
            file=sys.stderr,
        )
        raise SystemExit(1)
    return data


def verify_design_freeze(freeze_path: Path, split_path: Path, samples: pd.DataFrame) -> dict[str, Any]:
    freeze = json.loads(require_pinned_freeze(freeze_path).decode("utf-8"))

    # Verify freeze_content_sha256
    recorded_self = freeze.get("freeze_content_sha256", "")
    without_self = {k: v for k, v in freeze.items() if k != "freeze_content_sha256"}
    recomputed_self = hashlib.sha256(
        json.dumps(without_self, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    if recorded_self != recomputed_self:
        raise SystemExit(
            f"ERROR: design_freeze.json freeze_content_sha256 mismatch: recorded={recorded_self}, recomputed={recomputed_self}"
        )

    # Verify split_file_sha256
    live_split_sha = sha256_file(split_path)
    if freeze.get("split_file_sha256") != live_split_sha:
        raise SystemExit(
            f"ERROR: design_freeze.json split_file_sha256 mismatch: recorded={freeze.get('split_file_sha256')}, live={live_split_sha}"
        )

    # Verify discovery_study_ids & discovery_set_sha256
    live_disc_ids = sorted(samples.loc[samples["split_set"] == "discovery", "paper_ID"].astype(str).unique().tolist())
    if freeze.get("discovery_study_ids") != live_disc_ids:
        raise SystemExit("ERROR: design_freeze.json discovery_study_ids does not match live discovery studies.")
    live_disc_sha = hashlib.sha256(
        (live_split_sha + "\n" + "\n".join(live_disc_ids)).encode("utf-8")
    ).hexdigest()
    if freeze.get("discovery_set_sha256") != live_disc_sha:
        raise SystemExit(
            f"ERROR: design_freeze.json discovery_set_sha256 mismatch: recorded={freeze.get('discovery_set_sha256')}, live={live_disc_sha}"
        )
    return freeze


def compute_overlap_0001_0004(
    df: pd.DataFrame,
    p01: Path,
    p02: Path,
    p03: Path,
    p04: Path,
) -> dict[str, Any]:
    for lbl, p in (("0001", p01), ("0002", p02), ("0003", p03), ("0004", p04)):
        if not p.is_file():
            raise SystemExit(f"ERROR: prior node {lbl} parquet missing: {p}")
    d01 = pd.read_parquet(p01)
    d02 = pd.read_parquet(p02)
    d03 = pd.read_parquet(p03)
    d04 = pd.read_parquet(p04)

    our_sids = set(df["sample_ID"].astype(str))
    our_pids = set(df["paper_ID"].astype(str))
    our_coords = set(zip(df["latitude"], df["longitude"]))

    def ov(other: pd.DataFrame) -> dict[str, Any]:
        hs = our_sids & set(other["sample_ID"].astype(str))
        hp = our_pids & set(other["paper_ID"].astype(str))
        hc = our_coords & set(zip(other["latitude"], other["longitude"]))
        return {
            "samples": len(hs),
            "sample_pct": round(100.0 * len(hs) / len(our_sids), 2),
            "studies": len(hp),
            "coordinates": len(hc),
        }

    cols = ["sample_ID", "paper_ID", "latitude", "longitude"]
    d03_67 = d03[d03["pass_primary_coord_rule"] == True]  # noqa: E712
    u_67 = pd.concat([d01[cols], d02[cols], d03_67[cols], d04[cols]], ignore_index=True)
    u_80 = pd.concat([d01[cols], d02[cols], d03[cols], d04[cols]], ignore_index=True)
    return {
        "node_0001": ov(d01),
        "node_0002": ov(d02),
        "node_0003_primary67": ov(d03_67),
        "node_0003_all80": ov(d03),
        "node_0004": ov(d04),
        "union_0001_0004_primary67": ov(u_67),
        "union_0001_0004_all80": ov(u_80),
    }


def omnibus_coefficient_note(
    kind: str,
    statistic: float,
    df: str,
    coefficient: float,
    coefficient_p: float,
    occurrence: bool = False,
    omnibus_p: float | None = None,
) -> str:
    outcome = " of occurrence-level absolute pH deviation" if occurrence else ""
    omnibus_lbl = "omnibus guild partial F" if kind == "F" else "omnibus guild Wald chi-square"
    symbol = "F" if kind == "F" else "chi2"
    om_p_str = f", omnibus_p={omnibus_p:.4g}" if omnibus_p is not None else ""
    return (
        f"p_value is the 1-df ECM-vs-soil_saprotroph contrast test "
        f"(effect_size={coefficient:.4f}{outcome}, normal-approximation Wald CI, contrast_p={coefficient_p:.4g}); "
        f"{omnibus_lbl} ({symbol}={statistic:.4f}, df={df}{om_p_str})"
    )



def r_package_version(pkg: str) -> str:
    """Read an R package version from the runtime via packageVersion."""
    proc = subprocess.run(
        ["Rscript", "-e", f'cat(as.character(packageVersion("{pkg}")))'],
        capture_output=True, text=True, check=False,
    )
    ver = proc.stdout.strip()
    if proc.returncode != 0 or not ver:
        raise SystemExit(f"ERROR: could not read R packageVersion for {pkg}: {proc.stderr}")
    return ver


def reconcile_crossed_occurrence_models(df: pd.DataFrame) -> dict[str, Any]:
    """Compare occurrence-weighted OLS, genus-weighted OLS, and LMMs with study and/or genus intercepts."""
    req = ["abs_ph_dev", "guild", "genus", "paper_ID"]
    sub = df.dropna(subset=req).copy()
    with tempfile.TemporaryDirectory(prefix="hyphae-recon-") as td:
        in_csv = Path(td) / "occ.csv"
        out_json = Path(td) / "res.json"
        sub[req].to_csv(in_csv, index=False)
        r_script = (
            "suppressPackageStartupMessages({library(lme4); library(jsonlite)})\n"
            f'df <- read.csv("{in_csv}", stringsAsFactors = FALSE)\n'
            'df$guild <- factor(df$guild, levels = c("soil_saprotroph", "ectomycorrhizal", "plant_pathogen"))\n'
            "ecm <- function(m) as.numeric(fixef(m)[\"guildectomycorrhizal\"])\n"
            "ols <- lm(abs_ph_dev ~ guild, data = df)\n"
            "m_study <- lmer(abs_ph_dev ~ guild + (1 | paper_ID), data = df, REML = TRUE)\n"
            "m_genus <- lmer(abs_ph_dev ~ guild + (1 | genus), data = df, REML = TRUE)\n"
            "m_cross <- lmer(abs_ph_dev ~ guild + (1 | genus) + (1 | paper_ID), data = df, REML = TRUE)\n"
            "fe_study <- lm(abs_ph_dev ~ guild + factor(paper_ID), data = df)\n"
            "gm <- aggregate(abs_ph_dev ~ genus + guild, data = df, FUN = mean)\n"
            "cnt <- as.data.frame(table(genus = df$genus), stringsAsFactors = FALSE)\n"
            "names(cnt) <- c(\"genus\", \"n_occ\")\n"
            "gm <- merge(gm, cnt, by = \"genus\")\n"
            "g_ols <- lm(abs_ph_dev ~ guild, data = gm)\n"
            "g_wols <- lm(abs_ph_dev ~ guild, data = gm, weights = n_occ)\n"
            "re <- ranef(m_cross, condVar = TRUE)$genus\n"
            "vc <- as.data.frame(VarCorr(m_cross))\n"
            "gvar <- as.numeric(vc$vcov[vc$grp == \"genus\"])\n"
            "pv <- as.numeric(attr(re, \"postVar\")[1, 1, ])\n"
            "bl <- data.frame(genus = rownames(re), blup = as.numeric(re[, 1]), post_var = pv, stringsAsFactors = FALSE)\n"
            "bl$shrinkage <- 1 - bl$post_var / gvar\n"
            "bl <- merge(bl, gm[, c(\"genus\", \"guild\", \"n_occ\")], by = \"genus\")\n"
            "guilds <- c(\"ectomycorrhizal\", \"soil_saprotroph\", \"plant_pathogen\")\n"
            "by_guild <- list()\n"
            "for (g in guilds) {\n"
            "  b <- bl[bl$guild == g, ]\n"
            "  f <- sort(b$n_occ, decreasing = TRUE)\n"
            "  by_guild[[g]] <- list(\n"
            "    n_genera = nrow(b),\n"
            "    n_occurrences = sum(f),\n"
            "    mean_blup = mean(b$blup),\n"
            "    occurrence_weighted_mean_blup = sum(b$blup * b$n_occ) / sum(b$n_occ),\n"
            "    mean_shrinkage = mean(b$shrinkage),\n"
            "    occurrence_weighted_mean_shrinkage = sum(b$shrinkage * b$n_occ) / sum(b$n_occ),\n"
            "    median_shrinkage = median(b$shrinkage),\n"
            "    min_shrinkage = min(b$shrinkage),\n"
            "    max_shrinkage = max(b$shrinkage),\n"
            "    median_occurrences_per_genus = median(f),\n"
            "    max_occurrences_per_genus = max(f),\n"
            "    top1_occurrence_share = f[1] / sum(f),\n"
            "    top5_occurrence_share = sum(f[1:min(5, length(f))]) / sum(f),\n"
            "    top10_occurrence_share = sum(f[1:min(10, length(f))]) / sum(f)\n"
            "  )\n"
            "}\n"
            "res <- list(\n"
            "  n_obs = nrow(df),\n"
            "  n_genera = length(unique(df$genus)),\n"
            "  n_studies = length(unique(df$paper_ID)),\n"
            "  occurrence_weighted_ols_ecm = as.numeric(coef(ols)[\"guildectomycorrhizal\"]),\n"
            "  genus_equal_ols_on_genus_means_ecm = as.numeric(coef(g_ols)[\"guildectomycorrhizal\"]),\n"
            "  occurrence_weighted_ols_on_genus_means_ecm = as.numeric(coef(g_wols)[\"guildectomycorrhizal\"]),\n"
            "  study_only_lmm_ecm = ecm(m_study),\n"
            "  genus_only_lmm_ecm = ecm(m_genus),\n"
            "  crossed_lmm_ecm = ecm(m_cross),\n"
            "  study_fixed_effects_ols_ecm = as.numeric(coef(fe_study)[\"guildectomycorrhizal\"]),\n"
            "  genus_var = gvar,\n"
            '  study_var = as.numeric(vc$vcov[vc$grp == "paper_ID"]),\n'
            '  resid_var = as.numeric(vc$vcov[vc$grp == "Residual"]),\n'
            "  by_guild = by_guild\n"
            ")\n"
            f'writeLines(toJSON(res, auto_unbox = TRUE, digits = 17), "{out_json}")\n'
        )
        proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise SystemExit(f"ERROR: occurrence-model reconciliation failed: {proc.stdout} {proc.stderr}")
        res = json.loads(out_json.read_text(encoding="utf-8"))
    return res


def fit_crossed_lme4_occurrence(
    df: pd.DataFrame,
    model_name: str,
    include_depth: bool = False,
) -> dict[str, Any]:
    """Fit crossed random-effects LMM abs_ph_dev ~ guild [+ depth_within_study] + (1|genus) + (1|paper_ID) via R lme4."""
    req_cols = ["abs_ph_dev", "guild", "genus", "paper_ID"] + (["depth_within_study"] if include_depth else [])
    sub = df.dropna(subset=req_cols).copy()
    formula_rhs = "guild + depth_within_study + (1 | genus) + (1 | paper_ID)" if include_depth else "guild + (1 | genus) + (1 | paper_ID)"
    with tempfile.TemporaryDirectory(prefix="hyphae-lme4-") as td:
        in_csv = Path(td) / "occ.csv"
        out_json = Path(td) / "res.json"
        sub[req_cols].to_csv(in_csv, index=False)
        r_script = (
            "suppressPackageStartupMessages({library(lme4); library(jsonlite)})\n"
            f'df <- read.csv("{in_csv}", stringsAsFactors = FALSE)\n'
            'df$guild <- factor(df$guild, levels = c("soil_saprotroph", "ectomycorrhizal", "plant_pathogen"))\n'
            f"m <- lmer(abs_ph_dev ~ {formula_rhs}, data = df, REML = TRUE)\n"
            "cf <- summary(m)$coefficients\n"
            "vc <- as.data.frame(VarCorr(m))\n"
            "cov_m <- as.matrix(vcov(m))\n"
            'g_names <- c("guildectomycorrhizal", "guildplant_pathogen")\n'
            "b_g <- cf[g_names, 1]\n"
            "cov_g <- cov_m[g_names, g_names, drop = FALSE]\n"
            "wald_chi2 <- as.numeric(t(b_g) %*% solve(cov_g) %*% b_g)\n"
            "msgs <- m@optinfo$conv$lme4$messages\n"
            "if (is.null(msgs)) msgs <- character(0)\n"
            "res <- list(\n"
            "  n_obs = nrow(df),\n"
            "  n_genera = length(unique(df$genus)),\n"
            "  n_studies = length(unique(df$paper_ID)),\n"
            "  converged = (length(msgs) == 0),\n"
            "  warnings = as.list(msgs),\n"
            "  wald_chi2 = wald_chi2,\n"
            "  df = 2L,\n"
            '  genus_var = as.numeric(vc$vcov[vc$grp == "genus"]),\n'
            '  study_var = as.numeric(vc$vcov[vc$grp == "paper_ID"]),\n'
            '  resid_var = as.numeric(vc$vcov[vc$grp == "Residual"]),\n'
            '  ecm_est = as.numeric(cf["guildectomycorrhizal", 1]),\n'
            '  ecm_se = as.numeric(cf["guildectomycorrhizal", 2]),\n'
            '  pp_est = as.numeric(cf["guildplant_pathogen", 1]),\n'
            '  pp_se = as.numeric(cf["guildplant_pathogen", 2]),\n'
            '  lme4_version = as.character(packageVersion("lme4"))\n'
            ")\n"
            + (
                'res$depth_est <- as.numeric(cf["depth_within_study", 1])\n'
                'res$depth_se <- as.numeric(cf["depth_within_study", 2])\n'
                if include_depth else ""
            )
            + f'writeLines(toJSON(res, auto_unbox = TRUE, digits = 17), "{out_json}")\n'
        )
        proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise SystemExit(f"ERROR: R lme4 failed for {model_name}: {proc.stdout} {proc.stderr}")
        res = json.loads(out_json.read_text(encoding="utf-8"))

    ecm_est = float(res["ecm_est"])
    ecm_se = float(res["ecm_se"])
    ecm_p = float(2.0 * stats.norm.sf(abs(ecm_est / ecm_se)))
    pp_est = float(res["pp_est"])
    pp_se = float(res["pp_se"])
    pp_p = float(2.0 * stats.norm.sf(abs(pp_est / pp_se)))
    wald_chi2 = float(res["wald_chi2"])
    p_omnibus = float(stats.chi2.sf(wald_chi2, df=2))

    # Also compute two-way cluster-robust OLS (Cameron-Gelbach-Miller) on genus x paper_ID as cross-check
    ols_formula = (
        "abs_ph_dev ~ C(guild, Treatment(reference='soil_saprotroph')) + depth_within_study"
        if include_depth else
        "abs_ph_dev ~ C(guild, Treatment(reference='soil_saprotroph'))"
    )
    ols_fit = smf.ols(ols_formula, data=sub).fit()
    g_codes = pd.Categorical(sub["genus"]).codes
    p_codes = pd.Categorical(sub["paper_ID"]).codes
    gp_codes = pd.Categorical(sub["genus"].astype(str) + "|" + sub["paper_ID"].astype(str)).codes
    cov_2w = (
        ols_fit.get_robustcov_results(cov_type="cluster", groups=g_codes).cov_params()
        + ols_fit.get_robustcov_results(cov_type="cluster", groups=p_codes).cov_params()
        - ols_fit.get_robustcov_results(cov_type="cluster", groups=gp_codes).cov_params()
    )
    ecm_ols_key = [nm for nm in ols_fit.params.index if "[T.ectomycorrhizal]" in nm][0]
    ecm_ols_idx = list(ols_fit.params.index).index(ecm_ols_key)
    ecm_ols_est = float(ols_fit.params[ecm_ols_key])
    ecm_ols_se = float(np.sqrt(max(0.0, cov_2w[ecm_ols_idx, ecm_ols_idx])))
    ecm_ols_p = float(2.0 * stats.norm.sf(abs(ecm_ols_est / ecm_ols_se))) if ecm_ols_se > 0 else float("nan")

    contrasts = {
        "C(guild, Treatment(reference='soil_saprotroph'))[T.ectomycorrhizal]": {
            "estimate": ecm_est,
            "se": ecm_se,
            "ci_low": float(ecm_est - Z_975 * ecm_se),
            "ci_high": float(ecm_est + Z_975 * ecm_se),
            "p": ecm_p,
        },
        "C(guild, Treatment(reference='soil_saprotroph'))[T.plant_pathogen]": {
            "estimate": pp_est,
            "se": pp_se,
            "ci_low": float(pp_est - Z_975 * pp_se),
            "ci_high": float(pp_est + Z_975 * pp_se),
            "p": pp_p,
        },
    }
    out: dict[str, Any] = {
        "model": model_name,
        "n_obs": int(res["n_obs"]),
        "n_groups": int(res["n_studies"]),
        "n_genera": int(res["n_genera"]),
        "n_studies": int(res["n_studies"]),
        "converged": bool(res["converged"]),
        "stable": bool(res["converged"] and np.isfinite(wald_chi2) and float(res["genus_var"]) > 0.0 and float(res["study_var"]) > 0.0),
        "wald_chi2": wald_chi2,
        "df": 2,
        "p_omnibus": p_omnibus,
        "p_value": ecm_p,
        "ecm_coef": ecm_est,
        "ecm_se": ecm_se,
        "ecm_ci_low": float(ecm_est - Z_975 * ecm_se),
        "ecm_ci_high": float(ecm_est + Z_975 * ecm_se),
        "ecm_p": ecm_p,
        "pp_coef": pp_est,
        "pp_ci_low": float(pp_est - Z_975 * pp_se),
        "pp_ci_high": float(pp_est + Z_975 * pp_se),
        "pp_p": pp_p,
        "group_var": float(res["study_var"]),
        "genus_var": float(res["genus_var"]),
        "study_var": float(res["study_var"]),
        "resid_var": float(res["resid_var"]),
        "contrasts": contrasts,
        "warnings": [f"{model_name}: {w}" for w in res.get("warnings", [])],
        "method": "lme4_lmer_reml_crossed_genus_study_1df_contrast",
        "lme4_version": str(res["lme4_version"]),
        "twoway_cluster_ols_crosscheck": {
            "ecm_est": ecm_ols_est,
            "ecm_se": ecm_ols_se,
            "ecm_ci_low": float(ecm_ols_est - Z_975 * ecm_ols_se),
            "ecm_ci_high": float(ecm_ols_est + Z_975 * ecm_ols_se),
            "ecm_p": ecm_ols_p,
        },
    }
    if include_depth:
        d_est = float(res["depth_est"])
        d_se = float(res["depth_se"])
        out["depth_coef"] = d_est
        out["depth_se"] = d_se
        out["depth_p"] = float(2.0 * stats.norm.sf(abs(d_est / d_se)))
    return out



def _crosscheck_entry(res: dict[str, Any]) -> dict[str, Any]:
    """Record one optimizer cross-check, including a computed did-not-converge result."""
    def num(v: Any) -> float | None:
        if v is None:
            return None
        try:
            fv = float(v)
        except (TypeError, ValueError):
            return None
        return None if not np.isfinite(fv) else fv

    converged = bool(res.get("converged")) and not res.get("error")
    status = "converged" if converged else "did not converge"
    err = res.get("error")
    err_class = res.get("error_class")
    if not converged and err_class is None:
        err_class = "OptimizerDidNotConverge"
        if err is None:
            err = "OptimizerDidNotConverge: optimizer reported converged=False"
    return {
        "ecm_coef": num(res.get("ecm_coef")),
        "ecm_se": num(res.get("ecm_se")),
        "ecm_p": num(res.get("ecm_p")),
        "group_var": num(res.get("group_var")),
        "converged": converged,
        "status": status,
        "error_class": None if converged else err_class,
        "error": None if converged else err,
        "n_warnings": len(res.get("warnings") or []),
    }


def fit_multi_covariate_lmm(
    df: pd.DataFrame,
    covariates: list[str],
    group_col: str,
    model_name: str,
    optimizer: str = "powell",
) -> dict[str, Any]:
    """Fit std_breadth ~ C(guild, Treatment(reference='soil_saprotroph')) + cov1 + cov2 + ... + (1|group_col)."""
    sub = df.dropna(subset=["std_breadth", "guild", group_col] + covariates).copy()
    sub[group_col] = sub[group_col].astype(str)
    cov_terms = []
    for c in covariates:
        cname = f"{c}_c"
        sub[cname] = sub[c].astype(np.float64) - float(sub[c].astype(np.float64).mean())
        cov_terms.append(cname)
    rhs = "C(guild, Treatment(reference='soil_saprotroph'))" + ((" + " + " + ".join(cov_terms)) if cov_terms else "")
    wlist: list[str] = []
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        md = MixedLM.from_formula(f"std_breadth ~ {rhs}", groups=group_col, data=sub)
        try:
            fit = md.fit(reml=True, method=optimizer)
        except Exception as exc:
            return {
                "model": model_name,
                "optimizer": optimizer,
                "n_obs": int(len(sub)),
                "n_groups": int(sub[group_col].nunique()),
                "converged": False,
                "stable": False,
                "status": "did not converge",
                "error_class": type(exc).__name__,
                "error": f"{type(exc).__name__}: {exc}",
                "ecm_coef": float("nan"),
                "ecm_se": float("nan"),
                "ecm_p": float("nan"),
                "group_var": float("nan"),
                "resid_var": float("nan"),
                "warnings": [f"{model_name}({optimizer}): {type(exc).__name__}: {exc}"],
            }
        for w in wrec:
            wlist.append(f"{model_name}({optimizer}): {w.category.__name__}: {w.message}")
    fe_names = [nm for nm in fit.fe_params.index if "C(guild" in nm]
    assert len(fe_names) == 2
    b_vec = fit.fe_params.loc[fe_names].to_numpy(dtype=np.float64)
    cov_mat = fit.cov_params().loc[fe_names, fe_names].to_numpy(dtype=np.float64)
    wald_chi2 = float(b_vec.T @ np.linalg.inv(cov_mat) @ b_vec)
    p_omnibus = float(stats.chi2.sf(wald_chi2, df=2))
    ecm_key = [nm for nm in fe_names if "ectomycorrhizal" in nm][0]
    pp_key = [nm for nm in fe_names if "plant_pathogen" in nm][0]
    ecm_est = float(fit.fe_params[ecm_key])
    ecm_se = float(fit.bse_fe[ecm_key])
    ecm_p = float(fit.pvalues[ecm_key])
    pp_est = float(fit.fe_params[pp_key])
    pp_se = float(fit.bse_fe[pp_key])
    pp_p = float(fit.pvalues[pp_key])
    group_var = float(fit.cov_re.iloc[0, 0]) if fit.cov_re.shape[0] > 0 else 0.0
    resid_var = float(fit.scale)
    cov_coefs = {
        c: {
            "estimate": float(fit.fe_params[f"{c}_c"]),
            "se": float(fit.bse_fe[f"{c}_c"]),
            "p": float(fit.pvalues[f"{c}_c"]),
        }
        for c in covariates
    }
    return {
        "model": model_name,
        "optimizer": optimizer,
        "n_obs": int(len(sub)),
        "n_groups": int(sub[group_col].nunique()),
        "converged": bool(fit.converged),
        "stable": bool(fit.converged and np.isfinite(wald_chi2) and np.isfinite(ecm_se) and ecm_se > 0),
        "status": "converged" if bool(fit.converged) else "did not converge",
        "error_class": None if bool(fit.converged) else "OptimizerDidNotConverge",
        "error": None if bool(fit.converged) else "OptimizerDidNotConverge: optimizer reported converged=False",
        "wald_chi2": wald_chi2,
        "df": 2,
        "p_omnibus": p_omnibus,
        "p_value": ecm_p,
        "ecm_coef": ecm_est,
        "ecm_se": ecm_se,
        "ecm_ci_low": float(ecm_est - Z_975 * ecm_se),
        "ecm_ci_high": float(ecm_est + Z_975 * ecm_se),
        "ecm_p": ecm_p,
        "pp_coef": pp_est,
        "pp_se": pp_se,
        "pp_ci_low": float(pp_est - Z_975 * pp_se),
        "pp_ci_high": float(pp_est + Z_975 * pp_se),
        "pp_p": pp_p,
        "group_var": group_var,
        "resid_var": resid_var,
        "covariate_coefs": cov_coefs,
        "warnings": wlist,
        "counts": {g: int((sub["guild"] == g).sum()) for g in TARGET_GUILDS},
        "method": "mixedlm_reml_wald_1df_contrast",
    }


def resolve_cross_paper_duplicates_local(df: pd.DataFrame, key_cols: list[str]) -> pd.Series:
    counts = (
        df.groupby(key_cols + ["paper_ID"], sort=True)
        .size()
        .reset_index(name="n_samples_in_loc")
        .sort_values(key_cols + ["n_samples_in_loc", "paper_ID"], ascending=[True] * len(key_cols) + [False, True])
    )
    winners = counts.drop_duplicates(subset=key_cols, keep="first")[key_cols + ["paper_ID"]].rename(
        columns={"paper_ID": "_winner_paper"}
    )
    merged = df[key_cols + ["paper_ID"]].merge(winners, on=key_cols, how="left")
    return pd.Series((merged["paper_ID"].values == merged["_winner_paper"].values), index=df.index)


def independent_bh(pvalues: np.ndarray) -> np.ndarray:
    """Independent Benjamini-Hochberg calculation used to verify the FDR output."""
    values = np.asarray(pvalues, dtype=np.float64)
    n = len(values)
    order = np.argsort(values, kind="mergesort")
    adjusted = np.empty(n, dtype=np.float64)
    running = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        running = min(running, float(values[idx]) * n / rank)
        adjusted[idx] = running
    return adjusted


def make_test(
    name: str,
    hypothesis: str,
    effect_size: float,
    effect_size_metric: str,
    ci_low: float,
    ci_high: float,
    p_value: float,
    n: int,
    family: str,
    method: str,
    extra_notes: str,
    alternative: str = "two-sided",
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
        "_method": method,
        "_extra_notes": extra_notes,
    }




def site_habitat_table(samples_sub: pd.DataFrame, ph_col: str, spatial_col: str) -> pd.DataFrame:
    """Modal environment_type per study x spatial cell; ties broken by alphabetical class name."""
    valid = samples_sub[samples_sub[ph_col].notna()].copy()
    counts = (
        valid.groupby(["paper_ID", spatial_col, "environment_type"], sort=True)
        .size()
        .reset_index(name="n")
    )
    counts = counts.sort_values(
        ["paper_ID", spatial_col, "n", "environment_type"],
        ascending=[True, True, False, True],
    )
    modal = counts.drop_duplicates(subset=["paper_ID", spatial_col], keep="first")
    n_classes = (
        valid.groupby(["paper_ID", spatial_col], sort=True)["environment_type"]
        .nunique()
        .reset_index(name="n_habitat_classes")
    )
    out = modal[["paper_ID", spatial_col, "environment_type"]].merge(
        n_classes, on=["paper_ID", spatial_col], how="left"
    )
    return out.rename(columns={"environment_type": "habitat_class"})


def compute_habitat_conditioned_breadth(
    samples_sub: pd.DataFrame,
    occ_df: pd.DataFrame,
    tax_df: pd.DataFrame,
    ph_col: str,
    presence_col: str,
    spatial_col: str,
    metric: str,
    min_occ: int,
    n_null_draws: int,
    namespace: str,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """SD breadth minus the mean SD of null draws stratified to each genus's own habitat composition."""
    base, occ_cells, _bg = compute_genus_breadth_df(
        samples_sub,
        occ_df,
        tax_df,
        ph_col=ph_col,
        presence_col=presence_col,
        spatial_col=spatial_col,
        metric=metric,
        correction="null_diff",
        min_occ=min_occ,
        n_null_draws=n_null_draws,
        n_subsample_draws=1,
        namespace=f"{namespace}:unconditioned_reference",
    )
    if len(base) == 0:
        return base, {}

    hab = site_habitat_table(samples_sub, ph_col, spatial_col)
    valid = samples_sub[samples_sub[ph_col].notna()].copy()
    site_agg = (
        valid.groupby(["paper_ID", spatial_col], sort=True)
        .agg(site_ph=(ph_col, "mean"))
        .reset_index()
    )
    site_agg = site_agg.merge(hab, on=["paper_ID", spatial_col], how="left")
    assert site_agg["habitat_class"].notna().all()

    occ_h = occ_cells.merge(
        site_agg[["paper_ID", spatial_col, "habitat_class"]],
        on=["paper_ID", spatial_col],
        how="left",
    )
    assert occ_h["habitat_class"].notna().all()

    bg_by_class: dict[str, np.ndarray] = {}
    for cls, grp in site_agg.groupby("habitat_class", sort=True):
        bg_by_class[str(cls)] = grp["site_ph"].to_numpy(dtype=np.float64)

    rows = []
    n_draws_with_replacement = 0
    for g, grp in occ_h.groupby("genus", sort=True):
        g = str(g)
        if g not in set(base["genus"].astype(str)):
            continue
        arr = grp["site_ph"].to_numpy(dtype=np.float64)
        obs = raw_breadth(arr, metric)
        class_counts = grp["habitat_class"].astype(str).value_counts().to_dict()
        rng = seeded_rng(f"{namespace}:habitat_null:{metric}:{g}")
        vals = np.empty(n_null_draws, dtype=np.float64)
        for d in range(n_null_draws):
            parts = []
            for cls in sorted(class_counts):
                m = int(class_counts[cls])
                pool = bg_by_class[cls]
                replace = m > len(pool)
                if replace:
                    n_draws_with_replacement += 1
                parts.append(pool[rng.choice(len(pool), size=m, replace=replace)])
            vals[d] = raw_breadth(np.concatenate(parts), metric)
        null_mean = float(np.mean(vals))
        rows.append({"genus": g, "std_breadth_habitat": float(obs - null_mean), "null_mean_habitat": null_mean})

    hab_df = pd.DataFrame(rows)
    out = base.drop(columns=["std_breadth"]).merge(hab_df, on="genus", how="inner")
    out = out.rename(columns={"std_breadth_habitat": "std_breadth"})
    assert len(out) == len(base)
    meta = {
        "n_background_sites": int(len(site_agg)),
        "n_sites_with_mixed_habitat": int((site_agg["n_habitat_classes"] > 1).sum()),
        "background_sites_by_class": {
            str(k): int(v) for k, v in site_agg["habitat_class"].value_counts().sort_index().items()
        },
        "n_class_draws_with_replacement": int(n_draws_with_replacement),
        "site_habitat_rule": "modal environment_type within study x 0.01-deg cell; ties -> alphabetically first class",
    }
    return out.sort_values("genus").reset_index(drop=True), meta


def ols_guild_with_covariate(df: pd.DataFrame, covariate: str) -> dict[str, Any]:
    sub = df.dropna(subset=["std_breadth", "guild", covariate]).copy()
    fit = smf.ols(
        f"std_breadth ~ C(guild, Treatment(reference='soil_saprotroph')) + {covariate}",
        data=sub,
    ).fit()
    fe_g = [nm for nm in fit.params.index if "C(guild" in nm]
    assert len(fe_g) == 2
    r_mat = np.zeros((2, len(fit.params)))
    for ri, nm in enumerate(fe_g):
        r_mat[ri, list(fit.params.index).index(nm)] = 1.0
    ft = fit.f_test(r_mat)
    ecm_name = [nm for nm in fe_g if "ectomycorrhizal" in nm][0]
    pp_name = [nm for nm in fe_g if "plant_pathogen" in nm][0]
    ecm = float(fit.params[ecm_name])
    ecm_se = float(fit.bse[ecm_name])
    cov = float(fit.params[covariate])
    cov_se = float(fit.bse[covariate])
    return {
        "n": int(len(sub)),
        "partial_f": float(ft.fvalue),
        "p_value": float(ft.pvalue),
        "df_num": int(r_mat.shape[0]),
        "df_denom": int(fit.df_resid),
        "r2": float(fit.rsquared),
        "ecm_coef": ecm,
        "ecm_se": ecm_se,
        "ecm_ci_low": ecm - Z_975 * ecm_se,
        "ecm_ci_high": ecm + Z_975 * ecm_se,
        "ecm_p": float(fit.pvalues[ecm_name]),
        "pp_coef": float(fit.params[pp_name]),
        "pp_ci_low": float(fit.params[pp_name] - Z_975 * fit.bse[pp_name]),
        "pp_ci_high": float(fit.params[pp_name] + Z_975 * fit.bse[pp_name]),
        "covariate": covariate,
        "covariate_coef": cov,
        "covariate_se": cov_se,
        "covariate_ci_low": cov - Z_975 * cov_se,
        "covariate_ci_high": cov + Z_975 * cov_se,
        "covariate_p": float(fit.pvalues[covariate]),
        "counts": {g: int((sub["guild"] == g).sum()) for g in TARGET_GUILDS},
    }


def lmm_guild_with_covariate(
    df: pd.DataFrame,
    covariate: str,
    group_col: str,
    model_name: str,
) -> dict[str, Any]:
    sub = df.dropna(subset=["std_breadth", "guild", covariate, group_col]).copy()
    sub[group_col] = sub[group_col].astype(str)
    wlist: list[str] = []
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        md = MixedLM.from_formula(
            f"std_breadth ~ C(guild, Treatment(reference='soil_saprotroph')) + {covariate}",
            groups=group_col,
            data=sub,
        )
        fit = md.fit(reml=True, method="powell")
        for w in wrec:
            wlist.append(f"{model_name}: {w.category.__name__}: {w.message}")
    fe_names = [nm for nm in fit.fe_params.index if "C(guild" in nm]
    assert len(fe_names) == 2
    b_vec = fit.fe_params.loc[fe_names].to_numpy(dtype=np.float64)
    cov_mat = fit.cov_params().loc[fe_names, fe_names].to_numpy(dtype=np.float64)
    wald_chi2 = float(b_vec.T @ np.linalg.inv(cov_mat) @ b_vec)
    p_omnibus = float(stats.chi2.sf(wald_chi2, df=2))
    ecm_name = [nm for nm in fe_names if "ectomycorrhizal" in nm][0]
    pp_name = [nm for nm in fe_names if "plant_pathogen" in nm][0]
    ecm = float(fit.fe_params[ecm_name])
    ecm_se = float(fit.bse_fe[ecm_name])
    group_var = float(fit.cov_re.iloc[0, 0]) if fit.cov_re.shape[0] > 0 else 0.0
    stable = bool(
        fit.converged
        and np.isfinite(wald_chi2)
        and np.isfinite(ecm)
        and np.isfinite(ecm_se)
        and group_var > 0.0
        and np.isfinite(p_omnibus)
    )
    return {
        "model": model_name,
        "n_obs": int(len(sub)),
        "n_groups": int(sub[group_col].nunique()),
        "converged": bool(fit.converged),
        "stable": stable,
        "wald_chi2": wald_chi2,
        "p_value": p_omnibus,
        "group_var": group_var,
        "resid_var": float(fit.scale),
        "ecm_coef": ecm,
        "ecm_se": ecm_se,
        "ecm_ci_low": ecm - Z_975 * ecm_se,
        "ecm_ci_high": ecm + Z_975 * ecm_se,
        "ecm_p": float(fit.pvalues[ecm_name]),
        "pp_coef": float(fit.fe_params[pp_name]),
        "pp_ci_low": float(fit.fe_params[pp_name] - Z_975 * fit.bse_fe[pp_name]),
        "pp_ci_high": float(fit.fe_params[pp_name] + Z_975 * fit.bse_fe[pp_name]),
        "covariate_coef": float(fit.fe_params[covariate]),
        "warnings": wlist,
        "counts": {g: int((sub["guild"] == g).sum()) for g in TARGET_GUILDS},
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 2 confirmation analysis for hyphae-2026-0005.")
    parser.add_argument("--input-dir", default="nodes/hyphae-2026-0005/data/input")
    parser.add_argument("--output-dir", default="nodes/hyphae-2026-0005/data/output")
    parser.add_argument("--candidates-md", default="nodes/hyphae-2026-0005/data/input/CANDIDATES.md")
    parser.add_argument("--split-csv", default="nodes/hyphae-2026-0005/data/input/between_study_split.csv")
    parser.add_argument("--design-freeze", default="nodes/hyphae-2026-0005/data/input/design_freeze.json")
    parser.add_argument("--schema-path", default="schema/stats.schema.json")
    parser.add_argument("--node0001-parquet", default="nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet")
    parser.add_argument("--node0002-parquet", default="nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet")
    parser.add_argument("--node0003-parquet", default="nodes/hyphae-2026-0003/data/input/forest_soil_ph_samples.parquet")
    parser.add_argument("--node0004-parquet", default="nodes/hyphae-2026-0004/data/input/root_soil_richness_samples.parquet")
    args = parser.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    cand_path = Path(args.candidates_md)
    split_path = Path(args.split_csv)
    freeze_path = Path(args.design_freeze)
    schema_path = Path(args.schema_path)

    # Pinned full-file freeze gate: first check after parsing arguments, before any writes.
    require_pinned_freeze(freeze_path)

    # HARD GATE 1: CANDIDATES.md parsing
    expected_candidates_sha = PINNED_CANDIDATES_SHA256
    live_candidates_sha = sha256_file(cand_path) if cand_path.is_file() else ""
    if live_candidates_sha != expected_candidates_sha:
        raise SystemExit(
            f"ERROR: bundled CANDIDATES.md sha256 mismatch: live={live_candidates_sha}, expected={expected_candidates_sha}"
        )
    exp = parse_candidates_bs2(cand_path)

    samples = pd.read_parquet(in_dir / "natural_soil_samples.parquet")
    samples["sample_ID"] = samples["sample_ID"].astype(str)
    samples["paper_ID"] = samples["paper_ID"].astype(str)
    occ = pd.read_parquet(in_dir / "guild_occurrences_rarefied.parquet")
    tax = pd.read_parquet(in_dir / "target_genera_taxonomy.parquet")
    cascade = pd.read_parquet(in_dir / "cohort_filtering_summary.parquet")
    build_meta = json.loads(str(cascade.loc[cascade["step"] == "metadata_json", "detail"].iloc[0]))

    # HARD GATE 2: design_freeze.json existence + hash verification
    freeze = verify_design_freeze(freeze_path, split_path, samples)

    # HARD GATE 3: live cohort reconciliation against CANDIDATES.md
    ov_all = compute_overlap_0001_0004(
        samples,
        Path(args.node0001_parquet),
        Path(args.node0002_parquet),
        Path(args.node0003_parquet),
        Path(args.node0004_parquet),
    )
    sp_df = pd.read_csv(split_path)
    sp_bs2 = sp_df[sp_df["candidate"] == "A_pH_breadth"]
    exp_split_disc_samples = int(sp_bs2.loc[sp_bs2["set"] == "discovery", "n_samples"].sum())
    exp_split_conf_samples = int(sp_bs2.loc[sp_bs2["set"] == "confirmation", "n_samples"].sum())
    reconcile_checks = {
        "n_samples": (int(len(samples)), exp["n_samples"]),
        "n_studies": (int(samples["paper_ID"].nunique()), exp["n_studies"]),
        "n_coords": (int(build_meta["n_unique_coords"]), exp["n_coords"]),
        "n_disc_studies": (int(build_meta["n_discovery_studies"]), exp["n_disc_studies"]),
        "n_conf_studies": (int(build_meta["n_confirmation_studies"]), exp["n_conf_studies"]),
        "n_disc_samples_candidates_vs_split_csv": (int(exp["n_disc_samples"]), exp_split_disc_samples),
        "n_conf_samples_candidates_vs_split_csv": (int(exp["n_conf_samples"]), exp_split_conf_samples),
        "n_disc_samples_live_vs_candidates": (int(build_meta["n_discovery_samples"]), int(exp["n_disc_samples"])),
        "n_conf_samples_live_vs_candidates": (int(build_meta["n_confirmation_samples"]), int(exp["n_conf_samples"])),
        "n_disc_samples_live_vs_split_csv": (int(build_meta["n_discovery_samples"]), exp_split_disc_samples),
        "n_conf_samples_live_vs_split_csv": (int(build_meta["n_confirmation_samples"]), exp_split_conf_samples),
        "ov_union_samples": (int(ov_all["union_0001_0004_primary67"]["samples"]), exp["ov_samples"]),
        "ov_union_studies": (int(ov_all["union_0001_0004_primary67"]["studies"]), exp["ov_studies"]),
        "ov_union_coords": (int(ov_all["union_0001_0004_primary67"]["coordinates"]), exp["ov_coords"]),
    }
    mismatches = {k: v for k, v in reconcile_checks.items() if v[0] != v[1]}
    if mismatches:
        raise SystemExit(f"ERROR: CANDIDATES.md BS2 reconciliation failed: {mismatches}")

    options_evaluated_count = len(freeze["options_evaluated"])
    assert options_evaluated_count == EXPECTED_DISCOVERY_OPTIONS, (
        f"Expected {EXPECTED_DISCOVERY_OPTIONS} evaluated discovery options, got {options_evaluated_count}"
    )
    study_ids_total = set(samples["paper_ID"].astype(str))
    study_ids_discovery = set(samples.loc[samples["split_set"] == "discovery", "paper_ID"].astype(str))
    study_ids_confirmation = set(samples.loc[samples["split_set"] == "confirmation", "paper_ID"].astype(str))
    split_partition_valid = bool(
        len(study_ids_total) > 0
        and study_ids_discovery.isdisjoint(study_ids_confirmation)
        and study_ids_discovery | study_ids_confirmation == study_ids_total
    )
    assert split_partition_valid, "Discovery and confirmation studies do not partition the cohort."
    n_studies_total = len(study_ids_total)
    discovery_study_proportion = len(study_ids_discovery) / n_studies_total
    confirmation_study_proportion = len(study_ids_confirmation) / n_studies_total

    final_out_dir = out_dir
    staging = tempfile.TemporaryDirectory(prefix="hyphae-0005-phase2-")
    atexit.register(staging.cleanup)
    out_dir = Path(staging.name)

    metric = str(freeze["chosen_metric"])
    corr = str(freeze["chosen_prevalence_correction"])
    min_occ = int(freeze["chosen_min_occ"])
    n_null = int(freeze["n_null_draws"])
    n_sub = int(freeze["n_subsample_draws"])

    conf_all = samples[samples["split_set"] == "confirmation"].copy()
    disc_all = samples[samples["split_set"] == "discovery"].copy()
    conf_dedup001 = conf_all[conf_all["keep_dedup_001deg"]].copy()

    tests_raw: list[dict[str, Any]] = []

    # =========================================================================
    # 1. PRIMARY TEST & PAIRWISE TESTS (CONFIRMATION SET ONLY)
    # =========================================================================
    conf_tbl, conf_occ_cells, conf_bg_ph = compute_genus_breadth_df(
        conf_dedup001, occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="conf_primary",
    )
    conf_tbl.to_csv(out_dir / "confirmation_genus_breadth.csv", index=False)

    kw_pri = kw_with_epsilon2_ci(conf_tbl, "primary")
    tests_raw.append(
        make_test(
            name="primary_kw_guild_ph_breadth",
            hypothesis="Across confirmation-set natural-soil studies, standardized SoilGrids pH niche breadth differs among ectomycorrhizal, soil_saprotroph, and plant_pathogen fungal genera.",
            effect_size=kw_pri["epsilon2"],
            effect_size_metric="kruskal_wallis_epsilon_squared",
            ci_low=kw_pri["ci_low"],
            ci_high=kw_pri["ci_high"],
            p_value=kw_pri["p_value"],
            n=kw_pri["n"],
            family="primary_and_pairwise",
            method=kw_pri["method"],
            extra_notes=(
                f"H={kw_pri['H']:.4f}; df={kw_pri['df']}; counts={json.dumps(kw_pri['counts'], sort_keys=True)}; "
                f"medians={json.dumps({k: round(v, 4) for k, v in kw_pri['medians'].items()}, sort_keys=True)}; "
                f"ci_half_width={kw_pri['ci_half_width']:.4f}; mde_80pct={kw_pri['mde_80']:.4f}; "
                f"metric={metric}; correction={corr}; min_occ={min_occ}"
            ),
        )
    )

    pw_rows = []
    for g1, g2, slug in GUILD_PAIRS:
        a = conf_tbl.loc[conf_tbl["guild"] == g1, "std_breadth"].to_numpy(dtype=np.float64)
        b = conf_tbl.loc[conf_tbl["guild"] == g2, "std_breadth"].to_numpy(dtype=np.float64)
        pw = mw_pairwise_hl(a, b, slug)
        pw_rows.append({"pair": slug, "guild_1": g1, "guild_2": g2, **pw})
        tests_raw.append(
            make_test(
                name=f"pairwise_mw_{slug}",
                hypothesis=f"Standardized SoilGrids pH breadth differs between {g1} and {g2} genera on confirmation set.",
                effect_size=pw["hl_shift"],
                effect_size_metric="hodges_lehmann_shift_std_breadth",
                ci_low=pw["ci_low"],
                ci_high=pw["ci_high"],
                p_value=pw["p_value"],
                n=pw["n_total"],
                family="primary_and_pairwise",
                method=pw["method"],
                extra_notes=(
                    f"U={pw['U']:.1f}; n1={pw['n1']}; n2={pw['n2']}; "
                    f"rank_biserial={pw['rank_biserial']:.4f}; has_ties={pw['has_ties']}"
                ),
            )
        )
    pd.DataFrame(pw_rows).to_csv(out_dir / "pairwise_guild_comparisons.csv", index=False)

    # =========================================================================
    # 2. MIXED MODELS (Family, Order, Occurrence-level Study RE)
    # =========================================================================
    lmm_fam = fit_guild_lmm(conf_tbl, "std_breadth", "Family", "lmm_breadth_guild_family")
    lmm_ord = fit_guild_lmm(conf_tbl, "std_breadth", "Order", "lmm_breadth_guild_order")

    # Occurrence-level model with crossed random effects: abs(site_ph - genus_mean_ph) ~ guild + (1 | genus) + (1 | paper_ID)
    retained_meta = conf_tbl[["genus", "guild", "mean_ph"]].copy()
    occ_mod_df = conf_occ_cells.merge(retained_meta, on="genus", how="inner")
    occ_mod_df["abs_ph_dev"] = np.abs(occ_mod_df["site_ph"] - occ_mod_df["mean_ph"])
    lmm_occ = fit_crossed_lme4_occurrence(occ_mod_df, "lmm_occurrence_level_study", include_depth=False)

    lmm_all = [lmm_fam, lmm_ord, lmm_occ]
    lmm_csv_rows = []
    for lm in lmm_all:
        lm_ecm_keys = [nm for nm in lm["contrasts"] if "[T.ectomycorrhizal]" in nm]
        assert len(lm_ecm_keys) == 1
        lm_ecm = lm["contrasts"][lm_ecm_keys[0]]
        om_p = float(lm.get("p_omnibus", lm["p_value"]))
        is_occ = lm["model"] == "lmm_occurrence_level_study"
        lmm_csv_rows.append(
            {
                "model": lm["model"],
                "n_obs": lm["n_obs"],
                "n_groups": lm["n_groups"],
                "converged": lm["converged"],
                "wald_chi2": lm["wald_chi2"],
                "df": lm["df"],
                "p_value": lm_ecm["p"],
                "p_omnibus": om_p,
                "group_var": lm["group_var"],
                "genus_var": lm.get("genus_var", float("nan")),
                "resid_var": lm["resid_var"],
                "contrasts_json": json.dumps(lm["contrasts"], sort_keys=True),
                "n_warnings": len(lm["warnings"]),
            }
        )
        var_str = (
            f"n_genera={lm['n_genera']}; n_studies={lm['n_studies']}; genus_var={lm['genus_var']:.4f}; study_var={lm['study_var']:.4f}; resid_var={lm['resid_var']:.4f}"
            if is_occ else
            f"n_groups={lm['n_groups']}; group_var={lm['group_var']:.4f}; resid_var={lm['resid_var']:.4f}"
        )
        stage_str = "stage=revision_sensitivity; " if is_occ else ""
        tests_raw.append(
            make_test(
                name=lm["model"],
                hypothesis=(
                    f"ECM vs soil_saprotroph contrast in crossed genus+study mixed model {lm['model']} (confirmation set)."
                    if is_occ else
                    f"ECM vs soil_saprotroph contrast in mixed model {lm['model']} (confirmation set)."
                ),
                effect_size=lm_ecm["estimate"],
                effect_size_metric="lmm_ecm_vs_soil_saprotroph_coefficient",
                ci_low=lm_ecm["ci_low"],
                ci_high=lm_ecm["ci_high"],
                p_value=lm_ecm["p"],
                n=lm["n_obs"],
                family="mixed_models",
                method=lm["method"] if is_occ else "mixedlm_reml_wald_1df_contrast",
                extra_notes=(
                    f"{stage_str}df={lm['df']}; converged={lm['converged']}; {var_str}; "
                    f"contrasts={json.dumps({k: round(v['estimate'], 4) for k, v in lm['contrasts'].items()}, sort_keys=True)}; "
                    + omnibus_coefficient_note(
                        "Wald chi-square", lm["wald_chi2"], str(lm["df"]),
                        lm_ecm["estimate"], lm_ecm["p"], occurrence=is_occ, omnibus_p=om_p,
                    )
                ),
            )
        )
    pd.DataFrame(lmm_csv_rows).to_csv(out_dir / "lmm_summary.csv", index=False)

    # =========================================================================
    # 3. CONTROLS & SENSITIVITIES (sensitivities family)
    # =========================================================================
    def add_kw_sens(
        name: str,
        hyp: str,
        s_sub: pd.DataFrame,
        ph_col: str = "soilgrids_ph_0_5cm",
        pres_col: str = "present_1000",
        sp_col: str = "cell_001_id",
        m_use: str = metric,
        c_use: str = corr,
        mo_use: int = min_occ,
        dedup_study: bool = True,
        extra_prefix: str = "",
    ) -> dict[str, Any] | None:
        tdf, _, _ = compute_genus_breadth_df(
            s_sub, occ, tax,
            ph_col=ph_col, presence_col=pres_col, spatial_col=sp_col,
            metric=m_use, correction=c_use, min_occ=mo_use,
            n_null_draws=n_null, n_subsample_draws=n_sub,
            namespace=f"sens_{name}", dedup_by_study=dedup_study,
        )
        if len(tdf) == 0 or any((tdf["guild"] == g).sum() < 2 for g in TARGET_GUILDS):
            return None
        kw = kw_with_epsilon2_ci(tdf, name)
        pref = f"{extra_prefix}; " if extra_prefix else ""
        tests_raw.append(
            make_test(
                name=name,
                hypothesis=hyp,
                effect_size=kw["epsilon2"],
                effect_size_metric="kruskal_wallis_epsilon_squared",
                ci_low=kw["ci_low"],
                ci_high=kw["ci_high"],
                p_value=kw["p_value"],
                n=kw["n"],
                family="sensitivities",
                method=kw["method"],
                extra_notes=(
                    f"{pref}H={kw['H']:.4f}; df={kw['df']}; counts={json.dumps(kw['counts'], sort_keys=True)}; "
                    f"medians={json.dumps({k: round(v, 4) for k, v in kw['medians'].items()}, sort_keys=True)}"
                ),
            )
        )
        return kw

    # Cross-paper duplicate sensitivities: exact-coord dedup & add-back all
    add_kw_sens(
        "sens_dedup_exact_only",
        "Primary KW test using cross-paper exact-coordinate deduplication instead of 0.01-deg cell deduplication.",
        conf_all[conf_all["keep_dedup_exact"]],
    )
    add_kw_sens(
        "sens_dedup_addback_all",
        "Add-back sensitivity restoring all cross-paper duplicate coordinates/cells.",
        conf_all,
    )

    # Rarefaction at 2,000 and 5,000 reads
    conf_2000 = conf_dedup001[conf_dedup001["genus_assigned_reads"] >= 2000]
    kw_2000 = add_kw_sens(
        "sens_rar2000",
        "Primary KW test with occurrences defined after rarefaction to 2,000 genus-assigned reads.",
        conf_2000,
        pres_col="present_2000",
        extra_prefix=f"samples_kept={len(conf_2000)}; studies_kept={conf_2000['paper_ID'].nunique()}",
    )
    conf_5000 = conf_dedup001[conf_dedup001["genus_assigned_reads"] >= 5000]
    kw_5000 = add_kw_sens(
        "sens_rar5000",
        "Primary KW test with occurrences defined after rarefaction to 5,000 genus-assigned reads.",
        conf_5000,
        pres_col="present_5000",
        extra_prefix=f"samples_kept={len(conf_5000)}; studies_kept={conf_5000['paper_ID'].nunique()}",
    )

    # Sequencing-depth confounding checks (mandatory)
    depth_groups = [conf_tbl.loc[conf_tbl["guild"] == g, "mean_log10_reads"].to_numpy() for g in TARGET_GUILDS]
    h_dep, p_dep = stats.kruskal(*depth_groups)
    k_dep = len(depth_groups)
    n_dep = int(len(conf_tbl))
    eps_dep = float(max(0.0, (float(h_dep) - k_dep + 1.0) / (n_dep - k_dep)))
    rng_dep = seeded_rng("kw_boot:sens_depth_confounding_guild")
    boot_dep = np.empty(N_BOOT, dtype=np.float64)
    for bi in range(N_BOOT):
        groups_b = [arr[rng_dep.integers(0, len(arr), size=len(arr))] for arr in depth_groups]
        hb_dep = float(stats.kruskal(*groups_b).statistic)
        boot_dep[bi] = max(0.0, (hb_dep - k_dep + 1.0) / (n_dep - k_dep))
    dep_ci_low = float(np.percentile(boot_dep, 2.5))
    dep_ci_high = float(np.percentile(boot_dep, 97.5))
    primary_equal_depth = bool(
        set(conf_occ_cells["paper_ID"].astype(str)).issubset(
            set(conf_dedup001.loc[conf_dedup001["genus_assigned_reads"] >= PRIMARY_RAREFACTION_DEPTH, "paper_ID"].astype(str))
        )
        and (conf_dedup001["genus_assigned_reads"] >= PRIMARY_RAREFACTION_DEPTH).all()
    )
    tests_raw.append(
        make_test(
            name="sens_depth_confounding_guild",
            hypothesis="Genus-mean log10 sequencing depth differs across the 3 guilds on confirmation set (equal-depth rarefaction already applied in primary and 2k/5k sensitivities).",
            effect_size=eps_dep,
            effect_size_metric="kruskal_wallis_epsilon_squared",
            ci_low=dep_ci_low,
            ci_high=dep_ci_high,
            p_value=float(p_dep),
            n=int(len(conf_tbl)),
            family="sensitivities",
            method="kruskal_wallis_chi2_approx",
            extra_notes=f"H={float(h_dep):.4f}; df={k_dep - 1}; primary_already_equal_depth_rarefied_1000={primary_equal_depth}; CI=percentile bootstrap ({N_BOOT} draws, stratified by guild)",
        )
    )
    rho_dep, p_rho_dep = stats.spearmanr(conf_tbl["mean_log10_reads"].to_numpy(), conf_tbl["std_breadth"].to_numpy())
    rng_rd = seeded_rng("boot_depth_breadth_rho")
    boot_rd = np.empty(N_BOOT, dtype=np.float64)
    x_rd = conf_tbl["mean_log10_reads"].to_numpy()
    y_rd = conf_tbl["std_breadth"].to_numpy()
    for bi in range(N_BOOT):
        ii = rng_rd.integers(0, len(x_rd), size=len(x_rd))
        boot_rd[bi] = float(stats.spearmanr(x_rd[ii], y_rd[ii])[0])
    tests_raw.append(
        make_test(
            name="sens_depth_confounding_breadth",
            hypothesis="Genus-mean log10 sequencing depth is associated with standardized SoilGrids pH breadth on confirmation set.",
            effect_size=float(rho_dep),
            effect_size_metric="spearman_rho",
            ci_low=float(np.percentile(boot_rd, 2.5)),
            ci_high=float(np.percentile(boot_rd, 97.5)),
            p_value=float(p_rho_dep),
            n=int(len(conf_tbl)),
            family="sensitivities",
            method="spearman_rank_t_approx",
            extra_notes="primary_already_equal_depth_rarefied_1000=True",
        )
    )

    # Marker strata: ITS1-only and ITS2-only confirmation studies
    add_kw_sens(
        "sens_marker_its1",
        "Primary KW test restricted to ITS1 confirmation samples.",
        conf_dedup001[conf_dedup001["barcoding_region"] == "ITS1"],
    )
    add_kw_sens(
        "sens_marker_its2",
        "Primary KW test restricted to ITS2 confirmation samples.",
        conf_dedup001[conf_dedup001["barcoding_region"] == "ITS2"],
    )

    # Platform strata (run every platform retaining >=5 genera per guild) + full pairwise details for every platform
    skipped_platforms = []
    platform_strata_details: dict[str, Any] = {}
    for plat in sorted(conf_dedup001["sequencing_platform"].dropna().unique().tolist()):
        psub = conf_dedup001[conf_dedup001["sequencing_platform"] == plat]
        psub_ph = psub[psub["soilgrids_ph_0_5cm"].notna()]
        slug = re.sub(r"[^a-z0-9]+", "_", str(plat).lower()).strip("_")
        # One null realisation per platform: the same namespace as the former sens_platform_* test
        # (add_kw_sens used namespace "sens_" + name). Medians, KW and pairwise all come from this table.
        plat_namespace = f"sens_sens_platform_{slug}"
        t_check, _, _ = compute_genus_breadth_df(
            psub, occ, tax,
            ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
            metric=metric, correction=corr, min_occ=min_occ,
            n_null_draws=n_null, n_subsample_draws=n_sub, namespace=plat_namespace,
        )
        c_g = {g: int((t_check["guild"] == g).sum()) if len(t_check) else 0 for g in TARGET_GUILDS}
        if all(v >= 5 for v in c_g.values()):
            if len(t_check) == 0 or any((t_check["guild"] == g).sum() < 2 for g in TARGET_GUILDS):
                raise SystemExit(f"ERROR: platform stratum {plat} cannot support the KW test")
            kw_pl = kw_with_epsilon2_ci(t_check, f"sens_platform_{slug}")
            tests_raw.append(
                make_test(
                    name=f"sens_platform_{slug}",
                    hypothesis=f"Primary KW test restricted to sequencing_platform == '{plat}' confirmation samples.",
                    effect_size=kw_pl["epsilon2"],
                    effect_size_metric="kruskal_wallis_epsilon_squared",
                    ci_low=kw_pl["ci_low"],
                    ci_high=kw_pl["ci_high"],
                    p_value=kw_pl["p_value"],
                    n=kw_pl["n"],
                    family="sensitivities",
                    method=kw_pl["method"],
                    extra_notes=(
                        f"H={kw_pl['H']:.4f}; df={kw_pl['df']}; counts={json.dumps(kw_pl['counts'], sort_keys=True)}; "
                        f"medians={json.dumps({k: round(v, 4) for k, v in kw_pl['medians'].items()}, sort_keys=True)}"
                    ),
                )
            )
            plat_pw = {}
            for g1, g2, pslug in GUILD_PAIRS:
                a_p = t_check.loc[t_check["guild"] == g1, "std_breadth"].to_numpy(dtype=np.float64)
                b_p = t_check.loc[t_check["guild"] == g2, "std_breadth"].to_numpy(dtype=np.float64)
                pw_p = mw_pairwise_hl(a_p, b_p, f"rev_plat_{slug}_{pslug}")
                plat_pw[pslug] = {
                    "n1": pw_p["n1"],
                    "n2": pw_p["n2"],
                    "hl_shift": pw_p["hl_shift"],
                    "ci_low": pw_p["ci_low"],
                    "ci_high": pw_p["ci_high"],
                    "p_value": pw_p["p_value"],
                    "method": pw_p["method"],
                    "fdr_status": "uncorrected_descriptive_outside_family",
                }
            platform_strata_details[str(plat)] = {
                "included_in_kw": True,
                "null_namespace": plat_namespace,
                "n_samples_dedup": int(len(psub)),
                "n_samples_with_ph": int(len(psub_ph)),
                "n_studies_with_ph": int(psub_ph["paper_ID"].nunique()),
                "n_cells_with_ph": int(psub_ph["cell_001_id"].nunique()),
                "counts_per_guild": c_g,
                "medians_per_guild": {g: float(t_check.loc[t_check["guild"] == g, "std_breadth"].median()) for g in TARGET_GUILDS},
                "kw_H": kw_pl["H"],
                "kw_p": kw_pl["p_value"],
                "kw_epsilon2": kw_pl["epsilon2"],
                "kw_ci_low": kw_pl["ci_low"],
                "kw_ci_high": kw_pl["ci_high"],
                "kw_n": kw_pl["n"],
                "pairwise": plat_pw,
                "pairwise_fdr_status": "uncorrected_descriptive_outside_family",
            }
        else:
            reason = (
                f"no guild genus met min_occ={min_occ}"
                if all(v == 0 for v in c_g.values())
                else f"fewer than 5 genera in at least one guild at min_occ={min_occ}"
            )
            skipped_platforms.append({
                "platform": str(plat),
                "counts_per_guild": c_g,
                "n_samples": int(len(psub)),
                "n_samples_with_ph": int(len(psub_ph)),
                "n_studies_with_ph": int(psub_ph["paper_ID"].nunique()),
                "n_cells_with_ph": int(psub_ph["cell_001_id"].nunique()),
                "reason": reason,
            })
            platform_strata_details[str(plat)] = {
                "included_in_kw": False,
                "null_namespace": plat_namespace,
                "pairwise_fdr_status": "uncorrected_descriptive_outside_family",
                "n_samples_dedup": int(len(psub)),
                "n_samples_with_ph": int(len(psub_ph)),
                "n_studies_with_ph": int(psub_ph["paper_ID"].nunique()),
                "n_cells_with_ph": int(psub_ph["cell_001_id"].nunique()),
                "counts_per_guild": c_g,
                "medians_per_guild": {g: None for g in TARGET_GUILDS},
                "pairwise": None,
                "reason": reason,
            }

    # Spatial 5-degree block thinning (1 occurrence per genus x 5-deg block)
    add_kw_sens(
        "sens_spatial_5deg_block",
        "Primary KW test with at most one occurrence per genus x 5-degree spatial block.",
        conf_dedup001,
        sp_col="block_5deg_id",
        dedup_study=False,
    )

    # Residual Moran's I on confirmation study centroids
    study_centroids = (
        conf_dedup001.groupby("paper_ID", sort=True)
        .agg(lat=("latitude", "mean"), lon=("longitude", "mean"))
        .reset_index()
    )
    # Study-level mean standardized breadth residual (std_breadth - guild_mean) of genera occurring in each study
    guild_means = conf_tbl.groupby("guild")["std_breadth"].mean().to_dict()
    gen_resid = dict(zip(conf_tbl["genus"], conf_tbl["std_breadth"] - conf_tbl["guild"].map(guild_means)))
    occ_res = conf_occ_cells[conf_occ_cells["genus"].isin(gen_resid)].copy()
    occ_res["resid"] = occ_res["genus"].map(gen_resid)
    st_resid = occ_res.groupby("paper_ID", sort=True)["resid"].mean().reset_index()
    st_mor = study_centroids.merge(st_resid, on="paper_ID", how="inner")
    mor = compute_morans_i_analytical(
        st_mor["lat"].to_numpy(), st_mor["lon"].to_numpy(), st_mor["resid"].to_numpy()
    )
    # Moran diagnostic, outside the FDR family.

    # Sampling year covariate OLS: std_breadth ~ C(guild) + mean_sampling_year_c
    yr_df = conf_tbl.dropna(subset=["mean_sampling_year"]).copy()
    yr_df["year_c"] = yr_df["mean_sampling_year"] - yr_df["mean_sampling_year"].mean()
    ols_yr = smf.ols("std_breadth ~ C(guild, Treatment(reference='soil_saprotroph')) + year_c", data=yr_df).fit()
    fe_g = [nm for nm in ols_yr.params.index if "C(guild" in nm]
    r_mat = np.zeros((2, len(ols_yr.params)))
    for ri, nm in enumerate(fe_g):
        r_mat[ri, list(ols_yr.params.index).index(nm)] = 1.0
    ft_yr = ols_yr.f_test(r_mat)
    yr_ecm_keys = [nm for nm in ols_yr.params.index if "C(guild" in nm and "[T.ectomycorrhizal]" in nm]
    assert len(yr_ecm_keys) == 1
    yr_ecm_key = yr_ecm_keys[0]
    yr_ecm_est = float(ols_yr.params[yr_ecm_key])
    yr_ecm_se = float(ols_yr.bse[yr_ecm_key])

    yr_ecm_p = float(ols_yr.pvalues[yr_ecm_key])
    tests_raw.append(
        make_test(
            name="sens_sampling_year_adjusted_guild",
            hypothesis="ECM vs soil_saprotroph contrast on standardized SoilGrids pH breadth remains after adjusting for genus-mean sampling year.",
            effect_size=yr_ecm_est,
            effect_size_metric="ols_ecm_vs_soil_saprotroph_coefficient",
            ci_low=yr_ecm_est - Z_975 * yr_ecm_se,
            ci_high=yr_ecm_est + Z_975 * yr_ecm_se,
            p_value=yr_ecm_p,
            n=int(len(yr_df)),
            family="sensitivities",
            method="ols_t_test_1df_contrast",
            extra_notes=(
                f"df_num=2; df_denom={int(ols_yr.df_resid)}; r2={float(ols_yr.rsquared):.4f}; "
                + omnibus_coefficient_note(
                    "F", float(ft_yr.fvalue), f"{int(r_mat.shape[0])}, {int(ols_yr.df_resid)}",
                    yr_ecm_est, yr_ecm_p, omnibus_p=float(ft_yr.pvalue),
                )
            ),
        )
    )
    yr_est = float(ols_yr.params["year_c"])
    yr_se = float(ols_yr.bse["year_c"])
    tests_raw.append(
        make_test(
            name="sens_sampling_year_covariate_slope",
            hypothesis="Genus-mean sampling year predicts standardized SoilGrids pH breadth in the guild-adjusted OLS model.",
            effect_size=yr_est,
            effect_size_metric="ols_std_breadth_per_year",
            ci_low=yr_est - Z_975 * yr_se,
            ci_high=yr_est + Z_975 * yr_se,
            p_value=float(ols_yr.pvalues["year_c"]),
            n=int(len(yr_df)),
            family="sensitivities",
            method="ols_t_test",
            extra_notes=f"se={yr_se:.5f}; df_resid={int(ols_yr.df_resid)}",
        )
    )

    # Topsoil only (<=10 cm)
    add_kw_sens(
        "sens_topsoil_le10cm",
        "Primary KW test restricted to topsoil samples (parsed sample_depth_max_cm <= 10 cm).",
        conf_dedup001[conf_dedup001["is_topsoil_le10cm"]],
    )

    # Study-measured pH instead of SoilGrids
    add_kw_sens(
        "sens_measured_ph",
        "Primary KW test using study-measured pH instead of SoilGrids 0-5 cm pH.",
        conf_dedup001,
        ph_col="measured_pH",
    )

    # Alternative min_occ thresholds
    alt_thresholds = [t for t in (10, 15, 20, 30) if t != min_occ]
    add_kw_sens(
        f"sens_min_occ_{alt_thresholds[0]}",
        f"Primary KW test at alternative minimum-occurrence threshold min_occ={alt_thresholds[0]}.",
        conf_dedup001,
        mo_use=alt_thresholds[0],
    )
    add_kw_sens(
        f"sens_min_occ_{alt_thresholds[-1]}",
        f"Primary KW test at alternative minimum-occurrence threshold min_occ={alt_thresholds[-1]}.",
        conf_dedup001,
        mo_use=alt_thresholds[-1],
    )

    # Alternative raw breadth metric
    alt_metric = "sd" if metric == "q05_95" else "q05_95"
    add_kw_sens(
        f"sens_alt_metric_{alt_metric}",
        f"Primary KW test using the alternative breadth metric ({alt_metric}) with the same prevalence correction.",
        conf_dedup001,
        m_use=alt_metric,
    )

    # =========================================================================
    # 4. DESCRIPTIVE SETS OUTSIDE FDR (Discovery alone & Full set)
    # =========================================================================
    disc_tbl, _, _ = compute_genus_breadth_df(
        disc_all[disc_all["keep_dedup_001deg"]], occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="desc_discovery",
    )
    kw_disc = kw_with_epsilon2_ci(disc_tbl, "desc_discovery")

    full_tbl, _, _ = compute_genus_breadth_df(
        samples[samples["keep_dedup_001deg"]], occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="desc_full",
    )
    kw_full = kw_with_epsilon2_ci(full_tbl, "desc_full")

    desc_rows = [
        {"dataset": "discovery_only_descriptive", "n_genera": kw_disc["n"], "H": kw_disc["H"], "p_value": kw_disc["p_value"], "epsilon2": kw_disc["epsilon2"], "ci_low": kw_disc["ci_low"], "ci_high": kw_disc["ci_high"], "counts_json": json.dumps(kw_disc["counts"], sort_keys=True), "medians_json": json.dumps({k: round(v, 4) for k, v in kw_disc["medians"].items()}, sort_keys=True)},
        {"dataset": "full_set_descriptive", "n_genera": kw_full["n"], "H": kw_full["H"], "p_value": kw_full["p_value"], "epsilon2": kw_full["epsilon2"], "ci_low": kw_full["ci_low"], "ci_high": kw_full["ci_high"], "counts_json": json.dumps(kw_full["counts"], sort_keys=True), "medians_json": json.dumps({k: round(v, 4) for k, v in kw_full["medians"].items()}, sort_keys=True)},
    ]
    pd.DataFrame(desc_rows).to_csv(out_dir / "descriptive_sets_summary.csv", index=False)


    # =========================================================================
    # POST-FREEZE SENSITIVITIES (confirmation set only; family=post_freeze_sensitivities)
    # =========================================================================
    def add_postfreeze_kw_pairs(prefix: str, hyp: str, tbl: pd.DataFrame, extra: str) -> dict[str, Any]:
        kw = kw_with_epsilon2_ci(tbl, prefix)
        tests_raw.append(
            make_test(
                name=f"{prefix}_kw",
                hypothesis=hyp,
                effect_size=kw["epsilon2"],
                effect_size_metric="kruskal_wallis_epsilon_squared",
                ci_low=kw["ci_low"],
                ci_high=kw["ci_high"],
                p_value=kw["p_value"],
                n=kw["n"],
                family="post_freeze_sensitivities",
                method=kw["method"],
                extra_notes=(
                    f"stage=post_freeze_sensitivity; H={kw['H']:.4f}; df={kw['df']}; "
                    f"counts={json.dumps(kw['counts'], sort_keys=True)}; "
                    f"medians={json.dumps({k: round(v, 4) for k, v in kw['medians'].items()}, sort_keys=True)}; "
                    f"{extra}"
                ),
            )
        )
        pair_out = []
        for g1, g2, slug in GUILD_PAIRS:
            a = tbl.loc[tbl["guild"] == g1, "std_breadth"].to_numpy(dtype=np.float64)
            b = tbl.loc[tbl["guild"] == g2, "std_breadth"].to_numpy(dtype=np.float64)
            pw = mw_pairwise_hl(a, b, f"{prefix}:{slug}")
            pair_out.append({"pair": slug, **pw})
            tests_raw.append(
                make_test(
                    name=f"{prefix}_{slug}",
                    hypothesis=f"{hyp} Pairwise contrast: {g1} vs {g2}.",
                    effect_size=pw["hl_shift"],
                    effect_size_metric="hodges_lehmann_shift_std_breadth",
                    ci_low=pw["ci_low"],
                    ci_high=pw["ci_high"],
                    p_value=pw["p_value"],
                    n=pw["n_total"],
                    family="post_freeze_sensitivities",
                    method=pw["method"],
                    extra_notes=(
                        f"stage=post_freeze_sensitivity; U={pw['U']:.1f}; n1={pw['n1']}; n2={pw['n2']}; "
                        f"rank_biserial={pw['rank_biserial']:.4f}; has_ties={pw['has_ties']}"
                    ),
                )
            )
        return {"kw": kw, "pairs": pair_out}

    forest_conf = conf_dedup001[conf_dedup001["environment_type"] == "forest"].copy()
    forest_tbl, forest_occ_cells, _ = compute_genus_breadth_df(
        forest_conf, occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="postfreeze_forest",
    )
    assert len(forest_tbl) > 0
    forest_res = add_postfreeze_kw_pairs(
        "postfreeze_forest_only",
        "Post-freeze sensitivity: standardized SoilGrids pH breadth differs among guilds when occurrences and the null background are restricted to forest samples.",
        forest_tbl,
        (
            f"habitat_field=environment_type; forest_samples={len(forest_conf)}; "
            f"forest_studies={forest_conf['paper_ID'].nunique()}; metric={metric}; correction={corr}; min_occ={min_occ}"
        ),
    )

    hab_tbl, hab_meta = compute_habitat_conditioned_breadth(
        conf_dedup001, occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, min_occ=min_occ, n_null_draws=n_null, namespace="postfreeze_habitat_null",
    )
    assert len(hab_tbl) > 0
    hab_res = add_postfreeze_kw_pairs(
        "postfreeze_habitat_conditioned_null",
        "Post-freeze sensitivity: standardized SoilGrids pH breadth differs among guilds when each genus null is stratified to its own environment_type composition.",
        hab_tbl,
        (
            f"habitat_field=environment_type; mixed_sites={hab_meta['n_sites_with_mixed_habitat']}; "
            f"replacement_class_draws={hab_meta['n_class_draws_with_replacement']}; metric={metric}; correction=null_diff; min_occ={min_occ}"
        ),
    )

    depth_ols = ols_guild_with_covariate(conf_tbl, "mean_log10_reads")
    tests_raw.append(
        make_test(
            name="postfreeze_depth_ols_guild",
            hypothesis="Post-freeze sensitivity: ECM vs soil_saprotroph contrast on standardized SoilGrids pH breadth remains after adjusting for genus-mean log10 sequencing depth.",
            effect_size=depth_ols["ecm_coef"],
            effect_size_metric="ols_ecm_vs_soil_saprotroph_coefficient",
            ci_low=depth_ols["ecm_ci_low"],
            ci_high=depth_ols["ecm_ci_high"],
            p_value=depth_ols["ecm_p"],
            n=depth_ols["n"],
            family="post_freeze_sensitivities",
            method="ols_t_test_1df_contrast",
            extra_notes=(
                f"stage=post_freeze_sensitivity; df_num={depth_ols['df_num']}; df_denom={depth_ols['df_denom']}; "
                f"r2={depth_ols['r2']:.4f}; ecm_vs_soil_saprotroph={depth_ols['ecm_coef']:.4f} "
                f"[{depth_ols['ecm_ci_low']:.4f}, {depth_ols['ecm_ci_high']:.4f}]; "
                f"plant_pathogen_vs_soil_saprotroph={depth_ols['pp_coef']:.4f} "
                f"[{depth_ols['pp_ci_low']:.4f}, {depth_ols['pp_ci_high']:.4f}]; "
                f"depth_coef={depth_ols['covariate_coef']:.4f} "
                f"[{depth_ols['covariate_ci_low']:.4f}, {depth_ols['covariate_ci_high']:.4f}]; "
                f"counts={json.dumps(depth_ols['counts'], sort_keys=True)}; "
                + omnibus_coefficient_note(
                    "F", depth_ols["partial_f"], f"{depth_ols['df_num']}, {depth_ols['df_denom']}",
                    depth_ols["ecm_coef"], depth_ols["ecm_p"], omnibus_p=depth_ols["p_value"],
                )
            ),
        )
    )

    depth_lmm = lmm_guild_with_covariate(conf_tbl, "mean_log10_reads", "Family", "postfreeze_depth_lmm_family")
    if depth_lmm["stable"]:
        tests_raw.append(
            make_test(
                name="postfreeze_depth_lmm_family",
                hypothesis="Post-freeze sensitivity: ECM vs soil_saprotroph contrast on standardized SoilGrids pH breadth remains after adjusting for genus-mean log10 sequencing depth, with a Family random intercept.",
                effect_size=depth_lmm["ecm_coef"],
                effect_size_metric="lmm_ecm_vs_soil_saprotroph_coefficient",
                ci_low=depth_lmm["ecm_ci_low"],
                ci_high=depth_lmm["ecm_ci_high"],
                p_value=depth_lmm["ecm_p"],
                n=depth_lmm["n_obs"],
                family="post_freeze_sensitivities",
                method="mixedlm_reml_wald_1df_contrast",
                extra_notes=(
                    f"stage=post_freeze_sensitivity; n_groups={depth_lmm['n_groups']}; converged={depth_lmm['converged']}; "
                    f"stable={depth_lmm['stable']}; group_var={depth_lmm['group_var']:.4f}; "
                    f"ecm_vs_soil_saprotroph={depth_lmm['ecm_coef']:.4f} "
                    f"[{depth_lmm['ecm_ci_low']:.4f}, {depth_lmm['ecm_ci_high']:.4f}]; "
                    f"plant_pathogen_vs_soil_saprotroph={depth_lmm['pp_coef']:.4f} "
                    f"[{depth_lmm['pp_ci_low']:.4f}, {depth_lmm['pp_ci_high']:.4f}]; "
                    f"depth_coef={depth_lmm['covariate_coef']:.4f}; n_warnings={len(depth_lmm['warnings'])}; "
                    + omnibus_coefficient_note(
                        "Wald chi-square", depth_lmm["wald_chi2"], str(len(TARGET_GUILDS) - 1),
                        depth_lmm["ecm_coef"], depth_lmm["ecm_p"], occurrence=False, omnibus_p=depth_lmm["p_value"],
                    )
                ),
            )
        )

    # Study-level depth adjustment: crossed genus + study random-effects occurrence-level model via R lme4.
    occ_depth = conf_occ_cells.merge(retained_meta, on="genus", how="inner").copy()
    occ_depth["abs_ph_dev"] = np.abs(occ_depth["site_ph"] - occ_depth["mean_ph"])
    study_depth_mean = occ_depth.groupby("paper_ID", sort=True)["site_log10_reads"].transform("mean")
    occ_depth["depth_within_study"] = occ_depth["site_log10_reads"] - study_depth_mean
    occ_depth_fit_df = occ_depth.dropna(subset=["abs_ph_dev", "guild", "depth_within_study", "genus", "paper_ID"]).copy()
    depth_occ = fit_crossed_lme4_occurrence(occ_depth_fit_df, "postfreeze_depth_occurrence_study", include_depth=True)
    depth_occ["adjustment"] = "site log10 genus-assigned reads centered on the confirmation study mean, plus crossed genus and study random intercepts"
    if depth_occ["stable"]:
        tests_raw.append(
            make_test(
                name="postfreeze_depth_occurrence_study",
                hypothesis="Post-freeze sensitivity (refit in revision): ECM vs soil_saprotroph contrast in occurrence-level absolute pH deviation after within-study centering of log10 sequencing depth, with crossed genus and study random intercepts.",
                effect_size=depth_occ["ecm_coef"],
                effect_size_metric="lmm_ecm_vs_soil_saprotroph_coefficient",
                ci_low=depth_occ["ecm_ci_low"],
                ci_high=depth_occ["ecm_ci_high"],
                p_value=depth_occ["ecm_p"],
                n=depth_occ["n_obs"],
                family="post_freeze_sensitivities",
                method=depth_occ["method"],
                extra_notes=(
                    f"stage=post_freeze_sensitivity; revised_in=revision_sensitivity; "
                    f"n_genera={depth_occ['n_genera']}; n_studies={depth_occ['n_studies']}; converged={depth_occ['converged']}; "
                    f"stable={depth_occ['stable']}; genus_var={depth_occ['genus_var']:.4f}; study_var={depth_occ['study_var']:.4f}; "
                    f"resid_var={depth_occ['resid_var']:.4f}; "
                    f"ecm_vs_soil_saprotroph={depth_occ['ecm_coef']:.4f} [{depth_occ['ecm_ci_low']:.4f}, {depth_occ['ecm_ci_high']:.4f}]; "
                    f"depth_within_study_coef={depth_occ['depth_coef']:.4f}; adjustment={depth_occ['adjustment']}; "
                    + omnibus_coefficient_note(
                        "Wald chi-square", depth_occ["wald_chi2"], str(depth_occ["df"]),
                        depth_occ["ecm_coef"], depth_occ["ecm_p"], occurrence=True, omnibus_p=depth_occ["p_omnibus"],
                    )
                ),
            )
        )

    prev_df = conf_tbl.copy()
    prev_df["log_n_occ"] = np.log(prev_df["n_occ"].astype(np.float64))
    prev_ols = ols_guild_with_covariate(prev_df, "log_n_occ")
    tests_raw.append(
        make_test(
            name="postfreeze_prevalence_ols_guild",
            hypothesis="Post-freeze sensitivity: ECM vs soil_saprotroph contrast on standardized SoilGrids pH breadth remains after adjusting for log(n_occ).",
            effect_size=prev_ols["ecm_coef"],
            effect_size_metric="ols_ecm_vs_soil_saprotroph_coefficient",
            ci_low=prev_ols["ecm_ci_low"],
            ci_high=prev_ols["ecm_ci_high"],
            p_value=prev_ols["ecm_p"],
            n=prev_ols["n"],
            family="post_freeze_sensitivities",
            method="ols_t_test_1df_contrast",
            extra_notes=(
                f"stage=post_freeze_sensitivity; df_num={prev_ols['df_num']}; df_denom={prev_ols['df_denom']}; "
                f"r2={prev_ols['r2']:.4f}; ecm_vs_soil_saprotroph={prev_ols['ecm_coef']:.4f} "
                f"[{prev_ols['ecm_ci_low']:.4f}, {prev_ols['ecm_ci_high']:.4f}]; "
                f"plant_pathogen_vs_soil_saprotroph={prev_ols['pp_coef']:.4f} "
                f"[{prev_ols['pp_ci_low']:.4f}, {prev_ols['pp_ci_high']:.4f}]; "
                f"log_n_occ_coef={prev_ols['covariate_coef']:.4f} "
                f"[{prev_ols['covariate_ci_low']:.4f}, {prev_ols['covariate_ci_high']:.4f}]; "
                f"counts={json.dumps(prev_ols['counts'], sort_keys=True)}; "
                + omnibus_coefficient_note(
                    "F", prev_ols["partial_f"], f"{prev_ols['df_num']}, {prev_ols['df_denom']}",
                    prev_ols["ecm_coef"], prev_ols["ecm_p"], omnibus_p=prev_ols["p_value"],
                )
            ),
        )
    )


    # =========================================================================
    # 4B. ROUND 1 REVISION SENSITIVITIES (revision_sensitivities family)
    # =========================================================================
    def add_rev_kw_pairs(prefix: str, hyp_kw: str, tbl: pd.DataFrame, extra_kw: str) -> dict[str, Any]:
        kw_r = kw_with_epsilon2_ci(tbl, prefix)
        tests_raw.append(
            make_test(
                name=f"{prefix}_kw",
                hypothesis=hyp_kw,
                effect_size=kw_r["epsilon2"],
                effect_size_metric="kruskal_wallis_epsilon_squared",
                ci_low=kw_r["ci_low"],
                ci_high=kw_r["ci_high"],
                p_value=kw_r["p_value"],
                n=kw_r["n"],
                family="revision_sensitivities",
                method=kw_r["method"],
                extra_notes=(
                    f"stage=revision_sensitivity; {extra_kw}; H={kw_r['H']:.4f}; df={kw_r['df']}; "
                    f"counts={json.dumps(kw_r['counts'], sort_keys=True)}; "
                    f"medians={json.dumps({k: round(v, 4) for k, v in kw_r['medians'].items()}, sort_keys=True)}"
                ),
            )
        )
        pws = {}
        for g1, g2, slug in GUILD_PAIRS:
            a_r = tbl.loc[tbl["guild"] == g1, "std_breadth"].to_numpy(dtype=np.float64)
            b_r = tbl.loc[tbl["guild"] == g2, "std_breadth"].to_numpy(dtype=np.float64)
            pw_r = mw_pairwise_hl(a_r, b_r, f"{prefix}_{slug}")
            pws[slug] = pw_r
            tests_raw.append(
                make_test(
                    name=f"{prefix}_mw_{slug}",
                    hypothesis=f"Revision sensitivity ({prefix}): standardized SoilGrids pH breadth differs between {g1} and {g2} genera.",
                    effect_size=pw_r["hl_shift"],
                    effect_size_metric="hodges_lehmann_shift_std_breadth",
                    ci_low=pw_r["ci_low"],
                    ci_high=pw_r["ci_high"],
                    p_value=pw_r["p_value"],
                    n=pw_r["n_total"],
                    family="revision_sensitivities",
                    method=pw_r["method"],
                    extra_notes=(
                        f"stage=revision_sensitivity; U={pw_r['U']:.1f}; n1={pw_r['n1']}; n2={pw_r['n2']}; "
                        f"rank_biserial={pw_r['rank_biserial']:.4f}; has_ties={pw_r['has_ties']}"
                    ),
                )
            )
        return {"kw": kw_r, "pairwise": pws}

    # --- Item 2(a): Study-level cluster bootstrap (500 reps, full n_null=200) ---
    conf_pri_samples = conf_dedup001[conf_dedup001["soilgrids_ph_0_5cm"].notna()].copy()
    pri_site_df = conf_pri_samples.groupby(["paper_ID", "cell_001_id"], as_index=False, sort=True).agg(
        site_ph=("soilgrids_ph_0_5cm", "mean"),
        n_samples_in_site=("sample_ID", "nunique"),
    )
    pri_studies_sorted = sorted(pri_site_df["paper_ID"].unique().tolist())
    n_pri_studies = len(pri_studies_sorted)
    study_to_idx = {pid: idx for idx, pid in enumerate(pri_studies_sorted)}
    site_study_idx = pri_site_df["paper_ID"].map(study_to_idx).to_numpy()
    site_ph_vec = pri_site_df["site_ph"].to_numpy(dtype=np.float64)
    study_site_ph_list = [site_ph_vec[site_study_idx == idx] for idx in range(n_pri_studies)]

    tax_guild_map = dict(zip(tax["genus"].astype(str), tax["guild"].astype(str)))
    all_conf_genera = sorted(conf_occ_cells["genus"].astype(str).unique().tolist())
    g_to_idx = {g: idx for idx, g in enumerate(all_conf_genera)}
    g_guild_idx = np.array([TARGET_GUILDS.index(tax_guild_map[g]) for g in all_conf_genera], dtype=np.int32)
    n_all_conf_gen = len(all_conf_genera)

    tmp_occ = conf_occ_cells[["genus", "paper_ID", "site_ph"]].copy()
    tmp_occ["g_idx"] = tmp_occ["genus"].astype(str).map(g_to_idx)
    tmp_occ["s_idx"] = tmp_occ["paper_ID"].map(study_to_idx)
    tmp_occ["ph2"] = tmp_occ["site_ph"] ** 2
    gs_agg_boot = tmp_occ.groupby(["s_idx", "g_idx"], as_index=False).agg(
        cnt=("site_ph", "count"), s1=("site_ph", "sum"), s2=("ph2", "sum")
    )
    M_cnt = np.zeros((n_pri_studies, n_all_conf_gen), dtype=np.int32)
    M_s1 = np.zeros((n_pri_studies, n_all_conf_gen), dtype=np.float64)
    M_s2 = np.zeros((n_pri_studies, n_all_conf_gen), dtype=np.float64)
    M_cnt[gs_agg_boot["s_idx"].to_numpy(), gs_agg_boot["g_idx"].to_numpy()] = gs_agg_boot["cnt"].to_numpy()
    M_s1[gs_agg_boot["s_idx"].to_numpy(), gs_agg_boot["g_idx"].to_numpy()] = gs_agg_boot["s1"].to_numpy()
    M_s2[gs_agg_boot["s_idx"].to_numpy(), gs_agg_boot["g_idx"].to_numpy()] = gs_agg_boot["s2"].to_numpy()

    N_STUDY_BOOT = 500
    sb_eps: list[float] = []
    sb_hl: dict[str, list[float]] = {slug: [] for _, _, slug in GUILD_PAIRS}
    sb_ret_total: list[int] = []
    sb_ret_guild: dict[str, list[int]] = {g: [] for g in TARGET_GUILDS}
    for rep_i in range(N_STUDY_BOOT):
        rng_b = seeded_rng(f"study_cluster_boot:rep:{rep_i}")
        draw_s = rng_b.integers(0, n_pri_studies, size=n_pri_studies)
        w = np.bincount(draw_s, minlength=n_pri_studies)
        tot_cnt = w @ M_cnt
        keep_mask = tot_cnt >= min_occ
        k_vec = tot_cnt[keep_mask]
        g_keep = g_guild_idx[keep_mask]
        cnts_rep = [int((g_keep == gi).sum()) for gi in range(3)]
        sb_ret_total.append(int(keep_mask.sum()))
        for gi, gname in enumerate(TARGET_GUILDS):
            sb_ret_guild[gname].append(cnts_rep[gi])
        if any(c < 2 for c in cnts_rep):
            continue
        s1_vec = (w @ M_s1)[keep_mask]
        s2_vec = (w @ M_s2)[keep_mask]
        obs_sd = np.sqrt(np.maximum(0.0, (s2_vec - (s1_vec ** 2) / k_vec) / (k_vec - 1.0)))
        bg_b = np.concatenate([np.repeat(study_site_ph_list[si], w[si]) for si in range(n_pri_studies) if w[si] > 0])
        n_bg_b = len(bg_b)
        uniq_k = np.unique(k_vec)
        acc = np.zeros(len(uniq_k), dtype=np.float64)
        for _ in range(n_null):
            perm = bg_b[rng_b.permutation(n_bg_b)]
            cs1 = np.cumsum(perm)
            cs2 = np.cumsum(perm * perm)
            s1k = cs1[uniq_k - 1]
            s2k = cs2[uniq_k - 1]
            acc += np.sqrt(np.maximum(0.0, (s2k - (s1k * s1k) / uniq_k) / (uniq_k - 1.0)))
        acc /= float(n_null)
        k_to_null = dict(zip(uniq_k.tolist(), acc.tolist()))
        std_b = obs_sd - np.array([k_to_null[int(kk)] for kk in k_vec], dtype=np.float64)
        g0, g1, g2 = std_b[g_keep == 0], std_b[g_keep == 1], std_b[g_keep == 2]
        hb_s, _ = stats.kruskal(g0, g1, g2)
        sb_eps.append(float(max(0.0, (float(hb_s) - 2.0) / (len(std_b) - 3.0))))
        sb_hl["ecm_vs_soil_sap"].append(float(np.median(g0[:, None] - g1[None, :])))
        sb_hl["ecm_vs_plant_pathogen"].append(float(np.median(g0[:, None] - g2[None, :])))
        sb_hl["soil_sap_vs_plant_pathogen"].append(float(np.median(g1[:, None] - g2[None, :])))

    def summarize_vec(arr: list[int]) -> dict[str, float | int]:
        a = np.asarray(arr, dtype=np.float64)
        return {
            "mean": round(float(np.mean(a)), 2),
            "sd": round(float(np.std(a, ddof=1)), 2),
            "min": int(np.min(a)),
            "q25": float(np.percentile(a, 25)),
            "median": float(np.median(a)),
            "q75": float(np.percentile(a, 75)),
            "max": int(np.max(a)),
        }

    study_cluster_boot_summary = {
        "n_replicates_requested": N_STUDY_BOOT,
        "n_replicates_valid": len(sb_eps),
        "n_studies_resampled": n_pri_studies,
        "n_null_draws_per_replicate": n_null,
        "epsilon2_ci_95": [float(np.percentile(sb_eps, 2.5)), float(np.percentile(sb_eps, 97.5))],
        "pairwise_hl_ci_95": {
            slug: [float(np.percentile(sb_hl[slug], 2.5)), float(np.percentile(sb_hl[slug], 97.5))]
            for _, _, slug in GUILD_PAIRS
        },
        "genus_retention_variability": {
            "total": summarize_vec(sb_ret_total),
            **{g: summarize_vec(sb_ret_guild[g]) for g in TARGET_GUILDS},
        },
    }

    # --- Item 2(b): Family-clustered bootstrap (2000 reps) ---
    fams_sorted = sorted(conf_tbl["Family"].astype(str).unique().tolist())
    fam_arrays = [
        [conf_tbl.loc[(conf_tbl["Family"].astype(str) == fm) & (conf_tbl["guild"] == g), "std_breadth"].to_numpy(dtype=np.float64)
         for g in TARGET_GUILDS]
        for fm in fams_sorted
    ]
    n_fams_boot = len(fams_sorted)
    rng_fb = seeded_rng("family_cluster_boot:primary")
    fb_eps: list[float] = []
    fb_hl: dict[str, list[float]] = {slug: [] for _, _, slug in GUILD_PAIRS}
    for _ in range(N_BOOT):
        idx_f = rng_fb.integers(0, n_fams_boot, size=n_fams_boot)
        g_arrs = [np.concatenate([fam_arrays[i][gi] for i in idx_f if len(fam_arrays[i][gi]) > 0]) for gi in range(3)]
        if any(len(a) < 2 for a in g_arrs):
            continue
        hb_f, _ = stats.kruskal(*g_arrs)
        fb_eps.append(float(max(0.0, (float(hb_f) - 2.0) / (sum(len(a) for a in g_arrs) - 3.0))))
        fb_hl["ecm_vs_soil_sap"].append(float(np.median(g_arrs[0][:, None] - g_arrs[1][None, :])))
        fb_hl["ecm_vs_plant_pathogen"].append(float(np.median(g_arrs[0][:, None] - g_arrs[2][None, :])))
        fb_hl["soil_sap_vs_plant_pathogen"].append(float(np.median(g_arrs[1][:, None] - g_arrs[2][None, :])))

    family_cluster_boot_summary = {
        "n_replicates_requested": N_BOOT,
        "n_replicates_valid": len(fb_eps),
        "n_families_resampled": n_fams_boot,
        "epsilon2_ci_95": [float(np.percentile(fb_eps, 2.5)), float(np.percentile(fb_eps, 97.5))],
        "pairwise_hl_ci_95": {
            slug: [float(np.percentile(fb_hl[slug], 2.5)), float(np.percentile(fb_hl[slug], 97.5))]
            for _, _, slug in GUILD_PAIRS
        },
    }

    # --- Item 2(c): Study-stratified cluster-preserving null ---
    study_bg_map = {pid: grp["site_ph"].to_numpy(dtype=np.float64) for pid, grp in pri_site_df.groupby("paper_ID", sort=True)}
    ss_rows = []
    for g, gdf in conf_occ_cells.groupby("genus", sort=True, observed=True):
        k_g = len(gdf)
        if k_g < min_occ:
            continue
        arr_g = gdf["site_ph"].to_numpy(dtype=np.float64)
        obs_g = raw_breadth(arr_g, metric)
        sc = gdf.groupby("paper_ID", sort=True).size()
        study_items = list(sc.items())
        rng_ss = seeded_rng(f"study_strat_null:{g}")
        null_sds = np.empty(n_null, dtype=np.float64)
        for di in range(n_null):
            parts = []
            for pid, cnt in study_items:
                bg_p = study_bg_map[pid]
                if cnt >= len(bg_p):
                    parts.append(bg_p)
                else:
                    parts.append(bg_p[rng_ss.choice(len(bg_p), size=cnt, replace=False)])
            null_sds[di] = raw_breadth(np.concatenate(parts), metric)
        ss_rows.append({"genus": str(g), "guild": tax_guild_map[str(g)], "std_breadth": float(obs_g - np.mean(null_sds)), "n_occ": int(k_g)})
    ss_tbl = pd.DataFrame(ss_rows)
    ss_res = add_rev_kw_pairs(
        "rev_study_stratified_null",
        "Revision sensitivity: standardized SoilGrids pH breadth differs among guilds under a cluster-preserving null stratified by each genus's study composition.",
        ss_tbl,
        f"null_stratification=paper_ID; n_null_draws={n_null}; metric={metric}; correction=null_diff; min_occ={min_occ}",
    )

    # --- Item 3: Forest-only LMMs (Family, Order, Climate-adjusted Family), Joint Covariate Family LMM, Optimizer Cross-checks ---
    rev_forest_fam = fit_multi_covariate_lmm(forest_tbl, [], "Family", "rev_forest_only_lmm_family", optimizer="powell")
    rev_forest_ord = fit_multi_covariate_lmm(forest_tbl, [], "Order", "rev_forest_only_lmm_order", optimizer="powell")

    # Genus-mean CHELSA bio1 and bio12 over forest occurrences
    forest_site_clim = forest_conf[forest_conf["soilgrids_ph_0_5cm"].notna()].groupby(
        ["paper_ID", "cell_001_id"], as_index=False, sort=True
    ).agg(site_bio1=("chelsa_bio1_c", "mean"), site_bio12=("chelsa_bio12_mm", "mean"))
    forest_occ_clim = forest_occ_cells.merge(forest_site_clim, on=["paper_ID", "cell_001_id"], how="left")
    genus_forest_clim = forest_occ_clim.groupby("genus", as_index=False, sort=True, observed=True).agg(
        mean_chelsa_bio1_c=("site_bio1", "mean"),
        mean_chelsa_bio12_mm=("site_bio12", "mean"),
    )
    forest_clim_tbl = forest_tbl.merge(genus_forest_clim, on="genus", how="left")
    rev_forest_clim_lmm = fit_multi_covariate_lmm(
        forest_clim_tbl, ["mean_chelsa_bio1_c", "mean_chelsa_bio12_mm"], "Family",
        "rev_forest_only_climate_lmm_family", optimizer="powell",
    )

    # Joint covariate-adjusted Family LMM on full confirmation set: mean_log10_reads + mean_sampling_year + log_n_occ
    joint_tbl = conf_tbl.copy()
    joint_tbl["log_n_occ"] = np.log(joint_tbl["n_occ"].astype(np.float64))
    rev_joint_lmm = fit_multi_covariate_lmm(
        joint_tbl, ["mean_log10_reads", "mean_sampling_year", "log_n_occ"], "Family",
        "rev_joint_covariate_lmm_family", optimizer="powell",
    )

    for rlm in (rev_forest_fam, rev_forest_ord, rev_forest_clim_lmm, rev_joint_lmm):
        if (not rlm.get("converged")) or rlm.get("error"):
            raise SystemExit(
                f"ERROR: main revision model {rlm['model']} did not converge: "
                f"{rlm.get('error_class')}: {rlm.get('error')}"
            )

    for rlm, hyp_txt, cov_note in (
        (
            rev_forest_fam,
            "Revision sensitivity: within forest-only confirmation samples, ECM vs soil_saprotroph pH breadth contrast with a Family random intercept.",
            "subset=forest_only; group=Family",
        ),
        (
            rev_forest_ord,
            "Revision sensitivity: within forest-only confirmation samples, ECM vs soil_saprotroph pH breadth contrast with an Order random intercept.",
            "subset=forest_only; group=Order",
        ),
        (
            rev_forest_clim_lmm,
            "Revision sensitivity: within forest-only confirmation samples, ECM vs soil_saprotroph pH breadth contrast adjusting for genus-mean CHELSA bio1 and bio12 with a Family random intercept.",
            "subset=forest_only; group=Family; covariates=mean_chelsa_bio1_c+mean_chelsa_bio12_mm",
        ),
        (
            rev_joint_lmm,
            "Revision sensitivity: on the full confirmation set, ECM vs soil_saprotroph pH breadth contrast jointly adjusting for mean log10 depth, sampling year, and log(n_occ) with a Family random intercept.",
            "subset=full_confirmation; group=Family; covariates=mean_log10_reads+mean_sampling_year+log_n_occ",
        ),
    ):
        cov_str = (
            "; cov_coefs=" + json.dumps({k: round(v["estimate"], 5) for k, v in rlm["covariate_coefs"].items()}, sort_keys=True)
            if rlm["covariate_coefs"] else ""
        )
        tests_raw.append(
            make_test(
                name=rlm["model"],
                hypothesis=hyp_txt,
                effect_size=rlm["ecm_coef"],
                effect_size_metric="lmm_ecm_vs_soil_saprotroph_coefficient",
                ci_low=rlm["ecm_ci_low"],
                ci_high=rlm["ecm_ci_high"],
                p_value=rlm["ecm_p"],
                n=rlm["n_obs"],
                family="revision_sensitivities",
                method=rlm["method"],
                extra_notes=(
                    f"stage=revision_sensitivity; {cov_note}; n_groups={rlm['n_groups']}; "
                    f"converged={rlm['converged']}; group_var={rlm['group_var']:.4f}; resid_var={rlm['resid_var']:.4f}; "
                    f"n_warnings={len(rlm['warnings'])}{cov_str}; "
                    + omnibus_coefficient_note(
                        "Wald chi-square", rlm["wald_chi2"], str(rlm["df"]),
                        rlm["ecm_coef"], rlm["ecm_p"], occurrence=False, omnibus_p=rlm["p_omnibus"],
                    )
                ),
            )
        )

    # Optimizer cross-checks for lmm_breadth_guild_order and postfreeze_depth_lmm_family (powell vs lbfgs and nm)
    ord_lbfgs = fit_multi_covariate_lmm(conf_tbl, [], "Order", "lmm_breadth_guild_order", optimizer="lbfgs")
    ord_nm = fit_multi_covariate_lmm(conf_tbl, [], "Order", "lmm_breadth_guild_order", optimizer="nm")
    dep_lbfgs = fit_multi_covariate_lmm(conf_tbl, ["mean_log10_reads"], "Family", "postfreeze_depth_lmm_family", optimizer="lbfgs")
    dep_nm = fit_multi_covariate_lmm(conf_tbl, ["mean_log10_reads"], "Family", "postfreeze_depth_lmm_family", optimizer="nm")

    ord_powell_ecm = [v for k, v in lmm_ord["contrasts"].items() if "[T.ectomycorrhizal]" in k][0]
    def _powell_entry(coef: float, se: float, p: float, group_var: float, converged: bool, n_warnings: int) -> dict[str, Any]:
        ok = bool(converged)
        return {
            "ecm_coef": coef,
            "ecm_se": se,
            "ecm_p": p,
            "group_var": group_var,
            "converged": ok,
            "status": "converged" if ok else "did not converge",
            "error_class": None if ok else "OptimizerDidNotConverge",
            "error": None if ok else "OptimizerDidNotConverge: optimizer reported converged=False",
            "n_warnings": n_warnings,
        }

    def _abs_diff(a: float | None, b: float | None) -> float | None:
        if a is None or b is None:
            return None
        return abs(float(a) - float(b))

    ord_lbfgs_e = _crosscheck_entry(ord_lbfgs)
    ord_nm_e = _crosscheck_entry(ord_nm)
    dep_lbfgs_e = _crosscheck_entry(dep_lbfgs)
    dep_nm_e = _crosscheck_entry(dep_nm)
    ord_powell_e = _powell_entry(
        ord_powell_ecm["estimate"], ord_powell_ecm["se"], ord_powell_ecm["p"],
        lmm_ord["group_var"], lmm_ord["converged"], len(lmm_ord["warnings"]),
    )
    dep_powell_se = (depth_lmm["ecm_ci_high"] - depth_lmm["ecm_coef"]) / Z_975
    dep_powell_e = _powell_entry(
        depth_lmm["ecm_coef"], dep_powell_se, depth_lmm["ecm_p"],
        depth_lmm["group_var"], depth_lmm["converged"], len(depth_lmm["warnings"]),
    )
    optimizer_crosscheck = {
        "lmm_breadth_guild_order": {
            "powell": ord_powell_e,
            "lbfgs": ord_lbfgs_e,
            "nm": ord_nm_e,
            "max_abs_diff_ecm_coef_powell_vs_lbfgs": _abs_diff(ord_powell_e["ecm_coef"], ord_lbfgs_e["ecm_coef"]),
            "max_abs_diff_ecm_coef_powell_vs_nm": _abs_diff(ord_powell_e["ecm_coef"], ord_nm_e["ecm_coef"]),
        },
        "postfreeze_depth_lmm_family": {
            "powell": dep_powell_e,
            "lbfgs": dep_lbfgs_e,
            "nm": dep_nm_e,
            "max_abs_diff_ecm_coef_powell_vs_lbfgs": _abs_diff(dep_powell_e["ecm_coef"], dep_lbfgs_e["ecm_coef"]),
            "max_abs_diff_ecm_coef_powell_vs_nm": _abs_diff(dep_powell_e["ecm_coef"], dep_nm_e["ecm_coef"]),
        },
    }

    # --- Item 5: Taxonomy remap sensitivity (Mortierellaceae segregates -> soil_saprotroph) ---
    remap_path = in_dir / "taxonomic_remap_scenarios.json"
    mort_occ_path = in_dir / "mortierellaceae_occurrences_rarefied.parquet"
    assert remap_path.is_file() and mort_occ_path.is_file(), "Missing Mortierellaceae remap inputs"
    remap_spec = json.loads(remap_path.read_text(encoding="utf-8"))
    s1_spec = remap_spec["scenarios"]["s1_mortierellaceae_only"]["saprotroph_additions"]
    mort_genera_list = sorted(s1_spec["genera"])
    mort_ref = tax.loc[tax["genus"].astype(str) == s1_spec["reference_genus"]]
    assert len(mort_ref) == 1, f"Reference genus {s1_spec['reference_genus']} not found in taxonomy"
    mort_tax_add = pd.DataFrame([
        {
            "genus": mg,
            "guild": str(s1_spec["target_primary_lifestyle"]),
            "Family": str(mort_ref["Family"].iloc[0]),
            "Order": str(mort_ref["Order"].iloc[0]),
            "Phylum": str(mort_ref["Phylum"].iloc[0]),
        }
        for mg in mort_genera_list
    ])
    tax_mort = pd.concat([tax, mort_tax_add], ignore_index=True)
    mort_occ = pd.read_parquet(mort_occ_path)
    occ_mort = pd.concat([occ, mort_occ], ignore_index=True)
    mort_tbl, _, _ = compute_genus_breadth_df(
        conf_dedup001, occ_mort, tax_mort,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="rev_mortierellaceae",
    )
    mort_res = add_rev_kw_pairs(
        "rev_taxonomy_mortierellaceae",
        "Revision sensitivity: standardized SoilGrids pH breadth differs among guilds after remapping Mortierellaceae segregates (Podila, Linnemannia, etc.; DOI 10.1007/s13225-020-00455-5) to soil_saprotroph.",
        mort_tbl,
        f"scenario=s1_mortierellaceae_only; doi=10.1007/s13225-020-00455-5; metric={metric}; correction={corr}; min_occ={min_occ}",
    )
    unm_df_for_mort = pd.read_csv(in_dir / "unmatched_genera_summary.csv")
    mort_unm_rows = unm_df_for_mort[unm_df_for_mort["genus"].isin(mort_genera_list)].sort_values("total_reads", ascending=False)
    mort_reads_moved = int(mort_unm_rows["total_reads"].sum())
    mort_reads_pct_total = 100.0 * mort_reads_moved / float(build_meta["cohort_total_genus_reads"])
    mort_reads_pct_unmatched = 100.0 * mort_reads_moved / float(build_meta["cohort_unmatched_reads"])
    mort_genera_retained_conf = sorted(set(mort_tbl["genus"].astype(str)) & set(mort_genera_list))
    mort_gained_per_guild = {
        g: int(mort_res["kw"]["counts"][g] - kw_pri["counts"][g]) for g in TARGET_GUILDS
    }
    mort_remap_summary = {
        "scenario": "s1_mortierellaceae_only",
        "doi": "10.1007/s13225-020-00455-5",
        "reference_genus": str(s1_spec["reference_genus"]),
        "target_guild": str(s1_spec["target_primary_lifestyle"]),
        "genera_remapped_spec": mort_genera_list,
        "genera_observed_in_cohort": sorted(mort_unm_rows["genus"].astype(str).tolist()),
        "genera_retained_in_confirmation_min_occ_30": mort_genera_retained_conf,
        "genera_gained_per_guild": mort_gained_per_guild,
        "reads_moved": mort_reads_moved,
        "reads_moved_pct_of_total_genus_reads": round(mort_reads_pct_total, 4),
        "reads_moved_pct_of_unmatched_reads": round(mort_reads_pct_unmatched, 4),
        "per_genus_reads": [
            {"genus": str(r["genus"]), "total_reads": int(r["total_reads"]), "read_pct_total": round(100.0 * float(r["read_fraction"]), 4), "n_samples": int(r["n_samples"])}
            for _, r in mort_unm_rows.iterrows()
        ],
        "kw": {"H": mort_res["kw"]["H"], "p_value": mort_res["kw"]["p_value"], "epsilon2": mort_res["kw"]["epsilon2"], "counts": mort_res["kw"]["counts"], "medians": mort_res["kw"]["medians"]},
        "pairwise": {k: {"hl_shift": v["hl_shift"], "ci_low": v["ci_low"], "ci_high": v["ci_high"], "p_value": v["p_value"]} for k, v in mort_res["pairwise"].items()},
    }

    # --- Reviewer 2 extra: within-split 0.01-deg deduplication sensitivity ---
    conf_within_dedup = conf_all.copy()
    conf_within_dedup["keep_within_001deg"] = resolve_cross_paper_duplicates_local(conf_within_dedup, ["cell_001_id"])
    conf_within_sub = conf_within_dedup[conf_within_dedup["keep_within_001deg"]].copy()
    within_tbl, _, _ = compute_genus_breadth_df(
        conf_within_sub, occ, tax,
        ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
        metric=metric, correction=corr, min_occ=min_occ,
        n_null_draws=n_null, n_subsample_draws=n_sub, namespace="rev_within_split_dedup",
    )
    kw_within = kw_with_epsilon2_ci(within_tbl, "rev_within_split_dedup_kw")
    tests_raw.append(
        make_test(
            name="rev_within_split_dedup_kw",
            hypothesis="Revision sensitivity: primary KW test when 0.01-degree cross-paper deduplication is run strictly within the confirmation split.",
            effect_size=kw_within["epsilon2"],
            effect_size_metric="kruskal_wallis_epsilon_squared",
            ci_low=kw_within["ci_low"],
            ci_high=kw_within["ci_high"],
            p_value=kw_within["p_value"],
            n=kw_within["n"],
            family="revision_sensitivities",
            method=kw_within["method"],
            extra_notes=(
                f"stage=revision_sensitivity; samples_kept={len(conf_within_sub)}; studies_kept={conf_within_sub['paper_ID'].nunique()}; "
                f"H={kw_within['H']:.4f}; df={kw_within['df']}; "
                f"counts={json.dumps(kw_within['counts'], sort_keys=True)}; "
                f"medians={json.dumps({k: round(v, 4) for k, v in kw_within['medians'].items()}, sort_keys=True)}"
            ),
        )
    )

    # --- Items 6 & 9: Scope counts, continent counts, pH method mix, SoilGrids missingness breakdown, raw breadth ---
    site_samp_counts = pri_site_df["n_samples_in_site"].to_numpy(dtype=np.float64)
    primary_actual_inputs = {
        "samples": int(len(conf_pri_samples)),
        "studies": int(conf_pri_samples["paper_ID"].nunique()),
        "unique_coordinates": int(len(conf_pri_samples[["latitude", "longitude"]].drop_duplicates())),
        "study_x_001deg_sites": int(len(pri_site_df)),
        "samples_per_site_median": float(np.median(site_samp_counts)),
        "samples_per_site_iqr": [float(np.percentile(site_samp_counts, 25)), float(np.percentile(site_samp_counts, 75))],
        "samples_per_site_mean": round(float(np.mean(site_samp_counts)), 2),
        "samples_per_site_max": int(np.max(site_samp_counts)),
        "single_sample_sites_pct": round(100.0 * float(np.mean(site_samp_counts == 1)), 2),
    }
    sampling_year_range = {
        "year_of_sampling_from_min": int(samples["year_of_sampling_from"].dropna().min()),
        "year_of_sampling_to_max": int(samples["year_of_sampling_to"].dropna().max()),
        "sampling_year_mid_min": float(samples["sampling_year_mid"].dropna().min()),
        "sampling_year_mid_max": float(samples["sampling_year_mid"].dropna().max()),
        "primary_year_of_sampling_from_min": int(conf_pri_samples["year_of_sampling_from"].dropna().min()),
        "primary_year_of_sampling_to_max": int(conf_pri_samples["year_of_sampling_to"].dropna().max()),
    }
    # Counts by continent (full cohort and confirmation primary, plus retained genera per continent)
    cont_full = {
        str(c): {"samples": int(g["sample_ID"].nunique()), "studies": int(g["paper_ID"].nunique())}
        for c, g in samples.groupby("continent", dropna=False, sort=True)
    }
    site_cont = conf_pri_samples.groupby(["paper_ID", "cell_001_id"], as_index=False, sort=True).agg(
        continent=("continent", "first")
    )
    occ_cont = conf_occ_cells.merge(site_cont, on=["paper_ID", "cell_001_id"], how="left")
    retained_set = set(conf_tbl["genus"].astype(str))
    occ_cont_ret = occ_cont[occ_cont["genus"].astype(str).isin(retained_set)]
    cont_conf_pri = {}
    for c, g in conf_pri_samples.groupby("continent", dropna=False, sort=True):
        c_str = str(c)
        cont_conf_pri[c_str] = {
            "samples": int(g["sample_ID"].nunique()),
            "studies": int(g["paper_ID"].nunique()),
            "retained_primary_genera": int(occ_cont_ret.loc[occ_cont_ret["continent"] == c, "genus"].nunique()),
        }
    # Measured pH method mix for samples entering sens_measured_ph (conf_dedup001 with non-null measured_pH)
    mp_conf = conf_dedup001[conf_dedup001["measured_pH"].notna()]
    mp_counts = mp_conf["pH_method"].fillna("missing").astype(str).value_counts().sort_index()
    measured_ph_method_mix = {
        "n_samples_in_sens_measured_ph": int(len(mp_conf)),
        "n_studies_in_sens_measured_ph": int(mp_conf["paper_ID"].nunique()),
        "field_name": "pH_method",
        "counts": {str(k): int(v) for k, v in mp_counts.items()},
        "pct": {str(k): round(100.0 * int(v) / len(mp_conf), 2) for k, v in mp_counts.items()},
    }
    # 1,501 SoilGrids-missing unique coordinates broken down by continent and by study
    u_coords_sg = samples[["latitude", "longitude", "continent", "soilgrids_ph_0_5cm"]].drop_duplicates(subset=["latitude", "longitude"])
    miss_coords = u_coords_sg[u_coords_sg["soilgrids_ph_0_5cm"].isna()]
    miss_by_cont = miss_coords["continent"].fillna("missing").astype(str).value_counts()
    miss_by_study = (
        samples[samples["soilgrids_ph_0_5cm"].isna()]
        .groupby("paper_ID", sort=True)
        .apply(lambda g: int(len(g[["latitude", "longitude"]].drop_duplicates())), include_groups=False)
        .sort_values(ascending=False)
    )
    top5_sum = int(miss_by_study.head(5).sum())
    top10_sum = int(miss_by_study.head(10).sum())
    total_study_coord_miss = int(miss_by_study.sum())
    soilgrids_missing_breakdown = {
        "n_missing_unique_coords": int(len(miss_coords)),
        "by_continent": {str(k): int(v) for k, v in miss_by_cont.items()},
        "by_continent_pct": {str(k): round(100.0 * int(v) / len(miss_coords), 2) for k, v in miss_by_cont.items()},
        "n_studies_with_missing_coords": int(len(miss_by_study)),
        "total_study_x_missing_coord_pairs": total_study_coord_miss,
        "top_10_studies": [{"paper_ID": str(pid), "missing_coords": int(cnt)} for pid, cnt in miss_by_study.head(10).items()],
        "top5_studies_share_pct": round(100.0 * top5_sum / total_study_coord_miss, 2),
        "top10_studies_share_pct": round(100.0 * top10_sum / total_study_coord_miss, 2),
        "summary": (
            f"SoilGrids missingness ({len(miss_coords)} unique coordinates across {len(miss_by_study)} studies) is strongly "
            f"concentrated geographically and by study: Europe ({int(miss_by_cont.get('Europe', 0))}) and Antarctica "
            f"({int(miss_by_cont.get('Antarctica', 0))}) account for "
            f"{round(100.0 * (int(miss_by_cont.get('Europe', 0)) + int(miss_by_cont.get('Antarctica', 0))) / len(miss_coords), 1)}% "
            f"of missing coordinates, and the top 5 studies account for {round(100.0 * top5_sum / total_study_coord_miss, 1)}% "
            f"({top5_sum}/{total_study_coord_miss}) of study-coordinate pairs."
        ),
    }
    # Item 9: Median raw pH breadth (unstandardized SD in pH units) with IQR per guild on confirmation primary set
    raw_breadth_by_guild = {}
    for g in TARGET_GUILDS:
        vals_raw = conf_tbl.loc[conf_tbl["guild"] == g, "raw_breadth"].to_numpy(dtype=np.float64)
        q25, q50, q75 = np.percentile(vals_raw, [25.0, 50.0, 75.0])
        raw_breadth_by_guild[g] = {
            "n_genera": int(len(vals_raw)),
            "median_raw_sd_ph": float(q50),
            "q25": float(q25),
            "q75": float(q75),
            "iqr": float(q75 - q25),
        }
    # Verify KW epsilon-squared formula == (H - k + 1) / (n - k)
    kw_formula_expected = max(0.0, (kw_pri["H"] - len(TARGET_GUILDS) + 1.0) / (kw_pri["n"] - len(TARGET_GUILDS)))
    kw_epsilon2_formula_verified = bool(math.isclose(kw_pri["epsilon2"], kw_formula_expected, rel_tol=1e-12, abs_tol=1e-15))
    assert kw_epsilon2_formula_verified, "KW epsilon-squared formula mismatch!"

    # =========================================================================
    # 5. MULTIPLE TESTING: FULL-FAMILY BH + WITHIN-FAMILY BH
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
        meth = t["_method"]
        qf_full = float(q_full_all[i])
        qf_fam = float(q_fam_all[i])
        notes = f"family={fam}; q_full={qf_full:.4g}; q_family={qf_fam:.4g}; method={meth}; {t['_extra_notes']}"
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
                "method": meth,
            }
        )
    fdr_df = pd.DataFrame(fdr_rows)
    fdr_df.to_csv(out_dir / "bh_fdr_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "comparison": k,
                **v,
                "is_main": bool(k == "union_0001_0004_primary67"),
                "role": "main" if k == "union_0001_0004_primary67" else "secondary",
            }
            for k, v in ov_all.items()
        ]
    ).to_csv(out_dir / "overlap_0001_0004_summary.csv", index=False)

    # =========================================================================
    # 6. DIAGNOSTICS (all passed flags computed from real checks)
    # =========================================================================
    # Confirmation genus counts per guild at each threshold (10, 15, 20, 30)
    thresh_counts = {}
    for mo in (10, 15, 20, 30):
        t_m, _, _ = compute_genus_breadth_df(
            conf_dedup001, occ, tax,
            ph_col="soilgrids_ph_0_5cm", presence_col="present_1000", spatial_col="cell_001_id",
            metric=metric, correction=corr, min_occ=mo,
            n_null_draws=10, n_subsample_draws=5, namespace=f"cnt_mo_{mo}",
        )
        thresh_counts[str(mo)] = {
            "total": int(len(t_m)),
            **{g: int((t_m["guild"] == g).sum()) if len(t_m) else 0 for g in TARGET_GUILDS},
        }

    # Prevalence decorrelation on confirmation
    conf_rho, conf_rho_p = stats.spearmanr(conf_tbl["std_breadth"].to_numpy(), conf_tbl["n_occ"].to_numpy())

    # Coverage of each key variable
    cov_cols = [
        "soilgrids_ph_0_5cm", "measured_pH", "chelsa_bio1_c", "chelsa_bio12_mm",
        "sampling_year_mid", "sample_depth_max_cm", "barcoding_region",
        "PCR_primers", "sequencing_platform", "continent",
    ]
    var_cov = {
        c: {
            "non_missing_samples": int(samples[c].notna().sum()),
            "coverage_pct": round(100.0 * float(samples[c].notna().mean()), 2),
        }
        for c in cov_cols
    }

    fdr_names = set(fdr_df["name"].astype(str))
    descriptive_names = {str(row["dataset"]) for row in desc_rows}
    descriptive_excluded = bool(len(descriptive_names) == len(desc_rows) and descriptive_names.isdisjoint(fdr_names)
                                and not any("desc_discovery" in n or "desc_full" in n for n in fdr_names))
    moran_excluded = bool(not any("moran" in str(x).lower() for x in fdr_df["method"])
                          and not any("moran" in n.lower() for n in fdr_names))

    live_freeze = json.loads(freeze_path.read_text(encoding="utf-8"))
    freeze_without_self = {k: v for k, v in live_freeze.items() if k != "freeze_content_sha256"}
    live_freeze_content_sha = hashlib.sha256(
        json.dumps(freeze_without_self, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    live_disc_for_check = sorted(samples.loc[samples["split_set"] == "discovery", "paper_ID"].astype(str).unique().tolist())
    live_split_for_check = sha256_file(split_path)
    live_disc_sha_for_check = hashlib.sha256(
        (live_split_for_check + chr(10) + chr(10).join(live_disc_for_check)).encode("utf-8")
    ).hexdigest()
    live_freeze_file_sha = sha256_file(freeze_path)
    freeze_check_passed = bool(
        live_freeze_file_sha == PINNED_DESIGN_FREEZE_SHA256
        and split_partition_valid
        and options_evaluated_count == len(live_freeze["options_evaluated"]) == EXPECTED_DISCOVERY_OPTIONS
        and live_freeze_content_sha == live_freeze["freeze_content_sha256"] == freeze["freeze_content_sha256"]
        and live_split_for_check == live_freeze["split_file_sha256"]
        and live_disc_sha_for_check == live_freeze["discovery_set_sha256"]
        and live_disc_for_check == live_freeze["discovery_study_ids"]
    )

    # Independently recount the pre-filter cohort from the persisted input file.
    prefilter_rar = pd.read_parquet(
        in_dir / "natural_soil_samples.parquet",
        columns=["sample_ID", "split_set", "keep_dedup_001deg", "genus_assigned_reads"],
    )
    prefilter_rar = prefilter_rar.loc[
        (prefilter_rar["split_set"] == "confirmation") & prefilter_rar["keep_dedup_001deg"]
    ]
    prefilter_ids = set(prefilter_rar["sample_ID"].astype(str))
    rarefaction_partition_checks = []
    for depth, retained_df, presence_col in (
        (2000, conf_2000, "present_2000"),
        (5000, conf_5000, "present_5000"),
    ):
        retained_ids = set(retained_df["sample_ID"].astype(str))
        dropped_ids = {
            str(sid)
            for sid, reads in zip(prefilter_rar["sample_ID"], prefilter_rar["genus_assigned_reads"])
            if not reads >= depth
        }
        positive_ids = set(occ.loc[occ[presence_col], "sample_ID"].astype(str))
        rarefaction_partition_checks.append(bool(
            retained_ids.isdisjoint(dropped_ids)
            and retained_ids | dropped_ids == prefilter_ids
            and len(retained_df) == len(retained_ids)
            and len(retained_df) + len(dropped_ids) == len(prefilter_rar) == len(prefilter_ids)
            and (positive_ids & prefilter_ids).issubset(retained_ids)
        ))
    rarefaction_partition_passed = bool(all(rarefaction_partition_checks))

    rarefaction_passed = bool(
        set(conf_5000["sample_ID"]).issubset(set(conf_2000["sample_ID"]))
        and set(conf_2000["sample_ID"]).issubset(set(conf_dedup001["sample_ID"]))
        and len(conf_5000) == int((conf_dedup001["genus_assigned_reads"] >= 5000).sum())
        and len(conf_2000) == int((conf_dedup001["genus_assigned_reads"] >= 2000).sum())
        and kw_2000 is not None and kw_5000 is not None
        and rarefaction_partition_passed
    )

    exact_kept = samples[samples["keep_dedup_exact"]]
    cell_kept = samples[samples["keep_dedup_001deg"]]
    shares_exact = int((samples.groupby(["latitude", "longitude"])["paper_ID"].nunique() > 1).sum())
    shares_cell = int((samples.groupby("cell_001_id")["paper_ID"].nunique() > 1).sum())
    duplicate_passed = bool(
        len(samples[["latitude", "longitude"]].drop_duplicates()) == build_meta["n_unique_coords"]
        and int(samples["cell_001_id"].nunique()) == build_meta["n_unique_001deg_cells"]
        and shares_exact == build_meta["n_shared_exact_coords"]
        and shares_cell == build_meta["n_shared_001deg_cells"]
        and int((~samples["keep_dedup_exact"]).sum()) == build_meta["n_samples_dropped_dedup_exact"]
        and int((~samples["keep_dedup_001deg"]).sum()) == build_meta["n_samples_dropped_dedup_001deg"]
        and int(exact_kept.groupby(["latitude", "longitude"])["paper_ID"].nunique().max()) == 1
        and int(cell_kept.groupby("cell_001_id")["paper_ID"].nunique().max()) == 1
    )

    unmatched_live = pd.read_csv(in_dir / "unmatched_genera_summary.csv")
    unmatched_passed = bool(
        len(unmatched_live) == build_meta["cohort_unmatched_genera_count"]
        and build_meta["cohort_matched_genera_count"] + len(unmatched_live) == build_meta["cohort_total_genera_observed"]
        and int(unmatched_live["total_reads"].sum()) == build_meta["cohort_unmatched_reads"]
        and math.isclose(
            float(unmatched_live["total_reads"].sum()) / float(build_meta["cohort_total_genus_reads"]),
            float(build_meta["cohort_unmatched_read_fraction"]), rel_tol=1e-12, abs_tol=1e-15,
        )
        and set(unmatched_live["genus"].astype(str)).isdisjoint(set(tax["genus"].astype(str)))
    )

    descriptive_passed = bool(
        descriptive_excluded
        and set(disc_all["paper_ID"]).isdisjoint(set(conf_all["paper_ID"]))
        and len(samples) == len(disc_all) + len(conf_all)
        and kw_disc["n"] == len(disc_tbl) == sum(kw_disc["counts"].values())
        and kw_full["n"] == len(full_tbl) == sum(kw_full["counts"].values())
        and all(np.isfinite([kw["H"], kw["p_value"], kw["epsilon2"], kw["ci_low"], kw["ci_high"]]).all()
                for kw in (kw_disc, kw_full))
    )

    bh_check_full = independent_bh(fdr_df["p_value"].to_numpy(dtype=np.float64))
    bh_ok = bool(np.allclose(bh_check_full, fdr_df["q_full"].to_numpy(dtype=np.float64), rtol=1e-12, atol=0.0))
    for fam_check in families:
        sub_fdr = fdr_df[fdr_df["family"] == fam_check]
        bh_ok = bool(bh_ok and np.allclose(
            independent_bh(sub_fdr["p_value"].to_numpy(dtype=np.float64)),
            sub_fdr["q_family"].to_numpy(dtype=np.float64), rtol=1e-12, atol=0.0,
        ))
    bh_passed = bool(
        bh_ok and descriptive_excluded and moran_excluded
        and len(fdr_df) == len(tests_raw) and fdr_df["name"].is_unique
        and list(fdr_df["name"]) == [t["name"] for t in tests_final]
    )

    raw_hashes = build_meta["raw_sha256s"]
    raw_hash_passed = bool(
        len(raw_hashes) > 0
        and all(isinstance(v, str) and re.fullmatch(r"[0-9a-f]{64}", v) is not None for v in raw_hashes.values())
        and raw_hashes.get("CANDIDATES.md") == sha256_file(cand_path)
        and raw_hashes.get("between_study_split.csv") == sha256_file(split_path)
    )
    raw_locations = {
        "GlobalFungi_6_sample_metadata.txt.gz": Path("/data/globalfungi/GlobalFungi_6_sample_metadata.txt.gz"),
        "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz": Path("/data/globalfungi/GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"),
        "FungalTraits_1.2.csv": Path("/data/fungaltraits/FungalTraits_1.2.csv"),
        "CHELSA_bio1_1981-2010_V.2.1.tif": Path("/data/chelsa-v2.1/CHELSA_bio1_1981-2010_V.2.1.tif"),
        "CHELSA_bio12_1981-2010_V.2.1.tif": Path("/data/chelsa-v2.1/CHELSA_bio12_1981-2010_V.2.1.tif"),
        "phh2o_0-5cm_mean.vrt": Path("/data/soilgrids-v2/phh2o_0-5cm_mean.vrt"),
    }
    raw_hash_passed = bool(
        raw_hash_passed
        and set(raw_hashes) == set(raw_locations) | {"CANDIDATES.md", "between_study_split.csv"}
        and all(path.is_file() and sha256_file(path) == raw_hashes[name] for name, path in raw_locations.items())
    )

    runtime_modules = {"numpy": np, "pandas": pd, "pyarrow": pyarrow, "scipy": scipy, "statsmodels": statsmodels}
    runtime_passed = bool(
        platform.python_version() == ".".join(str(x) for x in sys.version_info[:3])
        and all(bool(mod.__version__) and mod.__version__ == importlib.metadata.version(name)
                for name, mod in runtime_modules.items())
        and bool(importlib.metadata.version("jsonschema"))
    )

    thread_settings = {name: os.environ.get(name) for name in THREAD_ENV_VARS}
    runtime_passed = bool(
        runtime_passed
        and all(value == PINNED_THREAD_COUNT for value in thread_settings.values())
    )

    live_reconciliation_candidates_sha = sha256_file(cand_path)
    reconcile_checks["candidates_md_sha256"] = (
        live_reconciliation_candidates_sha, RECONCILIATION_CANDIDATES_SHA256
    )
    mismatches = {k: v for k, v in reconcile_checks.items() if v[0] != v[1]}

    required_overlap = (
        "node_0001", "node_0002", "node_0003_primary67", "node_0003_all80", "node_0004",
        "union_0001_0004_primary67", "union_0001_0004_all80",
    )
    overlap_records_passed = bool(
        all(
            key in ov_all
            and {"samples", "studies", "coordinates", "sample_pct"}.issubset(ov_all[key])
            and math.isclose(
                float(ov_all[key]["sample_pct"]),
                round(100.0 * ov_all[key]["samples"] / int(samples["sample_ID"].nunique()), 2),
                abs_tol=1e-12,
            )
            for key in required_overlap
        )
    )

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
        "descriptive_sets_excluded_from_fdr": descriptive_excluded,
    }

    all_lmm_warnings = [w for lm in lmm_all for w in lm["warnings"]]

    # Platform strata agreement: tests.sens_platform_* vs revision_platform_strata_details, same table.
    platform_agreement = {}
    platform_agreement_ok = True
    tests_by_name = {t["name"]: t for t in tests_final}
    for plat, det in platform_strata_details.items():
        slug = re.sub(r"[^a-z0-9]+", "_", str(plat).lower()).strip("_")
        tname = f"sens_platform_{slug}"
        if not det.get("included_in_kw"):
            platform_agreement[str(plat)] = {"included_in_kw": False, "agree": tname not in tests_by_name}
            platform_agreement_ok = platform_agreement_ok and platform_agreement[str(plat)]["agree"]
            continue
        tr = tests_by_name[tname]
        note = tr["notes"]
        med_note = json.loads(re.search(r"medians=(\{.*?\})", note).group(1))
        cnt_note = json.loads(re.search(r"counts=(\{.*?\})", note).group(1))
        h_note = float(re.search(r"H=([0-9.eE+-]+)", note).group(1))
        med_round = {g: round(float(det["medians_per_guild"][g]), 4) for g in TARGET_GUILDS}
        agree = (
            float(tr["effect_size"]) == float(det["kw_epsilon2"])
            and float(tr["p_value"]) == float(det["kw_p"])
            and float(tr["ci_low"]) == float(det["kw_ci_low"])
            and float(tr["ci_high"]) == float(det["kw_ci_high"])
            and int(tr["n"]) == int(det["kw_n"])
            and med_note == med_round
            and cnt_note == det["counts_per_guild"]
            and abs(h_note - float(det["kw_H"])) < 5e-5
            and det.get("pairwise_fdr_status") == "uncorrected_descriptive_outside_family"
            and all(v.get("fdr_status") == "uncorrected_descriptive_outside_family" for v in det["pairwise"].values())
        )
        platform_agreement[str(plat)] = {
            "included_in_kw": True,
            "agree": bool(agree),
            "test_epsilon2": float(tr["effect_size"]),
            "detail_epsilon2": float(det["kw_epsilon2"]),
            "test_p": float(tr["p_value"]),
            "detail_p": float(det["kw_p"]),
            "note_medians_rounded_4": med_note,
            "detail_medians_rounded_4": med_round,
        }
        platform_agreement_ok = platform_agreement_ok and bool(agree)
    if not platform_agreement_ok:
        raise SystemExit(f"ERROR: platform strata disagree between tests and diagnostic: {platform_agreement}")

    occ_recon = reconcile_crossed_occurrence_models(occ_mod_df)
    if abs(float(occ_recon["crossed_lmm_ecm"]) - float(lmm_occ["ecm_coef"])) > 1e-8:
        raise SystemExit("ERROR: reconciliation crossed LMM does not reproduce lmm_occurrence_level_study")
    if abs(float(occ_recon["occurrence_weighted_ols_ecm"]) - float(lmm_occ["twoway_cluster_ols_crosscheck"]["ecm_est"])) > 1e-8:
        raise SystemExit("ERROR: reconciliation OLS does not reproduce the two-way cluster OLS point estimate")
    occ_recon["estimands"] = {
        "outcome": "occurrence-level absolute deviation of site SoilGrids pH from the genus mean pH",
        "unit": "pH units",
        "contrast": "ectomycorrhizal minus soil_saprotroph",
        "occurrence_weighted_ols": "OLS of occurrence-level absolute pH deviation on guild; each occurrence has equal weight; point estimate equals the two-way cluster-robust OLS cross-check, whose clustering changes SEs but not the coefficient",
        "crossed_lmm": "REML LMM of the same occurrence-level outcome on guild with crossed random intercepts (1|genus) + (1|paper_ID)",
        "genus_equal_ols_on_genus_means": "OLS of genus-mean absolute pH deviation on guild; each genus has equal weight",
        "study_only_lmm": "REML LMM of the occurrence-level outcome on guild with (1|paper_ID) only",
        "genus_only_lmm": "REML LMM of the occurrence-level outcome on guild with (1|genus) only",
        "study_fixed_effects_ols": "OLS of the occurrence-level outcome on guild plus study fixed effects",
        "shrinkage_definition": "1 - posterior variance of the genus random intercept / estimated genus variance, from the crossed REML fit",
    }
    occ_recon["stage"] = "revision_sensitivity"

    # Study-stratified null saturation.
    # A genus-study block is saturated when the genus occupies at least as many distinct
    # study x 0.01-degree sites in that study as the study has background sites in pri_site_df.
    # The null then returns that study's entire background pool, which equals the genus's
    # observed sites in that study. A block is single-site when the study has exactly one
    # background site; such a block is necessarily saturated if the genus occurs there.
    retained_genera = set(ss_tbl["genus"].astype(str))
    sat_rows = []
    for g, gdf in conf_occ_cells.groupby("genus", sort=True, observed=True):
        g = str(g)
        if g not in retained_genera:
            continue
        guild_g = tax_guild_map[g]
        for pid, cnt in gdf.groupby("paper_ID", sort=True).size().items():
            n_bg = int(len(study_bg_map[pid]))
            sat_rows.append({
                "genus": g,
                "guild": guild_g,
                "paper_ID": str(pid),
                "n_occ": int(cnt),
                "n_study_sites": n_bg,
                "saturated": bool(int(cnt) >= n_bg),
                "single_site_study": bool(n_bg == 1),
            })
    sat_df = pd.DataFrame(sat_rows)
    sat_summary = {
        "criterion": (
            "A genus-by-study block is saturated when the number of distinct study x 0.01-degree sites "
            "occupied by that genus in that study is >= the number of background sites of that study "
            "(pri_site_df). The study-stratified null then returns every background site of that study, "
            "which is exactly the set of sites observed for that genus in that study. "
            "A block is single-site when its study has exactly one background site; every such block is saturated."
        ),
        "null": "study-stratified cluster-preserving null, stratified by paper_ID",
        "by_guild": {},
    }
    for guild_g in TARGET_GUILDS:
        subg = sat_df[sat_df["guild"] == guild_g]
        n_occ = int(subg["n_occ"].sum())
        n_blocks = int(len(subg))
        studies = subg["paper_ID"].unique()
        genera = subg["genus"].unique()
        sat_studies = set(subg.loc[subg["saturated"], "paper_ID"])
        single_studies = set(subg.loc[subg["single_site_study"], "paper_ID"])
        fully_sat_genera = [
            gg for gg, ggdf in subg.groupby("genus")
            if bool(ggdf["saturated"].all())
        ]
        any_sat_genera = set(subg.loc[subg["saturated"], "genus"])
        sat_summary["by_guild"][guild_g] = {
            "n_occurrences": n_occ,
            "n_genus_study_blocks": n_blocks,
            "n_studies": int(len(studies)),
            "n_genera": int(len(genera)),
            "saturated_occurrences": int(subg.loc[subg["saturated"], "n_occ"].sum()),
            "saturated_occurrence_share": float(subg.loc[subg["saturated"], "n_occ"].sum() / n_occ),
            "saturated_genus_study_blocks": int(subg["saturated"].sum()),
            "saturated_genus_study_block_share": float(subg["saturated"].mean()),
            "studies_with_any_saturated_block": int(len(sat_studies)),
            "study_share_with_any_saturated_block": float(len(sat_studies) / len(studies)),
            "single_site_occurrences": int(subg.loc[subg["single_site_study"], "n_occ"].sum()),
            "single_site_occurrence_share": float(subg.loc[subg["single_site_study"], "n_occ"].sum() / n_occ),
            "single_site_studies": int(len(single_studies)),
            "single_site_study_share": float(len(single_studies) / len(studies)),
            "genera_fully_saturated": int(len(fully_sat_genera)),
            "genera_fully_saturated_share": float(len(fully_sat_genera) / len(genera)),
            "genera_with_any_saturated_block": int(len(any_sat_genera)),
            "genera_with_any_saturated_block_share": float(len(any_sat_genera) / len(genera)),
        }
    sat_summary["stage"] = "revision_sensitivity"

    def _hl_record(name: str) -> dict[str, Any]:
        tr = next(t for t in tests_final if t["name"] == name)
        return {
            "test_name": name,
            "effect_size": tr["effect_size"],
            "ci_low": tr["ci_low"],
            "ci_high": tr["ci_high"],
            "p_value": tr["p_value"],
            "n": tr["n"],
            "effect_size_metric": tr["effect_size_metric"],
            "key_effect": f"tests[name={name}].effect_size",
            "key_ci_low": f"tests[name={name}].ci_low",
            "key_ci_high": f"tests[name={name}].ci_high",
        }

    conditioned_null_hl = {
        "habitat_conditioned": {
            slug: _hl_record(f"postfreeze_habitat_conditioned_null_{slug}")
            for _, _, slug in GUILD_PAIRS
        },
        "study_stratified": {
            slug: _hl_record(f"rev_study_stratified_null_mw_{slug}")
            for _, _, slug in GUILD_PAIRS
        },
        "stage": "revision_sensitivity",
    }

    diagnostics = [
        {
            "name": "design_freeze_hash_verification",
            "passed": freeze_check_passed,
            "detail": json.dumps(
                {
                    "design_freeze_path": str(freeze_path),
                    "design_freeze_file_sha256": live_freeze_file_sha,
                    "pinned_design_freeze_sha256": PINNED_DESIGN_FREEZE_SHA256,
                    "options_evaluated_count": options_evaluated_count,
                    "n_studies_total": n_studies_total,
                    "n_discovery_studies": len(study_ids_discovery),
                    "n_confirmation_studies": len(study_ids_confirmation),
                    "discovery_study_proportion": discovery_study_proportion,
                    "confirmation_study_proportion": confirmation_study_proportion,
                    "discovery_study_pct": round(100.0 * discovery_study_proportion, 2),
                    "confirmation_study_pct": round(100.0 * confirmation_study_proportion, 2),
                    "split_file_sha256": freeze["split_file_sha256"],
                    "discovery_set_sha256": freeze["discovery_set_sha256"],
                    "freeze_content_sha256": freeze["freeze_content_sha256"],
                    "chosen_metric": metric,
                    "chosen_prevalence_correction": corr,
                    "chosen_min_occ": min_occ,
                    "selection_blind_to_guild_differences": freeze["selection_blind_to_guild_differences"],
                },
                sort_keys=True,
            ),
            "value": freeze["freeze_content_sha256"][:16],
        },
        {
            "name": "candidates_reconciliation",
            "passed": bool(len(mismatches) == 0),
            "detail": json.dumps({"checks_live_vs_expected": reconcile_checks, "mismatches": mismatches, "candidates_md_sha256": sha256_file(cand_path), "bs2_split_samples_candidates_md": {"discovery": int(exp["n_disc_samples"]), "confirmation": int(exp["n_conf_samples"])}, "bs2_split_samples_split_csv": {"discovery": exp_split_disc_samples, "confirmation": exp_split_conf_samples}}, sort_keys=True),
            "value": len(mismatches),
        },
        {
            "name": "overlap_with_nodes_0001_0004",
            "passed": bool(ov_all["union_0001_0004_primary67"]["samples"] == exp["ov_samples"] and overlap_records_passed),
            "detail": json.dumps(
                {
                    **ov_all,
                    "main_overlap_definition": "union_0001_0004_primary67",
                    "main_overlap": ov_all["union_0001_0004_primary67"],
                    "secondary_overlap_definition": "union_0001_0004_all80",
                    "secondary_overlap": ov_all["union_0001_0004_all80"],
                },
                sort_keys=True,
            ),
            "value": ov_all["union_0001_0004_primary67"]["sample_pct"],
        },
        {
            "name": "variable_coverage_and_soilgrids_gaps",
            "passed": bool(
                build_meta["n_unique_coords"] > 0
                and "soilgrids_raster_extraction" in build_meta
                and build_meta["soilgrids_raster_extraction"]["n_tiles_local"]
                + build_meta["soilgrids_raster_extraction"]["n_tiles_remote"]
                == build_meta["soilgrids_raster_extraction"]["n_tiles_opened"]
                and build_meta["soilgrids_raster_extraction"]["n_coords_outside_vrt_extent"]
                + build_meta["soilgrids_raster_extraction"]["n_coords_nodata_inside_vrt"]
                == build_meta["n_soilgrids_missing_coords"]
                and build_meta["soilgrids_raster_extraction"]["n_soilgrids_missing_from_extract_log"]
                == build_meta["n_soilgrids_missing_coords"]
            ),
            "detail": json.dumps(
                {
                    "variable_coverage": var_cov,
                    "bs2_unique_coords": build_meta["n_unique_coords"],
                    "bs2_soilgrids_missing_coords": build_meta["n_soilgrids_missing_coords"],
                    "candidates_md_bs1_ref_soilgrids_missing_coords": exp["sg_missing_coords_bs1_ref"],
                    "candidates_md_bs1_ref_total_coords": exp["sg_total_coords_bs1_ref"],
                    "soilgrids_raster_extraction": build_meta["soilgrids_raster_extraction"],
                    "soilgrids_sample_coverage_pct": var_cov["soilgrids_ph_0_5cm"]["coverage_pct"],
                },
                sort_keys=True,
            ),
            "value": build_meta["n_soilgrids_missing_coords"],
        },
        {
            "name": "chelsa_layers_available",
            "passed": bool(len(build_meta["chelsa_layers_available"]) >= 2),
            "detail": json.dumps({"chelsa_v21_tifs_staged": build_meta["chelsa_layers_available"]}, sort_keys=True),
            "value": len(build_meta["chelsa_layers_available"]),
        },
        {
            "name": "genus_counts_per_guild_by_threshold",
            "passed": bool(all(v >= 10 for v in kw_pri["counts"].values())),
            "detail": json.dumps(
                {"confirmation_counts_by_min_occ": thresh_counts, "skipped_platforms": skipped_platforms},
                sort_keys=True,
            ),
            "value": kw_pri["n"],
        },
        {
            "name": "prevalence_decorrelation_confirmation",
            "passed": bool(abs(float(conf_rho)) < 0.25),
            "detail": json.dumps(
                {
                    "spearman_rho_std_breadth_vs_n_occ": float(conf_rho),
                    "spearman_p": float(conf_rho_p),
                    "n_genera": int(len(conf_tbl)),
                    "disclosure": "Confirmation Spearman correlation between standardized breadth and n_occ is reported as a prevalence-dependence disclosure.",
                },
                sort_keys=True,
            ),
            "value": round(float(conf_rho), 6),
        },
        {
            "name": "primary_precision_and_mde",
            "passed": bool(kw_pri["ci_half_width"] > 0 and kw_pri["mde_80"] > 0),
            "detail": json.dumps(
                {
                    "n_genera": kw_pri["n"],
                    "epsilon2": kw_pri["epsilon2"],
                    "ci_low": kw_pri["ci_low"],
                    "ci_high": kw_pri["ci_high"],
                    "ci_half_width": kw_pri["ci_half_width"],
                    "se_boot": kw_pri["se_boot"],
                    "mde_80pct_epsilon2": kw_pri["mde_80"],
                },
                sort_keys=True,
            ),
            "value": round(kw_pri["mde_80"], 4),
        },
        {
            "name": "lmm_convergence_and_warnings",
            "passed": bool(all(lm["converged"] for lm in lmm_all)),
            "detail": json.dumps(
                {
                    "models": {lm["model"]: {"converged": lm["converged"], "n_obs": lm["n_obs"], "n_groups": lm["n_groups"]} for lm in lmm_all},
                    "warnings": all_lmm_warnings,
                },
                sort_keys=True,
            ),
            "value": len(all_lmm_warnings),
        },
        {
            "name": "rarefaction_dropouts_2000_5000",
            "passed": rarefaction_passed,
            "detail": json.dumps(
                {
                    "conf_dedup001_1000": {"samples": int(len(conf_dedup001)), "studies": int(conf_dedup001["paper_ID"].nunique()), "genera": kw_pri["n"]},
                    "conf_dedup001_2000": {"samples": int(len(conf_2000)), "studies": int(conf_2000["paper_ID"].nunique()), "genera": kw_2000["n"] if kw_2000 else 0, "samples_dropped": int(len(conf_dedup001) - len(conf_2000))},
                    "conf_dedup001_5000": {"samples": int(len(conf_5000)), "studies": int(conf_5000["paper_ID"].nunique()), "genera": kw_5000["n"] if kw_5000 else 0, "samples_dropped": int(len(conf_dedup001) - len(conf_5000))},
                },
                sort_keys=True,
            ),
            "value": int(len(conf_dedup001) - len(conf_5000)),
        },
        {
            "name": "cross_paper_duplicate_coordinates",
            "passed": duplicate_passed,
            "detail": json.dumps(
                {
                    "n_unique_coords": build_meta["n_unique_coords"],
                    "n_shared_exact_coords": build_meta["n_shared_exact_coords"],
                    "n_samples_dropped_dedup_exact": build_meta["n_samples_dropped_dedup_exact"],
                    "n_unique_001deg_cells": build_meta["n_unique_001deg_cells"],
                    "n_shared_001deg_cells": build_meta["n_shared_001deg_cells"],
                    "n_samples_dropped_dedup_001deg": build_meta["n_samples_dropped_dedup_001deg"],
                },
                sort_keys=True,
            ),
            "value": build_meta["n_shared_001deg_cells"],
        },
        {
            "name": "fungaltraits_unmatched_genera",
            "passed": unmatched_passed,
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
            "name": "descriptive_discovery_and_full_sets",
            "passed": descriptive_passed,
            "detail": json.dumps(
                {"excluded_from_fdr": descriptive_excluded, "discovery_only": kw_disc, "full_set": kw_full},
                sort_keys=True,
            ),
            "value": round(kw_full["epsilon2"], 4),
        },
        {
            "name": "bh_fdr_family_summary",
            "passed": bh_passed,
            "detail": json.dumps(fam_summary, sort_keys=True),
            "value": fam_summary["full_family"]["n_sig_q_lt_005"],
        },
        {
            "name": "raw_input_sha256s",
            "passed": raw_hash_passed,
            "detail": json.dumps(build_meta["raw_sha256s"], sort_keys=True),
            "value": len(build_meta["raw_sha256s"]),
        },
        {
            "name": "spatial_morans_i_residual",
            "passed": bool(np.isfinite(mor["moran_i"]) and np.isfinite(mor["p_value"]) and 0.0 <= mor["p_value"] <= 1.0),
            "detail": json.dumps(
                {
                    "excluded_from_fdr": moran_excluded,
                    "moran_i": mor["moran_i"],
                    "expected_i": mor["expected_i"],
                    "z": mor["z"],
                    "p_value": mor["p_value"],
                    "ci_low": mor["ci_low"],
                    "ci_high": mor["ci_high"],
                    "n_studies": mor["n"],
                    "method": mor["method"],
                    "weights": "inverse_distance_km_plus_10",
                },
                sort_keys=True,
            ),
            "value": mor["moran_i"],
        },
        {
            "name": "habitat_field_and_postfreeze_sensitivities",
            "passed": bool(
                samples["environment_type"].notna().all()
                and len(forest_tbl) > 0
                and len(hab_tbl) > 0
                and all((forest_tbl["guild"] == g).sum() >= 2 for g in TARGET_GUILDS)
                and all((hab_tbl["guild"] == g).sum() >= 2 for g in TARGET_GUILDS)
            ),
            "detail": json.dumps(
                {
                    "habitat_field": "environment_type",
                    "mapping": "identity: each recorded environment_type value is its own habitat class; woodland is not merged into forest",
                    "classes": sorted(samples["environment_type"].astype(str).unique().tolist()),
                    "coverage_samples_non_missing": int(samples["environment_type"].notna().sum()),
                    "coverage_pct": round(100.0 * float(samples["environment_type"].notna().mean()), 2),
                    "forest_only": {
                        "n_samples": int(len(forest_conf)),
                        "n_studies": int(forest_conf["paper_ID"].nunique()),
                        "counts": forest_res["kw"]["counts"],
                        "H": forest_res["kw"]["H"],
                        "p_value": forest_res["kw"]["p_value"],
                        "epsilon2": forest_res["kw"]["epsilon2"],
                    },
                    "habitat_conditioned_null": {
                        **hab_meta,
                        "counts": hab_res["kw"]["counts"],
                        "H": hab_res["kw"]["H"],
                        "p_value": hab_res["kw"]["p_value"],
                        "epsilon2": hab_res["kw"]["epsilon2"],
                    },
                    "depth_ols": depth_ols,
                    "depth_lmm_family": depth_lmm,
                    "depth_occurrence_study": depth_occ,
                    "prevalence_ols": prev_ols,
                },
                sort_keys=True,
            ),
            "value": round(100.0 * float(samples["environment_type"].notna().mean()), 2),
        },
        {
            "name": "runtime_package_versions",
            "passed": runtime_passed,
            "detail": json.dumps(
                {
                    "python": platform.python_version(),
                    "thread_settings": thread_settings,
                    "packages_used": {
                        "lme4_r": lmm_occ["lme4_version"],
                        "numpy": np.__version__,
                        "pandas": pd.__version__,
                        "pyarrow": pyarrow.__version__,
                        "scipy": scipy.__version__,
                        "statsmodels": statsmodels.__version__,
                        "jsonschema": importlib.metadata.version("jsonschema"),
                        "terra_r": r_package_version("terra"),
                        "jsonlite_r": r_package_version("jsonlite"),
                    },
                },
                sort_keys=True,
            ),
            "value": platform.python_version(),
        },
        {
            "name": "revision_primary_cluster_bootstraps",
            "passed": bool(
                study_cluster_boot_summary["n_replicates_valid"] == N_STUDY_BOOT
                and family_cluster_boot_summary["n_replicates_valid"] == N_BOOT
                and kw_epsilon2_formula_verified
            ),
            "detail": json.dumps(
                {
                    "study_level_cluster_bootstrap": study_cluster_boot_summary,
                    "family_clustered_bootstrap": family_cluster_boot_summary,
                    "kw_epsilon2_formula": "(H - k + 1) / (n - k)",
                    "kw_epsilon2_formula_verified": kw_epsilon2_formula_verified,
                    "occurrence_lmm_twoway_cluster_ols_crosscheck": {
                        "lmm_occurrence_level_study": lmm_occ["twoway_cluster_ols_crosscheck"],
                        "postfreeze_depth_occurrence_study": depth_occ["twoway_cluster_ols_crosscheck"],
                    },
                },
                sort_keys=True,
            ),
            "value": study_cluster_boot_summary["n_replicates_valid"],
        },
        {
            "name": "revision_optimizer_crosscheck",
            "passed": bool(
                (optimizer_crosscheck["lmm_breadth_guild_order"]["lbfgs"]["converged"] or optimizer_crosscheck["lmm_breadth_guild_order"]["nm"]["converged"])
                and (optimizer_crosscheck["postfreeze_depth_lmm_family"]["lbfgs"]["converged"] or optimizer_crosscheck["postfreeze_depth_lmm_family"]["nm"]["converged"])
                and optimizer_crosscheck["lmm_breadth_guild_order"]["max_abs_diff_ecm_coef_powell_vs_nm"] is not None
                and optimizer_crosscheck["postfreeze_depth_lmm_family"]["max_abs_diff_ecm_coef_powell_vs_nm"] is not None
                and optimizer_crosscheck["lmm_breadth_guild_order"]["max_abs_diff_ecm_coef_powell_vs_nm"] < 1e-3
                and optimizer_crosscheck["postfreeze_depth_lmm_family"]["max_abs_diff_ecm_coef_powell_vs_nm"] < 1e-3
            ),
            "detail": json.dumps(optimizer_crosscheck, sort_keys=True),
            "value": round(
                max(
                    optimizer_crosscheck["lmm_breadth_guild_order"]["max_abs_diff_ecm_coef_powell_vs_nm"],
                    optimizer_crosscheck["postfreeze_depth_lmm_family"]["max_abs_diff_ecm_coef_powell_vs_nm"],
                ),
                6,
            ),
        },
        {
            "name": "revision_platform_strata_details",
            "passed": bool(
                len(platform_strata_details) == int(conf_dedup001["sequencing_platform"].dropna().nunique())
                and platform_strata_details.get("DNBSEQ-G400", {}).get("reason") == f"no guild genus met min_occ={min_occ}"
                and platform_agreement_ok
            ),
            "detail": json.dumps(platform_strata_details, sort_keys=True),
            "value": len(platform_strata_details),
        },
        {
            "name": "revision_taxonomy_mortierellaceae_remap",
            "passed": bool(
                mort_reads_moved > 0
                and len(mort_genera_retained_conf) > 0
                and mort_gained_per_guild["soil_saprotroph"] == len(mort_genera_retained_conf)
            ),
            "detail": json.dumps(mort_remap_summary, sort_keys=True),
            "value": mort_reads_moved,
        },
        {
            "name": "revision_scope_counts_and_raw_breadth",
            "passed": bool(
                primary_actual_inputs["samples"] > 0
                and soilgrids_missing_breakdown["n_missing_unique_coords"] == build_meta["n_soilgrids_missing_coords"]
                and all(raw_breadth_by_guild[g]["median_raw_sd_ph"] > 0 for g in TARGET_GUILDS)
            ),
            "detail": json.dumps(
                {
                    "primary_actual_inputs": primary_actual_inputs,
                    "sampling_year_range": sampling_year_range,
                    "counts_by_continent_full_cohort": cont_full,
                    "counts_by_continent_confirmation_primary": cont_conf_pri,
                    "measured_ph_method_mix": measured_ph_method_mix,
                    "soilgrids_missing_coords_breakdown": soilgrids_missing_breakdown,
                    "raw_ph_breadth_sd_by_guild": raw_breadth_by_guild,
                },
                sort_keys=True,
            ),
            "value": primary_actual_inputs["samples"],
        },
        {
            "name": "reproducibility_split_and_soilgrids_manifest",
            "passed": bool(
                build_meta.get("split_generator_verified") is True
                and build_meta["soilgrids_raster_extraction"].get("n_tiles_local_sha256_verified")
                == build_meta["soilgrids_raster_extraction"].get("n_tiles_local")
                and (in_dir / "ph_raster_tile_manifest.csv").is_file()
                and sha256_file(in_dir / "ph_raster_tile_manifest.csv") == build_meta.get("soilgrids_tile_manifest_sha256")
            ),
            "detail": json.dumps(
                {
                    "split_generator_verified": build_meta.get("split_generator_verified"),
                    "split_generator_seed": build_meta.get("split_generator_seed"),
                    "split_generator_script": build_meta.get("split_generator_script"),
                    "soilgrids_tile_manifest_sha256": build_meta.get("soilgrids_tile_manifest_sha256"),
                    "n_tiles_local": build_meta["soilgrids_raster_extraction"].get("n_tiles_local"),
                    "n_tiles_local_sha256_verified": build_meta["soilgrids_raster_extraction"].get("n_tiles_local_sha256_verified"),
                    "n_tiles_remote": build_meta["soilgrids_raster_extraction"].get("n_tiles_remote"),
                },
                sort_keys=True,
            ),
            "value": build_meta["soilgrids_raster_extraction"].get("n_tiles_local_sha256_verified", 0),
        },
    ]

    diagnostics.extend([
        {
            "name": "revision_platform_strata_agreement",
            "passed": bool(platform_agreement_ok),
            "detail": json.dumps(platform_agreement, sort_keys=True),
            "value": int(sum(1 for v in platform_agreement.values() if v.get("agree"))),
        },
        {
            "name": "revision_occurrence_model_reconciliation",
            "passed": bool(
                abs(float(occ_recon["crossed_lmm_ecm"]) - float(lmm_occ["ecm_coef"])) <= 1e-8
                and abs(float(occ_recon["occurrence_weighted_ols_ecm"]) - float(lmm_occ["twoway_cluster_ols_crosscheck"]["ecm_est"])) <= 1e-8
            ),
            "detail": json.dumps(occ_recon, sort_keys=True),
            "value": float(occ_recon["crossed_lmm_ecm"]),
        },
        {
            "name": "revision_study_stratified_null_saturation",
            "passed": bool(len(sat_summary["by_guild"]) == len(TARGET_GUILDS)),
            "detail": json.dumps(sat_summary, sort_keys=True),
            "value": float(sat_summary["by_guild"]["ectomycorrhizal"]["saturated_occurrence_share"]),
        },
        {
            "name": "revision_conditioned_null_hl_shifts",
            "passed": bool(
                all(
                    conditioned_null_hl[k][slug]["ci_low"] <= conditioned_null_hl[k][slug]["effect_size"] <= conditioned_null_hl[k][slug]["ci_high"]
                    for k in ("habitat_conditioned", "study_stratified")
                    for _, _, slug in GUILD_PAIRS
                )
            ),
            "detail": json.dumps(conditioned_null_hl, sort_keys=True),
            "value": float(conditioned_null_hl["study_stratified"]["ecm_vs_soil_sap"]["effect_size"]),
        },
    ])

    stats_obj = {
        "schema_version": "0.1",
        "random_seed": RANDOM_SEED,
        "primary_test": "primary_kw_guild_ph_breadth",
        "tests": tests_final,
        "diagnostics": diagnostics,
    }

    schema_obj = json.loads(schema_path.read_text(encoding="utf-8"))
    errs = list(jsonschema.Draft202012Validator(schema_obj).iter_errors(stats_obj))
    if errs:
        msgs = "; ".join(f"{list(e.path)}: {e.message}" for e in errs[:5])
        raise SystemExit(f"ERROR: stats.json failed schema validation ({len(errs)} errors): {msgs}")

    failed_diagnostics = [d["name"] for d in diagnostics if not d["passed"]]
    if failed_diagnostics:
        raise SystemExit(f"ERROR: diagnostics failed: {failed_diagnostics}")
    for t in tests_final:
        vals = [t["effect_size"], t["ci_low"], t["ci_high"], t["p_value"]]
        if not all(np.isfinite(vals)) or not (t["ci_low"] <= t["effect_size"] <= t["ci_high"]):
            raise SystemExit(f"ERROR: invalid effect size or CI for {t['name']}: {vals}")
        if t["effect_size_metric"] in ("ols_partial_f_statistic", "lmm_omnibus_wald_chi2"):
            raise SystemExit(f"ERROR: omnibus statistic recorded as effect size for {t['name']}")
        if t["effect_size_metric"] == "kruskal_wallis_epsilon_squared" and t["effect_size"] > 0 and t["ci_high"] == t["effect_size"] and t["ci_low"] == 0:
            raise SystemExit(f"ERROR: filler CI detected for {t['name']}")

    require_pinned_freeze(freeze_path)
    stats_out = out_dir / "stats.json"
    stats_out.write_text(json.dumps(stats_obj, indent=2) + "\n", encoding="utf-8")
    require_pinned_freeze(freeze_path)
    final_out_dir.mkdir(parents=True, exist_ok=True)
    staged_files = sorted(
        (f for f in out_dir.iterdir() if f.is_file()),
        key=lambda f: (f.name == "stats.json", f.name),
    )
    adjacent_files = []
    try:
        for staged_file in staged_files:
            destination = final_out_dir / staged_file.name
            fd, adjacent_name = tempfile.mkstemp(prefix=".hyphae-publish-", dir=str(final_out_dir))
            os.close(fd)
            adjacent = Path(adjacent_name)
            adjacent_files.append((adjacent, destination))
            shutil.copyfile(staged_file, adjacent)
            os.chmod(adjacent, 0o644)
        for adjacent, destination in adjacent_files:
            os.replace(adjacent, destination)
    finally:
        for adjacent, _ in adjacent_files:
            if adjacent.exists():
                adjacent.unlink()
    staging.cleanup()
    print(f"Done. Wrote {final_out_dir / 'stats.json'} ({len(tests_final)} tests, {len(diagnostics)} diagnostics, 0 schema errors).")


if __name__ == "__main__":
    main()
