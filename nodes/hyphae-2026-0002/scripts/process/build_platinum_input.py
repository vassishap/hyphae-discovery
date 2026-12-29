#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0002.

Compares within-sample ITS2 vs ITS1 ectomycorrhizal (ECM) fungal read share
in GlobalFungi v6 unmanipulated forest soil samples that have both ITS1 and
ITS2 genus abundance profiles (within-amplicon ITSboth subregions).

Reads raw approved datasets from --data-dir (alias --data-root; default:
$HYPHAE_DATA_DIR, else /data when it holds globalfungi/, else
/workspace/hyphae-data) without modifying them, and writes:
  - nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet
  - nodes/hyphae-2026-0002/data/input/paired_ecm_genera.parquet
  - nodes/hyphae-2026-0002/data/input/threshold_sensitivity_samples_min200.parquet
  - nodes/hyphae-2026-0002/data/input/cohort_filtering_summary.parquet
  - nodes/hyphae-2026-0002/data/input/schema.json

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import unicodedata
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

EXACT_DUPLICATE_GENERA = ("Adelolecia", "Echinoascotheca", "Phialophoropsis")
CONFLICTING_HOMONYMS = ("Campanulospora", "Caudospora", "Paranectriella")

KEPT_MANIPULATED = ("NO",)
KEPT_SAMPLE_TYPES = ("soil", "topsoil")
KEPT_ENV_TYPES = ("forest",)
MIN_GENUS_ASSIGNED_READS = 1000
MIN_SENSITIVITY_READS = 200
THRESHOLD_SENSITIVITY_GRID = (200, 500, 1000, 2000)
RAREFACTION_DEPTH = 1000
RAREFACTION_N_DRAWS = 10
RANDOM_SEED = 20260002
PSEUDO_GENUS = "all_other_fungal_sequences"
# Placeholder labels (e.g. "Agaricostilbomycetes gen Incertae sedis") counted in genus-assigned reads
INCERTAE_SEDIS_TOKEN = "incertae sedis"
TOP_K_UNMATCHED = 10


def fold_ascii(text: str) -> str:
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode("ascii")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_data_dir(arg: str | None) -> Path:
    if arg:
        return Path(arg)
    env = os.environ.get("HYPHAE_DATA_DIR")
    if env:
        return Path(env)
    if Path("/data/globalfungi").is_dir():
        return Path("/data")
    return Path("/workspace/hyphae-data")


def load_fungaltraits(ft_path: Path) -> dict[str, Any]:
    ft = pd.read_csv(ft_path, encoding="cp1252")
    total_rows = int(len(ft))
    unique_genera = int(ft["GENUS"].nunique())

    dups = ft[ft.duplicated("GENUS", keep=False)].sort_values("GENUS")
    exact_dups = []
    conflict_dups = []
    for genus, grp in dups.groupby("GENUS"):
        pri_vals = grp["primary_lifestyle"].fillna("NA").unique().tolist()
        sec_vals = grp["Secondary_lifestyle"].fillna("NA").unique().tolist()
        if len(pri_vals) == 1 and len(sec_vals) == 1:
            exact_dups.append((genus, pri_vals[0], sec_vals[0]))
        else:
            conflict_dups.append((genus, pri_vals, sec_vals))

    assert [g for g, _, _ in exact_dups] == list(EXACT_DUPLICATE_GENERA), (
        f"Unexpected exact duplicates: {exact_dups}"
    )
    assert [g for g, _, _ in conflict_dups] == list(CONFLICTING_HOMONYMS), (
        f"Unexpected conflicting homonyms: {conflict_dups}"
    )

    ft_clean = ft.drop_duplicates(subset=["GENUS"], keep="first").copy()
    is_homonym = ft_clean["GENUS"].isin(CONFLICTING_HOMONYMS)
    ft_clean.loc[is_homonym, "primary_lifestyle"] = "ambiguous"
    ft_clean.loc[is_homonym, "Secondary_lifestyle"] = "ambiguous"

    ft_clean["GENUS_ASCII"] = ft_clean["GENUS"].map(fold_ascii)
    exact_genera = set(ft_clean["GENUS"])
    diacritic_df = ft_clean[ft_clean["GENUS"] != ft_clean["GENUS_ASCII"]].copy()
    diacritic_no_twin = diacritic_df[~diacritic_df["GENUS_ASCII"].isin(exact_genera)].copy()
    assert diacritic_no_twin["GENUS_ASCII"].nunique() == len(diacritic_no_twin), (
        "Unintended collision among diacritic-only genera!"
    )
    diacritic_map = dict(zip(diacritic_no_twin["GENUS_ASCII"], diacritic_no_twin["GENUS"]))

    pri_mask = (~is_homonym) & (ft_clean["primary_lifestyle"] == "ectomycorrhizal")
    sec_mask = (~is_homonym) & (ft_clean["Secondary_lifestyle"] == "ectomycorrhizal")
    exp_mask = (
        (~is_homonym)
        & ft_clean["Ectomycorrhiza_exploration_type_template"].notna()
        & (ft_clean["Ectomycorrhiza_exploration_type_template"].astype(str).str.strip() != "")
    )
    lin_mask = (
        (~is_homonym)
        & ft_clean["Ectomycorrhiza_lineage_template"].notna()
        & (ft_clean["Ectomycorrhiza_lineage_template"].astype(str).str.strip() != "")
    )
    alt_mask = exp_mask | lin_mask

    ecm_primary = set(ft_clean.loc[pri_mask, "GENUS"])
    ecm_secondary = set(ft_clean.loc[sec_mask, "GENUS"])
    ecm_alt = set(ft_clean.loc[alt_mask, "GENUS"])
    ft_valid_genera = exact_genera - set(CONFLICTING_HOMONYMS)

    return {
        "total_rows": total_rows,
        "unique_genera": unique_genera,
        "exact_duplicates": [g for g, _, _ in exact_dups],
        "conflicting_homonyms": [g for g, _, _ in conflict_dups],
        "exact_genera": exact_genera,
        "ft_valid_genera": ft_valid_genera,
        "diacritic_map": diacritic_map,
        "ecm_primary": ecm_primary,
        "ecm_secondary": ecm_secondary,
        "ecm_alt": ecm_alt,
        "ecm_alt_added_vs_primary": sorted(ecm_alt - ecm_primary),
        "ecm_alt_dropped_vs_primary": sorted(ecm_primary - ecm_alt),
        "n_ecm_primary": len(ecm_primary),
        "n_ecm_secondary": len(ecm_secondary),
        "n_ecm_alt": len(ecm_alt),
    }


def scan_abundance_long(
    path: Path,
    target_ids: set[str],
    exact_genera: set[str],
    diacritic_map: dict[str, str],
) -> dict[str, Any]:
    """Stream long abundance file for target_ids, summing rows across repeated header blocks."""
    headers_skipped = 0
    total_reads: dict[str, int] = defaultdict(int)
    genus_reads: dict[str, int] = defaultdict(int)
    per_sample_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    diacritic_hits: set[str] = set()
    homonym_reads: dict[str, int] = defaultdict(int)

    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("sample_ID\t"):
                headers_skipped += 1
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sid = parts[0]
            if sid not in target_ids:
                continue
            item = parts[1]
            val = int(parts[2])
            if val <= 0:
                continue
            total_reads[sid] += val
            if item == PSEUDO_GENUS:
                continue
            if item in exact_genera:
                canon = item
            elif item in diacritic_map:
                canon = diacritic_map[item]
                diacritic_hits.add(f"{item}->{canon}")
            else:
                canon = item
            if canon in CONFLICTING_HOMONYMS:
                homonym_reads[canon] += val
                continue
            genus_reads[sid] += val
            per_sample_counts[sid][canon] += val

    return {
        "headers_skipped": headers_skipped,
        "total_reads": dict(total_reads),
        "genus_reads": dict(genus_reads),
        "per_sample_counts": {k: dict(v) for k, v in per_sample_counts.items()},
        "diacritic_hits": sorted(diacritic_hits),
        "homonym_reads": dict(homonym_reads),
    }


def write_parquet_deterministic(df: pd.DataFrame, path: Path) -> None:
    df.to_parquet(path, index=False, engine="pyarrow", compression="snappy")


def describe_columns(df: pd.DataFrame) -> list[dict[str, Any]]:
    """Describe parquet columns in the layout required by SUBMIT.md (matches hyphae-2026-0001)."""
    fixed_units = {
        "sample_ID": "id",
        "paper_ID": "id",
        "paper_year": "year",
        "year_of_sampling_from": "year",
        "year_of_sampling_to": "year",
        "pH": "pH",
        "pH_method": "category",
        "paper_doi": "doi",
        "latitude": "degrees_north",
        "longitude": "degrees_east",
        "coord_001": "id",
        "coord_exact": "id",
        "continent": "category",
        "country": "category",
        "sample_type": "category",
        "environment_type": "category",
        "manipulated": "category",
        "barcoding_region": "category",
        "sequencing_platform": "category",
        "PCR_primers": "category",
        "log_depth_ratio_its2_its1": "log_ratio",
        "log_total_depth_ratio_its2_its1": "log_ratio",
        "log_non_ecm_depth_ratio_its2_its1": "log_ratio",
        "reads_its1": "reads",
        "reads_its2": "reads",
        "genus": "taxon",
        "stage_order": "ordinal",
        "stage": "category",
        "n_samples": "samples",
        "n_studies": "studies",
        "n_excluded_samples": "samples",
        "reason": "text",
    }
    n_rows = int(len(df))
    described = []
    for col in df.columns:
        if col in fixed_units:
            units = fixed_units[col]
        elif col.startswith("pass_"):
            units = "boolean"
        elif "_share" in col or "genus_prop" in col:
            units = "proportion"
        elif "richness" in col:
            units = "genera"
        elif col.startswith("total_reads_") or "_reads_" in col:
            units = "reads"
        else:
            raise ValueError(f"No units defined for column {col!r}")
        miss = int(df[col].isna().sum())
        described.append(
            {
                "name": col,
                "type": str(df[col].dtype),
                "units": units,
                "missing_count": miss,
                "missing_fraction": round(miss / n_rows, 6) if n_rows > 0 else 0.0,
            }
        )
    return described


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum inputs for hyphae-2026-0002")
    parser.add_argument("--data-dir", "--data-root", dest="data_dir", default=None)
    parser.add_argument(
        "--node-dir",
        default="nodes/hyphae-2026-0002",
        help="Path to node directory (default: nodes/hyphae-2026-0002)",
    )
    args = parser.parse_args()

    data_dir = resolve_data_dir(args.data_dir)
    node_dir = Path(args.node_dir)
    out_dir = node_dir / "data" / "input"
    out_dir.mkdir(parents=True, exist_ok=True)

    meta_path = data_dir / "globalfungi" / "GlobalFungi_6_sample_metadata.txt.gz"
    its1_path = data_dir / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS1.long.txt.gz"
    its2_path = data_dir / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS2.long.txt.gz"
    ft_path = data_dir / "fungaltraits" / "FungalTraits_1.2.csv"

    raw_hashes = {
        "GlobalFungi_6_sample_metadata.txt.gz": {
            "path": str(meta_path),
            "bytes": int(meta_path.stat().st_size),
            "sha256": sha256_file(meta_path),
        },
        "GlobalFungi_6_genus_abundance_ITS1.long.txt.gz": {
            "path": str(its1_path),
            "bytes": int(its1_path.stat().st_size),
            "sha256": sha256_file(its1_path),
        },
        "GlobalFungi_6_genus_abundance_ITS2.long.txt.gz": {
            "path": str(its2_path),
            "bytes": int(its2_path.stat().st_size),
            "sha256": sha256_file(its2_path),
        },
        "FungalTraits_1.2.csv": {
            "path": str(ft_path),
            "bytes": int(ft_path.stat().st_size),
            "sha256": sha256_file(ft_path),
        },
    }

    ft_info = load_fungaltraits(ft_path)
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)

    stages: list[dict[str, Any]] = []

    def log_stage(order: int, stage: str, df_cur: pd.DataFrame, prev_n: int, reason: str) -> int:
        n_s = int(len(df_cur))
        n_p = int(df_cur["paper_ID"].nunique())
        stages.append(
            {
                "stage_order": order,
                "stage": stage,
                "n_samples": n_s,
                "n_studies": n_p,
                "n_excluded_samples": int(prev_n - n_s),
                "reason": reason,
            }
        )
        return n_s

    prev = log_stage(0, "raw_globalfungi_v6_metadata", meta, len(meta), "All GlobalFungi v6 samples")

    df = meta[meta["manipulated"].isin(KEPT_MANIPULATED)].copy()
    prev = log_stage(1, "unmanipulated_only", df, prev, "Exclude experimentally manipulated samples (keep manipulated == NO)")

    df = df[df["environment_type"].isin(KEPT_ENV_TYPES)].copy()
    prev = log_stage(2, "forest_environment", df, prev, "Restrict to environment_type == forest")

    df = df[df["sample_type"].isin(KEPT_SAMPLE_TYPES)].copy()
    prev = log_stage(3, "soil_or_topsoil", df, prev, "Restrict to sample_type in {soil, topsoil}")

    fs_ids = set(df["sample_ID"])
    its1 = scan_abundance_long(its1_path, fs_ids, ft_info["exact_genera"], ft_info["diacritic_map"])
    its2 = scan_abundance_long(its2_path, fs_ids, ft_info["exact_genera"], ft_info["diacritic_map"])

    both_any = set(its1["total_reads"]) & set(its2["total_reads"])
    df = df[df["sample_ID"].isin(both_any)].copy()
    prev = log_stage(
        4,
        "present_in_both_its1_and_its2_files",
        df,
        prev,
        "Require sample_ID present with >0 total reads in both ITS1 and ITS2 genus abundance files",
    )

    both_gen_pos = {
        s for s in both_any if its1["genus_reads"].get(s, 0) > 0 and its2["genus_reads"].get(s, 0) > 0
    }
    df_pos = df[df["sample_ID"].isin(both_gen_pos)].copy()
    prev = log_stage(
        5,
        "positive_genus_assigned_reads_both_markers",
        df_pos,
        prev,
        "Require >0 genus-assigned reads (excluding all_other_fungal_sequences) in both ITS1 and ITS2",
    )

    ecm_pri = ft_info["ecm_primary"]
    ecm_alt = ft_info["ecm_alt"]
    ft_valid = ft_info["ft_valid_genera"]

    # Build supplementary read-threshold sensitivity table (>= 200 genus-assigned reads in both markers)
    both_200 = {
        s
        for s in both_gen_pos
        if its1["genus_reads"][s] >= MIN_SENSITIVITY_READS
        and its2["genus_reads"][s] >= MIN_SENSITIVITY_READS
    }
    df_200 = df_pos[df_pos["sample_ID"].isin(both_200)].dropna(subset=["latitude", "longitude"]).sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    thresh_rows: list[dict[str, Any]] = []
    for rec in df_200.itertuples(index=False):
        sid = rec.sample_ID
        g1 = its1["genus_reads"][sid]
        g2 = its2["genus_reads"][sid]
        e1 = sum(v for g, v in its1["per_sample_counts"][sid].items() if g in ecm_pri)
        e2 = sum(v for g, v in its2["per_sample_counts"][sid].items() if g in ecm_pri)
        s1 = e1 / g1
        s2 = e2 / g2
        lat = float(rec.latitude)
        lon = float(rec.longitude)
        thresh_rows.append(
            {
                "sample_ID": sid,
                "paper_ID": rec.paper_ID,
                "sequencing_platform": str(rec.sequencing_platform),
                "PCR_primers": str(rec.PCR_primers),
                "barcoding_region": str(rec.barcoding_region),
                "sample_type": str(rec.sample_type),
                "coord_001": f"{lat:.2f}_{lon:.2f}",
                "genus_assigned_reads_its1": int(g1),
                "genus_assigned_reads_its2": int(g2),
                "ecm_primary_reads_its1": int(e1),
                "ecm_primary_reads_its2": int(e2),
                "ecm_primary_share_its1": float(s1),
                "ecm_primary_share_its2": float(s2),
                "diff_ecm_primary_share": float(s2 - s1),
                "pass_200": bool(g1 >= 200 and g2 >= 200),
                "pass_500": bool(g1 >= 500 and g2 >= 500),
                "pass_1000": bool(g1 >= 1000 and g2 >= 1000),
                "pass_2000": bool(g1 >= 2000 and g2 >= 2000),
            }
        )
    thresh_df = pd.DataFrame(thresh_rows)

    # Primary cohort (>= 1,000 genus-assigned reads in both markers)
    both_min = {
        s
        for s in both_gen_pos
        if its1["genus_reads"][s] >= MIN_GENUS_ASSIGNED_READS
        and its2["genus_reads"][s] >= MIN_GENUS_ASSIGNED_READS
    }
    df = df_pos[df_pos["sample_ID"].isin(both_min)].copy()
    prev = log_stage(
        6,
        f"min_{MIN_GENUS_ASSIGNED_READS}_genus_reads_both_markers",
        df,
        prev,
        f"Require >= {MIN_GENUS_ASSIGNED_READS} genus-assigned reads in both ITS1 and ITS2",
    )

    df = df.dropna(subset=["latitude", "longitude"]).copy()
    prev = log_stage(
        7,
        "valid_coordinates",
        df,
        prev,
        "Require non-missing latitude and longitude for spatial clustering and site-overlap checks",
    )

    df = df.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)

    # Deterministic equal-depth hypergeometric rarefaction (10 draws; draw 0 = primary single-draw seed)
    rng_draws = [np.random.default_rng(RANDOM_SEED + k) for k in range(RAREFACTION_N_DRAWS)]
    rng_replay = [np.random.default_rng(RANDOM_SEED + k) for k in range(RAREFACTION_N_DRAWS)]

    def rarefy_all_richness_excluding_incertae(counts_dict: dict[str, int], rng: np.random.Generator) -> int:
        genera_sorted = sorted(counts_dict.keys())
        arr = np.array([counts_dict[g] for g in genera_sorted], dtype=np.int64)
        d0 = rng.multivariate_hypergeometric(arr, RAREFACTION_DEPTH)
        return int(sum(1 for g, v in zip(genera_sorted, d0) if v > 0 and INCERTAE_SEDIS_TOKEN not in g.lower()))

    rows: list[dict[str, Any]] = []
    genus_long_rows: list[dict[str, Any]] = []
    unmatched_its1_totals: dict[str, int] = defaultdict(int)
    unmatched_its2_totals: dict[str, int] = defaultdict(int)

    for rec in df.itertuples(index=False):
        sid = rec.sample_ID
        pid = rec.paper_ID
        c1 = its1["per_sample_counts"][sid]
        c2 = its2["per_sample_counts"][sid]

        g1 = its1["genus_reads"][sid]
        g2 = its2["genus_reads"][sid]
        t1 = its1["total_reads"][sid]
        t2 = its2["total_reads"][sid]

        ecm_pri_r1 = sum(v for g, v in c1.items() if g in ecm_pri)
        ecm_pri_r2 = sum(v for g, v in c2.items() if g in ecm_pri)
        ecm_alt_r1 = sum(v for g, v in c1.items() if g in ecm_alt)
        ecm_alt_r2 = sum(v for g, v in c2.items() if g in ecm_alt)

        non_ecm_r1 = g1 - ecm_pri_r1
        non_ecm_r2 = g2 - ecm_pri_r2

        ft_matched_r1 = 0
        for g, v in c1.items():
            if g in ft_valid:
                ft_matched_r1 += v
            else:
                unmatched_its1_totals[g] += v
        ft_matched_r2 = 0
        for g, v in c2.items():
            if g in ft_valid:
                ft_matched_r2 += v
            else:
                unmatched_its2_totals[g] += v
        ft_unmatched_r1 = g1 - ft_matched_r1
        ft_unmatched_r2 = g2 - ft_matched_r2

        all_rich1 = len(c1)
        all_rich2 = len(c2)
        inc1 = {g: v for g, v in c1.items() if INCERTAE_SEDIS_TOKEN in g.lower()}
        inc2 = {g: v for g, v in c2.items() if INCERTAE_SEDIS_TOKEN in g.lower()}
        inc_reads1 = int(sum(inc1.values()))
        inc_reads2 = int(sum(inc2.values()))
        all_rich_noinc1 = all_rich1 - len(inc1)
        all_rich_noinc2 = all_rich2 - len(inc2)
        ecm_pri_rich1 = sum(1 for g in c1 if g in ecm_pri)
        ecm_pri_rich2 = sum(1 for g in c2 if g in ecm_pri)
        ecm_alt_rich1 = sum(1 for g in c1 if g in ecm_alt)
        ecm_alt_rich2 = sum(1 for g in c2 if g in ecm_alt)

        def rarefy_sample_multi(counts_dict: dict[str, int]) -> tuple[int, int, int, int, float]:
            genera_sorted = sorted(counts_dict.keys())
            arr = np.array([counts_dict[g] for g in genera_sorted], dtype=np.int64)
            is_pri_arr = np.array([g in ecm_pri for g in genera_sorted], dtype=bool)
            is_alt_arr = np.array([g in ecm_alt for g in genera_sorted], dtype=bool)

            # Draw 0 (matches single-draw RNG stream for RANDOM_SEED)
            d0 = rng_draws[0].multivariate_hypergeometric(arr, RAREFACTION_DEPTH)
            r_ecm_pri = int(d0[is_pri_arr].sum())
            r_ecm_alt = int(d0[is_alt_arr].sum())
            r_ecm_pri_rich = int((d0[is_pri_arr] > 0).sum())
            r_all_rich = int((d0 > 0).sum())

            sum_pri_draws = r_ecm_pri
            for k in range(1, RAREFACTION_N_DRAWS):
                dk = rng_draws[k].multivariate_hypergeometric(arr, RAREFACTION_DEPTH)
                sum_pri_draws += int(dk[is_pri_arr].sum())
            mean_share_10 = sum_pri_draws / (RAREFACTION_N_DRAWS * RAREFACTION_DEPTH)
            return r_ecm_pri, r_ecm_alt, r_ecm_pri_rich, r_all_rich, float(mean_share_10)

        r_pri1, r_alt1, r_pri_rich1, r_all_rich1, r10_s1 = rarefy_sample_multi(c1)
        r_pri2, r_alt2, r_pri_rich2, r_all_rich2, r10_s2 = rarefy_sample_multi(c2)
        # Replay draw 0 from an identically seeded generator so the primary RNG stream is untouched
        r_all_rich_noinc1 = rarefy_all_richness_excluding_incertae(c1, rng_replay[0])
        r_all_rich_noinc2 = rarefy_all_richness_excluding_incertae(c2, rng_replay[0])

        s_pri1 = ecm_pri_r1 / g1
        s_pri2 = ecm_pri_r2 / g2
        s_alt1 = ecm_alt_r1 / g1
        s_alt2 = ecm_alt_r2 / g2
        rs_pri1 = r_pri1 / RAREFACTION_DEPTH
        rs_pri2 = r_pri2 / RAREFACTION_DEPTH
        rs_alt1 = r_alt1 / RAREFACTION_DEPTH
        rs_alt2 = r_alt2 / RAREFACTION_DEPTH

        gp_pri1 = ecm_pri_rich1 / all_rich1
        gp_pri2 = ecm_pri_rich2 / all_rich2
        gp_noinc1 = ecm_pri_rich1 / all_rich_noinc1
        gp_noinc2 = ecm_pri_rich2 / all_rich_noinc2
        rgp_noinc1 = r_pri_rich1 / r_all_rich_noinc1
        rgp_noinc2 = r_pri_rich2 / r_all_rich_noinc2
        rgp_pri1 = r_pri_rich1 / r_all_rich1
        rgp_pri2 = r_pri_rich2 / r_all_rich2

        s_ft1 = (ecm_pri_r1 / ft_matched_r1) if ft_matched_r1 > 0 else float("nan")
        s_ft2 = (ecm_pri_r2 / ft_matched_r2) if ft_matched_r2 > 0 else float("nan")
        log_non_ecm_ratio = (
            float(np.log(non_ecm_r2 / non_ecm_r1))
            if (non_ecm_r1 > 0 and non_ecm_r2 > 0)
            else float("nan")
        )

        lat = float(rec.latitude)
        lon = float(rec.longitude)
        ph_val = float(rec.pH) if (hasattr(rec, "pH") and not pd.isna(rec.pH)) else float("nan")
        ph_meth = "" if (not hasattr(rec, "pH_method") or pd.isna(rec.pH_method)) else str(rec.pH_method)
        yr_from = int(rec.year_of_sampling_from) if (hasattr(rec, "year_of_sampling_from") and not pd.isna(rec.year_of_sampling_from)) else -1
        yr_to = int(rec.year_of_sampling_to) if (hasattr(rec, "year_of_sampling_to") and not pd.isna(rec.year_of_sampling_to)) else -1

        rows.append(
            {
                "sample_ID": sid,
                "paper_ID": pid,
                "paper_doi": "" if pd.isna(rec.paper_doi) else str(rec.paper_doi),
                "paper_year": int(rec.paper_year) if not pd.isna(rec.paper_year) else -1,
                "year_of_sampling_from": yr_from,
                "year_of_sampling_to": yr_to,
                "pH": ph_val,
                "pH_method": ph_meth,
                "latitude": lat,
                "longitude": lon,
                "coord_001": f"{lat:.2f}_{lon:.2f}",
                "coord_exact": f"{lat:.6f}_{lon:.6f}",
                "continent": "" if pd.isna(rec.continent) else str(rec.continent),
                "country": "" if pd.isna(rec.country) else str(rec.country),
                "sample_type": str(rec.sample_type),
                "environment_type": str(rec.environment_type),
                "manipulated": str(rec.manipulated),
                "barcoding_region": str(rec.barcoding_region),
                "sequencing_platform": str(rec.sequencing_platform),
                "PCR_primers": str(rec.PCR_primers),
                "total_reads_its1": int(t1),
                "total_reads_its2": int(t2),
                "log_total_depth_ratio_its2_its1": float(np.log(t2 / t1)),
                "genus_assigned_reads_its1": int(g1),
                "genus_assigned_reads_its2": int(g2),
                "log_depth_ratio_its2_its1": float(np.log(g2 / g1)),
                "non_ecm_genus_reads_its1": int(non_ecm_r1),
                "non_ecm_genus_reads_its2": int(non_ecm_r2),
                "log_non_ecm_depth_ratio_its2_its1": log_non_ecm_ratio,
                "ft_matched_reads_its1": int(ft_matched_r1),
                "ft_matched_reads_its2": int(ft_matched_r2),
                "ft_unmatched_reads_its1": int(ft_unmatched_r1),
                "ft_unmatched_reads_its2": int(ft_unmatched_r2),
                "ft_unmatched_share_its1": float(ft_unmatched_r1 / g1),
                "ft_unmatched_share_its2": float(ft_unmatched_r2 / g2),
                "diff_ft_unmatched_share": float((ft_unmatched_r2 / g2) - (ft_unmatched_r1 / g1)),
                "ecm_share_of_ft_matched_its1": float(s_ft1),
                "ecm_share_of_ft_matched_its2": float(s_ft2),
                "diff_ecm_share_of_ft_matched": float(s_ft2 - s_ft1),
                "all_genus_richness_its1": int(all_rich1),
                "all_genus_richness_its2": int(all_rich2),
                "incertae_sedis_reads_its1": inc_reads1,
                "incertae_sedis_reads_its2": inc_reads2,
                "incertae_sedis_share_its1": float(inc_reads1 / g1),
                "incertae_sedis_share_its2": float(inc_reads2 / g2),
                "all_genus_richness_excl_incertae_its1": int(all_rich_noinc1),
                "all_genus_richness_excl_incertae_its2": int(all_rich_noinc2),
                "ecm_primary_genus_prop_excl_incertae_its1": float(gp_noinc1),
                "ecm_primary_genus_prop_excl_incertae_its2": float(gp_noinc2),
                "diff_ecm_primary_genus_prop_excl_incertae": float(gp_noinc2 - gp_noinc1),
                "ecm_primary_reads_its1": int(ecm_pri_r1),
                "ecm_primary_reads_its2": int(ecm_pri_r2),
                "ecm_primary_share_its1": float(s_pri1),
                "ecm_primary_share_its2": float(s_pri2),
                "diff_ecm_primary_share": float(s_pri2 - s_pri1),
                "ecm_alt_reads_its1": int(ecm_alt_r1),
                "ecm_alt_reads_its2": int(ecm_alt_r2),
                "ecm_alt_share_its1": float(s_alt1),
                "ecm_alt_share_its2": float(s_alt2),
                "diff_ecm_alt_share": float(s_alt2 - s_alt1),
                "ecm_primary_richness_its1": int(ecm_pri_rich1),
                "ecm_primary_richness_its2": int(ecm_pri_rich2),
                "diff_ecm_primary_richness": int(ecm_pri_rich2 - ecm_pri_rich1),
                "ecm_alt_richness_its1": int(ecm_alt_rich1),
                "ecm_alt_richness_its2": int(ecm_alt_rich2),
                "ecm_primary_genus_prop_its1": float(gp_pri1),
                "ecm_primary_genus_prop_its2": float(gp_pri2),
                "diff_ecm_primary_genus_prop": float(gp_pri2 - gp_pri1),
                "rarefied_ecm_primary_reads_1000_its1": int(r_pri1),
                "rarefied_ecm_primary_reads_1000_its2": int(r_pri2),
                "rarefied_ecm_primary_share_1000_its1": float(rs_pri1),
                "rarefied_ecm_primary_share_1000_its2": float(rs_pri2),
                "diff_rarefied_ecm_primary_share_1000": float(rs_pri2 - rs_pri1),
                "rarefied_10draw_mean_ecm_primary_share_its1": float(r10_s1),
                "rarefied_10draw_mean_ecm_primary_share_its2": float(r10_s2),
                "diff_rarefied_10draw_mean_ecm_primary_share": float(r10_s2 - r10_s1),
                "rarefied_ecm_alt_share_1000_its1": float(rs_alt1),
                "rarefied_ecm_alt_share_1000_its2": float(rs_alt2),
                "diff_rarefied_ecm_alt_share_1000": float(rs_alt2 - rs_alt1),
                "rarefied_ecm_primary_richness_1000_its1": int(r_pri_rich1),
                "rarefied_ecm_primary_richness_1000_its2": int(r_pri_rich2),
                "diff_rarefied_ecm_primary_richness_1000": int(r_pri_rich2 - r_pri_rich1),
                "rarefied_all_genus_richness_1000_its1": int(r_all_rich1),
                "rarefied_all_genus_richness_1000_its2": int(r_all_rich2),
                "rarefied_ecm_primary_genus_prop_1000_its1": float(rgp_pri1),
                "rarefied_ecm_primary_genus_prop_1000_its2": float(rgp_pri2),
                "diff_rarefied_ecm_primary_genus_prop_1000": float(rgp_pri2 - rgp_pri1),
                "rarefied_all_genus_richness_1000_excl_incertae_its1": int(r_all_rich_noinc1),
                "rarefied_all_genus_richness_1000_excl_incertae_its2": int(r_all_rich_noinc2),
                "diff_rarefied_ecm_primary_genus_prop_1000_excl_incertae": float(rgp_noinc2 - rgp_noinc1),
            }
        )

        present_ecm = sorted((set(c1) | set(c2)) & ecm_pri)
        for g in present_ecm:
            genus_long_rows.append(
                {
                    "sample_ID": sid,
                    "paper_ID": pid,
                    "genus": g,
                    "reads_its1": int(c1.get(g, 0)),
                    "reads_its2": int(c2.get(g, 0)),
                }
            )

    samples_df = pd.DataFrame(rows)
    genera_df = pd.DataFrame(genus_long_rows).sort_values(["paper_ID", "sample_ID", "genus"]).reset_index(drop=True)
    stages_df = pd.DataFrame(stages)

    # Top unmatched genera across primary cohort
    all_unmatched_names = sorted(set(unmatched_its1_totals) | set(unmatched_its2_totals))
    top_unmatched = sorted(
        [
            {
                "genus": g,
                "reads_its1": int(unmatched_its1_totals.get(g, 0)),
                "reads_its2": int(unmatched_its2_totals.get(g, 0)),
                "reads_both": int(unmatched_its1_totals.get(g, 0) + unmatched_its2_totals.get(g, 0)),
            }
            for g in all_unmatched_names
        ],
        key=lambda r: (-r["reads_both"], r["genus"]),
    )[:TOP_K_UNMATCHED]

    p_samples = out_dir / "paired_its1_its2_forest_samples.parquet"
    p_genera = out_dir / "paired_ecm_genera.parquet"
    p_thresh = out_dir / "threshold_sensitivity_samples_min200.parquet"
    p_stages = out_dir / "cohort_filtering_summary.parquet"
    write_parquet_deterministic(samples_df, p_samples)
    write_parquet_deterministic(genera_df, p_genera)
    write_parquet_deterministic(thresh_df, p_thresh)
    write_parquet_deterministic(stages_df, p_stages)

    ft_match_rate_its1 = float(samples_df["ft_matched_reads_its1"].sum() / samples_df["genus_assigned_reads_its1"].sum())
    ft_match_rate_its2 = float(samples_df["ft_matched_reads_its2"].sum() / samples_df["genus_assigned_reads_its2"].sum())

    schema_doc = {
        "node_id": "hyphae-2026-0002",
        "random_seed": RANDOM_SEED,
        "design_constants": {
            "kept_manipulated": list(KEPT_MANIPULATED),
            "kept_environment_types": list(KEPT_ENV_TYPES),
            "kept_sample_types": list(KEPT_SAMPLE_TYPES),
            "min_genus_assigned_reads_per_marker": MIN_GENUS_ASSIGNED_READS,
            "threshold_sensitivity_grid": list(THRESHOLD_SENSITIVITY_GRID),
            "rarefaction_depth_per_marker": RAREFACTION_DEPTH,
            "rarefaction_n_draws": RAREFACTION_N_DRAWS,
            "pseudo_genus_excluded": PSEUDO_GENUS,
        },
        "raw_inputs": raw_hashes,
        "abundance_parsing": {
            "its1_headers_skipped": int(its1["headers_skipped"]),
            "its2_headers_skipped": int(its2["headers_skipped"]),
            "its1_diacritic_matches": its1["diacritic_hits"],
            "its2_diacritic_matches": its2["diacritic_hits"],
            "its1_homonym_reads_excluded": its1["homonym_reads"],
            "its2_homonym_reads_excluded": its2["homonym_reads"],
        },
        "fungaltraits_reconciliation": {
            "encoding": "cp1252",
            "total_rows": ft_info["total_rows"],
            "unique_genera": ft_info["unique_genera"],
            "exact_duplicates_deduped": ft_info["exact_duplicates"],
            "conflicting_homonyms_excluded": ft_info["conflicting_homonyms"],
            "n_ecm_primary_genera": ft_info["n_ecm_primary"],
            "n_ecm_secondary_lifestyle_genera": ft_info["n_ecm_secondary"],
            "n_ecm_alt_genera": ft_info["n_ecm_alt"],
            "ecm_alt_definition": "Non-empty Ectomycorrhiza_exploration_type_template OR Ectomycorrhiza_lineage_template (not a superset of primary)",
            "ecm_alt_added_vs_primary": ft_info["ecm_alt_added_vs_primary"],
            "ecm_alt_dropped_vs_primary": ft_info["ecm_alt_dropped_vs_primary"],
            "scope_ft_matched_read_fraction_its1": ft_match_rate_its1,
            "scope_ft_matched_read_fraction_its2": ft_match_rate_its2,
            "scope_ft_unmatched_read_fraction_its1": 1.0 - ft_match_rate_its1,
            "scope_ft_unmatched_read_fraction_its2": 1.0 - ft_match_rate_its2,
            "top_unmatched_genera_in_scope": top_unmatched,
        },
        "tables": {
            "paired_its1_its2_forest_samples.parquet": {
                "rows": int(len(samples_df)),
                "studies": int(samples_df["paper_ID"].nunique()),
                "bytes": int(p_samples.stat().st_size),
                "sha256": sha256_file(p_samples),
                "columns": {c: str(samples_df[c].dtype) for c in samples_df.columns},
            },
            "paired_ecm_genera.parquet": {
                "rows": int(len(genera_df)),
                "unique_ecm_genera_observed": int(genera_df["genus"].nunique()),
                "bytes": int(p_genera.stat().st_size),
                "sha256": sha256_file(p_genera),
                "columns": {c: str(genera_df[c].dtype) for c in genera_df.columns},
            },
            "threshold_sensitivity_samples_min200.parquet": {
                "rows": int(len(thresh_df)),
                "studies": int(thresh_df["paper_ID"].nunique()),
                "bytes": int(p_thresh.stat().st_size),
                "sha256": sha256_file(p_thresh),
                "columns": {c: str(thresh_df[c].dtype) for c in thresh_df.columns},
            },
            "cohort_filtering_summary.parquet": {
                "rows": int(len(stages_df)),
                "bytes": int(p_stages.stat().st_size),
                "sha256": sha256_file(p_stages),
                "columns": {c: str(stages_df[c].dtype) for c in stages_df.columns},
            },
        },
    }

    tables_meta = schema_doc.pop("tables")
    retained = {
        name: {k: v for k, v in meta_.items() if k not in ("rows", "columns")}
        for name, meta_ in tables_meta.items()
    }

    def companion(path: Path, df: pd.DataFrame) -> dict[str, Any]:
        return {
            "file": path.name,
            "row_count": int(len(df)),
            "columns": describe_columns(df),
            **retained[path.name],
        }

    schema_doc = {
        "table": p_samples.name,
        "row_count": int(len(samples_df)),
        "columns": describe_columns(samples_df),
        **retained[p_samples.name],
        "companion_tables": [
            companion(p_genera, genera_df),
            companion(p_thresh, thresh_df),
            companion(p_stages, stages_df),
        ],
        "source_note": (
            "Generated by scripts/process/build_platinum_input.py from GlobalFungi 6 "
            "(GlobalFungi_6_sample_metadata.txt.gz + GlobalFungi_6_genus_abundance_ITS1.long.txt.gz + "
            "GlobalFungi_6_genus_abundance_ITS2.long.txt.gz) and official FungalTraits_1.2.csv "
            f"(CP1252, sha256={raw_hashes['FungalTraits_1.2.csv']['sha256']}; "
            f"ECM primary_lifestyle=='ectomycorrhizal' [{ft_info['n_ecm_primary']} genera]), "
            f"with deterministic rarefaction to {RAREFACTION_DEPTH} reads per marker (seed={RANDOM_SEED})."
        ),
        **schema_doc,
    }

    p_schema = out_dir / "schema.json"
    p_schema.write_text(json.dumps(schema_doc, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(samples_df)} primary samples ({samples_df['paper_ID'].nunique()} studies) and {len(thresh_df)} >=200-read sensitivity samples ({thresh_df['paper_ID'].nunique()} studies).")
    print(f"  FT match rate in scope: ITS1={ft_match_rate_its1:.4%}, ITS2={ft_match_rate_its2:.4%}")
    print(f"  Top 3 unmatched: {[(r['genus'], r['reads_both']) for r in top_unmatched[:3]]}")


if __name__ == "__main__":
    main()
