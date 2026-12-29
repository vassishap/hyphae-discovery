#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0003.

Within-study forest-soil pH gradient vs ectomycorrhizal:saprotroph (ECM:sap)
log-ratio in GlobalFungi v6 (combined ITS1+ITS2 genus abundance table).

Reads raw approved datasets from --data-dir (default: $HYPHAE_DATA_DIR, else
/data when it holds globalfungi/, else /workspace/hyphae-data) without
modifying them, and writes:
  - nodes/hyphae-2026-0003/data/input/forest_soil_ph_samples.parquet
  - nodes/hyphae-2026-0003/data/input/threshold_sensitivity_samples_min200.parquet
  - nodes/hyphae-2026-0003/data/input/cohort_filtering_summary.parquet
  - nodes/hyphae-2026-0003/data/input/schema.json

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import tempfile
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
THRESHOLD_SENSITIVITY_GRID = (200, 1000, 5000)
MIN_STUDY_SAMPLES = 10
MIN_STUDY_PH_RANGE = 1.5
MIN_STUDY_COORDS_PRIMARY = 5
PSEUDOCOUNT = 0.5

RAREFACTION_DEPTH = 1000
RAREFACTION_N_DRAWS = 10
RANDOM_SEED = 20260003

PSEUDO_GENUS = "all_other_fungal_sequences"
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
    diacritic_map = dict(zip(diacritic_no_twin["GENUS_ASCII"], diacritic_no_twin["GENUS"]))

    pri_col = ft_clean["primary_lifestyle"].fillna("").astype(str)
    sap_lifestyles = sorted({v for v in pri_col.unique() if v.endswith("_saprotroph")})

    ecm_mask = (~is_homonym) & (pri_col == "ectomycorrhizal")
    sap_mask = (~is_homonym) & (pri_col.isin(sap_lifestyles))

    ecm_genera = set(ft_clean.loc[ecm_mask, "GENUS"])
    sap_genera = set(ft_clean.loc[sap_mask, "GENUS"])
    assert len(ecm_genera & sap_genera) == 0, "ECM and saprotroph genus sets must be disjoint"

    sap_by_lifestyle = {
        ls: sorted(ft_clean.loc[(~is_homonym) & (pri_col == ls), "GENUS"].tolist())
        for ls in sap_lifestyles
    }
    genus_to_sap_lifestyle = {}
    for ls, g_list in sap_by_lifestyle.items():
        for g in g_list:
            genus_to_sap_lifestyle[g] = ls

    ft_valid_genera = exact_genera - set(CONFLICTING_HOMONYMS)

    return {
        "total_rows": total_rows,
        "unique_genera": unique_genera,
        "exact_duplicates": [g for g, _, _ in exact_dups],
        "conflicting_homonyms": [g for g, _, _ in conflict_dups],
        "exact_genera": exact_genera,
        "ft_valid_genera": ft_valid_genera,
        "diacritic_map": diacritic_map,
        "ecm_genera": ecm_genera,
        "sap_genera": sap_genera,
        "sap_lifestyles": sap_lifestyles,
        "sap_lifestyle_genus_counts": {ls: len(g_list) for ls, g_list in sap_by_lifestyle.items()},
        "genus_to_sap_lifestyle": genus_to_sap_lifestyle,
        "n_ecm_genera": len(ecm_genera),
        "n_sap_genera": len(sap_genera),
    }


def scan_abundance_long(
    path: Path,
    target_ids: set[str],
    exact_genera: set[str],
    diacritic_map: dict[str, str],
    ecm_genera: set[str],
    sap_genera: set[str],
    ft_valid_genera: set[str],
    genus_to_sap_lifestyle: dict[str, str],
) -> dict[str, Any]:
    """Stream combined ITS1+ITS2 long table for target_ids, summing across repeated header blocks."""
    headers_skipped = 0
    total_reads: dict[str, int] = defaultdict(int)
    genus_reads: dict[str, int] = defaultdict(int)
    ecm_reads: dict[str, int] = defaultdict(int)
    sap_reads: dict[str, int] = defaultdict(int)
    ft_matched_reads: dict[str, int] = defaultdict(int)
    incertae_reads: dict[str, int] = defaultdict(int)
    per_sample_unmatched: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    per_sample_sap_ls: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    per_sample_genera_matched: dict[str, set[str]] = defaultdict(set)
    per_sample_genera_unmatched: dict[str, set[str]] = defaultdict(set)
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
            if canon in ecm_genera:
                ecm_reads[sid] += val
            elif canon in sap_genera:
                sap_reads[sid] += val
                per_sample_sap_ls[sid][genus_to_sap_lifestyle[canon]] += val
            if canon in ft_valid_genera:
                ft_matched_reads[sid] += val
                per_sample_genera_matched[sid].add(canon)
            else:
                per_sample_unmatched[sid][canon] += val
                per_sample_genera_unmatched[sid].add(canon)
            if INCERTAE_SEDIS_TOKEN in canon.lower():
                incertae_reads[sid] += val

    return {
        "headers_skipped": headers_skipped,
        "total_reads": dict(total_reads),
        "genus_reads": dict(genus_reads),
        "ecm_reads": dict(ecm_reads),
        "sap_reads": dict(sap_reads),
        "ft_matched_reads": dict(ft_matched_reads),
        "incertae_reads": dict(incertae_reads),
        "per_sample_unmatched": {k: dict(v) for k, v in per_sample_unmatched.items()},
        "per_sample_sap_ls": {k: dict(v) for k, v in per_sample_sap_ls.items()},
        "per_sample_genera_matched": per_sample_genera_matched,
        "per_sample_genera_unmatched": per_sample_genera_unmatched,
        "diacritic_hits": sorted(diacritic_hits),
        "homonym_reads": dict(homonym_reads),
    }


def extract_chelsa_climate(
    coords_df: pd.DataFrame, script_path: Path, data_dir: Path
) -> pd.DataFrame:
    """Call extract_chelsa.R via Rscript on unique exact coordinates."""
    with tempfile.TemporaryDirectory(prefix="ha3_chelsa_") as tmp:
        c_in = Path(tmp) / "coords.csv"
        c_out = Path(tmp) / "chelsa.csv"
        coords_df[["coord_id", "latitude", "longitude"]].to_csv(c_in, index=False)
        cmd = ["Rscript", str(script_path), str(c_in), str(c_out), str(data_dir)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        if res.stdout:
            print(res.stdout.strip())
        out = pd.read_csv(c_out)
    return out


def clean_ph_method(val: Any) -> str:
    if pd.isna(val):
        return "NA"
    s = str(val).strip()
    if s == "" or s.upper() == "NA":
        return "NA"
    return s


def write_parquet_deterministic(df: pd.DataFrame, path: Path) -> None:
    df.to_parquet(path, index=False, engine="pyarrow", compression="snappy")


def describe_columns(df: pd.DataFrame) -> list[dict[str, Any]]:
    fixed_units = {
        "sample_ID": "id",
        "paper_ID": "id",
        "paper_doi": "doi",
        "paper_year": "year",
        "year_of_sampling_from": "year",
        "year_of_sampling_to": "year",
        "pH": "pH",
        "pH_method": "category",
        "pH_method_clean": "category",
        "latitude": "degrees_north",
        "longitude": "degrees_east",
        "coord_exact": "id",
        "coord_001": "id",
        "continent": "category",
        "country": "category",
        "sample_type": "category",
        "environment_type": "category",
        "manipulated": "category",
        "barcoding_region": "category",
        "sequencing_platform": "category",
        "PCR_primers": "category",
        "chelsa_bio1_c": "degrees_celsius",
        "chelsa_bio12_mm": "millimeters_per_year",
        "ecm_sap_log_ratio": "log_ratio",
        "ecm_share": "proportion",
        "saprotroph_share": "proportion",
        "ecm_share_ft_matched": "proportion",
        "saprotroph_share_ft_matched": "proportion",
        "ft_unmatched_share": "proportion",
        "incertae_sedis_share": "proportion",
        "pass_primary_coord_rule": "boolean",
        "study_n_samples": "samples",
        "study_n_coords_exact": "coordinates",
        "study_ph_range": "pH",
    }
    n_rows = int(len(df))
    out = []
    for col in df.columns:
        if col in fixed_units:
            units = fixed_units[col]
        elif col.endswith("_reads") or col.startswith("rare1000_"):
            units = "reads"
        else:
            raise ValueError(f"No units defined for column {col!r}")
        miss = int(df[col].isna().sum())
        out.append(
            {
                "name": col,
                "type": str(df[col].dtype),
                "units": units,
                "missing_count": miss,
                "missing_fraction": round(miss / n_rows, 6) if n_rows > 0 else 0.0,
            }
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum inputs for hyphae-2026-0003")
    parser.add_argument("--data-dir", "--data-root", dest="data_dir", default=None)
    parser.add_argument(
        "--node-dir",
        default="nodes/hyphae-2026-0003",
        help="Path to node directory (default: nodes/hyphae-2026-0003)",
    )
    args = parser.parse_args()

    data_dir = resolve_data_dir(args.data_dir)
    node_dir = Path(args.node_dir)
    out_dir = node_dir / "data" / "input"
    out_dir.mkdir(parents=True, exist_ok=True)
    chelsa_script = node_dir / "scripts" / "process" / "extract_chelsa.R"

    meta_path = data_dir / "globalfungi" / "GlobalFungi_6_sample_metadata.txt.gz"
    comb_path = data_dir / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"
    ft_path = data_dir / "fungaltraits" / "FungalTraits_1.2.csv"
    bio1_path = data_dir / "chelsa-v2.1" / "CHELSA_bio1_1981-2010_V.2.1.tif"
    bio12_path = data_dir / "chelsa-v2.1" / "CHELSA_bio12_1981-2010_V.2.1.tif"

    raw_files = {}
    for label, p in [
        ("GlobalFungi_6_sample_metadata.txt.gz", meta_path),
        ("GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz", comb_path),
        ("FungalTraits_1.2.csv", ft_path),
        ("CHELSA_bio1_1981-2010_V.2.1.tif", bio1_path),
        ("CHELSA_bio12_1981-2010_V.2.1.tif", bio12_path),
    ]:
        raw_files[label] = {
            "path": str(p),
            "bytes": int(p.stat().st_size),
            "sha256": sha256_file(p),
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

    prev = log_stage(0, "raw_globalfungi_v6_metadata", meta, len(meta), "All GlobalFungi v6 metadata rows")

    df = meta[meta["manipulated"].isin(KEPT_MANIPULATED)].copy()
    prev = log_stage(1, "unmanipulated_only", df, prev, "Keep manipulated == NO")

    df = df[df["environment_type"].isin(KEPT_ENV_TYPES)].copy()
    prev = log_stage(2, "forest_environment", df, prev, "Keep environment_type == forest")

    df = df[df["sample_type"].isin(KEPT_SAMPLE_TYPES)].copy()
    prev = log_stage(3, "soil_or_topsoil", df, prev, "Keep sample_type in {soil, topsoil}")

    # Parse coordinates as exact float64
    df["lat_num"] = pd.to_numeric(df["latitude"], errors="coerce")
    df["lon_num"] = pd.to_numeric(df["longitude"], errors="coerce")
    coord_ok = np.isfinite(df["lat_num"]) & np.isfinite(df["lon_num"])
    df = df[coord_ok].copy()
    prev = log_stage(4, "valid_coordinates", df, prev, "Require finite numeric latitude and longitude")

    # Parse GitHub metadata pH field
    raw_ph_nonnull = int(df["pH"].notna().sum())
    df["ph_num"] = pd.to_numeric(df["pH"].astype(str).str.strip(), errors="coerce")
    ph_non_numeric_dropped = int(raw_ph_nonnull - np.isfinite(df["ph_num"]).sum())
    df = df[np.isfinite(df["ph_num"])].copy()
    prev = log_stage(5, "valid_study_measured_ph", df, prev, "Require finite numeric study-measured GitHub pH field")

    # Stream combined ITS1+ITS2 long table for candidate sample_IDs
    cand_ids = set(df["sample_ID"])
    ab = scan_abundance_long(
        comb_path,
        cand_ids,
        ft_info["exact_genera"],
        ft_info["diacritic_map"],
        ft_info["ecm_genera"],
        ft_info["sap_genera"],
        ft_info["ft_valid_genera"],
        ft_info["genus_to_sap_lifestyle"],
    )

    # Filter to >= 200 genus-assigned reads (sensitivity pool)
    ids_200 = {s for s, g in ab["genus_reads"].items() if g >= MIN_SENSITIVITY_READS}
    df_200 = df[df["sample_ID"].isin(ids_200)].copy()
    prev = log_stage(
        6,
        "min_200_genus_assigned_reads",
        df_200,
        prev,
        "Require >=200 genus-assigned reads in combined ITS1+ITS2 table (excluding all_other_fungal_sequences and conflicting homonyms)",
    )

    # Extract CHELSA bio1 & bio12 for unique exact coordinates in df_200
    df_200["coord_exact"] = [
        f"{lat:.10g}_{lon:.10g}" for lat, lon in zip(df_200["lat_num"], df_200["lon_num"])
    ]
    df_200["coord_001"] = [
        f"{lat:.2f}_{lon:.2f}" for lat, lon in zip(df_200["lat_num"], df_200["lon_num"])
    ]
    # Verify coord_exact is 1-to-1 with exact float (lat, lon) pairs
    n_unique_float_pairs = int(df_200[["lat_num", "lon_num"]].drop_duplicates().shape[0])
    n_unique_coord_exact = int(df_200["coord_exact"].nunique())
    assert n_unique_float_pairs == n_unique_coord_exact, (
        f"coord_exact collision: float pairs={n_unique_float_pairs}, coord_exact={n_unique_coord_exact}"
    )

    uniq_coords = (
        df_200[["coord_exact", "lat_num", "lon_num"]]
        .drop_duplicates(subset=["coord_exact"])
        .rename(columns={"coord_exact": "coord_id", "lat_num": "latitude", "lon_num": "longitude"})
        .sort_values("coord_id")
        .reset_index(drop=True)
    )
    chelsa_df = extract_chelsa_climate(uniq_coords, chelsa_script, data_dir)
    chelsa_map_bio1 = dict(zip(chelsa_df["coord_id"], pd.to_numeric(chelsa_df["chelsa_bio1_c"], errors="coerce")))
    chelsa_map_bio12 = dict(zip(chelsa_df["coord_id"], pd.to_numeric(chelsa_df["chelsa_bio12_mm"], errors="coerce")))

    # Build the >=200-read sensitivity table
    df_200 = df_200.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    rows_200: list[dict[str, Any]] = []
    for rec in df_200.itertuples(index=False):
        sid = rec.sample_ID
        g = int(ab["genus_reads"][sid])
        t = int(ab["total_reads"][sid])
        e = int(ab["ecm_reads"].get(sid, 0))
        s = int(ab["sap_reads"].get(sid, 0))
        ftm = int(ab["ft_matched_reads"].get(sid, 0))
        ftu = int(g - ftm)
        inc = int(ab["incertae_reads"].get(sid, 0))
        assert e + s <= g, f"ECM+sap > genus_assigned for {sid}"
        lr = float(np.log((e + PSEUDOCOUNT) / (s + PSEUDOCOUNT)))
        yr_from = int(rec.year_of_sampling_from) if not pd.isna(rec.year_of_sampling_from) else -1
        yr_to = int(rec.year_of_sampling_to) if not pd.isna(rec.year_of_sampling_to) else -1
        rows_200.append(
            {
                "sample_ID": sid,
                "paper_ID": str(rec.paper_ID),
                "paper_doi": "" if pd.isna(rec.paper_doi) else str(rec.paper_doi),
                "paper_year": int(rec.paper_year) if not pd.isna(rec.paper_year) else -1,
                "year_of_sampling_from": yr_from,
                "year_of_sampling_to": yr_to,
                "pH": float(rec.ph_num),
                "pH_method": "" if pd.isna(rec.pH_method) else str(rec.pH_method),
                "pH_method_clean": clean_ph_method(rec.pH_method),
                "latitude": float(rec.lat_num),
                "longitude": float(rec.lon_num),
                "coord_exact": rec.coord_exact,
                "coord_001": rec.coord_001,
                "continent": "" if pd.isna(rec.continent) else str(rec.continent),
                "country": "" if pd.isna(rec.country) else str(rec.country),
                "sample_type": str(rec.sample_type),
                "environment_type": str(rec.environment_type),
                "manipulated": str(rec.manipulated),
                "barcoding_region": "" if pd.isna(rec.barcoding_region) else str(rec.barcoding_region),
                "sequencing_platform": "" if pd.isna(rec.sequencing_platform) else str(rec.sequencing_platform),
                "PCR_primers": "" if pd.isna(rec.PCR_primers) else str(rec.PCR_primers),
                "chelsa_bio1_c": float(chelsa_map_bio1.get(rec.coord_exact, np.nan)),
                "chelsa_bio12_mm": float(chelsa_map_bio12.get(rec.coord_exact, np.nan)),
                "total_reads": t,
                "genus_assigned_reads": g,
                "ecm_reads": e,
                "saprotroph_reads": s,
                "ft_matched_reads": ftm,
                "ft_unmatched_reads": ftu,
                "incertae_sedis_reads": inc,
                "ecm_sap_log_ratio": lr,
                "ecm_share": float(e / g),
                "saprotroph_share": float(s / g),
                "ecm_share_ft_matched": float(e / ftm) if ftm > 0 else float("nan"),
                "saprotroph_share_ft_matched": float(s / ftm) if ftm > 0 else float("nan"),
                "ft_unmatched_share": float(ftu / g),
                "incertae_sedis_share": float(inc / g),
            }
        )
    sens_200_df = pd.DataFrame(rows_200)

    # Primary depth filter >= 1,000 genus-assigned reads
    df_1000 = sens_200_df[sens_200_df["genus_assigned_reads"] >= MIN_GENUS_ASSIGNED_READS].copy()
    prev = log_stage(
        7,
        "min_1000_genus_assigned_reads",
        df_1000,
        prev,
        "Require >=1,000 genus-assigned reads (primary depth threshold)",
    )

    # Study inclusion: n >= 10 samples and within-study pH range >= 1.5
    st_stats = (
        df_1000.groupby("paper_ID", sort=True)
        .agg(
            study_n_samples=("sample_ID", "size"),
            study_n_coords_exact=("coord_exact", "nunique"),
            ph_min=("pH", "min"),
            ph_max=("pH", "max"),
        )
        .reset_index()
    )
    st_stats["study_ph_range"] = st_stats["ph_max"] - st_stats["ph_min"]
    kept_studies = st_stats[
        (st_stats["study_n_samples"] >= MIN_STUDY_SAMPLES)
        & (st_stats["study_ph_range"] >= MIN_STUDY_PH_RANGE - 1e-12)
    ].copy()
    kept_studies["pass_primary_coord_rule"] = kept_studies["study_n_coords_exact"] >= MIN_STUDY_COORDS_PRIMARY

    df_80 = (
        df_1000.merge(
            kept_studies[["paper_ID", "study_n_samples", "study_n_coords_exact", "study_ph_range", "pass_primary_coord_rule"]],
            on="paper_ID",
            how="inner",
        )
        .sort_values(["paper_ID", "sample_ID"])
        .reset_index(drop=True)
    )
    prev = log_stage(
        8,
        "study_inclusion_n10_phrange15",
        df_80,
        prev,
        "Keep studies with n>=10 samples and within-study pH range >=1.5",
    )

    df_67 = df_80[df_80["pass_primary_coord_rule"]].copy()
    log_stage(
        9,
        "primary_coord_rule_ge5_coords",
        df_67,
        prev,
        "Primary coordinate rule: keep studies with >=5 distinct exact (lat, lon) coordinates",
    )

    # 10-draw 1,000-read rarefaction on df_80 (exact 3-category marginalization: [ecm, sap, other])
    # Seeds derived deterministically from RANDOM_SEED
    ecm_arr = df_80["ecm_reads"].to_numpy(dtype=np.int64)
    sap_arr = df_80["saprotroph_reads"].to_numpy(dtype=np.int64)
    oth_arr = df_80["genus_assigned_reads"].to_numpy(dtype=np.int64) - ecm_arr - sap_arr
    counts_3 = np.column_stack([ecm_arr, sap_arr, oth_arr])
    n_rows_80 = len(df_80)
    for k in range(RAREFACTION_N_DRAWS):
        rng_k = np.random.default_rng(RANDOM_SEED + 1000 + k)
        r_ecm = np.empty(n_rows_80, dtype=np.int32)
        r_sap = np.empty(n_rows_80, dtype=np.int32)
        for i in range(n_rows_80):
            d = rng_k.multivariate_hypergeometric(counts_3[i], RAREFACTION_DEPTH)
            r_ecm[i] = d[0]
            r_sap[i] = d[1]
        df_80[f"rare1000_ecm_d{k}"] = r_ecm
        df_80[f"rare1000_sap_d{k}"] = r_sap

    # Cohort-level FungalTraits match & unmatched & saprotroph lifestyle diagnostics on df_80 and df_67
    def summarize_ft_cohort(sub: pd.DataFrame) -> dict[str, Any]:
        sids = sub["sample_ID"].tolist()
        unm_counts: dict[str, int] = defaultdict(int)
        sap_ls_reads: dict[str, int] = {ls: 0 for ls in ft_info["sap_lifestyles"]}
        matched_g: set[str] = set()
        unmatched_g: set[str] = set()
        for sid in sids:
            for g, v in ab["per_sample_unmatched"].get(sid, {}).items():
                unm_counts[g] += v
            for ls, v in ab["per_sample_sap_ls"].get(sid, {}).items():
                sap_ls_reads[ls] += v
            matched_g.update(ab["per_sample_genera_matched"].get(sid, set()))
            unmatched_g.update(ab["per_sample_genera_unmatched"].get(sid, set()))
        tot_g = int(sub["genus_assigned_reads"].sum())
        tot_ftm = int(sub["ft_matched_reads"].sum())
        tot_ftu = int(sub["ft_unmatched_reads"].sum())
        tot_inc = int(sub["incertae_sedis_reads"].sum())
        n_obs_genera = len(matched_g) + len(unmatched_g)
        inc_genera = sorted([g for g in (matched_g | unmatched_g) if INCERTAE_SEDIS_TOKEN in g.lower()])
        top_unm = sorted(unm_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:TOP_K_UNMATCHED]
        return {
            "n_samples": int(len(sub)),
            "n_studies": int(sub["paper_ID"].nunique()),
            "total_genus_assigned_reads": tot_g,
            "ft_matched_reads": tot_ftm,
            "ft_unmatched_reads": tot_ftu,
            "ft_matched_read_fraction": round(tot_ftm / tot_g, 6) if tot_g > 0 else 0.0,
            "ft_unmatched_read_fraction": round(tot_ftu / tot_g, 6) if tot_g > 0 else 0.0,
            "incertae_sedis_reads": tot_inc,
            "incertae_sedis_read_fraction": round(tot_inc / tot_g, 6) if tot_g > 0 else 0.0,
            "n_observed_genera": int(n_obs_genera),
            "n_matched_genera": int(len(matched_g)),
            "n_unmatched_genera": int(len(unmatched_g)),
            "genus_match_rate": round(len(matched_g) / n_obs_genera, 6) if n_obs_genera > 0 else 0.0,
            "n_incertae_sedis_labels": int(len(inc_genera)),
            "top_unmatched_genera": [
                {"genus": g, "reads": int(v), "share_of_genus_assigned": round(v / tot_g, 6) if tot_g > 0 else 0.0}
                for g, v in top_unm
            ],
            "saprotroph_lifestyle_reads": sap_ls_reads,
        }

    ft_diag_80 = summarize_ft_cohort(df_80)
    ft_diag_67 = summarize_ft_cohort(df_67)

    # Write parquets
    primary_pq = out_dir / "forest_soil_ph_samples.parquet"
    sens200_pq = out_dir / "threshold_sensitivity_samples_min200.parquet"
    cascade_pq = out_dir / "cohort_filtering_summary.parquet"
    write_parquet_deterministic(df_80, primary_pq)
    write_parquet_deterministic(sens_200_df, sens200_pq)
    cascade_df = pd.DataFrame(stages)
    write_parquet_deterministic(cascade_df, cascade_pq)

    schema_obj = {
        "node_id": "hyphae-2026-0003",
        "primary_table": "forest_soil_ph_samples.parquet",
        "row_count": int(len(df_80)),
        "columns": describe_columns(df_80),
        "random_seed": RANDOM_SEED,
        "rarefaction_depth": RAREFACTION_DEPTH,
        "rarefaction_n_draws": RAREFACTION_N_DRAWS,
        "raw_files": raw_files,
        "abundance_scan_summary": {
            "headers_skipped": int(ab["headers_skipped"]),
            "diacritic_hits": ab["diacritic_hits"],
            "conflicting_homonym_reads_excluded": ab["homonym_reads"],
        },
        "ph_parsing_summary": {
            "field": "pH (GitHub metadata; not API ph)",
            "non_null_before_numeric_parse_at_stage4": raw_ph_nonnull,
            "non_numeric_dropped": ph_non_numeric_dropped,
            "valid_numeric_retained_stage5": int(stages[5]["n_samples"]),
        },
        "fungaltraits_summary": {
            "total_rows": ft_info["total_rows"],
            "unique_genera": ft_info["unique_genera"],
            "exact_duplicates_deduplicated": ft_info["exact_duplicates"],
            "conflicting_homonyms_excluded": ft_info["conflicting_homonyms"],
            "n_ecm_genera": ft_info["n_ecm_genera"],
            "n_sap_genera": ft_info["n_sap_genera"],
            "sap_lifestyles": ft_info["sap_lifestyles"],
            "sap_lifestyle_genus_counts": ft_info["sap_lifestyle_genus_counts"],
            "cohort_80_studies": ft_diag_80,
            "cohort_67_primary_studies": ft_diag_67,
        },
        "cohort_cascade": stages,
        "tables": {
            "forest_soil_ph_samples.parquet": {
                "row_count": int(len(df_80)),
                "n_studies": int(df_80["paper_ID"].nunique()),
                "n_primary_studies": int(df_67["paper_ID"].nunique()),
                "n_primary_samples": int(len(df_67)),
            },
            "threshold_sensitivity_samples_min200.parquet": {
                "row_count": int(len(sens_200_df)),
                "n_studies": int(sens_200_df["paper_ID"].nunique()),
            },
            "cohort_filtering_summary.parquet": {
                "row_count": int(len(cascade_df)),
            },
        },
    }
    schema_path = out_dir / "schema.json"
    schema_path.write_text(json.dumps(schema_obj, indent=2) + "\n", encoding="utf-8")

    print("=== Cohort Cascade ===")
    for st in stages:
        print(f"  [{st['stage_order']}] {st['stage']}: {st['n_samples']} samples, {st['n_studies']} studies (-{st['n_excluded_samples']})")
    print(f"Wrote {primary_pq} ({primary_pq.stat().st_size} bytes)")
    print(f"Wrote {sens200_pq} ({sens200_pq.stat().st_size} bytes)")
    print(f"Wrote {cascade_pq} ({cascade_pq.stat().st_size} bytes)")
    print(f"Wrote {schema_path} ({schema_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
