#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0005 (BS2).

Between-study soil-pH niche breadth of ectomycorrhizal, soil_saprotroph, and
plant_pathogen fungal genera in natural soils of GlobalFungi v6.

Uses deterministic per-sample RNG seeded from SHA-256 of "{seed}:{depth}:{sample_ID}"
with sorted genus labels (order- and PYTHONHASHSEED-independent).

Writes to nodes/hyphae-2026-0005/data/input/:
  - natural_soil_samples.parquet
  - guild_occurrences_rarefied.parquet
  - target_genera_taxonomy.parquet
  - cohort_filtering_summary.parquet
  - unmatched_genera_summary.csv
  - schema.json

Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import sys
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
NATURAL_ENVS = (
    "forest",
    "grassland",
    "woodland",
    "shrubland",
    "tundra",
    "desert",
    "wetland",
    "mangrove",
)
TARGET_GUILDS = ("ectomycorrhizal", "soil_saprotroph", "plant_pathogen")

MIN_GENUS_ASSIGNED_READS = 1000
RAREFACTION_DEPTHS = (1000, 2000, 5000)
RANDOM_SEED = 20260005
SPLIT_CANDIDATE = "A_pH_breadth"
EXPECTED_SPLIT_SHA_PREFIX = "116f23c5"

PSEUDO_GENUS = "all_other_fungal_sequences"
INCERTAE_SEDIS_TOKEN = "incertae sedis"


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
    raise SystemExit("ERROR: data directory not found; pass --data-dir, set HYPHAE_DATA_DIR, or mount at /data.")


def sample_rng(sample_id: str, depth: int) -> np.random.Generator:
    digest = hashlib.sha256(f"{RANDOM_SEED}:{depth}:{sample_id}".encode("utf-8")).digest()
    seed = int.from_bytes(digest[:8], "big")
    return np.random.default_rng(seed)


def parse_max_depth_cm(val: Any) -> float:
    if pd.isna(val):
        return float("nan")
    s = str(val).strip()
    if not s or s.upper() == "NA":
        return float("nan")
    nums = re.findall(r"\d+(?:\.\d+)?", s)
    if not nums:
        return float("nan")
    return float(max(float(x) for x in nums))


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

    assert [g for g, _, _ in exact_dups] == list(EXACT_DUPLICATE_GENERA)
    assert [g for g, _, _ in conflict_dups] == list(CONFLICTING_HOMONYMS)

    ft_clean = ft.drop_duplicates(subset=["GENUS"], keep="first").copy()
    is_homonym = ft_clean["GENUS"].isin(CONFLICTING_HOMONYMS)
    ft_clean.loc[is_homonym, "primary_lifestyle"] = "ambiguous"
    ft_clean.loc[is_homonym, "Secondary_lifestyle"] = "ambiguous"

    ft_clean["GENUS_ASCII"] = ft_clean["GENUS"].map(fold_ascii)
    exact_genera = set(ft_clean["GENUS"])
    diacritic_df = ft_clean[ft_clean["GENUS"] != ft_clean["GENUS_ASCII"]].copy()
    diacritic_no_twin = diacritic_df[~diacritic_df["GENUS_ASCII"].isin(exact_genera)].copy()
    diacritic_map = dict(zip(diacritic_no_twin["GENUS_ASCII"], diacritic_no_twin["GENUS"]))

    ft_valid_genera = exact_genera - set(CONFLICTING_HOMONYMS)
    genus_to_info: dict[str, dict[str, str]] = {}
    for _, row in ft_clean.iterrows():
        g = str(row["GENUS"])
        if g not in ft_valid_genera:
            continue
        ls = "" if pd.isna(row["primary_lifestyle"]) else str(row["primary_lifestyle"]).strip()
        genus_to_info[g] = {
            "primary_lifestyle": ls,
            "Family": "Unknown" if pd.isna(row["Family"]) or not str(row["Family"]).strip() else str(row["Family"]).strip(),
            "Order": "Unknown" if pd.isna(row["Order"]) or not str(row["Order"]).strip() else str(row["Order"]).strip(),
            "Phylum": "Unknown" if pd.isna(row["Phylum"]) or not str(row["Phylum"]).strip() else str(row["Phylum"]).strip(),
        }

    return {
        "total_rows": total_rows,
        "unique_genera": unique_genera,
        "exact_duplicates": [g for g, _, _ in exact_dups],
        "conflicting_homonyms": [g for g, _, _ in conflict_dups],
        "exact_genera": exact_genera,
        "ft_valid_genera": ft_valid_genera,
        "diacritic_map": diacritic_map,
        "genus_to_info": genus_to_info,
    }


def match_genus(genus: str, ft_info: dict[str, Any]) -> tuple[str | None, str, bool]:
    """Return (matched_ft_genus_or_None, guild_or_empty, is_incertae_sedis)."""
    is_inc = INCERTAE_SEDIS_TOKEN in genus.lower()
    if genus in ft_info["exact_genera"]:
        m = genus
    else:
        folded = fold_ascii(genus)
        m = ft_info["diacritic_map"].get(folded)
    if m is not None and m in ft_info["ft_valid_genera"]:
        ls = ft_info["genus_to_info"][m]["primary_lifestyle"]
        return m, ls, is_inc
    return None, "", is_inc


def scan_abundance_pass1(path: Path, target_ids: set[str]) -> tuple[dict[str, int], dict[str, int], int]:
    total_reads: dict[str, int] = defaultdict(int)
    genus_reads: dict[str, int] = defaultdict(int)
    headers_skipped = 0
    with gzip.open(path, "rt", encoding="utf-8") as f:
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
            genus = parts[1]
            cnt = int(parts[2])
            if cnt <= 0:
                continue
            total_reads[sid] += cnt
            if genus != PSEUDO_GENUS:
                genus_reads[sid] += cnt
    return total_reads, genus_reads, headers_skipped


def scan_abundance_pass2(path: Path, eligible_ids: set[str]) -> dict[str, dict[str, int]]:
    sample_counts: dict[str, dict[str, int]] = {sid: defaultdict(int) for sid in eligible_ids}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("sample_ID\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sid = parts[0]
            if sid not in eligible_ids:
                continue
            genus = parts[1]
            if genus == PSEUDO_GENUS:
                continue
            cnt = int(parts[2])
            if cnt <= 0:
                continue
            sample_counts[sid][genus] += cnt
    return sample_counts


def extract_rasters(df: pd.DataFrame, r_script: Path, data_dir: Path, manifest_path: Path | None = None) -> tuple[pd.DataFrame, dict[str, int]]:
    coords = (
        df[["latitude", "longitude"]]
        .dropna()
        .drop_duplicates()
        .sort_values(["latitude", "longitude"])
        .reset_index(drop=True)
    )
    coords["coord_id"] = np.arange(len(coords), dtype=np.int64)

    with tempfile.TemporaryDirectory() as tmpdir:
        in_csv = Path(tmpdir) / "coords.csv"
        out_csv = Path(tmpdir) / "rasters.csv"
        coords[["coord_id", "longitude", "latitude"]].to_csv(in_csv, index=False)
        cmd = ["Rscript", str(r_script), str(in_csv), str(out_csv), str(data_dir)]
        if manifest_path is not None and manifest_path.is_file():
            cmd.append(str(manifest_path))
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise SystemExit(
                f"ERROR: extract_rasters.R failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
            )
        print(proc.stdout.strip())
        extracted = pd.read_csv(out_csv)

    tile_m = re.search(
        r"SoilGrids phh2o done in [0-9.]+s \(missing=(\d+); points in VRT sources=(\d+), tiles opened=(\d+) \[local=(\d+), remote=(\d+), local_sha256_verified=(\d+)\]\)",
        proc.stdout,
    )
    if tile_m is None:
        raise SystemExit("ERROR: could not parse SoilGrids tile accounting from extract_rasters.R stdout")
    raster_stats = {
        "n_coords_extracted": int(len(coords)),
        "n_soilgrids_missing_from_extract_log": int(tile_m.group(1)),
        "n_coords_in_vrt_sources": int(tile_m.group(2)),
        "n_tiles_opened": int(tile_m.group(3)),
        "n_tiles_local": int(tile_m.group(4)),
        "n_tiles_remote": int(tile_m.group(5)),
        "n_tiles_local_sha256_verified": int(tile_m.group(6)),
    }
    merged_coords = coords.merge(extracted, on="coord_id", how="left")
    merged = df.merge(
        merged_coords[["latitude", "longitude", "chelsa_bio1_c", "chelsa_bio12_mm", "soilgrids_ph_0_5cm"]],
        on=["latitude", "longitude"],
        how="left",
    )
    return merged, raster_stats


def resolve_cross_paper_duplicates(df: pd.DataFrame, key_cols: list[str]) -> pd.Series:
    """Assign each location to the paper_ID with most samples there (ties -> smallest paper_ID)."""
    counts = (
        df.groupby(key_cols + ["paper_ID"], sort=True)
        .size()
        .reset_index(name="n")
    )
    counts = counts.sort_values(key_cols + ["n", "paper_ID"], ascending=[True] * len(key_cols) + [False, True])
    winners = counts.drop_duplicates(subset=key_cols, keep="first")[key_cols + ["paper_ID"]].rename(
        columns={"paper_ID": "_winner_paper_ID"}
    )
    merged = df[key_cols + ["paper_ID"]].merge(winners, on=key_cols, how="left")
    return (merged["paper_ID"].values == merged["_winner_paper_ID"].values)


def build_schema_json(df: pd.DataFrame) -> dict[str, Any]:
    units_map: dict[str, tuple[str, str]] = {
        "sample_ID": ("identifier", "GlobalFungi v6 unique sample identifier"),
        "paper_ID": ("identifier", "GlobalFungi v6 study/paper identifier"),
        "split_set": ("category", "Pre-declared split assignment (discovery or confirmation)"),
        "split_stratum": ("category", "Stratification cell (modal continent | modal marker)"),
        "sample_type": ("category", "GlobalFungi v6 sample_type (soil or topsoil)"),
        "environment_type": ("category", "GlobalFungi v6 natural environment_type"),
        "latitude": ("degrees_north", "Sample latitude (WGS84, float64)"),
        "longitude": ("degrees_east", "Sample longitude (WGS84, float64)"),
        "cell_001_id": ("grid_cell", "0.01-degree spatial cell identifier floor(lat*100)_floor(lon*100)"),
        "block_5deg_id": ("grid_cell", "5-degree spatial block identifier floor(lat/5)_floor(lon/5)"),
        "continent": ("category", "GlobalFungi v6 continent"),
        "country": ("category", "GlobalFungi v6 country"),
        "barcoding_region": ("category", "GlobalFungi v6 barcoding_region (ITS1, ITS2, ITSboth)"),
        "PCR_primers": ("category", "GlobalFungi v6 PCR_primers"),
        "sequencing_platform": ("category", "GlobalFungi v6 sequencing_platform"),
        "year_of_sampling_from": ("year", "Sampling start year"),
        "year_of_sampling_to": ("year", "Sampling end year"),
        "sampling_year_mid": ("year", "Midpoint of year_of_sampling_from and year_of_sampling_to"),
        "sample_depth_raw": ("text", "Raw GlobalFungi v6 sample_depth string"),
        "sample_depth_max_cm": ("cm", "Maximum numeric depth parsed from sample_depth"),
        "is_topsoil_le10cm": ("boolean", "True if sample_depth_max_cm <= 10.0 cm"),
        "measured_pH": ("pH", "Study-measured soil pH from GlobalFungi pH field"),
        "pH_method": ("category", "Study-reported pH measurement method"),
        "chelsa_bio1_c": ("degrees_C", "CHELSA v2.1 bio1 mean annual temperature (1981-2010)"),
        "chelsa_bio12_mm": ("mm_per_year", "CHELSA v2.1 bio12 annual precipitation (1981-2010)"),
        "soilgrids_ph_0_5cm": ("pH", "SoilGrids v2.0 phh2o 0-5 cm mean"),
        "total_reads": ("reads", "Total reads in combined ITS1+ITS2 genus table"),
        "genus_assigned_reads": ("reads", "Genus-assigned reads excluding all_other_fungal_sequences"),
        "clean_genus_reads": ("reads", "Genus-assigned reads excluding all_other_fungal_sequences and incertae sedis"),
        "ecm_reads": ("reads", "Reads assigned to FungalTraits 1.2 ectomycorrhizal genera"),
        "soil_sap_reads": ("reads", "Reads assigned to FungalTraits 1.2 soil_saprotroph genera"),
        "plant_pathogen_reads": ("reads", "Reads assigned to FungalTraits 1.2 plant_pathogen genera"),
        "keep_dedup_exact": ("boolean", "True if retained after cross-paper exact-coordinate duplicate resolution"),
        "keep_dedup_001deg": ("boolean", "True if retained after cross-paper 0.01-degree cell duplicate resolution"),
    }
    columns = []
    for col in df.columns:
        dtype_s = str(df[col].dtype)
        if dtype_s.startswith("int"):
            jtype = "integer"
        elif dtype_s.startswith("float"):
            jtype = "number"
        elif dtype_s == "bool":
            jtype = "boolean"
        else:
            jtype = "string"
        units, desc = units_map.get(col, ("unitless", col))
        columns.append(
            {
                "name": col,
                "type": jtype,
                "units": units,
                "missing_count": int(df[col].isna().sum()),
                "description": desc,
            }
        )
    return {
        "schema_version": "0.1",
        "table": "natural_soil_samples.parquet",
        "row_count": int(len(df)),
        "columns": columns,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum input tables for hyphae-2026-0005.")
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--out-dir", default="nodes/hyphae-2026-0005/data/input")
    parser.add_argument("--split-csv", default="nodes/hyphae-2026-0005/data/input/between_study_split.csv")
    parser.add_argument("--extract-rasters-script", default="nodes/hyphae-2026-0005/scripts/process/extract_rasters.R")
    parser.add_argument("--split-generator-script", default="nodes/hyphae-2026-0005/scripts/process/generate_between_study_split.py")
    parser.add_argument("--soilgrids-manifest", default="nodes/hyphae-2026-0005/data/input/ph_raster_tile_manifest.csv")
    parser.add_argument("--taxonomic-remap-json", default="nodes/hyphae-2026-0005/data/input/taxonomic_remap_scenarios.json")
    args = parser.parse_args()

    data_dir = resolve_data_dir(args.data_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    split_path = Path(args.split_csv)
    if not split_path.is_file():
        raise SystemExit(f"ERROR: split CSV missing: {split_path}")
    split_sha = sha256_file(split_path)
    if not split_sha.startswith(EXPECTED_SPLIT_SHA_PREFIX):
        raise SystemExit(f"ERROR: split CSV SHA mismatch: got {split_sha}, expected prefix {EXPECTED_SPLIT_SHA_PREFIX}")
    split_gen_script = Path(args.split_generator_script)
    if not split_gen_script.is_file():
        raise SystemExit(f"ERROR: split generator script missing: {split_gen_script}")
    gen_proc = subprocess.run(
        [sys.executable, str(split_gen_script), "--data-dir", str(data_dir), "--output", str(split_path), "--verify-only"],
        text=True,
        capture_output=True,
    )
    if gen_proc.returncode != 0:
        raise SystemExit(f"ERROR: split generator verification failed: {gen_proc.stdout} {gen_proc.stderr}")
    print(f"0. {gen_proc.stdout.strip()}")

    meta_path = data_dir / "globalfungi" / "GlobalFungi_6_sample_metadata.txt.gz"
    abund_path = data_dir / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"
    ft_path = data_dir / "fungaltraits" / "FungalTraits_1.2.csv"
    bio1_path = data_dir / "chelsa-v2.1" / "CHELSA_bio1_1981-2010_V.2.1.tif"
    bio12_path = data_dir / "chelsa-v2.1" / "CHELSA_bio12_1981-2010_V.2.1.tif"
    sg_vrt_path = data_dir / "soilgrids-v2" / "phh2o_0-5cm_mean.vrt"
    cand_path = out_dir / "CANDIDATES.md"

    for p in (meta_path, abund_path, ft_path, bio1_path, bio12_path, sg_vrt_path):
        if not p.is_file():
            raise SystemExit(f"ERROR: required raw input missing: {p}")

    chelsa_layers_available = sorted(p.name for p in (data_dir / "chelsa-v2.1").glob("*.tif"))
    raw_sha256s = {
        "GlobalFungi_6_sample_metadata.txt.gz": sha256_file(meta_path),
        "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz": sha256_file(abund_path),
        "FungalTraits_1.2.csv": sha256_file(ft_path),
        "CHELSA_bio1_1981-2010_V.2.1.tif": sha256_file(bio1_path),
        "CHELSA_bio12_1981-2010_V.2.1.tif": sha256_file(bio12_path),
        "phh2o_0-5cm_mean.vrt": sha256_file(sg_vrt_path),
        "between_study_split.csv": split_sha,
    }
    if cand_path.is_file():
        raw_sha256s["CANDIDATES.md"] = sha256_file(cand_path)

    print("1. Loading FungalTraits 1.2...")
    ft_info = load_fungaltraits(ft_path)

    print("2. Loading GlobalFungi 6 metadata and applying BS2 natural-soil filters...")
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)
    n_all_samples = int(len(meta))
    n_all_studies = int(meta["paper_ID"].nunique())

    m_unmanip = meta[meta["manipulated"].isin(KEPT_MANIPULATED)].copy()
    n_unmanip_samples = int(len(m_unmanip))
    n_unmanip_studies = int(m_unmanip["paper_ID"].nunique())

    m_soil = m_unmanip[m_unmanip["sample_type"].isin(KEPT_SAMPLE_TYPES)].copy()
    n_soil_samples = int(len(m_soil))
    n_soil_studies = int(m_soil["paper_ID"].nunique())

    m_nat = m_soil[m_soil["environment_type"].isin(NATURAL_ENVS)].copy()
    n_nat_samples = int(len(m_nat))
    n_nat_studies = int(m_nat["paper_ID"].nunique())

    print(f"3. Scanning genus table pass 1 for {n_nat_samples} natural-soil samples...")
    m_nat["sample_ID"] = m_nat["sample_ID"].astype(str)
    target_ids = set(m_nat["sample_ID"])
    total_reads, genus_reads, headers_skipped = scan_abundance_pass1(abund_path, target_ids)

    m_nat["total_reads"] = m_nat["sample_ID"].map(total_reads).fillna(0).astype(np.int64)
    m_nat["genus_assigned_reads"] = m_nat["sample_ID"].map(genus_reads).fillna(0).astype(np.int64)

    elig = m_nat[m_nat["genus_assigned_reads"] >= MIN_GENUS_ASSIGNED_READS].copy()
    elig = elig.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    n_elig_samples = int(len(elig))
    n_elig_studies = int(elig["paper_ID"].nunique())
    print(f"   Eligible cohort: {n_elig_studies} studies, {n_elig_samples} samples")

    # Merge pre-declared discovery/confirmation split
    sp = pd.read_csv(split_path)
    sp_bs2 = sp[sp["candidate"] == SPLIT_CANDIDATE][["paper_ID", "set", "stratum"]].copy()
    sp_bs2["paper_ID"] = sp_bs2["paper_ID"].astype(str)
    elig["paper_ID"] = elig["paper_ID"].astype(str)
    elig = elig.merge(sp_bs2.rename(columns={"set": "split_set", "stratum": "split_stratum"}), on="paper_ID", how="left")
    if elig["split_set"].isna().any():
        missing_pids = sorted(elig.loc[elig["split_set"].isna(), "paper_ID"].unique().tolist())
        raise SystemExit(f"ERROR: {len(missing_pids)} cohort studies missing from split CSV: {missing_pids[:5]}")
    assert set(elig["paper_ID"].unique()) == set(sp_bs2["paper_ID"].unique()), "Cohort studies != split CSV studies"

    # Spatial cell & block IDs + cross-paper duplicate resolution
    elig["cell_001_id"] = [
        f"{math.floor(lat * 100.0)}_{math.floor(lon * 100.0)}"
        for lat, lon in zip(elig["latitude"].to_numpy(), elig["longitude"].to_numpy())
    ]
    elig["block_5deg_id"] = [
        f"{math.floor(lat / 5.0)}_{math.floor(lon / 5.0)}"
        for lat, lon in zip(elig["latitude"].to_numpy(), elig["longitude"].to_numpy())
    ]
    elig["keep_dedup_exact"] = resolve_cross_paper_duplicates(elig, ["latitude", "longitude"])
    elig["keep_dedup_001deg"] = resolve_cross_paper_duplicates(elig, ["cell_001_id"])

    # Sampling year & sample_depth parsing
    elig["year_of_sampling_from"] = pd.to_numeric(elig["year_of_sampling_from"], errors="coerce")
    elig["year_of_sampling_to"] = pd.to_numeric(elig["year_of_sampling_to"], errors="coerce")
    elig["sampling_year_mid"] = elig[["year_of_sampling_from", "year_of_sampling_to"]].mean(axis=1)
    elig["sample_depth_raw"] = elig["sample_depth"].astype(str).where(elig["sample_depth"].notna(), None)
    elig["sample_depth_max_cm"] = elig["sample_depth"].map(parse_max_depth_cm)
    elig["is_topsoil_le10cm"] = elig["sample_depth_max_cm"].notna() & (elig["sample_depth_max_cm"] <= 10.0)
    elig["measured_pH"] = pd.to_numeric(elig["pH"], errors="coerce")

    print("4. Scanning genus table pass 2 and running deterministic per-sample rarefaction (1k, 2k, 5k)...")
    eligible_ids = set(elig["sample_ID"])
    sample_counts = scan_abundance_pass2(abund_path, eligible_ids)

    all_genera = sorted({g for d in sample_counts.values() for g in d.keys()})
    genus_match_cache: dict[str, tuple[str | None, str, bool]] = {
        g: match_genus(g, ft_info) for g in all_genera
    }

    # Summarize unmatched genera & per-sample guild read counts
    unmatched_reads_by_genus: dict[str, int] = defaultdict(int)
    unmatched_samples_by_genus: dict[str, int] = defaultdict(int)
    total_cohort_genus_reads = 0
    total_cohort_incertae_reads = 0
    total_cohort_unmatched_reads = 0

    clean_reads_col = np.zeros(n_elig_samples, dtype=np.int64)
    ecm_reads_col = np.zeros(n_elig_samples, dtype=np.int64)
    sap_reads_col = np.zeros(n_elig_samples, dtype=np.int64)
    pat_reads_col = np.zeros(n_elig_samples, dtype=np.int64)

    # Target guild occurrences at 1000, 2000, 5000 reads
    remap_path = Path(args.taxonomic_remap_json)
    if not remap_path.is_file():
        raise SystemExit(f"ERROR: taxonomic remap JSON missing: {remap_path}")
    remap_obj = json.loads(remap_path.read_text(encoding="utf-8"))
    mort_genera_set = set(remap_obj["scenarios"]["s1_mortierellaceae_only"]["saprotroph_additions"]["genera"])

    occ_sid: list[str] = []
    occ_gen: list[str] = []
    occ_p1000: list[bool] = []
    occ_p2000: list[bool] = []
    occ_p5000: list[bool] = []
    mort_sid: list[str] = []
    mort_gen: list[str] = []
    mort_p1000: list[bool] = []
    mort_p2000: list[bool] = []
    mort_p5000: list[bool] = []
    observed_target_genera: set[str] = set()

    target_guild_set = set(TARGET_GUILDS)

    for idx_row, sid in enumerate(elig["sample_ID"].tolist()):
        cd = sample_counts[sid]
        labels = sorted(cd.keys())
        counts = np.array([cd[g] for g in labels], dtype=np.int64)
        tot_r = int(counts.sum())

        clean_r = 0
        ecm_r = 0
        sap_r = 0
        pat_r = 0
        target_indices: list[tuple[int, str]] = []
        mort_indices: list[tuple[int, str]] = []

        for gi, g in enumerate(labels):
            cnt = int(counts[gi])
            total_cohort_genus_reads += cnt
            m_ft, ls, is_inc = genus_match_cache[g]
            if is_inc:
                total_cohort_incertae_reads += cnt
            else:
                clean_r += cnt
            if m_ft is None:
                total_cohort_unmatched_reads += cnt
                unmatched_reads_by_genus[g] += cnt
                unmatched_samples_by_genus[g] += 1
                if g in mort_genera_set:
                    mort_indices.append((gi, g))
            elif ls in target_guild_set:
                target_indices.append((gi, m_ft))
                if ls == "ectomycorrhizal":
                    ecm_r += cnt
                elif ls == "soil_saprotroph":
                    sap_r += cnt
                elif ls == "plant_pathogen":
                    pat_r += cnt

        clean_reads_col[idx_row] = clean_r
        ecm_reads_col[idx_row] = ecm_r
        sap_reads_col[idx_row] = sap_r
        pat_reads_col[idx_row] = pat_r

        if not target_indices and not mort_indices:
            continue

        # Deterministic per-sample rarefaction draws at 1000, 2000, 5000
        d1000 = sample_rng(sid, 1000).multivariate_hypergeometric(counts, 1000) if tot_r >= 1000 else None
        d2000 = sample_rng(sid, 2000).multivariate_hypergeometric(counts, 2000) if tot_r >= 2000 else None
        d5000 = sample_rng(sid, 5000).multivariate_hypergeometric(counts, 5000) if tot_r >= 5000 else None

        # Aggregate if multiple spelling variants map to the same canonical FungalTraits genus
        agg: dict[str, list[bool]] = {}
        for gi, canon_g in target_indices:
            b1 = bool(d1000 is not None and d1000[gi] > 0)
            b2 = bool(d2000 is not None and d2000[gi] > 0)
            b5 = bool(d5000 is not None and d5000[gi] > 0)
            if not (b1 or b2 or b5):
                continue
            if canon_g not in agg:
                agg[canon_g] = [b1, b2, b5]
            else:
                agg[canon_g][0] = agg[canon_g][0] or b1
                agg[canon_g][1] = agg[canon_g][1] or b2
                agg[canon_g][2] = agg[canon_g][2] or b5

        for canon_g in sorted(agg.keys()):
            observed_target_genera.add(canon_g)
            b1, b2, b5 = agg[canon_g]
            occ_sid.append(sid)
            occ_gen.append(canon_g)
            occ_p1000.append(b1)
            occ_p2000.append(b2)
            occ_p5000.append(b5)

        for gi, mg in mort_indices:
            b1 = bool(d1000 is not None and d1000[gi] > 0)
            b2 = bool(d2000 is not None and d2000[gi] > 0)
            b5 = bool(d5000 is not None and d5000[gi] > 0)
            if b1 or b2 or b5:
                mort_sid.append(sid)
                mort_gen.append(mg)
                mort_p1000.append(b1)
                mort_p2000.append(b2)
                mort_p5000.append(b5)

    elig["clean_genus_reads"] = clean_reads_col
    elig["ecm_reads"] = ecm_reads_col
    elig["soil_sap_reads"] = sap_reads_col
    elig["plant_pathogen_reads"] = pat_reads_col

    print("5. Extracting CHELSA bio1/bio12 and SoilGrids pH 0-5cm via R terra...")
    manifest_path = Path(args.soilgrids_manifest)
    if not manifest_path.is_file():
        raise SystemExit(f"ERROR: SoilGrids tile manifest missing: {manifest_path}")
    elig, raster_stats = extract_rasters(elig, Path(args.extract_rasters_script), data_dir, manifest_path=manifest_path)

    keep_cols = [
        "sample_ID",
        "paper_ID",
        "split_set",
        "split_stratum",
        "sample_type",
        "environment_type",
        "latitude",
        "longitude",
        "cell_001_id",
        "block_5deg_id",
        "continent",
        "country",
        "barcoding_region",
        "PCR_primers",
        "sequencing_platform",
        "year_of_sampling_from",
        "year_of_sampling_to",
        "sampling_year_mid",
        "sample_depth_raw",
        "sample_depth_max_cm",
        "is_topsoil_le10cm",
        "measured_pH",
        "pH_method",
        "chelsa_bio1_c",
        "chelsa_bio12_mm",
        "soilgrids_ph_0_5cm",
        "total_reads",
        "genus_assigned_reads",
        "clean_genus_reads",
        "ecm_reads",
        "soil_sap_reads",
        "plant_pathogen_reads",
        "keep_dedup_exact",
        "keep_dedup_001deg",
    ]
    out_samples = elig[keep_cols].sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    out_samples.to_parquet(out_dir / "natural_soil_samples.parquet", index=False)

    occ_df = pd.DataFrame(
        {
            "sample_ID": pd.Categorical(occ_sid),
            "genus": pd.Categorical(occ_gen),
            "present_1000": np.array(occ_p1000, dtype=bool),
            "present_2000": np.array(occ_p2000, dtype=bool),
            "present_5000": np.array(occ_p5000, dtype=bool),
        }
    )
    occ_df.to_parquet(out_dir / "guild_occurrences_rarefied.parquet", index=False)

    mort_occ_df = pd.DataFrame(
        {
            "sample_ID": pd.Categorical(mort_sid),
            "genus": pd.Categorical(mort_gen),
            "present_1000": np.array(mort_p1000, dtype=bool),
            "present_2000": np.array(mort_p2000, dtype=bool),
            "present_5000": np.array(mort_p5000, dtype=bool),
        }
    )
    mort_occ_df.to_parquet(out_dir / "mortierellaceae_occurrences_rarefied.parquet", index=False)

    tax_rows = []
    for g in sorted(observed_target_genera):
        info = ft_info["genus_to_info"][g]
        tax_rows.append(
            {
                "genus": g,
                "guild": info["primary_lifestyle"],
                "Family": info["Family"],
                "Order": info["Order"],
                "Phylum": info["Phylum"],
            }
        )
    pd.DataFrame(tax_rows).to_parquet(out_dir / "target_genera_taxonomy.parquet", index=False)

    unmatched_rows = []
    for g, rcnt in sorted(unmatched_reads_by_genus.items(), key=lambda kv: (-kv[1], kv[0])):
        unmatched_rows.append(
            {
                "genus": g,
                "is_incertae_sedis": bool(genus_match_cache[g][2]),
                "total_reads": int(rcnt),
                "read_fraction": float(rcnt / total_cohort_genus_reads),
                "n_samples": int(unmatched_samples_by_genus[g]),
            }
        )
    pd.DataFrame(unmatched_rows).to_csv(out_dir / "unmatched_genera_summary.csv", index=False)

    schema_obj = build_schema_json(out_samples)
    (out_dir / "schema.json").write_text(json.dumps(schema_obj, indent=2) + "\n", encoding="utf-8")

    # Cross-paper duplicate stats
    coord_p = out_samples.groupby(["latitude", "longitude"])["paper_ID"].nunique()
    shared_exact_coords = int((coord_p > 1).sum())
    cell_p = out_samples.groupby("cell_001_id")["paper_ID"].nunique()
    shared_001_cells = int((cell_p > 1).sum())
    unique_coords_df = out_samples[["latitude", "longitude", "soilgrids_ph_0_5cm"]].drop_duplicates(subset=["latitude", "longitude"])
    n_unique_coords = int(len(unique_coords_df))
    n_sg_missing_coords = int(unique_coords_df["soilgrids_ph_0_5cm"].isna().sum())

    meta_payload = {
        "raw_sha256s": raw_sha256s,
        "split_generator_verified": True,
        "split_generator_seed": 20260005,
        "split_generator_script": str(split_gen_script),
        "soilgrids_tile_manifest_sha256": sha256_file(manifest_path),
        "taxonomic_remap_scenarios_sha256": sha256_file(remap_path),
        "chelsa_layers_available": chelsa_layers_available,
        "headers_skipped_in_genus_table": headers_skipped,
        "fungaltraits_total_rows": ft_info["total_rows"],
        "fungaltraits_unique_genera": ft_info["unique_genera"],
        "cohort_total_genera_observed": len(all_genera),
        "cohort_unmatched_genera_count": len(unmatched_rows),
        "cohort_matched_genera_count": len(all_genera) - len(unmatched_rows),
        "cohort_total_genus_reads": int(total_cohort_genus_reads),
        "cohort_unmatched_reads": int(total_cohort_unmatched_reads),
        "cohort_unmatched_read_fraction": float(total_cohort_unmatched_reads / total_cohort_genus_reads),
        "cohort_incertae_sedis_reads": int(total_cohort_incertae_reads),
        "cohort_incertae_sedis_read_fraction": float(total_cohort_incertae_reads / total_cohort_genus_reads),
        "top_15_unmatched_genera": unmatched_rows[:15],
        "n_unique_coords": n_unique_coords,
        "n_soilgrids_missing_coords": n_sg_missing_coords,
        "soilgrids_raster_extraction": {
            **raster_stats,
            "n_coords_outside_vrt_extent": int(raster_stats["n_coords_extracted"] - raster_stats["n_coords_in_vrt_sources"]),
            "n_coords_nodata_inside_vrt": int(n_sg_missing_coords - (raster_stats["n_coords_extracted"] - raster_stats["n_coords_in_vrt_sources"])),
            "remote_tile_reading_used": bool(raster_stats["n_tiles_remote"] > 0),
        },
        "n_shared_exact_coords": shared_exact_coords,
        "n_samples_dropped_dedup_exact": int((~out_samples["keep_dedup_exact"]).sum()),
        "n_unique_001deg_cells": int(out_samples["cell_001_id"].nunique()),
        "n_shared_001deg_cells": shared_001_cells,
        "n_samples_dropped_dedup_001deg": int((~out_samples["keep_dedup_001deg"]).sum()),
        "n_discovery_studies": int(out_samples.loc[out_samples["split_set"] == "discovery", "paper_ID"].nunique()),
        "n_discovery_samples": int((out_samples["split_set"] == "discovery").sum()),
        "n_confirmation_studies": int(out_samples.loc[out_samples["split_set"] == "confirmation", "paper_ID"].nunique()),
        "n_confirmation_samples": int((out_samples["split_set"] == "confirmation").sum()),
    }

    cascade_rows = [
        {"step": "1_all_gf6_samples", "n_samples": n_all_samples, "n_studies": n_all_studies, "detail": "All rows in GlobalFungi_6_sample_metadata.txt.gz"},
        {"step": "2_unmanipulated", "n_samples": n_unmanip_samples, "n_studies": n_unmanip_studies, "detail": "manipulated == NO"},
        {"step": "3_soil_or_topsoil", "n_samples": n_soil_samples, "n_studies": n_soil_studies, "detail": "sample_type in (soil, topsoil)"},
        {"step": "4_natural_environments", "n_samples": n_nat_samples, "n_studies": n_nat_studies, "detail": "environment_type in natural environments"},
        {"step": "5_genus_reads_ge1000", "n_samples": n_elig_samples, "n_studies": n_elig_studies, "detail": "genus_assigned_reads >= 1000 (excl. all_other_fungal_sequences)"},
        {"step": "metadata_json", "n_samples": n_elig_samples, "n_studies": n_elig_studies, "detail": json.dumps(meta_payload, sort_keys=True)},
    ]
    pd.DataFrame(cascade_rows).to_parquet(out_dir / "cohort_filtering_summary.parquet", index=False)
    print(f"Done. Wrote natural_soil_samples.parquet ({len(out_samples)} rows), guild_occurrences_rarefied.parquet ({len(occ_df)} rows).")


if __name__ == "__main__":
    main()
