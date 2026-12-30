#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0004.

Within-study root vs soil rarefied fungal genus richness in GlobalFungi v6
(combined ITS1+ITS2 genus abundance table).

Reads raw approved datasets from --data-dir without modifying them, and writes:
  - nodes/hyphae-2026-0004/data/input/root_soil_richness_samples.parquet
  - nodes/hyphae-2026-0004/data/input/cohort_filtering_summary.parquet
  - nodes/hyphae-2026-0004/data/input/unmatched_genera_summary.csv
  - nodes/hyphae-2026-0004/data/input/schema.json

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
ARM_SAMPLE_TYPES = ("root", "soil")

MIN_GENUS_ASSIGNED_READS = 1000
MIN_ARM_SAMPLES = 5

RAREFACTION_DEPTHS = (1000, 2000, 5000)
RAREFACTION_N_DRAWS = 10
RANDOM_SEED = 20260004

PSEUDO_GENUS = "all_other_fungal_sequences"
INCERTAE_SEDIS_TOKEN = "incertae sedis"

GUILD_ORDER = (
    "ectomycorrhizal",
    "root_endophyte",
    "plant_pathogen",
    "soil_saprotroph",
    "litter_saprotroph",
    "wood_saprotroph",
    "other",
)
NAMED_GUILDS = set(GUILD_ORDER[:-1])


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
    raise SystemExit(
        "ERROR: data directory not found; pass --data-dir, set HYPHAE_DATA_DIR, or mount at /data."
    )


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
    genus_to_lifestyle: dict[str, str] = {}
    for g, ls, hom in zip(ft_clean["GENUS"], pri_col, is_homonym):
        if hom:
            genus_to_lifestyle[g] = "ambiguous"
        else:
            genus_to_lifestyle[g] = ls

    ft_valid_genera = exact_genera - set(CONFLICTING_HOMONYMS)

    guild_genus_counts = {
        g: int(sum(1 for k, v in genus_to_lifestyle.items() if k in ft_valid_genera and v == g))
        for g in GUILD_ORDER[:-1]
    }

    return {
        "total_rows": total_rows,
        "unique_genera": unique_genera,
        "exact_duplicates": [g for g, _, _ in exact_dups],
        "conflicting_homonyms": [g for g, _, _ in conflict_dups],
        "exact_genera": exact_genera,
        "ft_valid_genera": ft_valid_genera,
        "diacritic_map": diacritic_map,
        "genus_to_lifestyle": genus_to_lifestyle,
        "guild_genus_counts": guild_genus_counts,
    }


def classify_genus(genus: str, ft_info: dict[str, Any]) -> tuple[str, bool, bool]:
    """Return (guild_label, ft_matched, is_incertae_sedis)."""
    is_inc = INCERTAE_SEDIS_TOKEN in genus.lower()
    exact_genera = ft_info["exact_genera"]
    diacritic_map = ft_info["diacritic_map"]
    ft_valid = ft_info["ft_valid_genera"]
    g2ls = ft_info["genus_to_lifestyle"]

    matched_name: str | None = None
    if genus in exact_genera:
        matched_name = genus
    else:
        folded = fold_ascii(genus)
        if folded in diacritic_map:
            matched_name = diacritic_map[folded]

    if matched_name is not None and matched_name in ft_valid:
        ls = g2ls.get(matched_name, "")
        guild = ls if ls in NAMED_GUILDS else "other"
        return guild, True, is_inc
    return "other", False, is_inc


def scan_abundance_pass1(path: Path, target_ids: set[str]) -> tuple[dict[str, int], dict[str, int], int]:
    """First pass: compute total and genus-assigned read counts for candidate samples."""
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


def scan_abundance_pass2(
    path: Path,
    eligible_ids: set[str],
) -> dict[str, dict[str, int]]:
    """Second pass: load full genus count dictionaries for eligible samples only."""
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


def rarefy_sample_metrics(
    counts_dict: dict[str, int],
    genus_meta: dict[str, tuple[int, bool, bool]],
    rng: np.random.Generator,
) -> dict[str, float | int]:
    """Compute observed and rarefied richness + guild richness + guild read shares.

    genus_meta maps genus -> (guild_idx in 0..6, ft_matched, is_incertae_sedis).
    Primary rarefaction draws depth reads from all genus-assigned reads (excluding
    all_other_fungal_sequences) and counts unique non-incertae-sedis genera per draw,
    averaged over RAREFACTION_N_DRAWS draws.
    Clean sensitivity rarefaction excludes incertae sedis BEFORE drawing 1,000 reads.
    """
    genera = sorted(counts_dict.keys())
    counts = np.array([counts_dict[g] for g in genera], dtype=np.int64)
    guild_idx = np.array([genus_meta[g][0] for g in genera], dtype=np.int64)
    ft_matched = np.array([genus_meta[g][1] for g in genera], dtype=bool)
    is_inc = np.array([genus_meta[g][2] for g in genera], dtype=bool)
    not_inc = ~is_inc

    total_g_reads = int(counts.sum())
    clean_g_reads = int(counts[not_inc].sum())
    inc_reads = int(counts[is_inc].sum())
    ft_matched_reads = int(counts[ft_matched].sum())
    ft_unmatched_reads = int(counts[~ft_matched].sum())

    # Observed richness (non-incertae-sedis genera)
    obs_richness = int(not_inc.sum())

    # Per-guild read shares (denominator = all genus-assigned reads, excluding pseudo-genus;
    # incertae sedis reads are in 'other' unless excluded; we also report clean denominator)
    guild_reads = np.bincount(guild_idx, weights=counts, minlength=len(GUILD_ORDER))
    guild_shares = guild_reads / float(total_g_reads)

    # Primary rarefaction at 1000, 2000, 5000
    rar_total: dict[int, float] = {}
    rar_guild_1000 = np.zeros(len(GUILD_ORDER), dtype=np.float64)

    for depth in RAREFACTION_DEPTHS:
        if total_g_reads >= depth:
            draws = rng.multivariate_hypergeometric(counts, depth, size=RAREFACTION_N_DRAWS)
            present_clean = (draws[:, not_inc] > 0)
            rar_total[depth] = float(present_clean.sum(axis=1).mean())
            if depth == 1000:
                g_clean = guild_idx[not_inc]
                for gi in range(len(GUILD_ORDER)):
                    mask_g = (g_clean == gi)
                    if mask_g.any():
                        rar_guild_1000[gi] = float(present_clean[:, mask_g].sum(axis=1).mean())
                    else:
                        rar_guild_1000[gi] = 0.0
        else:
            rar_total[depth] = float("nan")

    # Sensitivity: exclude incertae sedis BEFORE rarefying to 1,000
    if clean_g_reads >= 1000:
        clean_counts = counts[not_inc]
        draws_c = rng.multivariate_hypergeometric(clean_counts, 1000, size=RAREFACTION_N_DRAWS)
        rar1000_clean = float((draws_c > 0).sum(axis=1).mean())
    else:
        rar1000_clean = float("nan")

    res: dict[str, float | int] = {
        "genus_assigned_reads": total_g_reads,
        "clean_genus_reads": clean_g_reads,
        "incertae_sedis_reads": inc_reads,
        "incertae_sedis_read_share": float(inc_reads / total_g_reads),
        "ft_matched_read_share": float(ft_matched_reads / total_g_reads),
        "ft_unmatched_read_share": float(ft_unmatched_reads / total_g_reads),
        "richness_observed": obs_richness,
        "richness_rar1000": rar_total[1000],
        "richness_rar2000": rar_total[2000],
        "richness_rar5000": rar_total[5000],
        "richness_rar1000_clean": rar1000_clean,
    }
    for gi, gname in enumerate(GUILD_ORDER):
        res[f"richness_rar1000_{gname}"] = float(rar_guild_1000[gi])
        res[f"share_{gname}"] = float(guild_shares[gi])
    return res


def extract_rasters(
    df: pd.DataFrame,
    r_script: Path,
    data_dir: Path,
) -> pd.DataFrame:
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
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise SystemExit(
                f"ERROR: extract_rasters.R failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
            )
        print(proc.stdout.strip())
        extracted = pd.read_csv(out_csv)

    merged_coords = coords.merge(extracted, on="coord_id", how="left")
    out = df.merge(
        merged_coords[["latitude", "longitude", "chelsa_bio1_c", "chelsa_bio12_mm", "soilgrids_ph_0_5cm"]],
        on=["latitude", "longitude"],
        how="left",
    )
    return out


def build_schema_json(df: pd.DataFrame) -> dict[str, Any]:
    units_map: dict[str, tuple[str, str]] = {
        "sample_ID": ("identifier", "GlobalFungi v6 unique sample identifier"),
        "paper_ID": ("identifier", "GlobalFungi v6 study/paper identifier"),
        "arm": ("category", "Sample-type arm (root or soil)"),
        "sample_type": ("category", "GlobalFungi v6 sample_type (root or soil)"),
        "sample_type_specification": ("category", "GlobalFungi v6 sample_type_specification"),
        "latitude": ("degrees_north", "Sample latitude (WGS84, float64)"),
        "longitude": ("degrees_east", "Sample longitude (WGS84, float64)"),
        "continent": ("category", "GlobalFungi v6 continent"),
        "country": ("category", "GlobalFungi v6 country"),
        "environment_type": ("category", "GlobalFungi v6 environment_type"),
        "ecosystem_classification": ("category", "GlobalFungi v6 ecosystem_classification"),
        "dominant_plant_species": ("text", "GlobalFungi v6 dominant_plant_species"),
        "barcoding_region": ("category", "GlobalFungi v6 barcoding_region (ITS1, ITS2, ITSboth)"),
        "sequencing_platform": ("category", "GlobalFungi v6 sequencing_platform"),
        "year_of_sampling_from": ("year", "Sampling start year"),
        "year_of_sampling_to": ("year", "Sampling end year"),
        "total_reads": ("reads", "Total reads in combined ITS1+ITS2 genus table including pseudo-genus"),
        "genus_assigned_reads": ("reads", "Genus-assigned reads excluding all_other_fungal_sequences"),
        "clean_genus_reads": ("reads", "Genus-assigned reads excluding all_other_fungal_sequences and incertae sedis"),
        "incertae_sedis_reads": ("reads", "Reads assigned to genus labels containing incertae sedis"),
        "incertae_sedis_read_share": ("proportion", "Fraction of genus-assigned reads in incertae sedis labels"),
        "ft_matched_read_share": ("proportion", "Fraction of genus-assigned reads matched to valid FungalTraits 1.2 genera"),
        "ft_unmatched_read_share": ("proportion", "Fraction of genus-assigned reads not matched to valid FungalTraits 1.2 genera"),
        "richness_observed": ("genera", "Observed count of unique non-incertae-sedis fungal genera"),
        "richness_rar1000": ("genera", "Rarefied non-incertae-sedis genus richness at 1,000 genus-assigned reads (mean of 10 draws)"),
        "richness_rar2000": ("genera", "Rarefied non-incertae-sedis genus richness at 2,000 genus-assigned reads (mean of 10 draws)"),
        "richness_rar5000": ("genera", "Rarefied non-incertae-sedis genus richness at 5,000 genus-assigned reads (mean of 10 draws)"),
        "richness_rar1000_clean": ("genera", "Rarefied genus richness at 1,000 clean reads (incertae sedis excluded before rarefaction)"),
        "chelsa_bio1_c": ("degrees_C", "CHELSA v2.1 bio1 mean annual temperature (1981-2010)"),
        "chelsa_bio12_mm": ("mm_per_year", "CHELSA v2.1 bio12 annual precipitation (1981-2010)"),
        "soilgrids_ph_0_5cm": ("pH", "SoilGrids v2.0 phh2o 0-5 cm mean"),
        "n_shared_coords_study": ("count", "Number of exact coordinates shared by root and soil within the study"),
        "pass_primary_shared_coord": ("boolean", "True if study has >=1 exact coordinate shared by root and soil"),
        "pass_ge5_shared_coords": ("boolean", "True if study has >=5 exact coordinates shared by root and soil"),
    }
    for gname in GUILD_ORDER:
        units_map[f"richness_rar1000_{gname}"] = (
            "genera",
            f"Rarefied genus richness at 1,000 reads for FungalTraits 1.2 guild: {gname}",
        )
        units_map[f"share_{gname}"] = (
            "proportion",
            f"Read share of genus-assigned reads for FungalTraits 1.2 guild: {gname}",
        )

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
        "table": "root_soil_richness_samples.parquet",
        "row_count": int(len(df)),
        "columns": columns,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum input tables for hyphae-2026-0004.")
    parser.add_argument("--data-dir", default=None, help="Raw approved data directory (default: /data).")
    parser.add_argument(
        "--out-dir",
        default="nodes/hyphae-2026-0004/data/input",
        help="Output directory for platinum tables (repo-relative).",
    )
    parser.add_argument(
        "--extract-rasters-script",
        default="nodes/hyphae-2026-0004/scripts/process/extract_rasters.R",
        help="Path to R terra raster extraction script.",
    )
    args = parser.parse_args()

    data_dir = resolve_data_dir(args.data_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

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

    raw_sha256s = {
        "GlobalFungi_6_sample_metadata.txt.gz": sha256_file(meta_path),
        "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz": sha256_file(abund_path),
        "FungalTraits_1.2.csv": sha256_file(ft_path),
        "CHELSA_bio1_1981-2010_V.2.1.tif": sha256_file(bio1_path),
        "CHELSA_bio12_1981-2010_V.2.1.tif": sha256_file(bio12_path),
        "phh2o_0-5cm_mean.vrt": sha256_file(sg_vrt_path),
    }
    if cand_path.is_file():
        raw_sha256s["CANDIDATES.md"] = sha256_file(cand_path)

    print("1. Loading FungalTraits 1.2...")
    ft_info = load_fungaltraits(ft_path)

    print("2. Loading GlobalFungi 6 metadata...")
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)
    n_all_samples = int(len(meta))
    n_all_studies = int(meta["paper_ID"].nunique())

    m_unmanip = meta[meta["manipulated"].isin(KEPT_MANIPULATED)].copy()
    n_unmanip_samples = int(len(m_unmanip))
    n_unmanip_studies = int(m_unmanip["paper_ID"].nunique())

    m_arms = m_unmanip[m_unmanip["sample_type"].isin(ARM_SAMPLE_TYPES)].copy()
    n_arm_samples = int(len(m_arms))
    n_arm_studies = int(m_arms["paper_ID"].nunique())

    print(f"3. Scanning genus table pass 1 for {n_arm_samples} candidate samples...")
    target_ids = set(m_arms["sample_ID"].astype(str))
    total_reads, genus_reads, headers_skipped = scan_abundance_pass1(abund_path, target_ids)

    m_arms["sample_ID"] = m_arms["sample_ID"].astype(str)
    m_arms["total_reads"] = m_arms["sample_ID"].map(total_reads).fillna(0).astype(np.int64)
    m_arms["genus_assigned_reads"] = m_arms["sample_ID"].map(genus_reads).fillna(0).astype(np.int64)

    m_ge1000 = m_arms[m_arms["genus_assigned_reads"] >= MIN_GENUS_ASSIGNED_READS].copy()
    n_ge1000_samples = int(len(m_ge1000))
    n_ge1000_studies = int(m_ge1000["paper_ID"].nunique())

    ct = m_ge1000.groupby(["paper_ID", "sample_type"]).size().unstack(fill_value=0)
    elig_studies = sorted(ct[(ct.get("root", 0) >= MIN_ARM_SAMPLES) & (ct.get("soil", 0) >= MIN_ARM_SAMPLES)].index.tolist())
    elig = m_ge1000[m_ge1000["paper_ID"].isin(elig_studies)].copy()
    elig = elig.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)

    n_elig_samples = int(len(elig))
    n_elig_studies = int(elig["paper_ID"].nunique())
    n_elig_root = int((elig["sample_type"] == "root").sum())
    n_elig_soil = int((elig["sample_type"] == "soil").sum())
    print(f"   Eligible cohort: {n_elig_studies} studies, {n_elig_samples} samples (root={n_elig_root}, soil={n_elig_soil})")

    # Shared coordinate counts per study
    shared_coord_map: dict[str, int] = {}
    for pid, grp in elig.groupby("paper_ID", sort=True):
        rc = set(zip(grp.loc[grp["sample_type"] == "root", "latitude"], grp.loc[grp["sample_type"] == "root", "longitude"]))
        sc = set(zip(grp.loc[grp["sample_type"] == "soil", "latitude"], grp.loc[grp["sample_type"] == "soil", "longitude"]))
        # Exclude NaN coordinates if any
        rc = {(a, b) for a, b in rc if pd.notna(a) and pd.notna(b)}
        sc = {(a, b) for a, b in sc if pd.notna(a) and pd.notna(b)}
        shared_coord_map[str(pid)] = len(rc & sc)

    elig["arm"] = elig["sample_type"].astype(str)
    elig["n_shared_coords_study"] = elig["paper_ID"].astype(str).map(shared_coord_map).astype(np.int64)
    elig["pass_primary_shared_coord"] = elig["n_shared_coords_study"] >= 1
    elig["pass_ge5_shared_coords"] = elig["n_shared_coords_study"] >= 5

    n_primary_studies = int(elig.loc[elig["pass_primary_shared_coord"], "paper_ID"].nunique())
    n_primary_samples = int(elig["pass_primary_shared_coord"].sum())
    n_ge5_studies = int(elig.loc[elig["pass_ge5_shared_coords"], "paper_ID"].nunique())
    n_unique_coords = int(elig[["latitude", "longitude"]].dropna().drop_duplicates().shape[0])

    print("4. Scanning genus table pass 2 for eligible samples and rarefying...")
    eligible_ids = set(elig["sample_ID"])
    sample_counts = scan_abundance_pass2(abund_path, eligible_ids)

    # Pre-classify all genera appearing in eligible samples
    all_genera = sorted({g for d in sample_counts.values() for g in d.keys()})
    guild_to_idx = {g: i for i, g in enumerate(GUILD_ORDER)}
    genus_meta: dict[str, tuple[int, bool, bool]] = {}
    for g in all_genera:
        glabel, matched, is_inc = classify_genus(g, ft_info)
        genus_meta[g] = (guild_to_idx[glabel], matched, is_inc)

    # Summarize unmatched genera across eligible samples
    unmatched_reads_by_genus: dict[str, int] = defaultdict(int)
    unmatched_samples_by_genus: dict[str, int] = defaultdict(int)
    total_cohort_genus_reads = 0
    total_cohort_incertae_reads = 0
    total_cohort_unmatched_reads = 0
    for sid in elig["sample_ID"]:
        cd = sample_counts[sid]
        for g, cnt in cd.items():
            total_cohort_genus_reads += cnt
            _, matched, is_inc = genus_meta[g]
            if is_inc:
                total_cohort_incertae_reads += cnt
            if not matched:
                total_cohort_unmatched_reads += cnt
                unmatched_reads_by_genus[g] += cnt
                unmatched_samples_by_genus[g] += 1

    unmatched_rows = []
    for g, rcnt in sorted(unmatched_reads_by_genus.items(), key=lambda kv: (-kv[1], kv[0])):
        unmatched_rows.append(
            {
                "genus": g,
                "is_incertae_sedis": bool(genus_meta[g][2]),
                "total_reads": int(rcnt),
                "read_fraction": float(rcnt / total_cohort_genus_reads),
                "n_samples": int(unmatched_samples_by_genus[g]),
            }
        )
    unmatched_df = pd.DataFrame(unmatched_rows)
    unmatched_df.to_csv(out_dir / "unmatched_genera_summary.csv", index=False)

    # Deterministic rarefaction in sorted sample_ID order
    rng = np.random.default_rng(RANDOM_SEED)
    metrics_rows: list[dict[str, Any]] = []
    for sid in elig["sample_ID"]:
        m = rarefy_sample_metrics(sample_counts[sid], genus_meta, rng)
        m["sample_ID"] = sid
        metrics_rows.append(m)
    metrics_df = pd.DataFrame(metrics_rows)

    keep_meta_cols = [
        "sample_ID",
        "paper_ID",
        "arm",
        "sample_type",
        "sample_type_specification",
        "latitude",
        "longitude",
        "continent",
        "country",
        "environment_type",
        "ecosystem_classification",
        "dominant_plant_species",
        "barcoding_region",
        "sequencing_platform",
        "year_of_sampling_from",
        "year_of_sampling_to",
        "total_reads",
        "n_shared_coords_study",
        "pass_primary_shared_coord",
        "pass_ge5_shared_coords",
    ]
    out_df = elig[keep_meta_cols].merge(metrics_df, on="sample_ID", how="left")

    print("5. Extracting CHELSA bio1/bio12 and SoilGrids pH 0-5cm via R terra...")
    out_df = extract_rasters(out_df, Path(args.extract_rasters_script), data_dir)

    # Ensure deterministic column order and row sorting
    out_df = out_df.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    for col in ("year_of_sampling_from", "year_of_sampling_to"):
        out_df[col] = pd.to_numeric(out_df[col], errors="coerce")

    parquet_path = out_dir / "root_soil_richness_samples.parquet"
    out_df.to_parquet(parquet_path, index=False)

    # Write schema.json in strict validator layout
    schema_obj = build_schema_json(out_df)
    (out_dir / "schema.json").write_text(json.dumps(schema_obj, indent=2) + "\n", encoding="utf-8")

    # Write cohort_filtering_summary.parquet
    ft_summary_payload = {
        "raw_sha256s": raw_sha256s,
        "headers_skipped_in_genus_table": headers_skipped,
        "fungaltraits_total_rows": ft_info["total_rows"],
        "fungaltraits_unique_genera": ft_info["unique_genera"],
        "fungaltraits_exact_duplicates": ft_info["exact_duplicates"],
        "fungaltraits_conflicting_homonyms": ft_info["conflicting_homonyms"],
        "fungaltraits_guild_genus_counts": ft_info["guild_genus_counts"],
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
        "n_elig_root": n_elig_root,
        "n_elig_soil": n_elig_soil,
    }
    cascade_rows = [
        {"step": "1_all_gf6_samples", "n_samples": n_all_samples, "n_studies": n_all_studies, "detail": "All rows in GlobalFungi_6_sample_metadata.txt.gz"},
        {"step": "2_unmanipulated", "n_samples": n_unmanip_samples, "n_studies": n_unmanip_studies, "detail": "manipulated == NO"},
        {"step": "3_root_or_soil", "n_samples": n_arm_samples, "n_studies": n_arm_studies, "detail": "sample_type in (root, soil)"},
        {"step": "4_genus_reads_ge1000", "n_samples": n_ge1000_samples, "n_studies": n_ge1000_studies, "detail": "genus_assigned_reads >= 1000 (excl. all_other_fungal_sequences)"},
        {"step": "5_ge5_per_arm", "n_samples": n_elig_samples, "n_studies": n_elig_studies, "detail": f"n_root >= 5 and n_soil >= 5 within paper_ID (root={n_elig_root}, soil={n_elig_soil})"},
        {"step": "6_primary_ge1_shared_coord", "n_samples": n_primary_samples, "n_studies": n_primary_studies, "detail": "pass_primary_shared_coord == True (>=1 exact coordinate shared by both arms)"},
        {"step": "7_sensitivity_ge5_shared_coords", "n_samples": int(out_df["pass_ge5_shared_coords"].sum()), "n_studies": n_ge5_studies, "detail": "pass_ge5_shared_coords == True (>=5 exact coordinates shared by both arms)"},
        {"step": "metadata_json", "n_samples": n_elig_samples, "n_studies": n_elig_studies, "detail": json.dumps(ft_summary_payload, sort_keys=True)},
    ]
    pd.DataFrame(cascade_rows).to_parquet(out_dir / "cohort_filtering_summary.parquet", index=False)
    print(f"Done. Wrote {parquet_path} ({len(out_df)} rows, {len(out_df.columns)} cols).")


if __name__ == "__main__":
    main()
