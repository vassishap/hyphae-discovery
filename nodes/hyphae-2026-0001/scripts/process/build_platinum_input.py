#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0001.

Reads raw approved datasets from --data-dir (alias --data-root; default:
$HYPHAE_DATA_DIR, else /data when it holds globalfungi/, else
/workspace/hyphae-data) without modifying them, and writes:
  - nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet
  - nodes/hyphae-2026-0001/data/input/paired_pathogen_genera.parquet
  - nodes/hyphae-2026-0001/data/input/cohort_filtering_summary.parquet
  - nodes/hyphae-2026-0001/data/input/schema.json

Raster covariates (CHELSA v2.1 bio1/bio12, SoilGrids v2.0 phh2o 0-5 cm) are
extracted by scripts/process/extract_rasters.R (R terra, pinned in
hyphae-runtime:v1). Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unicodedata
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

EXACT_DUPLICATE_GENERA = ("Adelolecia", "Echinoascotheca", "Phialophoropsis")
CONFLICTING_HOMONYMS = ("Campanulospora", "Caudospora", "Paranectriella")
TOP5_PATHOGEN_GENERA = (
    "Fusarium",
    "Alternaria",
    "Gibellulopsis",
    "Dactylonectria",
    "Ilyonectria",
)

KEPT_MANIPULATED = ("NO",)
KEPT_SAMPLE_TYPES = ("soil", "topsoil")
KEPT_ENV_TYPES = ("forest", "cropland")
MIN_GENUS_ASSIGNED_READS = 1000
RAREFACTION_DEPTH = 1000
RAREFACTION_SEED = 20260001


def fold_ascii(text: str) -> str:
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode("ascii")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_fungaltraits(ft_path: Path) -> dict[str, Any]:
    # Official FungalTraits v1.2 CSV is CP1252-encoded (some genus names carry diaereses)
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

    # NFKD ASCII folding: exact GENUS match takes precedence; only fold
    # diacritic genera whose ASCII form is absent from FungalTraits (zero collisions).
    ft_clean["GENUS_ASCII"] = ft_clean["GENUS"].map(fold_ascii)
    exact_genera = set(ft_clean["GENUS"])
    diacritic_df = ft_clean[ft_clean["GENUS"] != ft_clean["GENUS_ASCII"]].copy()
    diacritic_no_twin = diacritic_df[~diacritic_df["GENUS_ASCII"].isin(exact_genera)].copy()
    assert diacritic_no_twin["GENUS_ASCII"].nunique() == len(diacritic_no_twin), (
        "Unintended collision among diacritic-only genera!"
    )
    diacritic_map = dict(zip(diacritic_df["GENUS_ASCII"], diacritic_df["GENUS"]))
    fallback_map = dict(zip(diacritic_no_twin["GENUS_ASCII"], diacritic_no_twin["GENUS"]))

    primary_pp_rows = ft_clean[ft_clean["primary_lifestyle"] == "plant_pathogen"]
    broad_pp_rows = ft_clean[
        (ft_clean["primary_lifestyle"] == "plant_pathogen")
        | (ft_clean["Secondary_lifestyle"] == "plant_pathogen")
    ]
    ecm_rows = ft_clean[ft_clean["primary_lifestyle"] == "ectomycorrhizal"]

    sap_lifestyles = sorted(
        {
            str(v)
            for v in ft_clean["primary_lifestyle"].dropna().unique()
            if str(v).endswith("saprotroph")
        }
    )
    sap_rows = ft_clean[ft_clean["primary_lifestyle"].isin(sap_lifestyles)]

    def expand_with_ascii(exact_set: set[str]) -> set[str]:
        return exact_set | {
            asc for asc, canon in fallback_map.items() if canon in exact_set
        }

    primary_pp = expand_with_ascii(set(primary_pp_rows["GENUS"]))
    broad_pp = expand_with_ascii(set(broad_pp_rows["GENUS"]))
    ecm_genera = expand_with_ascii(set(ecm_rows["GENUS"]))
    sap_genera = expand_with_ascii(set(sap_rows["GENUS"]))

    ascii_to_canonical = {g: g for g in ft_clean["GENUS"]}
    for asc, canon in fallback_map.items():
        ascii_to_canonical[asc] = canon

    return {
        "total_rows": total_rows,
        "unique_genera": unique_genera,
        "exact_dups": exact_dups,
        "conflict_dups": conflict_dups,
        "diacritic_count": int(len(diacritic_df)),
        "diacritic_pp_count": int(
            (diacritic_df["primary_lifestyle"] == "plant_pathogen").sum()
        ),
        "diacritic_map": diacritic_map,
        "ascii_to_canonical": ascii_to_canonical,
        "primary_pp": primary_pp,
        "broad_pp": broad_pp,
        "ecm_genera": ecm_genera,
        "sap_genera": sap_genera,
        "sap_lifestyles": sap_lifestyles,
        "n_primary_pp_canonical": int(len(primary_pp_rows)),
        "n_broad_pp_canonical": int(len(broad_pp_rows)),
        "n_ecm_canonical": int(len(ecm_rows)),
        "n_sap_canonical": int(len(sap_rows)),
    }


def resolve_data_root(cli_value: Path | None) -> Path:
    """Resolve raw-data root: CLI > $HYPHAE_DATA_DIR > /data > /workspace/hyphae-data."""
    if cli_value is not None:
        return cli_value
    env_value = os.environ.get("HYPHAE_DATA_DIR")
    if env_value:
        return Path(env_value)
    if (Path("/data") / "globalfungi").is_dir():
        return Path("/data")
    return Path("/workspace/hyphae-data")


def sample_rasters(
    unique_coords: list[tuple[float, float]], data_root: Path
) -> pd.DataFrame:
    """Extract raster covariates via scripts/process/extract_rasters.R (R terra).

    Coordinates are exchanged through temporary CSV files in the system temp
    directory (never inside the raw-data root, which may be read-only).
    """
    r_script = Path(__file__).resolve().parent / "extract_rasters.R"
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("Rscript not found on PATH (required for extract_rasters.R)")
    coords_df = pd.DataFrame(
        {
            "coord_id": np.arange(len(unique_coords), dtype=np.int64),
            "latitude": [lat for lat, _ in unique_coords],
            "longitude": [lon for _, lon in unique_coords],
        }
    )
    with tempfile.TemporaryDirectory(prefix="hyphae_0001_rasters_") as tmp:
        coords_csv = Path(tmp) / "coords.csv"
        out_csv = Path(tmp) / "extracted.csv"
        coords_df.to_csv(coords_csv, index=False, float_format="%.17g")
        print(
            f"Extracting CHELSA bio1/bio12 and SoilGrids pH for {len(unique_coords)} "
            f"unique coordinates with {r_script.name} (R terra)...",
            flush=True,
        )
        subprocess.run(
            [rscript, str(r_script), str(coords_csv), str(out_csv), str(data_root)],
            check=True,
            stdout=sys.stdout,
            stderr=sys.stderr,
        )
        extracted = pd.read_csv(out_csv)
    extracted = extracted.sort_values("coord_id").reset_index(drop=True)
    if len(extracted) != len(coords_df) or not np.array_equal(
        extracted["coord_id"].to_numpy(), coords_df["coord_id"].to_numpy()
    ):
        raise RuntimeError("extract_rasters.R output does not align with input coordinates")
    return pd.DataFrame(
        {
            "latitude": coords_df["latitude"].to_numpy(dtype=np.float64),
            "longitude": coords_df["longitude"].to_numpy(dtype=np.float64),
            "chelsa_bio1_c": extracted["chelsa_bio1_c"].to_numpy(dtype=np.float64),
            "chelsa_bio12_mm": extracted["chelsa_bio12_mm"].to_numpy(dtype=np.float64),
            "soilgrids_ph_0_5cm": extracted["soilgrids_ph_0_5cm"].to_numpy(dtype=np.float64),
        }
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum input for hyphae-2026-0001")
    parser.add_argument(
        "--data-dir",
        "--data-root",
        dest="data_dir",
        type=Path,
        default=None,
        help=(
            "Root directory holding globalfungi/ and fungaltraits/ subdirectories "
            "(default: $HYPHAE_DATA_DIR, else /data if present, else /workspace/hyphae-data)"
        ),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("nodes/hyphae-2026-0001/data/input"),
        help="Output directory for platinum input parquet and schema.json",
    )
    args = parser.parse_args()

    data_root = resolve_data_root(args.data_dir)
    print(f"Data root: {data_root}", flush=True)

    meta_path = data_root / "globalfungi" / "GlobalFungi_6_sample_metadata.txt.gz"
    abund_path = (
        data_root / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"
    )
    ft_path = data_root / "fungaltraits" / "FungalTraits_1.2.csv"
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print("1. Loading official FungalTraits_1.2.csv (CP1252)...", flush=True)
    ft_sha = sha256_file(ft_path)
    ft_info = load_fungaltraits(ft_path)
    primary_pp: set[str] = ft_info["primary_pp"]
    broad_pp: set[str] = ft_info["broad_pp"]
    ecm_genera: set[str] = ft_info["ecm_genera"]
    sap_genera: set[str] = ft_info["sap_genera"]
    sap_lifestyles: list[str] = ft_info["sap_lifestyles"]
    diacritic_map: dict[str, str] = ft_info["diacritic_map"]
    ascii_to_canonical: dict[str, str] = ft_info["ascii_to_canonical"]
    print(
        f"   SHA256={ft_sha}, rows={ft_info['total_rows']}, "
        f"unique_genera={ft_info['unique_genera']}, "
        f"primary_pp={ft_info['n_primary_pp_canonical']}, "
        f"broad_pp={ft_info['n_broad_pp_canonical']}, "
        f"ecm={ft_info['n_ecm_canonical']}, "
        f"saprotroph={ft_info['n_sap_canonical']} ({len(sap_lifestyles)} lifestyles: {sap_lifestyles}), "
        f"diacritic_genera={ft_info['diacritic_count']} "
        f"({ft_info['diacritic_pp_count']} primary PP)",
        flush=True,
    )

    print("2. Loading GlobalFungi 6 metadata...", flush=True)
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)
    n_meta_total = int(len(meta))
    n_papers_total = int(meta["paper_ID"].nunique())

    m1 = meta[meta["manipulated"].isin(KEPT_MANIPULATED)]
    n_unmanip = int(len(m1))
    m2 = m1[m1["sample_type"].isin(KEPT_SAMPLE_TYPES)]
    n_soil = int(len(m2))
    cand = m2[m2["environment_type"].isin(KEPT_ENV_TYPES)].copy()
    n_cand = int(len(cand))
    n_cand_papers = int(cand["paper_ID"].nunique())
    print(
        f"   Metadata total={n_meta_total} ({n_papers_total} papers) -> unmanip={n_unmanip} "
        f"-> soil/topsoil={n_soil} -> forest/cropland={n_cand} ({n_cand_papers} papers)",
        flush=True,
    )

    cand_ids = set(cand["sample_ID"])

    print("3. Streaming GlobalFungi 6 genus abundance table...", flush=True)
    t_stream = time.time()
    genus_reads = defaultdict(int)
    other_reads = defaultdict(int)
    pp_pri_reads = defaultdict(int)
    pp_brd_reads = defaultdict(int)
    ecm_reads = defaultdict(int)
    sap_reads = defaultdict(int)
    caud_reads = defaultdict(int)
    camp_reads = defaultdict(int)
    para_reads = defaultdict(int)
    top5_reads = {g: defaultdict(int) for g in TOP5_PATHOGEN_GENERA}
    n_genera = defaultdict(int)
    n_pp_pri_genera = defaultdict(int)
    n_pp_brd_genera = defaultdict(int)

    repeated_headers = 0
    total_abund_rows = 0
    matched_abund_rows = 0

    with gzip.open(abund_path, "rt", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            total_abund_rows += 1
            if line.startswith("sample_ID\t"):
                repeated_headers += 1
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3:
                continue
            sid, item, val_str = parts
            if sid not in cand_ids:
                continue
            matched_abund_rows += 1
            val = int(val_str)
            if val <= 0:
                continue
            if item == "all_other_fungal_sequences":
                other_reads[sid] += val
            else:
                genus_reads[sid] += val
                n_genera[sid] += 1
                if item in primary_pp:
                    pp_pri_reads[sid] += val
                    n_pp_pri_genera[sid] += 1
                if item in broad_pp:
                    pp_brd_reads[sid] += val
                    n_pp_brd_genera[sid] += 1
                if item in ecm_genera:
                    ecm_reads[sid] += val
                if item in sap_genera:
                    sap_reads[sid] += val
                if item == "Caudospora":
                    caud_reads[sid] += val
                elif item == "Campanulospora":
                    camp_reads[sid] += val
                elif item == "Paranectriella":
                    para_reads[sid] += val
                elif item in top5_reads:
                    top5_reads[item][sid] += val

    print(
        f"   Streamed {total_abund_rows} rows in {time.time() - t_stream:.1f}s, "
        f"skipped {repeated_headers} repeated headers, matched {matched_abund_rows} candidate rows.",
        flush=True,
    )

    cand["genus_assigned_reads"] = cand["sample_ID"].map(genus_reads).fillna(0).astype(np.int64)
    cand["other_fungal_reads"] = cand["sample_ID"].map(other_reads).fillna(0).astype(np.int64)
    cand["total_fungal_reads"] = cand["genus_assigned_reads"] + cand["other_fungal_reads"]
    cand["pp_primary_reads"] = cand["sample_ID"].map(pp_pri_reads).fillna(0).astype(np.int64)
    cand["pp_broad_reads"] = cand["sample_ID"].map(pp_brd_reads).fillna(0).astype(np.int64)
    cand["ecm_reads"] = cand["sample_ID"].map(ecm_reads).fillna(0).astype(np.int64)
    cand["genus_assigned_non_ecm_reads"] = cand["genus_assigned_reads"] - cand["ecm_reads"]
    cand["saprotroph_reads"] = cand["sample_ID"].map(sap_reads).fillna(0).astype(np.int64)
    cand["caudospora_reads"] = cand["sample_ID"].map(caud_reads).fillna(0).astype(np.int64)
    cand["campanulospora_reads"] = cand["sample_ID"].map(camp_reads).fillna(0).astype(np.int64)
    cand["paranectriella_reads"] = cand["sample_ID"].map(para_reads).fillna(0).astype(np.int64)
    for g in TOP5_PATHOGEN_GENERA:
        cand[f"{g.lower()}_reads"] = cand["sample_ID"].map(top5_reads[g]).fillna(0).astype(np.int64)
    cand["n_genera_detected"] = cand["sample_ID"].map(n_genera).fillna(0).astype(np.int64)
    cand["n_pp_primary_genera"] = cand["sample_ID"].map(n_pp_pri_genera).fillna(0).astype(np.int64)
    cand["n_pp_broad_genera"] = cand["sample_ID"].map(n_pp_brd_genera).fillna(0).astype(np.int64)

    qual = cand[cand["genus_assigned_reads"] >= MIN_GENUS_ASSIGNED_READS].copy()
    n_qual_total = int(len(qual))
    n_qual_forest = int((qual["environment_type"] == "forest").sum())
    n_qual_cropland = int((qual["environment_type"] == "cropland").sum())
    n_qual_papers = int(qual["paper_ID"].nunique())
    n_qual_forest_papers = int(qual.loc[qual["environment_type"] == "forest", "paper_ID"].nunique())
    n_qual_cropland_papers = int(
        qual.loc[qual["environment_type"] == "cropland", "paper_ID"].nunique()
    )

    env_by_paper = qual.groupby("paper_ID")["environment_type"].nunique()
    paired_papers = sorted(env_by_paper[env_by_paper == 2].index.tolist())
    paired = (
        qual[qual["paper_ID"].isin(paired_papers)]
        .sort_values(["paper_ID", "environment_type", "sample_ID"])
        .reset_index(drop=True)
    )

    n_paired_studies = len(paired_papers)
    n_paired_samples = int(len(paired))
    n_paired_forest = int((paired["environment_type"] == "forest").sum())
    n_paired_cropland = int((paired["environment_type"] == "cropland").sum())
    print(
        f"   Qualifying (>={MIN_GENUS_ASSIGNED_READS} reads): {n_qual_total} samples "
        f"({n_qual_forest} forest in {n_qual_forest_papers} papers, "
        f"{n_qual_cropland} cropland in {n_qual_cropland_papers} papers; {n_qual_papers} total papers).",
        flush=True,
    )
    print(
        f"   Paired cohort: {n_paired_studies} studies, {n_paired_samples} samples "
        f"({n_paired_forest} forest, {n_paired_cropland} cropland).",
        flush=True,
    )

    paired["pp_primary_share"] = paired["pp_primary_reads"] / paired["genus_assigned_reads"]
    paired["pp_broad_share"] = paired["pp_broad_reads"] / paired["genus_assigned_reads"]
    paired["pp_primary_share_all_fungal"] = (
        paired["pp_primary_reads"] / paired["total_fungal_reads"]
    )
    paired["pp_primary_plus_caudospora_share"] = (
        (paired["pp_primary_reads"] + paired["caudospora_reads"])
        / paired["genus_assigned_reads"]
    )
    paired["pp_primary_genus_prop"] = paired["n_pp_primary_genera"] / paired["n_genera_detected"]
    paired["pp_primary_non_ecm_share"] = np.where(
        paired["genus_assigned_non_ecm_reads"] > 0,
        paired["pp_primary_reads"] / paired["genus_assigned_non_ecm_reads"],
        np.nan,
    )
    paired["pp_to_saprotroph_log_ratio"] = np.log(
        (paired["pp_primary_reads"] + 0.5) / (paired["saprotroph_reads"] + 0.5)
    )

    paired["latitude"] = pd.to_numeric(paired["latitude"], errors="coerce")
    paired["longitude"] = pd.to_numeric(paired["longitude"], errors="coerce")
    paired["gf_ph"] = pd.to_numeric(paired["pH"], errors="coerce")
    paired["paper_year"] = pd.to_numeric(paired["paper_year"], errors="coerce").astype("Int64")

    valid_coords = (
        paired[["latitude", "longitude"]]
        .dropna()
        .drop_duplicates()
        .sort_values(["latitude", "longitude"])
    )
    unique_coords = list(zip(valid_coords["latitude"], valid_coords["longitude"]))
    env_df = sample_rasters(unique_coords, data_root)

    paired = paired.merge(env_df, on=["latitude", "longitude"], how="left")

    paired["coord_cluster_id"] = (
        paired["paper_ID"].astype(str)
        + "__"
        + paired["latitude"].round(2).map(lambda v: f"{v:.2f}" if pd.notna(v) else "NA")
        + "_"
        + paired["longitude"].round(2).map(lambda v: f"{v:.2f}" if pd.notna(v) else "NA")
    )

    print(
        "4. Computing per-genus pathogen breakdown, diacritic audit, and 1,000-read "
        "hypergeometric rarefaction for paired cohort...",
        flush=True,
    )
    t_rare = time.time()
    paired_env_map = dict(zip(paired["sample_ID"], paired["environment_type"]))
    paired_depth_map = dict(zip(paired["sample_ID"], paired["genus_assigned_reads"]))
    track_genera = broad_pp | set(CONFLICTING_HOMONYMS) | set(diacritic_map.keys()) | set(diacritic_map.values())

    g_forest_reads = defaultdict(int)
    g_crop_reads = defaultdict(int)
    g_forest_samples = defaultdict(int)
    g_crop_samples = defaultdict(int)
    g_forest_share_sum = defaultdict(float)
    g_crop_share_sum = defaultdict(float)
    diacritic_hits = defaultdict(lambda: {"gf6_spelling": "", "canonical_ft": "", "reads": 0, "samples": 0})
    sample_genus_counts: dict[str, list[tuple[str, int]]] = defaultdict(list)

    with gzip.open(abund_path, "rt", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            if line.startswith("sample_ID\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3:
                continue
            sid, item, val_str = parts
            if sid not in paired_env_map:
                continue
            val = int(val_str)
            if val <= 0 or item == "all_other_fungal_sequences":
                continue

            sample_genus_counts[sid].append((item, val))

            if item in diacritic_map or item in diacritic_map.values():
                key = fold_ascii(item)
                d = diacritic_hits[key]
                d["gf6_spelling"] = item
                d["canonical_ft"] = ascii_to_canonical.get(item, item)
                d["reads"] += val
                d["samples"] += 1

            if item in track_genera and (item in broad_pp or item in CONFLICTING_HOMONYMS):
                canon = ascii_to_canonical.get(item, item)
                share = val / paired_depth_map[sid]
                if paired_env_map[sid] == "forest":
                    g_forest_reads[canon] += val
                    g_forest_samples[canon] += 1
                    g_forest_share_sum[canon] += share
                else:
                    g_crop_reads[canon] += val
                    g_crop_samples[canon] += 1
                    g_crop_share_sum[canon] += share

    # Deterministic multivariate hypergeometric rarefaction (without replacement)
    # to 1,000 genus-assigned reads per sample in sorted sample_ID / genus order.
    rng = np.random.default_rng(RAREFACTION_SEED)
    rare_gen_richness: dict[str, int] = {}
    rare_pp_richness: dict[str, int] = {}
    rare_pp_share: dict[str, float] = {}
    n_rare_below_depth = 0
    n_rare_depth_mismatch = 0
    for sid in sorted(paired_env_map.keys()):
        items = sorted(sample_genus_counts[sid], key=lambda x: x[0])
        counts = np.array([c for _, c in items], dtype=np.int64)
        is_pp = np.array([g in primary_pp for g, _ in items], dtype=bool)
        total_genus_reads = int(counts.sum())
        if total_genus_reads != int(paired_depth_map[sid]):
            n_rare_depth_mismatch += 1
        if total_genus_reads < RAREFACTION_DEPTH:
            # Samples with < RAREFACTION_DEPTH genus-assigned reads cannot be
            # rarefied without replacement: excluded (NaN) for every rarefied
            # column, and no random numbers are drawn for them.
            n_rare_below_depth += 1
            rare_gen_richness[sid] = np.nan
            rare_pp_richness[sid] = np.nan
            rare_pp_share[sid] = np.nan
            continue
        if total_genus_reads == RAREFACTION_DEPTH:
            drawn = counts
        else:
            drawn = rng.multivariate_hypergeometric(counts, RAREFACTION_DEPTH)
        present = drawn > 0
        rare_gen_richness[sid] = int(present.sum())
        rare_pp_richness[sid] = int((present & is_pp).sum())
        # Primary plant_pathogen read share from the SAME rarefied draw.
        rare_pp_share[sid] = float(drawn[is_pp].sum()) / float(RAREFACTION_DEPTH)

    paired["rarefied_genus_richness_1000"] = (
        paired["sample_ID"].map(rare_gen_richness).astype(np.int64)
    )
    paired["rarefied_pp_primary_richness_1000"] = (
        paired["sample_ID"].map(rare_pp_richness).astype(np.int64)
    )
    if n_rare_below_depth > 0:
        paired["rarefied_genus_richness_1000"] = paired["rarefied_genus_richness_1000"].astype(np.float64)
        paired["rarefied_pp_primary_richness_1000"] = paired[
            "rarefied_pp_primary_richness_1000"
        ].astype(np.float64)
    paired["rarefied_pp_primary_share_1000"] = (
        paired["sample_ID"].map(rare_pp_share).astype(np.float64)
    )
    print(
        f"   Completed pass 4 + hypergeometric rarefaction (depth={RAREFACTION_DEPTH}, "
        f"seed={RAREFACTION_SEED}) in {time.time() - t_rare:.1f}s.",
        flush=True,
    )
    print("   Diacritic-folded genus hits in paired cohort:", dict(diacritic_hits), flush=True)

    keep_cols = [
        "sample_ID",
        "paper_ID",
        "paper_year",
        "paper_doi",
        "continent",
        "country",
        "latitude",
        "longitude",
        "coord_cluster_id",
        "sample_type",
        "environment_type",
        "barcoding_region",
        "sequencing_platform",
        "genus_assigned_reads",
        "other_fungal_reads",
        "total_fungal_reads",
        "pp_primary_reads",
        "pp_broad_reads",
        "ecm_reads",
        "genus_assigned_non_ecm_reads",
        "saprotroph_reads",
        "fusarium_reads",
        "alternaria_reads",
        "gibellulopsis_reads",
        "dactylonectria_reads",
        "ilyonectria_reads",
        "caudospora_reads",
        "campanulospora_reads",
        "paranectriella_reads",
        "n_genera_detected",
        "n_pp_primary_genera",
        "n_pp_broad_genera",
        "rarefied_genus_richness_1000",
        "rarefied_pp_primary_richness_1000",
        "rarefied_pp_primary_share_1000",
        "pp_primary_share",
        "pp_broad_share",
        "pp_primary_share_all_fungal",
        "pp_primary_plus_caudospora_share",
        "pp_primary_non_ecm_share",
        "pp_to_saprotroph_log_ratio",
        "pp_primary_genus_prop",
        "gf_ph",
        "chelsa_bio1_c",
        "chelsa_bio12_mm",
        "soilgrids_ph_0_5cm",
    ]
    out_samples = paired[keep_cols].copy()

    canonical_track = {ascii_to_canonical.get(g, g) for g in (broad_pp | set(CONFLICTING_HOMONYMS))}
    genus_rows = []
    for g in sorted(canonical_track):
        fr = g_forest_reads[g]
        cr = g_crop_reads[g]
        if fr == 0 and cr == 0:
            continue
        if g in CONFLICTING_HOMONYMS:
            guild_cat = "ambiguous_homonym"
        elif g in primary_pp:
            guild_cat = "primary_plant_pathogen"
        else:
            guild_cat = "secondary_plant_pathogen"
        genus_rows.append(
            {
                "genus": g,
                "guild_category": guild_cat,
                "forest_reads": fr,
                "cropland_reads": cr,
                "total_reads": fr + cr,
                "forest_samples_detected": g_forest_samples[g],
                "cropland_samples_detected": g_crop_samples[g],
                "forest_mean_share": g_forest_share_sum[g] / n_paired_forest,
                "cropland_mean_share": g_crop_share_sum[g] / n_paired_cropland,
            }
        )
    out_genera = (
        pd.DataFrame(genus_rows)
        .sort_values(["total_reads", "genus"], ascending=[False, True])
        .reset_index(drop=True)
    )

    diacritic_note = "; ".join(
        f"{v['gf6_spelling']}->{v['canonical_ft']}({v['samples']} samples,{v['reads']} reads)"
        for _, v in sorted(diacritic_hits.items())
    ) or "none"

    summary_rows = [
        {"stage": "gf6_metadata_total", "samples": n_meta_total, "studies": n_papers_total, "note": "All rows in GlobalFungi_6_sample_metadata.txt.gz"},
        {"stage": "unmanipulated_NO", "samples": n_unmanip, "studies": int(m1["paper_ID"].nunique()), "note": "Kept manipulated == NO; excluded YES"},
        {"stage": "soil_or_topsoil", "samples": n_soil, "studies": int(m2["paper_ID"].nunique()), "note": f"Kept sample_type in {{soil, topsoil}}; excluded {int(m1['sample_type'].nunique() - m2['sample_type'].nunique())} other types"},
        {"stage": "forest_or_cropland", "samples": n_cand, "studies": n_cand_papers, "note": f"Kept environment_type in {{forest, cropland}}; excluded {int(m2['environment_type'].nunique() - cand['environment_type'].nunique())} other types"},
        {"stage": "qualifying_unpaired_all", "samples": n_qual_total, "studies": n_qual_papers, "note": f"genus_assigned_reads >= {MIN_GENUS_ASSIGNED_READS} (excluding all_other_fungal_sequences)"},
        {"stage": "qualifying_unpaired_forest", "samples": n_qual_forest, "studies": n_qual_forest_papers, "note": "All qualifying forest samples"},
        {"stage": "qualifying_unpaired_cropland", "samples": n_qual_cropland, "studies": n_qual_cropland_papers, "note": "All qualifying cropland samples"},
        {"stage": "paired_cohort_all", "samples": n_paired_samples, "studies": n_paired_studies, "note": "Studies with >=1 qualifying forest AND >=1 qualifying cropland sample"},
        {"stage": "paired_cohort_forest", "samples": n_paired_forest, "studies": n_paired_studies, "note": "Forest samples in paired studies"},
        {"stage": "paired_cohort_cropland", "samples": n_paired_cropland, "studies": n_paired_studies, "note": "Cropland samples in paired studies"},
        {"stage": "abund_repeated_headers_skipped", "samples": repeated_headers, "studies": 0, "note": "Repeated header lines skipped in GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"},
        {"stage": "diacritic_folded_matches", "samples": sum(v["samples"] for v in diacritic_hits.values()), "studies": len(diacritic_hits), "note": diacritic_note},
        {"stage": "saprotroph_primary_lifestyles", "samples": ft_info["n_sap_canonical"], "studies": len(sap_lifestyles), "note": ",".join(sap_lifestyles)},
    ]
    out_summary = pd.DataFrame(summary_rows)

    samples_parquet = args.out_dir / "paired_forest_cropland_samples.parquet"
    genera_parquet = args.out_dir / "paired_pathogen_genera.parquet"
    summary_parquet = args.out_dir / "cohort_filtering_summary.parquet"

    out_samples.to_parquet(samples_parquet, index=False)
    out_genera.to_parquet(genera_parquet, index=False)
    out_summary.to_parquet(summary_parquet, index=False)

    units_map = {
        "sample_ID": "id",
        "paper_ID": "id",
        "paper_year": "year",
        "paper_doi": "doi",
        "continent": "category",
        "country": "category",
        "latitude": "degrees_north",
        "longitude": "degrees_east",
        "coord_cluster_id": "id",
        "sample_type": "category",
        "environment_type": "category",
        "barcoding_region": "category",
        "sequencing_platform": "category",
        "genus_assigned_reads": "reads",
        "other_fungal_reads": "reads",
        "total_fungal_reads": "reads",
        "pp_primary_reads": "reads",
        "pp_broad_reads": "reads",
        "ecm_reads": "reads",
        "genus_assigned_non_ecm_reads": "reads",
        "saprotroph_reads": "reads",
        "fusarium_reads": "reads",
        "alternaria_reads": "reads",
        "gibellulopsis_reads": "reads",
        "dactylonectria_reads": "reads",
        "ilyonectria_reads": "reads",
        "caudospora_reads": "reads",
        "campanulospora_reads": "reads",
        "paranectriella_reads": "reads",
        "n_genera_detected": "genera",
        "n_pp_primary_genera": "genera",
        "n_pp_broad_genera": "genera",
        "rarefied_genus_richness_1000": "genera",
        "rarefied_pp_primary_richness_1000": "genera",
        "rarefied_pp_primary_share_1000": "proportion",
        "pp_primary_share": "proportion",
        "pp_broad_share": "proportion",
        "pp_primary_share_all_fungal": "proportion",
        "pp_primary_plus_caudospora_share": "proportion",
        "pp_primary_non_ecm_share": "proportion",
        "pp_to_saprotroph_log_ratio": "log_ratio",
        "pp_primary_genus_prop": "proportion",
        "gf_ph": "pH",
        "chelsa_bio1_c": "degC",
        "chelsa_bio12_mm": "mm/yr",
        "soilgrids_ph_0_5cm": "pH",
    }

    columns_schema = []
    n_rows = int(len(out_samples))
    for col in out_samples.columns:
        miss = int(out_samples[col].isna().sum())
        columns_schema.append(
            {
                "name": col,
                "type": str(out_samples[col].dtype),
                "units": units_map[col],
                "missing_count": miss,
                "missing_fraction": round(miss / n_rows, 6) if n_rows > 0 else 0.0,
            }
        )

    schema_payload = {
        "table": "paired_forest_cropland_samples.parquet",
        "row_count": n_rows,
        "columns": columns_schema,
        "companion_tables": [
            {"file": "paired_pathogen_genera.parquet", "row_count": int(len(out_genera))},
            {"file": "cohort_filtering_summary.parquet", "row_count": int(len(out_summary))},
        ],
        "source_note": (
            "Generated by scripts/process/build_platinum_input.py from GlobalFungi 6 "
            "(GlobalFungi_6_sample_metadata.txt.gz + GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz), "
            f"official FungalTraits_1.2.csv (CP1252, sha256={ft_sha}, NFKD ASCII folding for {len(diacritic_map)} diacritic genera; "
            f"ECM primary_lifestyle=='ectomycorrhizal' [{ft_info['n_ecm_canonical']} genera]; "
            f"saprotroph primary_lifestyle in {sap_lifestyles} [{ft_info['n_sap_canonical']} genera]), "
            "CHELSA v2.1 (bio1, bio12 1981-2010 COGs), SoilGrids v2.0 (phh2o_0-5cm_mean.vrt), "
            f"and deterministic hypergeometric rarefaction to {RAREFACTION_DEPTH} reads (seed={RAREFACTION_SEED}; "
            f"rarefied_pp_primary_share_1000 = rarefied primary plant_pathogen reads / {RAREFACTION_DEPTH} "
            f"from the same draw as rarefied_pp_primary_richness_1000; samples with < {RAREFACTION_DEPTH} "
            f"genus-assigned reads are NaN in all rarefied columns: {n_rare_below_depth} such samples)."
        ),
    }

    schema_path = args.out_dir / "schema.json"
    schema_path.write_text(json.dumps(schema_payload, indent=2) + "\n", encoding="utf-8")

    print("\n=== SANITY CHECKS ===")
    print("bio1 (°C) min/median/max/missing:",
          round(float(out_samples["chelsa_bio1_c"].min()), 2),
          round(float(out_samples["chelsa_bio1_c"].median()), 2),
          round(float(out_samples["chelsa_bio1_c"].max()), 2),
          int(out_samples["chelsa_bio1_c"].isna().sum()))
    print("bio12 (mm/yr) min/median/max/missing:",
          round(float(out_samples["chelsa_bio12_mm"].min()), 2),
          round(float(out_samples["chelsa_bio12_mm"].median()), 2),
          round(float(out_samples["chelsa_bio12_mm"].max()), 2),
          int(out_samples["chelsa_bio12_mm"].isna().sum()))
    print("soilgrids pH min/median/max/missing:",
          round(float(out_samples["soilgrids_ph_0_5cm"].min()), 2),
          round(float(out_samples["soilgrids_ph_0_5cm"].median()), 2),
          round(float(out_samples["soilgrids_ph_0_5cm"].max()), 2),
          int(out_samples["soilgrids_ph_0_5cm"].isna().sum()))
    print("zero non-ECM reads samples:", int((out_samples["genus_assigned_non_ecm_reads"] == 0).sum()),
          "median ECM share forest:", round(float((out_samples.loc[out_samples["environment_type"] == "forest", "ecm_reads"] / out_samples.loc[out_samples["environment_type"] == "forest", "genus_assigned_reads"]).median()), 4),
          "cropland:", round(float((out_samples.loc[out_samples["environment_type"] == "cropland", "ecm_reads"] / out_samples.loc[out_samples["environment_type"] == "cropland", "genus_assigned_reads"]).median()), 4))
    print("rarefied pp richness (1000 reads) median forest/cropland:",
          float(out_samples.loc[out_samples["environment_type"] == "forest", "rarefied_pp_primary_richness_1000"].median()),
          float(out_samples.loc[out_samples["environment_type"] == "cropland", "rarefied_pp_primary_richness_1000"].median()))
    print("rarefaction: samples below depth (NaN):", n_rare_below_depth,
          "samples whose genus-count sum != genus_assigned_reads:", n_rare_depth_mismatch)
    print("Caudospora nonzero samples in paired cohort:",
          int((out_samples["caudospora_reads"] > 0).sum()),
          "total reads:", int(out_samples["caudospora_reads"].sum()))
    print("Wrote:", samples_parquet, genera_parquet, summary_parquet, schema_path)


if __name__ == "__main__":
    main()
