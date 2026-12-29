#!/usr/bin/env python3
"""Build platinum input tables for Hyphae Node hyphae-2026-0003.

Within-study forest-soil pH gradient vs ectomycorrhizal:saprotroph (ECM:sap)
log-ratio in GlobalFungi v6 (combined ITS1+ITS2 genus abundance table).

Reads raw approved datasets from --data-dir without modifying them, and writes:
  - nodes/hyphae-2026-0003/data/input/forest_soil_ph_samples.parquet
  - nodes/hyphae-2026-0003/data/input/threshold_sensitivity_samples_min200.parquet
  - nodes/hyphae-2026-0003/data/input/cohort_filtering_summary.parquet
  - nodes/hyphae-2026-0003/data/input/schema.json

Optional --taxonomic-remap-file reads a versioned JSON defining verified
taxonomic-segregate sensitivity scenarios (S1: Mortierellaceae -> soil_saprotroph;
S2: symmetric S1 + Penicillago -> unspecified_saprotroph + Inocybe/Cortinarius
segregates -> ectomycorrhizal) while keeping the primary FungalTraits 1.2
definition strictly unchanged.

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
    raise SystemExit("ERROR: data directory not found; pass --data-dir, set HYPHAE_DATA_DIR, or mount the datasets at /data.")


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

    pri_col = ft_clean["primary_lifestyle"].fillna("").astype(str)
    sap_lifestyles = sorted({v for v in pri_col.unique() if v.endswith("_saprotroph")})

    ecm_mask = (~is_homonym) & (pri_col == "ectomycorrhizal")
    sap_mask = (~is_homonym) & (pri_col.isin(sap_lifestyles))

    ecm_genera = set(ft_clean.loc[ecm_mask, "GENUS"])
    sap_genera = set(ft_clean.loc[sap_mask, "GENUS"])
    assert len(ecm_genera & sap_genera) == 0

    sap_by_lifestyle = {
        ls: sorted(ft_clean.loc[(~is_homonym) & (pri_col == ls), "GENUS"].tolist())
        for ls in sap_lifestyles
    }
    genus_to_sap_lifestyle = {g: ls for ls, gl in sap_by_lifestyle.items() for g in gl}
    ft_valid_genera = exact_genera - set(CONFLICTING_HOMONYMS)

    # Verify reference genera lifestyles directly from FungalTraits 1.2
    ref_lifestyles = {}
    for ref_g in ("Mortierella", "Penicillium", "Inocybe", "Cortinarius"):
        sub = ft_clean[ft_clean["GENUS"] == ref_g]
        ref_lifestyles[ref_g] = str(sub["primary_lifestyle"].iloc[0]) if len(sub) > 0 else "absent"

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
        "sap_lifestyle_genus_counts": {ls: len(gl) for ls, gl in sap_by_lifestyle.items()},
        "genus_to_sap_lifestyle": genus_to_sap_lifestyle,
        "n_ecm_genera": len(ecm_genera),
        "n_sap_genera": len(sap_genera),
        "reference_lifestyles": ref_lifestyles,
    }


def load_taxonomic_remap(remap_path: Path | None, ft_info: dict[str, Any]) -> dict[str, Any]:
    if remap_path is None or not remap_path.is_file():
        return {"enabled": False, "path": str(remap_path) if remap_path else "", "status": "not_provided"}
    obj = json.loads(remap_path.read_text(encoding="utf-8"))
    ref_ls = ft_info["reference_lifestyles"]
    pen_is_sap = ref_ls["Penicillium"].endswith("_saprotroph")
    mort_is_sap = ref_ls["Mortierella"].endswith("_saprotroph")
    assert mort_is_sap, f"Expected Mortierella to be *_saprotroph, got {ref_ls['Mortierella']}"

    sc = obj["scenarios"]
    s1_sap = sorted(g for g in sc["s1_mortierellaceae_only"]["saprotroph_additions"]["genera"] if g not in ft_info["ft_valid_genera"])
    s2_sap_raw = sc["s2_symmetric"]["saprotroph_additions"]["genera"]
    s2_sap = sorted(
        g for g in s2_sap_raw
        if g not in ft_info["ft_valid_genera"] and (g != "Penicillago" or pen_is_sap)
    )
    s2_ecm = sorted(g for g in sc["s2_symmetric"]["ecm_additions"]["genera"] if g not in ft_info["ft_valid_genera"])
    assert len(set(s2_sap) & set(s2_ecm)) == 0, "S2 sap and ECM additions must be disjoint"

    return {
        "enabled": True,
        "path": str(remap_path),
        "sha256": sha256_file(remap_path),
        "status": str(obj.get("status", "verified")),
        "source_document": str(obj.get("source_document", "")),
        "excluded_genera_explicitly": obj.get("excluded_genera_explicitly", []),
        "reference_lifestyles_verified_from_ft12": ref_ls,
        "penicillago_included_in_s2": pen_is_sap,
        "s1_sap_genera": s1_sap,
        "s1_sap_set": set(s1_sap),
        "s1_dois": sc["s1_mortierellaceae_only"]["saprotroph_additions"]["dois"],
        "s2_sap_genera": s2_sap,
        "s2_sap_set": set(s2_sap),
        "s2_ecm_genera": s2_ecm,
        "s2_ecm_set": set(s2_ecm),
        "s2_sap_dois": sc["s2_symmetric"]["saprotroph_additions"]["dois"],
        "s2_ecm_dois": sc["s2_symmetric"]["ecm_additions"]["dois"],
    }


def scan_abundance_long(
    path: Path,
    target_ids: set[str],
    ft_info: dict[str, Any],
    remap_info: dict[str, Any],
) -> dict[str, Any]:
    exact_genera = ft_info["exact_genera"]
    diacritic_map = ft_info["diacritic_map"]
    ecm_genera = ft_info["ecm_genera"]
    sap_genera = ft_info["sap_genera"]
    ft_valid_genera = ft_info["ft_valid_genera"]
    genus_to_sap_ls = ft_info["genus_to_sap_lifestyle"]

    s1_sap_set = remap_info.get("s1_sap_set", set())
    s2_sap_set = remap_info.get("s2_sap_set", set())
    s2_ecm_set = remap_info.get("s2_ecm_set", set())

    headers_skipped = 0
    total_reads: dict[str, int] = defaultdict(int)
    genus_reads: dict[str, int] = defaultdict(int)
    ecm_reads: dict[str, int] = defaultdict(int)
    sap_reads: dict[str, int] = defaultdict(int)
    s1_add_sap: dict[str, int] = defaultdict(int)
    s2_add_sap: dict[str, int] = defaultdict(int)
    s2_add_ecm: dict[str, int] = defaultdict(int)
    per_sample_s1_sap_g: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    per_sample_s2_sap_g: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    per_sample_s2_ecm_g: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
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
                per_sample_sap_ls[sid][genus_to_sap_ls[canon]] += val
            if canon in s1_sap_set:
                s1_add_sap[sid] += val
                per_sample_s1_sap_g[sid][canon] += val
            if canon in s2_sap_set:
                s2_add_sap[sid] += val
                per_sample_s2_sap_g[sid][canon] += val
            if canon in s2_ecm_set:
                s2_add_ecm[sid] += val
                per_sample_s2_ecm_g[sid][canon] += val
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
        "s1_add_sap": dict(s1_add_sap),
        "s2_add_sap": dict(s2_add_sap),
        "s2_add_ecm": dict(s2_add_ecm),
        "per_sample_s1_sap_g": {k: dict(v) for k, v in per_sample_s1_sap_g.items()},
        "per_sample_s2_sap_g": {k: dict(v) for k, v in per_sample_s2_sap_g.items()},
        "per_sample_s2_ecm_g": {k: dict(v) for k, v in per_sample_s2_ecm_g.items()},
        "ft_matched_reads": dict(ft_matched_reads),
        "incertae_reads": dict(incertae_reads),
        "per_sample_unmatched": {k: dict(v) for k, v in per_sample_unmatched.items()},
        "per_sample_sap_ls": {k: dict(v) for k, v in per_sample_sap_ls.items()},
        "per_sample_genera_matched": per_sample_genera_matched,
        "per_sample_genera_unmatched": per_sample_genera_unmatched,
        "diacritic_hits": sorted(diacritic_hits),
        "homonym_reads": dict(homonym_reads),
    }


def extract_chelsa_climate(coords_df: pd.DataFrame, script_path: Path, data_dir: Path) -> pd.DataFrame:
    with tempfile.TemporaryDirectory(prefix="ha3_chelsa_") as tmp:
        c_in = Path(tmp) / "coords.csv"
        c_out = Path(tmp) / "chelsa.csv"
        coords_df[["coord_id", "latitude", "longitude"]].to_csv(c_in, index=False)
        res = subprocess.run(["Rscript", str(script_path), str(c_in), str(c_out), str(data_dir)], capture_output=True, text=True, check=True)
        if res.stdout:
            print(res.stdout.strip())
        return pd.read_csv(c_out)


def clean_ph_method(val: Any) -> str:
    if pd.isna(val):
        return "NA"
    s = str(val).strip()
    return "NA" if (s == "" or s.upper() == "NA") else s


def write_parquet_deterministic(df: pd.DataFrame, path: Path) -> None:
    df.to_parquet(path, index=False, engine="pyarrow", compression="snappy")


def describe_columns(df: pd.DataFrame) -> list[dict[str, Any]]:
    fixed_units = {
        "sample_ID": "id", "paper_ID": "id", "paper_doi": "doi", "paper_year": "year",
        "year_of_sampling_from": "year", "year_of_sampling_to": "year", "pH": "pH",
        "pH_method": "category", "pH_method_clean": "category",
        "latitude": "degrees_north", "longitude": "degrees_east",
        "coord_exact": "id", "coord_001": "id", "continent": "category", "country": "category",
        "sample_type": "category", "environment_type": "category", "manipulated": "category",
        "dominant_plant_species": "text", "sample_depth": "text",
        "barcoding_region": "category", "sequencing_platform": "category", "PCR_primers": "category",
        "chelsa_bio1_c": "degrees_celsius", "chelsa_bio12_mm": "millimeters_per_year",
        "ecm_sap_log_ratio": "log_ratio", "s1_ecm_sap_log_ratio": "log_ratio", "s2_ecm_sap_log_ratio": "log_ratio",
        "ecm_share": "proportion", "saprotroph_share": "proportion",
        "ecm_share_ft_matched": "proportion", "saprotroph_share_ft_matched": "proportion",
        "ft_unmatched_share": "proportion", "incertae_sedis_share": "proportion",
        "pass_primary_coord_rule": "boolean", "study_n_samples": "samples",
        "study_n_coords_exact": "coordinates", "study_ph_range": "pH",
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
        out.append({"name": col, "type": str(df[col].dtype), "units": units, "missing_count": miss, "missing_fraction": round(miss / n_rows, 6) if n_rows > 0 else 0.0})
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Build platinum inputs for hyphae-2026-0003")
    parser.add_argument("--data-dir", "--data-root", dest="data_dir", default=None)
    parser.add_argument("--node-dir", default="nodes/hyphae-2026-0003")
    parser.add_argument(
        "--taxonomic-remap-file",
        default="nodes/hyphae-2026-0003/data/input/taxonomic_remap_scenarios.json",
        help="Path to versioned JSON defining verified taxonomic remap sensitivity scenarios S1 and S2.",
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

    raw_files = {
        label: {"path": str(p), "bytes": int(p.stat().st_size), "sha256": sha256_file(p)}
        for label, p in [
            ("GlobalFungi_6_sample_metadata.txt.gz", meta_path),
            ("GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz", comb_path),
            ("FungalTraits_1.2.csv", ft_path),
            ("CHELSA_bio1_1981-2010_V.2.1.tif", bio1_path),
            ("CHELSA_bio12_1981-2010_V.2.1.tif", bio12_path),
        ]
    }

    ft_info = load_fungaltraits(ft_path)
    remap_path = Path(args.taxonomic_remap_file) if args.taxonomic_remap_file else None
    remap_info = load_taxonomic_remap(remap_path, ft_info)
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)

    stages: list[dict[str, Any]] = []
    def log_stage(order: int, stage: str, df_cur: pd.DataFrame, prev_n: int, reason: str) -> int:
        n_s, n_p = int(len(df_cur)), int(df_cur["paper_ID"].nunique())
        stages.append({"stage_order": order, "stage": stage, "n_samples": n_s, "n_studies": n_p, "n_excluded_samples": int(prev_n - n_s), "reason": reason})
        return n_s

    prev = log_stage(0, "raw_globalfungi_v6_metadata", meta, len(meta), "All GlobalFungi v6 metadata rows")
    df = meta[meta["manipulated"].isin(KEPT_MANIPULATED)].copy()
    prev = log_stage(1, "unmanipulated_only", df, prev, "Keep manipulated == NO")
    df = df[df["environment_type"].isin(KEPT_ENV_TYPES)].copy()
    prev = log_stage(2, "forest_environment", df, prev, "Keep environment_type == forest")
    df = df[df["sample_type"].isin(KEPT_SAMPLE_TYPES)].copy()
    prev = log_stage(3, "soil_or_topsoil", df, prev, "Keep sample_type in {soil, topsoil}")

    df["lat_num"] = pd.to_numeric(df["latitude"], errors="coerce")
    df["lon_num"] = pd.to_numeric(df["longitude"], errors="coerce")
    df = df[np.isfinite(df["lat_num"]) & np.isfinite(df["lon_num"])].copy()
    prev = log_stage(4, "valid_coordinates", df, prev, "Require finite numeric latitude and longitude")

    raw_ph_nonnull = int(df["pH"].notna().sum())
    df["ph_num"] = pd.to_numeric(df["pH"].astype(str).str.strip(), errors="coerce")
    ph_non_numeric_dropped = int(raw_ph_nonnull - np.isfinite(df["ph_num"]).sum())
    df = df[np.isfinite(df["ph_num"])].copy()
    prev = log_stage(5, "valid_study_measured_ph", df, prev, "Require finite numeric study-measured GitHub pH field")

    ab = scan_abundance_long(comb_path, set(df["sample_ID"]), ft_info, remap_info)

    ids_200 = {s for s, g in ab["genus_reads"].items() if g >= MIN_SENSITIVITY_READS}
    df_200 = df[df["sample_ID"].isin(ids_200)].copy()
    prev = log_stage(6, "min_200_genus_assigned_reads", df_200, prev, "Require >=200 genus-assigned reads in combined ITS1+ITS2 table")

    df_200["coord_exact"] = [f"{lat:.10g}_{lon:.10g}" for lat, lon in zip(df_200["lat_num"], df_200["lon_num"])]
    df_200["coord_001"] = [f"{lat:.2f}_{lon:.2f}" for lat, lon in zip(df_200["lat_num"], df_200["lon_num"])]
    assert int(df_200[["lat_num", "lon_num"]].drop_duplicates().shape[0]) == int(df_200["coord_exact"].nunique())

    uniq_coords = (
        df_200[["coord_exact", "lat_num", "lon_num"]].drop_duplicates(subset=["coord_exact"])
        .rename(columns={"coord_exact": "coord_id", "lat_num": "latitude", "lon_num": "longitude"})
        .sort_values("coord_id").reset_index(drop=True)
    )
    chelsa_df = extract_chelsa_climate(uniq_coords, chelsa_script, data_dir)
    chelsa_map_bio1 = dict(zip(chelsa_df["coord_id"], pd.to_numeric(chelsa_df["chelsa_bio1_c"], errors="coerce")))
    chelsa_map_bio12 = dict(zip(chelsa_df["coord_id"], pd.to_numeric(chelsa_df["chelsa_bio12_mm"], errors="coerce")))

    df_200 = df_200.sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    rows_200: list[dict[str, Any]] = []
    for rec in df_200.itertuples(index=False):
        sid = rec.sample_ID
        g = int(ab["genus_reads"][sid])
        t = int(ab["total_reads"][sid])
        e = int(ab["ecm_reads"].get(sid, 0))
        s = int(ab["sap_reads"].get(sid, 0))
        s1_as = int(ab["s1_add_sap"].get(sid, 0))
        s2_as = int(ab["s2_add_sap"].get(sid, 0))
        s2_ae = int(ab["s2_add_ecm"].get(sid, 0))
        s1_s = s + s1_as
        s2_s = s + s2_as
        s2_e = e + s2_ae
        ftm = int(ab["ft_matched_reads"].get(sid, 0))
        ftu = int(g - ftm)
        inc = int(ab["incertae_reads"].get(sid, 0))
        assert e + s <= g and e + s1_s <= g and s2_e + s2_s <= g
        yr_from = int(rec.year_of_sampling_from) if not pd.isna(rec.year_of_sampling_from) else -1
        yr_to = int(rec.year_of_sampling_to) if not pd.isna(rec.year_of_sampling_to) else -1
        rows_200.append({
            "sample_ID": sid, "paper_ID": str(rec.paper_ID),
            "paper_doi": "" if pd.isna(rec.paper_doi) else str(rec.paper_doi),
            "paper_year": int(rec.paper_year) if not pd.isna(rec.paper_year) else -1,
            "year_of_sampling_from": yr_from, "year_of_sampling_to": yr_to,
            "pH": float(rec.ph_num),
            "pH_method": "" if pd.isna(rec.pH_method) else str(rec.pH_method),
            "pH_method_clean": clean_ph_method(rec.pH_method),
            "latitude": float(rec.lat_num), "longitude": float(rec.lon_num),
            "coord_exact": rec.coord_exact, "coord_001": rec.coord_001,
            "continent": "" if pd.isna(rec.continent) else str(rec.continent),
            "country": "" if pd.isna(rec.country) else str(rec.country),
            "sample_type": str(rec.sample_type), "environment_type": str(rec.environment_type),
            "manipulated": str(rec.manipulated),
            "dominant_plant_species": "" if pd.isna(rec.dominant_plant_species) else str(rec.dominant_plant_species),
            "sample_depth": "" if pd.isna(rec.sample_depth) else str(rec.sample_depth),
            "barcoding_region": "" if pd.isna(rec.barcoding_region) else str(rec.barcoding_region),
            "sequencing_platform": "" if pd.isna(rec.sequencing_platform) else str(rec.sequencing_platform),
            "PCR_primers": "" if pd.isna(rec.PCR_primers) else str(rec.PCR_primers),
            "chelsa_bio1_c": float(chelsa_map_bio1.get(rec.coord_exact, np.nan)),
            "chelsa_bio12_mm": float(chelsa_map_bio12.get(rec.coord_exact, np.nan)),
            "total_reads": t, "genus_assigned_reads": g, "ecm_reads": e, "saprotroph_reads": s,
            "s1_added_sap_reads": s1_as, "s1_saprotroph_reads": s1_s,
            "s2_added_sap_reads": s2_as, "s2_added_ecm_reads": s2_ae, "s2_saprotroph_reads": s2_s, "s2_ecm_reads": s2_e,
            "ft_matched_reads": ftm, "ft_unmatched_reads": ftu, "incertae_sedis_reads": inc,
            "ecm_sap_log_ratio": float(np.log((e + PSEUDOCOUNT) / (s + PSEUDOCOUNT))),
            "s1_ecm_sap_log_ratio": float(np.log((e + PSEUDOCOUNT) / (s1_s + PSEUDOCOUNT))),
            "s2_ecm_sap_log_ratio": float(np.log((s2_e + PSEUDOCOUNT) / (s2_s + PSEUDOCOUNT))),
            "ecm_share": float(e / g), "saprotroph_share": float(s / g),
            "ecm_share_ft_matched": float(e / ftm) if ftm > 0 else float("nan"),
            "saprotroph_share_ft_matched": float(s / ftm) if ftm > 0 else float("nan"),
            "ft_unmatched_share": float(ftu / g), "incertae_sedis_share": float(inc / g),
        })
    sens_200_df = pd.DataFrame(rows_200)

    df_1000 = sens_200_df[sens_200_df["genus_assigned_reads"] >= MIN_GENUS_ASSIGNED_READS].copy()
    prev = log_stage(7, "min_1000_genus_assigned_reads", df_1000, prev, "Require >=1,000 genus-assigned reads")

    st_stats = df_1000.groupby("paper_ID", sort=True).agg(
        study_n_samples=("sample_ID", "size"), study_n_coords_exact=("coord_exact", "nunique"),
        ph_min=("pH", "min"), ph_max=("pH", "max"),
    ).reset_index()
    st_stats["study_ph_range"] = st_stats["ph_max"] - st_stats["ph_min"]
    kept_studies = st_stats[(st_stats["study_n_samples"] >= MIN_STUDY_SAMPLES) & (st_stats["study_ph_range"] >= MIN_STUDY_PH_RANGE - 1e-12)].copy()
    kept_studies["pass_primary_coord_rule"] = kept_studies["study_n_coords_exact"] >= MIN_STUDY_COORDS_PRIMARY

    df_80 = df_1000.merge(kept_studies[["paper_ID", "study_n_samples", "study_n_coords_exact", "study_ph_range", "pass_primary_coord_rule"]], on="paper_ID", how="inner").sort_values(["paper_ID", "sample_ID"]).reset_index(drop=True)
    prev = log_stage(8, "study_inclusion_n10_phrange15", df_80, prev, "Keep studies with n>=10 and pH range >=1.5")

    df_67 = df_80[df_80["pass_primary_coord_rule"]].copy()
    log_stage(9, "primary_coord_rule_ge5_coords", df_67, prev, "Keep studies with >=5 distinct exact coords")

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
            r_ecm[i], r_sap[i] = d[0], d[1]
        df_80[f"rare1000_ecm_d{k}"] = r_ecm
        df_80[f"rare1000_sap_d{k}"] = r_sap

    def summarize_ft_cohort(sub: pd.DataFrame) -> dict[str, Any]:
        sids = sub["sample_ID"].tolist()
        unm_counts: dict[str, int] = defaultdict(int)
        s1_g_counts: dict[str, int] = defaultdict(int)
        s2_sap_g_counts: dict[str, int] = defaultdict(int)
        s2_ecm_g_counts: dict[str, int] = defaultdict(int)
        sap_ls_reads: dict[str, int] = {ls: 0 for ls in ft_info["sap_lifestyles"]}
        matched_g, unmatched_g = set(), set()
        for sid in sids:
            for g, v in ab["per_sample_unmatched"].get(sid, {}).items(): unm_counts[g] += v
            for g, v in ab["per_sample_s1_sap_g"].get(sid, {}).items(): s1_g_counts[g] += v
            for g, v in ab["per_sample_s2_sap_g"].get(sid, {}).items(): s2_sap_g_counts[g] += v
            for g, v in ab["per_sample_s2_ecm_g"].get(sid, {}).items(): s2_ecm_g_counts[g] += v
            for ls, v in ab["per_sample_sap_ls"].get(sid, {}).items(): sap_ls_reads[ls] += v
            matched_g.update(ab["per_sample_genera_matched"].get(sid, set()))
            unmatched_g.update(ab["per_sample_genera_unmatched"].get(sid, set()))
        tot_g = int(sub["genus_assigned_reads"].sum())
        tot_ftm = int(sub["ft_matched_reads"].sum())
        tot_ftu = int(sub["ft_unmatched_reads"].sum())
        tot_inc = int(sub["incertae_sedis_reads"].sum())
        tot_sap = int(sub["saprotroph_reads"].sum())
        tot_ecm = int(sub["ecm_reads"].sum())
        s1_tot = int(sub["s1_added_sap_reads"].sum())
        s2_sap_tot = int(sub["s2_added_sap_reads"].sum())
        s2_ecm_tot = int(sub["s2_added_ecm_reads"].sum())
        n_obs_g = len(matched_g) + len(unmatched_g)
        inc_genera = sorted([g for g in (matched_g | unmatched_g) if INCERTAE_SEDIS_TOKEN in g.lower()])
        top_unm = sorted(unm_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:TOP_K_UNMATCHED]
        return {
            "n_samples": int(len(sub)), "n_studies": int(sub["paper_ID"].nunique()),
            "total_genus_assigned_reads": tot_g, "baseline_sap_reads": tot_sap, "baseline_ecm_reads": tot_ecm,
            "ft_matched_reads": tot_ftm, "ft_unmatched_reads": tot_ftu,
            "ft_matched_read_fraction": round(tot_ftm / tot_g, 6) if tot_g > 0 else 0.0,
            "ft_unmatched_read_fraction": round(tot_ftu / tot_g, 6) if tot_g > 0 else 0.0,
            "incertae_sedis_reads": tot_inc,
            "incertae_sedis_read_fraction": round(tot_inc / tot_g, 6) if tot_g > 0 else 0.0,
            "n_observed_genera": int(n_obs_g), "n_matched_genera": int(len(matched_g)), "n_unmatched_genera": int(len(unmatched_g)),
            "genus_match_rate": round(len(matched_g) / n_obs_g, 6) if n_obs_g > 0 else 0.0,
            "n_incertae_sedis_labels": int(len(inc_genera)),
            "top_unmatched_genera": [{"genus": g, "reads": int(v), "share_of_genus_assigned": round(v / tot_g, 6)} for g, v in top_unm],
            "saprotroph_lifestyle_reads": sap_ls_reads,
            "s1_summary": {
                "sap_reads_added": s1_tot,
                "pct_of_baseline_sap": round(100.0 * s1_tot / tot_sap, 4) if tot_sap > 0 else 0.0,
                "samples_affected": int((sub["s1_added_sap_reads"] > 0).sum()),
                "median_rel_sap_increase_pct": round(100.0 * float((sub["s1_added_sap_reads"] / sub["saprotroph_reads"]).median()), 4),
                "median_outcome_shift_all": float((sub["s1_ecm_sap_log_ratio"] - sub["ecm_sap_log_ratio"]).median()),
                "median_outcome_shift_affected": float((sub.loc[sub["s1_added_sap_reads"] > 0, "s1_ecm_sap_log_ratio"] - sub.loc[sub["s1_added_sap_reads"] > 0, "ecm_sap_log_ratio"]).median()),
                "by_genus": dict(sorted(s1_g_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
            },
            "s2_summary": {
                "sap_reads_added": s2_sap_tot,
                "pct_of_baseline_sap": round(100.0 * s2_sap_tot / tot_sap, 4) if tot_sap > 0 else 0.0,
                "ecm_reads_added": s2_ecm_tot,
                "pct_of_baseline_ecm": round(100.0 * s2_ecm_tot / tot_ecm, 4) if tot_ecm > 0 else 0.0,
                "samples_affected_sap": int((sub["s2_added_sap_reads"] > 0).sum()),
                "samples_affected_ecm": int((sub["s2_added_ecm_reads"] > 0).sum()),
                "samples_affected_either": int(((sub["s2_added_sap_reads"] > 0) | (sub["s2_added_ecm_reads"] > 0)).sum()),
                "median_outcome_shift_all": float((sub["s2_ecm_sap_log_ratio"] - sub["ecm_sap_log_ratio"]).median()),
                "median_outcome_shift_affected": float((sub.loc[(sub["s2_added_sap_reads"] > 0) | (sub["s2_added_ecm_reads"] > 0), "s2_ecm_sap_log_ratio"] - sub.loc[(sub["s2_added_sap_reads"] > 0) | (sub["s2_added_ecm_reads"] > 0), "ecm_sap_log_ratio"]).median()),
                "sap_by_genus": dict(sorted(s2_sap_g_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
                "ecm_by_genus": dict(sorted(s2_ecm_g_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
            },
        }

    ft_diag_80 = summarize_ft_cohort(df_80)
    ft_diag_67 = summarize_ft_cohort(df_67)

    write_parquet_deterministic(df_80, out_dir / "forest_soil_ph_samples.parquet")
    write_parquet_deterministic(sens_200_df, out_dir / "threshold_sensitivity_samples_min200.parquet")
    write_parquet_deterministic(pd.DataFrame(stages), out_dir / "cohort_filtering_summary.parquet")

    remap_meta = {k: v for k, v in remap_info.items() if not k.endswith("_set")}
    schema_obj = {
        "node_id": "hyphae-2026-0003",
        "primary_table": "forest_soil_ph_samples.parquet",
        "row_count": int(len(df_80)),
        "columns": describe_columns(df_80),
        "random_seed": RANDOM_SEED,
        "rarefaction_depth": RAREFACTION_DEPTH,
        "rarefaction_n_draws": RAREFACTION_N_DRAWS,
        "raw_files": raw_files,
        "taxonomic_remap": remap_meta,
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
            "reference_lifestyles": ft_info["reference_lifestyles"],
            "cohort_80_studies": ft_diag_80,
            "cohort_67_primary_studies": ft_diag_67,
        },
        "cohort_cascade": stages,
        "tables": {
            "forest_soil_ph_samples.parquet": {"row_count": int(len(df_80)), "n_studies": int(df_80["paper_ID"].nunique()), "n_primary_studies": int(df_67["paper_ID"].nunique()), "n_primary_samples": int(len(df_67))},
            "threshold_sensitivity_samples_min200.parquet": {"row_count": int(len(sens_200_df)), "n_studies": int(sens_200_df["paper_ID"].nunique())},
            "cohort_filtering_summary.parquet": {"row_count": int(len(stages))},
        },
    }
    (out_dir / "schema.json").write_text(json.dumps(schema_obj, indent=2) + "\n", encoding="utf-8")

    print("S1 (67-study):", json.dumps(ft_diag_67["s1_summary"]))
    print("S2 (67-study):", json.dumps(ft_diag_67["s2_summary"]))
    print("S1 (80-study) sap_reads_added:", ft_diag_80["s1_summary"]["sap_reads_added"], "samples:", ft_diag_80["s1_summary"]["samples_affected"])
    print("S2 (80-study) sap_reads_added:", ft_diag_80["s2_summary"]["sap_reads_added"], "ecm_reads_added:", ft_diag_80["s2_summary"]["ecm_reads_added"])


if __name__ == "__main__":
    main()
