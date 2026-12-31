#!/usr/bin/env python3
"""Phase 1 (Discovery Set Only) for Hyphae Node hyphae-2026-0005 (BS2).

Loads ONLY the pre-declared discovery studies (split_set == "discovery"),
compares breadth metrics, prevalence corrections, and minimum-occurrence
thresholds using pre-stated, guild-blind criteria (prevalence decorrelation,
split-half stability, and genus retention per guild), and writes the frozen
design specification to nodes/hyphae-2026-0005/data/input/design_freeze.json.

Never touches confirmation data and never inspects guild differences.
Only packages pinned in hyphae-runtime:v1 are imported.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

RANDOM_SEED = 20260005
N_NULL_DRAWS = 200
N_SUBSAMPLE_DRAWS = 50
MIN_GENERA_PER_GUILD_FLOOR = 25
TARGET_GUILDS = ("ectomycorrhizal", "soil_saprotroph", "plant_pathogen")
METRICS = ("q05_95", "sd")
PREVALENCE_CORRECTIONS = ("null_z", "null_diff", "subsample_k")
MIN_OCC_THRESHOLDS = (10, 15, 20, 30)
SPLIT_CANDIDATE = "A_pH_breadth"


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
    """Compute deterministic null (mean, sd) of raw_breadth for each occurrence count n."""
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


def compute_breadth_table(
    genus_ph_map: dict[str, np.ndarray],
    genus_guild_map: dict[str, str],
    bg_ph: np.ndarray,
    metric: str,
    correction: str,
    min_occ: int,
    namespace: str,
) -> pd.DataFrame:
    eligible = {g: arr for g, arr in genus_ph_map.items() if len(arr) >= min_occ}
    if not eligible:
        return pd.DataFrame(columns=["genus", "guild", "n_occ", "raw_breadth", "std_breadth"])

    null_lut: dict[int, tuple[float, float]] = {}
    if correction in ("null_z", "null_diff"):
        unique_ns = sorted({len(arr) for arr in eligible.values()})
        null_lut = build_null_lookup(bg_ph, unique_ns, metric, N_NULL_DRAWS, namespace)

    rows = []
    for g in sorted(eligible.keys()):
        arr = eligible[g]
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
            sub_vals = np.empty(N_SUBSAMPLE_DRAWS, dtype=np.float64)
            for d in range(N_SUBSAMPLE_DRAWS):
                idx = rng.choice(k, size=min_occ, replace=False)
                sub_vals[d] = raw_breadth(arr[idx], metric)
            sb = float(np.mean(sub_vals))
        else:
            raise ValueError(f"Unknown correction: {correction}")
        rows.append(
            {
                "genus": g,
                "guild": genus_guild_map[g],
                "n_occ": int(k),
                "raw_breadth": float(obs),
                "std_breadth": float(sb),
            }
        )
    return pd.DataFrame(rows)


def compute_split_half_stability(
    genus_ph_map: dict[str, np.ndarray],
    genus_guild_map: dict[str, str],
    bg_ph: np.ndarray,
    metric: str,
    correction: str,
    min_occ: int,
) -> tuple[float, int]:
    """Split each genus with >= 2*min_occ occurrences into two deterministic halves and correlate breadth."""
    h1_map: dict[str, np.ndarray] = {}
    h2_map: dict[str, np.ndarray] = {}
    for g, arr in sorted(genus_ph_map.items()):
        if len(arr) >= 2 * min_occ:
            h1_map[g] = arr[0::2]
            h2_map[g] = arr[1::2]
    if len(h1_map) < 10:
        return float("nan"), len(h1_map)
    t1 = compute_breadth_table(h1_map, genus_guild_map, bg_ph, metric, correction, min_occ, "disc_h1")
    t2 = compute_breadth_table(h2_map, genus_guild_map, bg_ph, metric, correction, min_occ, "disc_h2")
    m = t1[["genus", "std_breadth"]].merge(t2[["genus", "std_breadth"]], on="genus", suffixes=("_1", "_2"))
    if len(m) < 10:
        return float("nan"), len(m)
    r_val, _ = stats.pearsonr(m["std_breadth_1"].to_numpy(), m["std_breadth_2"].to_numpy())
    return float(r_val), int(len(m))


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 1 discovery-only design freeze for hyphae-2026-0005.")
    parser.add_argument("--input-dir", default="nodes/hyphae-2026-0005/data/input")
    parser.add_argument("--split-csv", default="nodes/hyphae-2026-0005/data/input/between_study_split.csv")
    parser.add_argument("--out-freeze", default="nodes/hyphae-2026-0005/data/input/design_freeze.json")
    args = parser.parse_args()

    in_dir = Path(args.input_dir)
    split_path = Path(args.split_csv)
    out_path = Path(args.out_freeze)

    for p in (
        in_dir / "natural_soil_samples.parquet",
        in_dir / "guild_occurrences_rarefied.parquet",
        in_dir / "target_genera_taxonomy.parquet",
        split_path,
    ):
        if not p.is_file():
            raise SystemExit(f"ERROR: required input missing: {p}")

    split_sha = sha256_file(split_path)
    samples = pd.read_parquet(in_dir / "natural_soil_samples.parquet")
    occ = pd.read_parquet(in_dir / "guild_occurrences_rarefied.parquet")
    tax = pd.read_parquet(in_dir / "target_genera_taxonomy.parquet")

    # STRICT ISOLATION: Discovery set ONLY
    disc_samples = samples[samples["split_set"] == "discovery"].copy()
    assert (disc_samples["split_set"] == "discovery").all()
    discovery_study_ids = sorted(disc_samples["paper_ID"].astype(str).unique().tolist())
    assert len(discovery_study_ids) > 0

    discovery_set_sha = hashlib.sha256(
        (split_sha + "\n" + "\n".join(discovery_study_ids)).encode("utf-8")
    ).hexdigest()

    # Apply primary cross-paper 0.01-deg dedup and non-missing SoilGrids pH
    disc_valid = disc_samples[disc_samples["keep_dedup_001deg"] & disc_samples["soilgrids_ph_0_5cm"].notna()].copy()
    site_ph = (
        disc_valid.groupby(["paper_ID", "cell_001_id"], sort=True)["soilgrids_ph_0_5cm"]
        .mean()
        .reset_index()
    )
    bg_ph = site_ph["soilgrids_ph_0_5cm"].to_numpy(dtype=np.float64)

    # Deduplicate occurrences to at most 1 per genus x paper_ID x 0.01-deg cell
    disc_sids = set(disc_valid["sample_ID"].astype(str))
    occ_disc = occ[occ["present_1000"] & occ["sample_ID"].astype(str).isin(disc_sids)][["sample_ID", "genus"]].copy()
    occ_disc["sample_ID"] = occ_disc["sample_ID"].astype(str)
    occ_disc["genus"] = occ_disc["genus"].astype(str)

    s_map = disc_valid[["sample_ID", "paper_ID", "cell_001_id"]].copy()
    s_map["sample_ID"] = s_map["sample_ID"].astype(str)
    occ_cells = occ_disc.merge(s_map, on="sample_ID", how="inner")
    occ_cells = occ_cells[["genus", "paper_ID", "cell_001_id"]].drop_duplicates()
    occ_cells = occ_cells.merge(site_ph, on=["paper_ID", "cell_001_id"], how="inner")
    occ_cells = occ_cells.sort_values(["genus", "paper_ID", "cell_001_id"]).reset_index(drop=True)

    genus_guild_map = dict(zip(tax["genus"].astype(str), tax["guild"].astype(str)))
    genus_ph_map: dict[str, np.ndarray] = {}
    for g, grp in occ_cells.groupby("genus", sort=True):
        genus_ph_map[str(g)] = grp["soilgrids_ph_0_5cm"].to_numpy(dtype=np.float64)

    options_evaluated: list[dict[str, Any]] = []
    for metric in METRICS:
        for corr in PREVALENCE_CORRECTIONS:
            for min_occ in MIN_OCC_THRESHOLDS:
                tbl = compute_breadth_table(
                    genus_ph_map, genus_guild_map, bg_ph, metric, corr, min_occ, "disc"
                )
                counts_by_guild = {
                    g: int((tbl["guild"] == g).sum()) for g in TARGET_GUILDS
                }
                passed_floor = all(counts_by_guild[g] >= MIN_GENERA_PER_GUILD_FLOOR for g in TARGET_GUILDS)
                if len(tbl) >= 10:
                    rho, p_rho = stats.spearmanr(tbl["std_breadth"].to_numpy(), tbl["n_occ"].to_numpy())
                    rho_f, p_rho_f = float(rho), float(p_rho)
                else:
                    rho_f, p_rho_f = float("nan"), float("nan")
                sh_r, sh_n = compute_split_half_stability(
                    genus_ph_map, genus_guild_map, bg_ph, metric, corr, min_occ
                )
                score = (sh_r - 2.0 * abs(rho_f)) if (passed_floor and np.isfinite(sh_r) and np.isfinite(rho_f)) else -999.0
                options_evaluated.append(
                    {
                        "metric": metric,
                        "prevalence_correction": corr,
                        "min_occ": int(min_occ),
                        "n_genera_total": int(len(tbl)),
                        "n_genera_per_guild": counts_by_guild,
                        "passed_retention_floor": bool(passed_floor),
                        "spearman_rho_vs_n_occ": round(rho_f, 6) if np.isfinite(rho_f) else None,
                        "spearman_p_vs_n_occ": float(p_rho_f) if np.isfinite(p_rho_f) else None,
                        "split_half_pearson_r": round(sh_r, 6) if np.isfinite(sh_r) else None,
                        "split_half_n_genera": int(sh_n),
                        "selection_score": round(float(score), 6),
                    }
                )

    # Select best option strictly by guild-blind pre-stated criteria
    eligible_opts = [
        o for o in options_evaluated
        if o["passed_retention_floor"]
        and o["spearman_rho_vs_n_occ"] is not None
        and o["split_half_pearson_r"] is not None
    ]
    if not eligible_opts:
        raise SystemExit("ERROR: No discovery option satisfied the retention floor and stability criteria.")
    eligible_opts.sort(
        key=lambda o: (-o["selection_score"], abs(o["spearman_rho_vs_n_occ"]), o["min_occ"], o["metric"], o["prevalence_correction"])
    )
    chosen = eligible_opts[0]

    freeze_payload: dict[str, Any] = {
        "schema_version": "0.1",
        "node_id": "hyphae-2026-0005",
        "candidate": SPLIT_CANDIDATE,
        "random_seed": RANDOM_SEED,
        "n_null_draws": N_NULL_DRAWS,
        "n_subsample_draws": N_SUBSAMPLE_DRAWS,
        "selection_blind_to_guild_differences": True,
        "selection_criteria": (
            f"Discovery-only, guild-blind selection: (1) >= {MIN_GENERA_PER_GUILD_FLOOR} discovery genera "
            "retained in each of the 3 guilds (ectomycorrhizal, soil_saprotroph, plant_pathogen); "
            "(2) maximize split_half_pearson_r - 2*|spearman_rho(std_breadth, n_occ)| to jointly "
            "reward prevalence decorrelation and measurement stability. Guild differences were never computed in Phase 1."
        ),
        "chosen_metric": chosen["metric"],
        "chosen_prevalence_correction": chosen["prevalence_correction"],
        "chosen_min_occ": chosen["min_occ"],
        "occurrence_definition": "Genus presence (>0 reads) after per-sample deterministic rarefaction to 1,000 genus-assigned reads (SHA-256 seeded from 20260005:1000:sample_ID with sorted genus labels).",
        "clustering_rule": "At most one occurrence per genus x paper_ID x 0.01-degree cell (mean SoilGrids 0-5 cm pH of retained samples in that study x cell).",
        "dedup_rule": "Cross-paper duplicate 0.01-degree cells resolved to paper_ID with most samples in that cell (ties -> lexicographically smallest paper_ID); exact-coord dedup and add-back run as sensitivities.",
        "model_specification": {
            "primary_test": "Two-sided Kruskal-Wallis test of frozen standardized pH breadth across ectomycorrhizal, soil_saprotroph, and plant_pathogen genera (confirmation set only).",
            "pairwise_tests": "Two-sided Mann-Whitney U tests (exact where tie-free & n<=60, else normal approx with tie & continuity correction) with BH-FDR.",
            "mixed_models": [
                "breadth ~ C(guild) + (1 | Family)",
                "breadth ~ C(guild) + (1 | Order)",
                "occurrence-level abs(pH - genus_mean_pH) ~ C(guild) + (1 | paper_ID)",
            ],
        },
        "discovery_summary": {
            "n_discovery_studies": len(discovery_study_ids),
            "n_discovery_samples_total": int(len(disc_samples)),
            "n_discovery_samples_dedup_with_sg_ph": int(len(disc_valid)),
            "n_discovery_background_sites": int(len(bg_ph)),
        },
        "options_evaluated": options_evaluated,
        "split_file_sha256": split_sha,
        "discovery_study_ids": discovery_study_ids,
        "discovery_set_sha256": discovery_set_sha,
    }

    canonical = json.dumps(freeze_payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    freeze_payload["freeze_content_sha256"] = hashlib.sha256(canonical).hexdigest()

    out_path.write_text(json.dumps(freeze_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"Phase 1 freeze written to {out_path}: chosen=({chosen['metric']}, {chosen['prevalence_correction']}, min_occ={chosen['min_occ']}), "
        f"rho={chosen['spearman_rho_vs_n_occ']}, split_half_r={chosen['split_half_pearson_r']}, "
        f"counts={chosen['n_genera_per_guild']}, freeze_sha={freeze_payload['freeze_content_sha256'][:12]}..."
    )


if __name__ == "__main__":
    main()
