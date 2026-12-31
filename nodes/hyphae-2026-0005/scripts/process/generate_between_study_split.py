#!/usr/bin/env python3
"""Deterministic generator for nodes/hyphae-2026-0005/data/input/between_study_split.csv.

Reproduces the pre-declared stratified between-study discovery/confirmation split
(30% discovery / 70% confirmation within each modal continent x modal barcoding_region
stratum, ordered by SHA-256 of "{RANDOM_SEED}:{candidate}:{paper_ID}") directly from
the raw GlobalFungi v6 files mounted read-only at /data/globalfungi/.

Only Python standard library modules are used.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import io
from pathlib import Path

RANDOM_SEED = 20260005
EXPECTED_SPLIT_SHA256 = "116f23c5bae106bef406e2cef0afd99a78aec1f296650ce66bf8f7d12d4bf065"
NATURAL_ENVS = frozenset(
    {"forest", "grassland", "woodland", "shrubland", "tundra", "desert", "wetland", "mangrove"}
)
ALL_CAND_ENVS = NATURAL_ENVS | frozenset({"cropland", "anthropogenic"})


def generate_split_bytes(data_dir: Path, seed: int = RANDOM_SEED) -> bytes:
    meta_path = data_dir / "globalfungi" / "GlobalFungi_6_sample_metadata.txt.gz"
    abund_path = data_dir / "globalfungi" / "GlobalFungi_6_genus_abundance_ITS1_ITS2.long.txt.gz"
    for p in (meta_path, abund_path):
        if not p.is_file():
            raise SystemExit(f"ERROR: required raw input missing: {p}")

    meta: dict[str, tuple[str, str, str, str]] = {}
    with gzip.open(meta_path, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if (
                r["manipulated"] == "NO"
                and r["sample_type"] in ("soil", "topsoil")
                and r["environment_type"] in ALL_CAND_ENVS
            ):
                meta[r["sample_ID"]] = (
                    r["paper_ID"],
                    r["environment_type"],
                    r["continent"],
                    r["barcoding_region"],
                )

    assigned: collections.Counter[str] = collections.Counter()
    with gzip.open(abund_path, "rt", encoding="utf-8") as f:
        _hdr = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sid = parts[0]
            if sid not in meta:
                continue
            if parts[1] == "all_other_fungal_sequences":
                continue
            assigned[sid] += int(parts[2])

    base = [s for s in sorted(meta) if assigned.get(s, 0) >= 1000]
    cands = {
        "A_pH_breadth": [s for s in base if meta[s][1] in NATURAL_ENVS],
        "B_ecm_amf_bio15": [s for s in base if meta[s][1] in ALL_CAND_ENVS],
        "C_pathogen_bio15": [s for s in base if meta[s][1] in NATURAL_ENVS],
    }

    def modal_stratum(paper_id: str, groups: dict[str, list[str]]) -> str:
        ids = groups[paper_id]
        cont = sorted(
            collections.Counter(meta[s][2] for s in ids).items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[0][0]
        mark = sorted(
            collections.Counter(meta[s][3] for s in ids).items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[0][0]
        return f"{cont}|{mark}"

    rows: list[dict[str, object]] = []
    for name, ids in cands.items():
        by_paper: dict[str, list[str]] = collections.defaultdict(list)
        for s in ids:
            by_paper[meta[s][0]].append(s)
        strata: dict[str, list[str]] = collections.defaultdict(list)
        for p in sorted(by_paper):
            strata[modal_stratum(p, by_paper)].append(p)
        assign: dict[str, str] = {}
        for st in sorted(strata):
            papers = strata[st]
            ranked = sorted(
                papers,
                key=lambda p: hashlib.sha256(f"{seed}:{name}:{p}".encode("utf-8")).hexdigest(),
            )
            n_disc = int(round(0.30 * len(ranked)))
            if len(ranked) >= 2:
                n_disc = min(max(n_disc, 1), len(ranked) - 1)
            for i, p in enumerate(ranked):
                assign[p] = "discovery" if i < n_disc else "confirmation"
        for p in sorted(assign):
            rows.append(
                {
                    "candidate": name,
                    "paper_ID": p,
                    "set": assign[p],
                    "stratum": modal_stratum(p, by_paper),
                    "n_samples": len(by_paper[p]),
                }
            )

    buf = io.StringIO()
    writer = csv.DictWriter(
        buf,
        fieldnames=["candidate", "paper_ID", "set", "stratum", "n_samples"],
        lineterminator="\r\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode("utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate or verify between_study_split.csv for hyphae-2026-0005.")
    parser.add_argument("--data-dir", default="/data")
    parser.add_argument("--output", default="nodes/hyphae-2026-0005/data/input/between_study_split.csv")
    parser.add_argument("--verify-only", action="store_true", help="Recompute in memory and assert SHA-256 matches --output.")
    args = parser.parse_args()

    payload = generate_split_bytes(Path(args.data_dir), seed=RANDOM_SEED)
    sha = hashlib.sha256(payload).hexdigest()
    if sha != EXPECTED_SPLIT_SHA256:
        raise SystemExit(
            f"ERROR: regenerated between_study_split.csv SHA-256 mismatch: got={sha}, expected={EXPECTED_SPLIT_SHA256}"
        )

    out_path = Path(args.output)
    if args.verify_only:
        if not out_path.is_file():
            raise SystemExit(f"ERROR: split file missing at {out_path}")
        live_sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
        if live_sha != sha:
            raise SystemExit(f"ERROR: on-disk split SHA-256 {live_sha} != regenerated {sha}")
        print(f"VERIFIED between_study_split.csv (seed={RANDOM_SEED}, sha256={sha})")
    else:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        print(f"WROTE {out_path} (seed={RANDOM_SEED}, sha256={sha})")


if __name__ == "__main__":
    main()
