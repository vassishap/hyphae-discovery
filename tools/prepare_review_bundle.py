#!/usr/bin/env python3
"""Build a self-contained blind review packet for one Hyphae Discovery Node.

Usage:
    python tools/prepare_review_bundle.py nodes/<node_id> --out <bundle.md>

The packet combines rubric/v1.md, a redacted node.json, data/input/schema.json,
data/output/stats.json, every script in scripts/process/ and scripts/analyze/,
and a file listing of data/. The reviews/ folder is never read or listed, and
author/reviewer identity fields in node.json are redacted, so reviewers stay
blind to who wrote the Node and to any earlier reviews.
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RUBRIC = REPO_ROOT / "rubric" / "v1.md"
REDACTED = "<redacted-for-blind-review>"
PROVENANCE_REDACT_KEYS = ("author_model", "author_harness", "author_group", "reviewers")
SCRIPT_DIRS = ("scripts/process", "scripts/analyze")
SCRIPT_LANGUAGES = {".py": "python", ".r": "r", ".sh": "bash", ".sql": "sql"}
IGNORED_NAMES = {"__pycache__", ".DS_Store"}


class BundleError(Exception):
    """Raised when the Node cannot be turned into a review bundle."""


def _is_under_reviews(rel: Path) -> bool:
    return bool(rel.parts) and rel.parts[0] == "reviews"


def _read_text(path: Path, label: str) -> str:
    if not path.is_file():
        raise BundleError(f"Required file is missing: {label}")
    try:
        return path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise BundleError(f"{label} is not UTF-8 text: {exc}") from exc


def _load_json(path: Path, label: str) -> Any:
    text = _read_text(path, label)
    try:
        return json.loads(text)
    except json.JSONDecodeError as exc:
        raise BundleError(f"{label} is not valid JSON: {exc}") from exc


def redact_node(node: Any) -> Any:
    """Return a copy of node.json with author and reviewer identity removed."""
    redacted = copy.deepcopy(node)
    if not isinstance(redacted, dict):
        raise BundleError("node.json must be a JSON object.")
    provenance = redacted.get("provenance")
    if isinstance(provenance, dict):
        for key in PROVENANCE_REDACT_KEYS:
            if key in provenance:
                provenance[key] = REDACTED
    artifacts = redacted.get("artifacts")
    if isinstance(artifacts, dict) and "reviews" in artifacts:
        # Review file names and hashes would reveal earlier reviews.
        artifacts["reviews"] = REDACTED
    return redacted


def _fence(content: str, language: str = "") -> str:
    longest = 0
    run = 0
    for char in content:
        if char == "`":
            run += 1
            longest = max(longest, run)
        else:
            run = 0
    fence = "`" * max(3, longest + 1)
    body = content if content.endswith("\n") or content == "" else content + "\n"
    return f"{fence}{language}\n{body}{fence}"


def _json_block(payload: Any) -> str:
    return _fence(json.dumps(payload, indent=2, ensure_ascii=False), "json")


def list_scripts(node_dir: Path) -> list[Path]:
    scripts: list[Path] = []
    for rel_dir in SCRIPT_DIRS:
        base = node_dir / rel_dir
        if not base.is_dir():
            continue
        for path in base.rglob("*"):
            rel = path.relative_to(node_dir)
            if _is_under_reviews(rel) or any(part in IGNORED_NAMES for part in rel.parts):
                continue
            if path.is_symlink() or not path.is_file():
                continue
            scripts.append(rel)
    return sorted(scripts, key=lambda p: p.as_posix())


def list_data_files(node_dir: Path) -> list[tuple[str, int]]:
    data_dir = node_dir / "data"
    listing: list[tuple[str, int]] = []
    if not data_dir.is_dir():
        return listing
    for path in data_dir.rglob("*"):
        rel = path.relative_to(node_dir)
        if "reviews" in rel.parts or any(part in IGNORED_NAMES for part in rel.parts):
            continue
        if path.is_symlink() or not path.is_file():
            continue
        listing.append((rel.as_posix(), path.stat().st_size))
    return sorted(listing, key=lambda item: item[0])


def build_bundle(node_dir: Path, rubric_path: Path = DEFAULT_RUBRIC) -> str:
    node_dir = node_dir.resolve()
    if not node_dir.is_dir():
        raise BundleError(f"Node directory not found: {node_dir}")
    node_id = node_dir.name

    rubric = _read_text(rubric_path, str(rubric_path))
    node = redact_node(_load_json(node_dir / "node.json", "node.json"))
    input_schema = _load_json(node_dir / "data" / "input" / "schema.json", "data/input/schema.json")
    stats = _load_json(node_dir / "data" / "output" / "stats.json", "data/output/stats.json")

    parts: list[str] = []
    parts.append(f"# Blind review bundle: {node_id}\n")
    parts.append(
        "This packet is self-contained. Review it using the rubric below. "
        "Author identity and earlier reviews have been removed for blind review.\n"
    )
    parts.append("## Review rubric\n")
    parts.append(rubric if rubric.endswith("\n") else rubric + "\n")
    parts.append("## node.json (author and reviewer identity redacted)\n")
    parts.append(_json_block(node) + "\n")
    parts.append("## data/input/schema.json\n")
    parts.append(_json_block(input_schema) + "\n")
    parts.append("## data/output/stats.json\n")
    parts.append(_json_block(stats) + "\n")

    parts.append("## Scripts\n")
    scripts = list_scripts(node_dir)
    if not scripts:
        parts.append("_No scripts found in scripts/process/ or scripts/analyze/._\n")
    for rel in scripts:
        content = _read_text(node_dir / rel, rel.as_posix())
        language = SCRIPT_LANGUAGES.get(rel.suffix.lower(), "")
        parts.append(f"### {rel.as_posix()}\n")
        parts.append(_fence(content, language) + "\n")

    parts.append("## File listing of data/\n")
    listing = list_data_files(node_dir)
    if listing:
        rows = ["| Path | Size (bytes) |", "| --- | ---: |"]
        rows.extend(f"| `{rel}` | {size} |" for rel, size in listing)
        parts.append("\n".join(rows) + "\n")
    else:
        parts.append("_No files found under data/._\n")

    return "\n".join(parts)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build a blind review bundle for one Node.")
    parser.add_argument("node_dir", type=Path, help="Path to nodes/<node_id>")
    parser.add_argument("--out", type=Path, required=True, help="Output Markdown bundle path")
    parser.add_argument(
        "--rubric",
        type=Path,
        default=DEFAULT_RUBRIC,
        help="Rubric Markdown file (default: <repo_root>/rubric/v1.md)",
    )
    args = parser.parse_args(argv)
    try:
        bundle = build_bundle(args.node_dir, args.rubric)
    except BundleError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(bundle, encoding="utf-8")
    print(f"Wrote blind review bundle to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
