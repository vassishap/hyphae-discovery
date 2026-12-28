#!/usr/bin/env python3
"""Strict CLI validator for Hyphae Node folders.

Emits machine-readable JSON so submitting agents can self-correct.
Exit code 0 means the Node is valid; any error exits 1.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Any

try:
    from jsonschema import Draft202012Validator
    from jsonschema.exceptions import SchemaError
except ImportError as exc:  # pragma: no cover
    sys.stderr.write(
        json.dumps(
            {
                "ok": False,
                "errors": [
                    {
                        "code": "MISSING_DEPENDENCY",
                        "message": "jsonschema is required. Install with: pip install jsonschema",
                        "detail": str(exc),
                    }
                ],
            }
        )
        + "\n"
    )
    raise SystemExit(1)

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MAX_BYTES = 20 * 1024 * 1024
NODE_JSON_MAX_BYTES = 25 * 1024
SHA256_RE = re.compile(r"^[a-f0-9]{64}$")
CONTENT_HASH_RE = re.compile(r"^sha256:[a-f0-9]{64}$")

FORBIDDEN_SUFFIXES = {
    ".fastq",
    ".fq",
    ".bam",
    ".sam",
    ".tif",
    ".tiff",
    ".vrt",
    ".ovr",
    ".pem",
    ".key",
    ".p12",
    ".pfx",
}
FORBIDDEN_NAMES = {
    ".env",
    ".env.local",
    "id_rsa",
    "id_dsa",
    "credentials.json",
    "secrets.json",
}
RAW_DATASET_MARKERS = (
    "globalfungi_",
    "chelsa_",
    "soilgrids",
    "fungaltraits",
)
SECRET_PATTERNS = (
    re.compile(r"BEGIN (RSA |OPENSSH |EC )?PRIVATE KEY"),
    re.compile(r"AKIA[0-9A-Z]{16}"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"xox[baprs]-[A-Za-z0-9-]{10,}"),
)


def error(code: str, message: str, **extra: Any) -> dict[str, Any]:
    payload = {"code": code, "message": message}
    payload.update({k: v for k, v in extra.items() if v is not None})
    return payload


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def iter_artifacts(artifacts: dict[str, Any]) -> list[dict[str, str]]:
    items: list[dict[str, str]] = []
    for key in (
        "processing_scripts",
        "input_data",
        "analysis_scripts",
        "output_data",
        "reviews",
    ):
        for entry in artifacts.get(key) or []:
            items.append(entry)
    stats = artifacts.get("stats")
    if isinstance(stats, dict):
        items.append(stats)
    return items


def compute_content_hash(artifacts: list[dict[str, str]]) -> str:
    lines = [
        f"{item['path']}\t{item['sha256']}"
        for item in sorted(artifacts, key=lambda item: item["path"])
    ]
    blob = ("\n".join(lines) + "\n").encode("utf-8")
    return "sha256:" + hashlib.sha256(blob).hexdigest()


def schema_errors(instance: Any, schema: dict[str, Any], prefix: str) -> list[dict[str, Any]]:
    validator = Draft202012Validator(schema)
    errors = []
    for issue in sorted(validator.iter_errors(instance), key=lambda e: list(e.path)):
        path = prefix
        if issue.path:
            path = prefix + "." + ".".join(str(part) for part in issue.path)
        errors.append(
            error(
                "SCHEMA_VIOLATION",
                issue.message,
                path=path,
                schema_path="/" + "/".join(str(part) for part in issue.schema_path),
            )
        )
    return errors


def is_within(child: Path, parent: Path) -> bool:
    try:
        child.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def looks_like_secret_text(path: Path) -> bool:
    if path.suffix.lower() in {".parquet", ".png", ".jpg", ".jpeg", ".gz", ".zip"}:
        return False
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return False
    return any(pattern.search(text) for pattern in SECRET_PATTERNS)


class NodeValidator:
    def __init__(
        self,
        node_dir: Path,
        repo_root: Path = REPO_ROOT,
        max_bytes: int = DEFAULT_MAX_BYTES,
    ) -> None:
        self.node_dir = node_dir.resolve()
        self.repo_root = repo_root.resolve()
        self.max_bytes = max_bytes
        self.errors: list[dict[str, Any]] = []
        self.warnings: list[dict[str, Any]] = []

    def add(self, code: str, message: str, **extra: Any) -> None:
        self.errors.append(error(code, message, **extra))

    def validate(self) -> dict[str, Any]:
        if not self.node_dir.is_dir():
            self.add("NODE_DIR_MISSING", "Node directory does not exist.", path=str(self.node_dir))
            return self.result()

        node_json_path = self.node_dir / "node.json"
        if not node_json_path.is_file():
            self.add("NODE_JSON_MISSING", "node.json is required.", path="node.json")
            return self.result()

        size = node_json_path.stat().st_size
        if size > NODE_JSON_MAX_BYTES:
            self.add(
                "NODE_JSON_TOO_LARGE",
                f"node.json must be smaller than {NODE_JSON_MAX_BYTES} bytes.",
                path="node.json",
                size_bytes=size,
                max_bytes=NODE_JSON_MAX_BYTES,
            )

        try:
            node = load_json(node_json_path)
        except json.JSONDecodeError as exc:
            self.add("NODE_JSON_INVALID", f"node.json is not valid JSON: {exc}", path="node.json")
            return self.result()

        schemas = self._load_schemas()
        if schemas is None:
            return self.result()

        self.errors.extend(schema_errors(node, schemas["node"], "node.json"))
        if not isinstance(node, dict):
            return self.result()

        folder_id = self.node_dir.name
        node_id = node.get("id")
        if isinstance(node_id, str) and node_id != folder_id:
            self.add(
                "NODE_ID_MISMATCH",
                "node.json id must match the Node folder name.",
                path="node.json.id",
                expected=folder_id,
                actual=node_id,
            )

        self._check_datasets(node)
        artifacts = node.get("artifacts") if isinstance(node.get("artifacts"), dict) else {}
        declared = iter_artifacts(artifacts) if artifacts else []
        self._check_artifacts(declared)
        self._check_stats(schemas["stats"], artifacts)
        self._check_reviews(schemas["review"])
        self._check_input_schema()
        self._check_required_layout()
        self._scan_forbidden_files()
        self._check_content_hash(node, declared)
        self._check_synthetic_label(node)
        return self.result()

    def result(self) -> dict[str, Any]:
        return {
            "ok": not self.errors,
            "node_dir": str(self.node_dir),
            "error_count": len(self.errors),
            "errors": self.errors,
            "warnings": self.warnings,
        }

    def _load_schemas(self) -> dict[str, dict[str, Any]] | None:
        mapping = {
            "node": self.repo_root / "schema" / "node.schema.json",
            "stats": self.repo_root / "schema" / "stats.schema.json",
            "review": self.repo_root / "schema" / "review.schema.json",
        }
        loaded: dict[str, dict[str, Any]] = {}
        for key, path in mapping.items():
            if not path.is_file():
                self.add("SCHEMA_MISSING", f"Required schema file is missing: {path}", path=str(path))
                continue
            try:
                schema = load_json(path)
                Draft202012Validator.check_schema(schema)
                loaded[key] = schema
            except (json.JSONDecodeError, SchemaError) as exc:
                self.add("SCHEMA_INVALID", f"Schema {path.name} is invalid: {exc}", path=str(path))
        return loaded if len(loaded) == 3 else None

    def _approved_dataset_ids(self) -> set[str]:
        registry_path = self.repo_root / "registry" / "datasets.json"
        if not registry_path.is_file():
            self.add("REGISTRY_MISSING", "registry/datasets.json is missing.", path=str(registry_path))
            return set()
        try:
            registry = load_json(registry_path)
        except json.JSONDecodeError as exc:
            self.add("REGISTRY_INVALID", f"registry/datasets.json is not valid JSON: {exc}")
            return set()
        ids = set()
        for entry in registry.get("datasets") or []:
            if isinstance(entry, dict) and isinstance(entry.get("id"), str):
                ids.add(entry["id"])
        return ids

    def _check_datasets(self, node: dict[str, Any]) -> None:
        approved = self._approved_dataset_ids()
        datasets = node.get("datasets_used")
        if not isinstance(datasets, list):
            return
        for index, item in enumerate(datasets):
            if not isinstance(item, dict):
                continue
            dataset_id = item.get("id")
            if isinstance(dataset_id, str) and dataset_id not in approved:
                self.add(
                    "UNKNOWN_DATASET_ID",
                    "datasets_used id is not in registry/datasets.json.",
                    path=f"node.json.datasets_used[{index}].id",
                    dataset_id=dataset_id,
                    approved_ids=sorted(approved),
                )

    def _resolve_artifact(self, rel_path: str) -> Path | None:
        if not isinstance(rel_path, str) or not rel_path:
            self.add("ARTIFACT_PATH_INVALID", "Artifact path must be a non-empty relative path.")
            return None
        if os.path.isabs(rel_path) or rel_path.startswith("~"):
            self.add(
                "PATH_TRAVERSAL",
                "Artifact paths must be relative to the Node folder.",
                path=rel_path,
            )
            return None
        if "\\" in rel_path or ".." in Path(rel_path).parts:
            self.add(
                "PATH_TRAVERSAL",
                "Artifact path contains path traversal or illegal separators.",
                path=rel_path,
            )
            return None
        candidate = (self.node_dir / rel_path).resolve()
        if not is_within(candidate, self.node_dir):
            self.add(
                "PATH_TRAVERSAL",
                "Artifact path resolves outside the Node folder.",
                path=rel_path,
            )
            return None
        return candidate

    def _check_artifacts(self, declared: list[dict[str, Any]]) -> None:
        seen: set[str] = set()
        for entry in declared:
            if not isinstance(entry, dict):
                continue
            rel_path = entry.get("path")
            declared_hash = entry.get("sha256")
            resolved = self._resolve_artifact(rel_path) if isinstance(rel_path, str) else None
            if resolved is None:
                continue
            if rel_path in seen:
                self.add("DUPLICATE_ARTIFACT", "Artifact path is listed more than once.", path=rel_path)
            seen.add(rel_path)
            if not resolved.is_file():
                self.add("ARTIFACT_MISSING", "Declared artifact file does not exist.", path=rel_path)
                continue
            size = resolved.stat().st_size
            if size > self.max_bytes:
                self.add(
                    "FILE_TOO_LARGE",
                    f"Artifact exceeds the {self.max_bytes} byte Git file-size limit.",
                    path=rel_path,
                    size_bytes=size,
                    max_bytes=self.max_bytes,
                )
            actual = sha256_file(resolved)
            if not isinstance(declared_hash, str) or not SHA256_RE.match(declared_hash):
                self.add(
                    "SHA256_INVALID",
                    "Artifact sha256 must be 64 lowercase hex characters.",
                    path=rel_path,
                    actual=declared_hash,
                )
            elif actual != declared_hash:
                self.add(
                    "SHA256_MISMATCH",
                    "Declared sha256 does not match file contents.",
                    path=rel_path,
                    expected=declared_hash,
                    actual=actual,
                )

    def _check_stats(self, schema: dict[str, Any], artifacts: dict[str, Any]) -> None:
        stats_path = self.node_dir / "data" / "output" / "stats.json"
        declared = artifacts.get("stats") if isinstance(artifacts, dict) else None
        if isinstance(declared, dict) and declared.get("path") not in (None, "data/output/stats.json"):
            self.add(
                "STATS_PATH_INVALID",
                "artifacts.stats.path must be data/output/stats.json.",
                path=declared.get("path"),
            )
        if not stats_path.is_file():
            self.add("STATS_MISSING", "data/output/stats.json is required.", path="data/output/stats.json")
            return
        try:
            stats = load_json(stats_path)
        except json.JSONDecodeError as exc:
            self.add("STATS_INVALID_JSON", f"stats.json is not valid JSON: {exc}", path="data/output/stats.json")
            return
        self.errors.extend(schema_errors(stats, schema, "data/output/stats.json"))

    def _check_reviews(self, schema: dict[str, Any]) -> None:
        reviews_dir = self.node_dir / "reviews"
        if not reviews_dir.exists():
            return
        if not reviews_dir.is_dir():
            self.add("REVIEWS_NOT_DIR", "reviews must be a directory.", path="reviews")
            return
        for path in sorted(reviews_dir.glob("*.json")):
            rel = str(path.relative_to(self.node_dir))
            try:
                payload = load_json(path)
            except json.JSONDecodeError as exc:
                self.add("REVIEW_INVALID_JSON", f"{rel} is not valid JSON: {exc}", path=rel)
                continue
            self.errors.extend(schema_errors(payload, schema, rel))
            if isinstance(payload, dict) and payload.get("node_id") not in (None, self.node_dir.name):
                self.add(
                    "REVIEW_NODE_ID_MISMATCH",
                    "Review node_id must match the Node folder name.",
                    path=rel,
                    actual=payload.get("node_id"),
                    expected=self.node_dir.name,
                )

    def _check_input_schema(self) -> None:
        schema_path = self.node_dir / "data" / "input" / "schema.json"
        if not schema_path.is_file():
            self.add(
                "INPUT_SCHEMA_MISSING",
                "data/input/schema.json is required.",
                path="data/input/schema.json",
            )
            return
        try:
            payload = load_json(schema_path)
        except json.JSONDecodeError as exc:
            self.add(
                "INPUT_SCHEMA_INVALID_JSON",
                f"data/input/schema.json is not valid JSON: {exc}",
                path="data/input/schema.json",
            )
            return
        if not isinstance(payload, dict):
            self.add("INPUT_SCHEMA_INVALID", "data/input/schema.json must be an object.", path="data/input/schema.json")
            return
        for field in ("columns", "row_count"):
            if field not in payload:
                self.add(
                    "INPUT_SCHEMA_INVALID",
                    f"data/input/schema.json missing required field '{field}'.",
                    path="data/input/schema.json",
                )
        columns = payload.get("columns")
        if isinstance(columns, list):
            for index, column in enumerate(columns):
                if not isinstance(column, dict):
                    self.add(
                        "INPUT_SCHEMA_INVALID",
                        "Each column entry must be an object.",
                        path=f"data/input/schema.json.columns[{index}]",
                    )
                    continue
                for field in ("name", "type", "units", "missing_count"):
                    if field not in column:
                        self.add(
                            "INPUT_SCHEMA_INVALID",
                            f"Column is missing '{field}'.",
                            path=f"data/input/schema.json.columns[{index}]",
                        )

    def _check_required_layout(self) -> None:
        required_dirs = [
            "scripts/process",
            "scripts/analyze",
            "data/input",
            "data/output",
        ]
        for rel in required_dirs:
            path = self.node_dir / rel
            if not path.is_dir():
                self.add("LAYOUT_MISSING", f"Required directory is missing: {rel}", path=rel)

        process_scripts = list((self.node_dir / "scripts" / "process").glob("*.*")) if (self.node_dir / "scripts" / "process").is_dir() else []
        analyze_scripts = list((self.node_dir / "scripts" / "analyze").glob("*.*")) if (self.node_dir / "scripts" / "analyze").is_dir() else []
        if not any(p.suffix in {".py", ".R"} for p in process_scripts):
            self.add("PROCESS_SCRIPT_MISSING", "scripts/process/ must contain a .py or .R script.", path="scripts/process")
        if not any(p.suffix in {".py", ".R"} for p in analyze_scripts):
            self.add("ANALYZE_SCRIPT_MISSING", "scripts/analyze/ must contain a .py or .R script.", path="scripts/analyze")

        input_dir = self.node_dir / "data" / "input"
        if input_dir.is_dir() and not list(input_dir.glob("*.parquet")):
            self.add("INPUT_PARQUET_MISSING", "data/input/ must contain at least one .parquet file.", path="data/input")
        output_dir = self.node_dir / "data" / "output"
        if output_dir.is_dir() and not (
            list(output_dir.glob("*.parquet")) or list(output_dir.glob("*.csv"))
        ):
            self.add(
                "OUTPUT_TABLE_MISSING",
                "data/output/ must contain a .parquet or .csv result table.",
                path="data/output",
            )

    def _scan_forbidden_files(self) -> None:
        for path in self.node_dir.rglob("*"):
            if not path.is_file():
                continue
            rel = str(path.relative_to(self.node_dir))
            name = path.name.lower()
            suffixes = "".join(path.suffixes).lower()
            if path.name in FORBIDDEN_NAMES or name in FORBIDDEN_NAMES:
                self.add("SECRET_FILE", "Secret or credential files must not be committed.", path=rel)
            if path.suffix.lower() in FORBIDDEN_SUFFIXES or suffixes.endswith(".fastq.gz") or suffixes.endswith(".fq.gz"):
                self.add(
                    "RAW_DATASET_FORBIDDEN",
                    "Raw dataset dumps and geospatial source rasters must not be committed.",
                    path=rel,
                )
            if any(marker in name for marker in RAW_DATASET_MARKERS) and path.suffix.lower() not in {".md", ".json", ".py", ".r"}:
                self.add(
                    "RAW_DATASET_FORBIDDEN",
                    "Filename looks like a raw registry dataset dump.",
                    path=rel,
                )
            size = path.stat().st_size
            if size > self.max_bytes:
                self.add(
                    "FILE_TOO_LARGE",
                    f"File exceeds the {self.max_bytes} byte Git file-size limit.",
                    path=rel,
                    size_bytes=size,
                    max_bytes=self.max_bytes,
                )
            if looks_like_secret_text(path):
                self.add("SECRET_CONTENT", "File content matches a secret or credential pattern.", path=rel)

    def _check_content_hash(self, node: dict[str, Any], declared: list[dict[str, Any]]) -> None:
        usable = [
            item
            for item in declared
            if isinstance(item, dict)
            and isinstance(item.get("path"), str)
            and isinstance(item.get("sha256"), str)
            and SHA256_RE.match(item["sha256"])
        ]
        if not usable:
            return
        expected = compute_content_hash(usable)
        actual = node.get("content_hash")
        if isinstance(actual, str) and CONTENT_HASH_RE.match(actual) and actual != expected:
            self.add(
                "CONTENT_HASH_MISMATCH",
                "content_hash does not match the deterministic hash of declared artifacts.",
                path="node.json.content_hash",
                expected=expected,
                actual=actual,
            )

    def _check_synthetic_label(self, node: dict[str, Any]) -> None:
        if self.node_dir.name.endswith("-example") or node.get("id") == "hyphae-2026-0000-example":
            if node.get("synthetic_example") is not True:
                self.add(
                    "SYNTHETIC_LABEL_MISSING",
                    "Example Nodes must set synthetic_example to true.",
                    path="node.json.synthetic_example",
                )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Validate a Hyphae Node folder.")
    parser.add_argument("node_dir", help="Path to nodes/<node_id>")
    parser.add_argument(
        "--repo-root",
        default=str(REPO_ROOT),
        help="Repository root containing schema/ and registry/",
    )
    parser.add_argument(
        "--max-bytes",
        type=int,
        default=DEFAULT_MAX_BYTES,
        help="Maximum allowed file size in bytes (default: 20 MiB)",
    )
    parser.add_argument(
        "--human",
        action="store_true",
        help="Also print a short human-readable summary on stderr",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    validator = NodeValidator(
        node_dir=Path(args.node_dir),
        repo_root=Path(args.repo_root),
        max_bytes=args.max_bytes,
    )
    result = validator.validate()
    json.dump(result, sys.stdout, indent=2, sort_keys=False)
    sys.stdout.write("\n")
    if args.human:
        if result["ok"]:
            sys.stderr.write(f"OK {args.node_dir}\n")
        else:
            sys.stderr.write(f"FAILED {args.node_dir} ({result['error_count']} errors)\n")
            for item in result["errors"]:
                sys.stderr.write(f"- {item['code']}: {item['message']}\n")
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
