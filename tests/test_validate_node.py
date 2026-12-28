from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = REPO_ROOT / "nodes" / "hyphae-2026-0000-example"
VALIDATOR = REPO_ROOT / "tools" / "validate_node.py"


def run_validator(node_dir: Path, extra: list[str] | None = None) -> subprocess.CompletedProcess[str]:
    cmd = [sys.executable, str(VALIDATOR), str(node_dir), "--repo-root", str(REPO_ROOT)]
    if extra:
        cmd.extend(extra)
    return subprocess.run(cmd, check=False, capture_output=True, text=True)


def load_result(proc: subprocess.CompletedProcess[str]) -> dict:
    return json.loads(proc.stdout)


def copy_example(tmp_path: Path) -> Path:
    dest = tmp_path / "hyphae-2026-0000-example"
    shutil.copytree(EXAMPLE, dest)
    return dest


def rewrite_json(path: Path, mutator) -> None:
    payload = json.loads(path.read_text(encoding="utf-8"))
    mutator(payload)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def test_example_node_passes() -> None:
    proc = run_validator(EXAMPLE)
    result = load_result(proc)
    assert proc.returncode == 0, result
    assert result["ok"] is True
    assert result["error_count"] == 0


def test_missing_file_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)
    (node / "data" / "output" / "stats.json").unlink()
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    codes = {item["code"] for item in result["errors"]}
    assert "ARTIFACT_MISSING" in codes or "STATS_MISSING" in codes


def test_bad_sha256_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)

    def mutate(payload: dict) -> None:
        payload["artifacts"]["stats"]["sha256"] = "0" * 64

    rewrite_json(node / "node.json", mutate)
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] == "SHA256_MISMATCH" for item in result["errors"])


def test_unknown_dataset_id_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)

    def mutate(payload: dict) -> None:
        payload["datasets_used"][0]["id"] = "not-a-real-dataset"

    rewrite_json(node / "node.json", mutate)
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] == "UNKNOWN_DATASET_ID" for item in result["errors"])


def test_schema_violation_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)

    def mutate(payload: dict) -> None:
        payload["abstract"]["verdict"] = "maybe"

    rewrite_json(node / "node.json", mutate)
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] == "SCHEMA_VIOLATION" for item in result["errors"])


def test_path_traversal_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)

    def mutate(payload: dict) -> None:
        payload["artifacts"]["processing_scripts"][0]["path"] = "../secret.py"

    rewrite_json(node / "node.json", mutate)
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] in {"PATH_TRAVERSAL", "SCHEMA_VIOLATION"} for item in result["errors"])


def test_file_size_limit_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)
    proc = run_validator(node, extra=["--max-bytes", "16"])
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] == "FILE_TOO_LARGE" for item in result["errors"])


def test_content_hash_mismatch_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)

    def mutate(payload: dict) -> None:
        payload["content_hash"] = "sha256:" + ("a" * 64)

    rewrite_json(node / "node.json", mutate)
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    assert any(item["code"] == "CONTENT_HASH_MISMATCH" for item in result["errors"])


def test_invalid_review_fails(tmp_path: Path) -> None:
    node = copy_example(tmp_path)
    review = next((node / "reviews").glob("*.json"))
    review.write_text("{}\n", encoding="utf-8")
    proc = run_validator(node)
    result = load_result(proc)
    assert proc.returncode == 1
    codes = {item["code"] for item in result["errors"]}
    assert "SCHEMA_VIOLATION" in codes or "SHA256_MISMATCH" in codes
