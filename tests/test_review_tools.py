"""Milestone 3 tests: blind review bundles, rubric-v1 review validation, and editor aggregation."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from jsonschema import Draft202012Validator

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.aggregate_reviews import RUBRIC_V1_REVIEW_SCHEMA, aggregate  # noqa: E402
from tools.prepare_review_bundle import REDACTED, build_bundle  # noqa: E402

EXAMPLE = REPO_ROOT / "nodes" / "hyphae-2026-0000-example"
REVIEW_SCHEMA = json.loads((REPO_ROOT / "schema" / "review.schema.json").read_text(encoding="utf-8"))
RUBRIC = REPO_ROOT / "rubric" / "v1.md"
PY = sys.executable

CRITERIA = (
    "hypothesis_grounding",
    "data_scope_validity",
    "methods_stats_rigor",
    "reproducibility_consistency",
    "claim_calibration",
    "context_limitations",
)

SECRET_REVIEW_TEXT = "SECRET-EARLIER-REVIEW-OPINION-DO-NOT-LEAK"
SECRET_REVIEW_FILE = "reviewer-secret-zeta.json"


def make_review(
    verdict: str = "accept",
    escalate: bool = False,
    model: str = "synthetic-reviewer-model",
    required_fix: str | None = None,
) -> dict[str, Any]:
    criteria = {
        name: {"rating": "pass", "evidence": f"Checked {name} against stats.json.", "required_fix": None}
        for name in CRITERIA
    }
    if required_fix is not None:
        criteria["methods_stats_rigor"] = {
            "rating": "major",
            "evidence": "No correction for spatial clustering.",
            "required_fix": required_fix,
        }
    return {
        "rubric_version": "v1",
        "reviewer_model": model,
        "criteria": criteria,
        "falsification_check": {
            "alternative_explanation": "Soil pH could drive both moisture and richness.",
            "addressed_by_node": False,
        },
        "evidence_strength": "solid",
        "verdict": verdict,
        "escalate_to_human": escalate,
        "escalation_reason": "Surprising effect size." if escalate else None,
        "summary": f"Synthetic review with verdict {verdict}.",
    }


def write_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def run(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run([PY, *args], cwd=REPO_ROOT, capture_output=True, text=True, check=False)


# ---------------------------------------------------------------- rubric file


def test_rubric_committed_and_describes_output_format() -> None:
    text = RUBRIC.read_text(encoding="utf-8")
    assert "rubric-v1" in text
    assert '"escalate_to_human"' in text


# ---------------------------------------------------------------- bundle


@pytest.fixture()
def blind_node(tmp_path: Path) -> Path:
    node = tmp_path / "hyphae-2026-0000-example"
    shutil.copytree(EXAMPLE, node)
    # Plant secrets in reviews/ that must never reach the bundle.
    reviews = node / "reviews"
    for old in reviews.glob("*.json"):
        old.unlink()
    write_json(reviews / SECRET_REVIEW_FILE, {"summary": SECRET_REVIEW_TEXT})
    (reviews / "notes.txt").write_text(SECRET_REVIEW_TEXT, encoding="utf-8")
    node_json = json.loads((node / "node.json").read_text(encoding="utf-8"))
    node_json["provenance"]["author_model"] = "secret-author-model-xyz"
    node_json["provenance"]["author_harness"] = "secret-harness-xyz"
    node_json["provenance"]["author_group"] = "secret-group-xyz"
    node_json["provenance"]["reviewers"] = ["reviewer-secret-zeta"]
    node_json["artifacts"]["reviews"] = [{"path": f"reviews/{SECRET_REVIEW_FILE}", "sha256": "a" * 64}]
    write_json(node / "node.json", node_json)
    return node


def test_bundle_cli_redacts_identity_and_excludes_reviews(blind_node: Path, tmp_path: Path) -> None:
    out = tmp_path / "bundle.md"
    proc = run(["tools/prepare_review_bundle.py", str(blind_node), "--out", str(out)])
    assert proc.returncode == 0, proc.stderr
    text = out.read_text(encoding="utf-8")

    embedded = text.split("## node.json", 1)[1].split("```json", 1)[1].split("```", 1)[0]
    node = json.loads(embedded)
    for key in ("author_model", "author_harness", "author_group", "reviewers"):
        assert node["provenance"][key] == REDACTED
    assert node["artifacts"]["reviews"] == REDACTED

    for leak in (
        "secret-author-model-xyz",
        "secret-harness-xyz",
        "secret-group-xyz",
        "reviewer-secret-zeta",
        SECRET_REVIEW_FILE,
        SECRET_REVIEW_TEXT,
        "a" * 64,
        "notes.txt",
    ):
        assert leak not in text, leak


def test_bundle_contains_rubric_inputs_scripts_and_listing(blind_node: Path) -> None:
    text = build_bundle(blind_node)
    assert RUBRIC.read_text(encoding="utf-8").strip() in text
    assert "## data/input/schema.json" in text
    assert "## data/output/stats.json" in text
    headings = [line for line in text.splitlines() if line.startswith("### scripts/")]
    assert headings == sorted(headings)
    assert headings == [
        "### scripts/analyze/analyze_richness.R",
        "### scripts/analyze/analyze_richness.py",
        "### scripts/process/check_synthetic_input.R",
        "### scripts/process/make_synthetic_input.py",
    ]
    assert "| `data/output/stats.json` |" in text
    assert "| `data/input/synthetic_plots.parquet` |" in text
    assert build_bundle(blind_node) == text  # deterministic


def test_bundle_never_opens_reviews(blind_node: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    opened: list[str] = []
    original_read_text = Path.read_text
    original_iterdir = Path.iterdir

    def spy_read_text(self: Path, *args: Any, **kwargs: Any) -> str:
        opened.append(str(self))
        return original_read_text(self, *args, **kwargs)

    def spy_iterdir(self: Path, *args: Any, **kwargs: Any) -> Any:
        opened.append(str(self))
        return original_iterdir(self, *args, **kwargs)

    monkeypatch.setattr(Path, "read_text", spy_read_text)
    monkeypatch.setattr(Path, "iterdir", spy_iterdir)
    build_bundle(blind_node)
    assert not any("reviews" in Path(p).parts for p in opened)


def test_bundle_missing_node_fails_cleanly(tmp_path: Path) -> None:
    proc = run(["tools/prepare_review_bundle.py", str(tmp_path / "nope"), "--out", str(tmp_path / "b.md")])
    assert proc.returncode == 1
    assert "error:" in proc.stderr


# ---------------------------------------------------------------- schema validation


def test_rubric_review_passes_both_schemas() -> None:
    review = make_review()
    Draft202012Validator(RUBRIC_V1_REVIEW_SCHEMA).validate(review)
    Draft202012Validator(REVIEW_SCHEMA).validate(review)


def test_example_node_review_artifacts_remain_valid() -> None:
    validator = Draft202012Validator(REVIEW_SCHEMA)
    for path in sorted((EXAMPLE / "reviews").glob("*.json")):
        validator.validate(json.loads(path.read_text(encoding="utf-8")))
    proc = run(["tools/validate_node.py", str(EXAMPLE)])
    assert proc.returncode == 0, proc.stdout


@pytest.mark.parametrize(
    "mutate",
    [
        lambda r: r.pop("verdict"),
        lambda r: r.pop("criteria"),
        lambda r: r["criteria"].pop("claim_calibration"),
        lambda r: r.__setitem__("verdict", "maybe"),
        lambda r: r.__setitem__("escalate_to_human", "yes"),
        lambda r: r["criteria"]["methods_stats_rigor"].__setitem__("rating", "bad"),
        lambda r: r.__setitem__("extra_field", 1),
        lambda r: r.__setitem__("rubric_version", "v2"),
    ],
)
def test_invalid_rubric_reviews_fail(mutate: Any) -> None:
    review = make_review()
    mutate(review)
    assert list(Draft202012Validator(RUBRIC_V1_REVIEW_SCHEMA).iter_errors(review))
    assert list(Draft202012Validator(REVIEW_SCHEMA).iter_errors(review))


def test_empty_object_still_invalid() -> None:
    assert list(Draft202012Validator(REVIEW_SCHEMA).iter_errors({}))


# ---------------------------------------------------------------- aggregation rule


@pytest.mark.parametrize(
    ("verdicts", "escalate", "round_no", "expected"),
    [
        (["accept", "accept", "accept"], False, 1, "accept"),
        (["accept", "accept", "accept"], False, 2, "accept"),
        (["accept", "accept", "revise"], False, 1, "escalate_to_human"),
        (["revise", "accept", "accept"], False, 2, "escalate_to_human"),
        (["accept", "accept", "accept"], True, 1, "escalate_to_human"),
        (["accept", "accept", "accept"], True, 2, "escalate_to_human"),
        (["accept", "revise", "revise"], True, 1, "escalate_to_human"),
        (["accept", "accept", "reject"], False, 1, "revise"),
        (["accept", "accept", "reject"], False, 2, "reject"),
        (["accept", "revise", "reject"], False, 1, "revise"),
        (["accept", "revise", "reject"], False, 2, "reject"),
        (["revise", "revise", "accept"], False, 1, "revise"),
        (["revise", "revise", "revise"], False, 1, "revise"),
        (["revise", "revise", "accept"], False, 2, "reject"),
        (["revise", "revise", "revise"], False, 2, "reject"),
        (["reject", "reject", "accept"], False, 1, "reject"),
        (["reject", "reject", "revise"], False, 2, "reject"),
        (["reject", "reject", "reject"], False, 1, "reject"),
    ],
)
def test_aggregation_branches(verdicts: list[str], escalate: bool, round_no: int, expected: str) -> None:
    decision, _rule = aggregate(verdicts, [escalate, False, False], round_no)
    assert decision == expected


def run_aggregate(tmp_path: Path, reviews: list[dict[str, Any]], round_no: int) -> tuple[subprocess.CompletedProcess[str], Path, Path]:
    paths = [write_json(tmp_path / f"r{i}.json", review) for i, review in enumerate(reviews, 1)]
    out_json = tmp_path / "editor-decision.json"
    out_md = tmp_path / "pr-comment.md"
    proc = run(
        [
            "tools/aggregate_reviews.py",
            *[str(p) for p in paths],
            "--node-id",
            "hyphae-2026-0001-synthetic",
            "--round",
            str(round_no),
            "--out-json",
            str(out_json),
            "--out-md",
            str(out_md),
        ]
    )
    return proc, out_json, out_md


def test_aggregate_cli_outputs(tmp_path: Path) -> None:
    reviews = [
        make_review("accept"),
        make_review("revise", required_fix="Add a spatial block bootstrap."),
        make_review("accept"),
    ]
    proc, out_json, out_md = run_aggregate(tmp_path, reviews, 1)
    assert proc.returncode == 0, proc.stderr
    decision = json.loads(out_json.read_text(encoding="utf-8"))
    for key in (
        "node_id",
        "round",
        "decision",
        "verdict_counts",
        "escalate_to_human",
        "escalation_reasons",
        "reviewers",
        "required_fixes",
        "falsification_checks",
        "generated_at",
    ):
        assert key in decision
    assert decision["node_id"] == "hyphae-2026-0001-synthetic"
    assert decision["round"] == 1
    assert decision["decision"] == "escalate_to_human"
    assert decision["verdict_counts"] == {"accept": 2, "revise": 1, "reject": 0}
    assert decision["escalate_to_human"] is False
    assert len(decision["reviewers"]) == 3
    assert decision["required_fixes"][0]["required_fix"] == "Add a spatial block bootstrap."
    assert len(decision["falsification_checks"]) == 3
    assert decision["generated_at"].endswith("Z")

    md = out_md.read_text(encoding="utf-8")
    assert "Editor decision: `escalate_to_human`" in md
    for label in ("Reviewer 1", "Reviewer 2", "Reviewer 3"):
        assert label in md
    assert "### Required fixes" in md
    assert "Add a spatial block bootstrap." in md
    assert "### Falsification checks" in md
    assert "Soil pH could drive both moisture and richness." in md


def test_aggregate_cli_escalation_reason_recorded(tmp_path: Path) -> None:
    proc, out_json, out_md = run_aggregate(
        tmp_path, [make_review("accept"), make_review("accept", escalate=True), make_review("accept")], 1
    )
    assert proc.returncode == 0, proc.stderr
    decision = json.loads(out_json.read_text(encoding="utf-8"))
    assert decision["decision"] == "escalate_to_human"
    assert decision["escalate_to_human"] is True
    assert decision["escalation_reasons"] == [{"reviewer": "Reviewer 2", "reason": "Surprising effect size."}]
    assert "Surprising effect size." in out_md.read_text(encoding="utf-8")


def test_aggregate_cli_reject_round2(tmp_path: Path) -> None:
    proc, out_json, _ = run_aggregate(
        tmp_path, [make_review("revise"), make_review("revise"), make_review("accept")], 2
    )
    assert proc.returncode == 0, proc.stderr
    assert json.loads(out_json.read_text(encoding="utf-8"))["decision"] == "reject"


def test_aggregate_cli_invalid_review_fails_cleanly(tmp_path: Path) -> None:
    bad = make_review("accept")
    del bad["falsification_check"]
    proc, out_json, out_md = run_aggregate(tmp_path, [make_review(), bad, make_review()], 1)
    assert proc.returncode == 1
    assert "not a valid rubric-v1 review" in proc.stderr
    assert "Traceback" not in proc.stderr
    assert not out_json.exists()
    assert not out_md.exists()


def test_aggregate_cli_legacy_review_rejected(tmp_path: Path) -> None:
    legacy = json.loads((EXAMPLE / "reviews" / "reviewer-a.json").read_text(encoding="utf-8"))
    proc, _, _ = run_aggregate(tmp_path, [legacy, make_review(), make_review()], 1)
    assert proc.returncode == 1
    assert "not a valid rubric-v1 review" in proc.stderr


def test_aggregate_cli_bad_json_fails_cleanly(tmp_path: Path) -> None:
    proc, _, _ = run_aggregate(tmp_path, [make_review(), make_review(), make_review()], 1)
    (tmp_path / "r2.json").write_text("{not json", encoding="utf-8")
    proc = run(
        [
            "tools/aggregate_reviews.py",
            str(tmp_path / "r1.json"),
            str(tmp_path / "r2.json"),
            str(tmp_path / "r3.json"),
            "--node-id",
            "hyphae-2026-0001-synthetic",
            "--round",
            "1",
            "--out-json",
            str(tmp_path / "d.json"),
            "--out-md",
            str(tmp_path / "d.md"),
        ]
    )
    assert proc.returncode == 1
    assert "not valid JSON" in proc.stderr


def test_aggregate_cli_rejects_round_3(tmp_path: Path) -> None:
    paths = [write_json(tmp_path / f"r{i}.json", make_review()) for i in range(3)]
    proc = run(
        [
            "tools/aggregate_reviews.py",
            *[str(p) for p in paths],
            "--node-id",
            "x",
            "--round",
            "3",
            "--out-json",
            str(tmp_path / "d.json"),
            "--out-md",
            str(tmp_path / "d.md"),
        ]
    )
    assert proc.returncode == 2
