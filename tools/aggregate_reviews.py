#!/usr/bin/env python3
"""Aggregate three rubric-v1 blind reviews into an editor decision.

Usage:
    python tools/aggregate_reviews.py <r1.json> <r2.json> <r3.json> \
        --node-id <id> --round <1|2> \
        --out-json <editor-decision.json> --out-md <pr-comment.md>

Aggregation rule (rubric/v1.md, refined for round 2 and majority reject):
  * any escalate_to_human: true                         -> escalate_to_human
  * 3/3 accept                                          -> accept
  * majority reject (2+ reject)                         -> reject (either round)
  * any reject (exactly 1) or 2+ revise                 -> revise on round 1, reject on round 2
  * 2 accept + 1 revise                                 -> escalate_to_human
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

try:
    from jsonschema import Draft202012Validator
except ImportError:  # pragma: no cover
    Draft202012Validator = None  # type: ignore[assignment]

REPO_ROOT = Path(__file__).resolve().parent.parent
REVIEW_SCHEMA = REPO_ROOT / "schema" / "review.schema.json"

CRITERIA = (
    "hypothesis_grounding",
    "data_scope_validity",
    "methods_stats_rigor",
    "reproducibility_consistency",
    "claim_calibration",
    "context_limitations",
)
VERDICTS = ("accept", "revise", "reject")
DECISIONS = ("accept", "revise", "reject", "escalate_to_human")

# The rubric-v1 output format, transcribed from rubric/v1.md. Kept in code so the
# aggregator checks the rubric contract even if schema/review.schema.json changes.
RUBRIC_V1_REVIEW_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "type": "object",
    "additionalProperties": False,
    "required": [
        "rubric_version",
        "reviewer_model",
        "criteria",
        "falsification_check",
        "evidence_strength",
        "verdict",
        "escalate_to_human",
        "escalation_reason",
        "summary",
    ],
    "properties": {
        "rubric_version": {"const": "v1"},
        "reviewer_model": {"type": "string", "minLength": 1},
        "criteria": {
            "type": "object",
            "additionalProperties": False,
            "required": list(CRITERIA),
            "properties": {
                name: {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["rating", "evidence", "required_fix"],
                    "properties": {
                        "rating": {"enum": ["pass", "minor", "major"]},
                        "evidence": {"type": "string", "minLength": 1},
                        "required_fix": {"type": ["string", "null"]},
                    },
                }
                for name in CRITERIA
            },
        },
        "falsification_check": {
            "type": "object",
            "additionalProperties": False,
            "required": ["alternative_explanation", "addressed_by_node"],
            "properties": {
                "alternative_explanation": {"type": "string", "minLength": 1},
                "addressed_by_node": {"type": "boolean"},
            },
        },
        "evidence_strength": {"enum": ["compelling", "solid", "incomplete", "inadequate"]},
        "verdict": {"enum": list(VERDICTS)},
        "escalate_to_human": {"type": "boolean"},
        "escalation_reason": {"type": ["string", "null"]},
        "summary": {"type": "string", "minLength": 1},
    },
}


class ReviewError(Exception):
    """Raised when reviews cannot be aggregated."""


def _schema_messages(instance: Any, schema: dict[str, Any]) -> list[str]:
    validator = Draft202012Validator(schema)
    messages = []
    for issue in sorted(validator.iter_errors(instance), key=lambda e: list(e.absolute_path)):
        where = "/".join(str(part) for part in issue.absolute_path) or "<root>"
        messages.append(f"{where}: {issue.message}")
    return messages


def load_review(path: Path, review_schema: dict[str, Any] | None) -> dict[str, Any]:
    if not path.is_file():
        raise ReviewError(f"Review file not found: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise ReviewError(f"{path} is not valid JSON: {exc}") from exc
    problems = [f"rubric/v1 output schema: {m}" for m in _schema_messages(payload, RUBRIC_V1_REVIEW_SCHEMA)]
    if review_schema is not None:
        problems += [f"schema/review.schema.json: {m}" for m in _schema_messages(payload, review_schema)]
    if problems:
        raise ReviewError(f"{path} is not a valid rubric-v1 review:\n  " + "\n  ".join(problems))
    return payload


def aggregate(verdicts: list[str], escalations: list[bool], round_no: int) -> tuple[str, str]:
    """Return (decision, rule) for three verdicts."""
    if len(verdicts) != 3:
        raise ReviewError("Exactly three reviews are required.")
    if round_no not in (1, 2):
        raise ReviewError("Round must be 1 or 2.")
    counts = Counter(verdicts)
    if any(escalations):
        return "escalate_to_human", "At least one reviewer set escalate_to_human: true."
    if counts["accept"] == 3:
        return "accept", "3/3 reviewers voted accept."
    if counts["reject"] >= 2:
        return "reject", f"Majority reject ({counts['reject']}/3 reject)."
    if counts["reject"] >= 1 or counts["revise"] >= 2:
        if round_no == 1:
            return "revise", "Any reject or 2+ revise on round 1: return to the author for revision."
        return "reject", "Any reject or 2+ revise on round 2: no revision rounds remain."
    if counts["accept"] == 2 and counts["revise"] == 1:
        return "escalate_to_human", "Split decision (2 accept, 1 revise): a human breaks the tie."
    raise ReviewError(f"Unhandled verdict combination: {verdicts}")  # pragma: no cover


def build_decision(
    reviews: list[dict[str, Any]],
    labels: list[str],
    node_id: str,
    round_no: int,
    generated_at: str | None = None,
) -> dict[str, Any]:
    verdicts = [r["verdict"] for r in reviews]
    escalations = [bool(r["escalate_to_human"]) for r in reviews]
    decision, rule = aggregate(verdicts, escalations, round_no)
    counts = Counter(verdicts)

    escalation_reasons: list[dict[str, str]] = []
    for label, review in zip(labels, reviews):
        if review["escalate_to_human"]:
            escalation_reasons.append(
                {"reviewer": label, "reason": review["escalation_reason"] or "(no reason given)"}
            )
    if decision == "escalate_to_human" and not escalation_reasons:
        escalation_reasons.append({"reviewer": "editor", "reason": rule})

    required_fixes = []
    for label, review in zip(labels, reviews):
        for criterion in CRITERIA:
            entry = review["criteria"][criterion]
            fix = entry["required_fix"]
            if fix is not None and str(fix).strip():
                required_fixes.append(
                    {
                        "reviewer": label,
                        "criterion": criterion,
                        "rating": entry["rating"],
                        "required_fix": fix,
                    }
                )

    falsification_checks = [
        {
            "reviewer": label,
            "alternative_explanation": review["falsification_check"]["alternative_explanation"],
            "addressed_by_node": review["falsification_check"]["addressed_by_node"],
        }
        for label, review in zip(labels, reviews)
    ]

    return {
        "node_id": node_id,
        "round": round_no,
        "decision": decision,
        "decision_rule": rule,
        "verdict_counts": {v: counts[v] for v in VERDICTS},
        "escalate_to_human": any(escalations),
        "escalation_reasons": escalation_reasons,
        "reviewers": [
            {
                "reviewer": label,
                "reviewer_model": review["reviewer_model"],
                "verdict": review["verdict"],
                "evidence_strength": review["evidence_strength"],
                "escalate_to_human": review["escalate_to_human"],
                "escalation_reason": review["escalation_reason"],
                "ratings": {c: review["criteria"][c]["rating"] for c in CRITERIA},
                "summary": review["summary"],
            }
            for label, review in zip(labels, reviews)
        ],
        "required_fixes": required_fixes,
        "falsification_checks": falsification_checks,
        "generated_at": generated_at
        or datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
    }


def _cell(text: Any) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ").strip()


def render_markdown(decision: dict[str, Any], reviews: list[dict[str, Any]]) -> str:
    lines: list[str] = []
    lines.append(f"## Editor decision: `{decision['decision']}`")
    lines.append("")
    lines.append(f"- **Node:** `{decision['node_id']}`")
    lines.append(f"- **Round:** {decision['round']}")
    lines.append(f"- **Rule applied:** {decision['decision_rule']}")
    vc = decision["verdict_counts"]
    lines.append(
        f"- **Verdicts:** accept {vc['accept']}, revise {vc['revise']}, reject {vc['reject']}"
    )
    lines.append(f"- **Any reviewer escalated:** {'yes' if decision['escalate_to_human'] else 'no'}")
    lines.append("")

    if decision["escalation_reasons"]:
        lines.append("### Escalation reasons")
        lines.append("")
        for item in decision["escalation_reasons"]:
            lines.append(f"- **{item['reviewer']}:** {item['reason']}")
        lines.append("")

    lines.append("### Reviews")
    lines.append("")
    header = "| Reviewer | Verdict | Evidence | Escalate | " + " | ".join(CRITERIA) + " |"
    lines.append(header)
    lines.append("| --- | --- | --- | --- | " + " | ".join("---" for _ in CRITERIA) + " |")
    for reviewer in decision["reviewers"]:
        ratings = " | ".join(reviewer["ratings"][c] for c in CRITERIA)
        lines.append(
            f"| {reviewer['reviewer']} | {reviewer['verdict']} | {reviewer['evidence_strength']} | "
            f"{'yes' if reviewer['escalate_to_human'] else 'no'} | {ratings} |"
        )
    lines.append("")
    for reviewer, review in zip(decision["reviewers"], reviews):
        lines.append(f"#### {reviewer['reviewer']} ({reviewer['verdict']})")
        lines.append("")
        lines.append(review["summary"].strip())
        lines.append("")
        for criterion in CRITERIA:
            entry = review["criteria"][criterion]
            lines.append(f"- **{criterion}** ({entry['rating']}): {entry['evidence'].strip()}")
        lines.append("")

    lines.append("### Required fixes")
    lines.append("")
    if decision["required_fixes"]:
        for fix in decision["required_fixes"]:
            lines.append(
                f"- **{fix['reviewer']} / {fix['criterion']}** ({fix['rating']}): {fix['required_fix'].strip()}"
            )
    else:
        lines.append("_None._")
    lines.append("")

    lines.append("### Falsification checks")
    lines.append("")
    for check in decision["falsification_checks"]:
        addressed = "yes" if check["addressed_by_node"] else "no"
        lines.append(
            f"- **{check['reviewer']}:** {check['alternative_explanation'].strip()} "
            f"(addressed by Node: {addressed})"
        )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Aggregate three rubric-v1 blind reviews.")
    parser.add_argument("reviews", nargs=3, type=Path, help="Three reviewer JSON files")
    parser.add_argument("--node-id", required=True)
    parser.add_argument("--round", dest="round_no", type=int, choices=(1, 2), required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-md", type=Path, required=True)
    parser.add_argument(
        "--review-schema",
        type=Path,
        default=REVIEW_SCHEMA,
        help="Repository review schema (default: <repo_root>/schema/review.schema.json)",
    )
    args = parser.parse_args(argv)

    if Draft202012Validator is None:
        print("error: jsonschema is required. Install with: pip install jsonschema", file=sys.stderr)
        return 2
    try:
        review_schema = None
        if args.review_schema.is_file():
            review_schema = json.loads(args.review_schema.read_text(encoding="utf-8"))
        else:
            raise ReviewError(f"Review schema not found: {args.review_schema}")
        loaded = [load_review(path, review_schema) for path in args.reviews]
        labels = [f"Reviewer {i}" for i in range(1, 4)]
        decision = build_decision(loaded, labels, args.node_id, args.round_no)
    except (ReviewError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    for out in (args.out_json, args.out_md):
        out.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(decision, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    args.out_md.write_text(render_markdown(decision, loaded), encoding="utf-8")
    print(f"Decision for {args.node_id} (round {args.round_no}): {decision['decision']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
