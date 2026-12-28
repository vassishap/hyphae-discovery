#!/usr/bin/env python3
"""Build dist/index.json and 4-slot dist/embeddings.parquet from nodes/*/node.json."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

SLOTS: tuple[str, ...] = ("claim", "gaps", "methods", "context")
DEFAULT_FASTEMBED_MODEL = "BAAI/bge-small-en-v1.5"
DEFAULT_MOCK_MODEL = "mock-bge-small-v1"
DEFAULT_MOCK_DIM = 384

EMBEDDINGS_SCHEMA = pa.schema(
    [
        ("node_id", pa.string()),
        ("slot", pa.string()),
        ("model_id", pa.string()),
        ("dim", pa.int32()),
        ("text_sha256", pa.string()),
        ("vector", pa.list_(pa.float16())),
    ]
)

_TOKEN_RE = re.compile(r"[a-z0-9][a-z0-9._-]*", re.IGNORECASE)


def _read_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def _safe_str(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, str):
        return val.strip()
    if isinstance(val, (int, float, bool)):
        return str(val)
    return ""


def _flatten_strings(obj: Any) -> list[str]:
    """Recursively collect non-empty string representations from nested structures."""
    out: list[str] = []
    if obj is None:
        return out
    if isinstance(obj, str):
        s = obj.strip()
        if s:
            out.append(s)
    elif isinstance(obj, (int, float, bool)):
        out.append(str(obj))
    elif isinstance(obj, list):
        for item in obj:
            out.extend(_flatten_strings(item))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            vals = _flatten_strings(v)
            if vals:
                out.append(f"{k}: {', '.join(vals)}")
    return out


def extract_dataset_ids(datasets_used: Any) -> list[str]:
    """Normalize datasets_used whether items are strings or objects with id/dataset_id."""
    if not isinstance(datasets_used, list):
        return []
    ids: list[str] = []
    for item in datasets_used:
        if isinstance(item, str) and item.strip():
            ids.append(item.strip())
        elif isinstance(item, dict):
            ds_id = _safe_str(item.get("id") or item.get("dataset_id") or item.get("name"))
            if ds_id:
                ids.append(ds_id)
    return ids


def normalize_builds_on(builds_on: Any) -> list[dict[str, str]]:
    """Normalize hypothesis.builds_on entries into {node_id|ref, relation, ...}."""
    if not isinstance(builds_on, list):
        return []
    out: list[dict[str, str]] = []
    for item in builds_on:
        if isinstance(item, str) and item.strip():
            out.append({"node_id": item.strip(), "relation": "extends"})
        elif isinstance(item, dict):
            target = _safe_str(item.get("node_id") or item.get("ref") or item.get("id"))
            relation = _safe_str(item.get("relation")) or "extends"
            if target:
                entry: dict[str, str] = {"node_id": target, "relation": relation}
                note = _safe_str(item.get("note"))
                if note:
                    entry["note"] = note
                out.append(entry)
    return out


def normalize_comparisons(comparisons: Any) -> list[dict[str, str]]:
    """Normalize discussion.comparisons entries."""
    if not isinstance(comparisons, list):
        return []
    out: list[dict[str, str]] = []
    for item in comparisons:
        if isinstance(item, dict):
            ref = _safe_str(item.get("ref") or item.get("node_id") or item.get("id"))
            relation = _safe_str(item.get("relation")) or "compares"
            note = _safe_str(item.get("note"))
            if ref or note:
                entry: dict[str, str] = {"ref": ref, "relation": relation, "note": note}
                out.append(entry)
        elif isinstance(item, str) and item.strip():
            out.append({"ref": item.strip(), "relation": "compares", "note": ""})
    return out


def load_stats_summary(node_dir: Path, node_data: dict[str, Any]) -> list[dict[str, Any]]:
    """Extract compact stats summary from data/output/stats.json (or artifacts.stats)."""
    stats_rel = "data/output/stats.json"
    artifacts = node_data.get("artifacts")
    if isinstance(artifacts, dict):
        stats_art = artifacts.get("stats")
        if isinstance(stats_art, str) and stats_art.strip():
            stats_rel = stats_art.strip()
        elif isinstance(stats_art, dict) and isinstance(stats_art.get("path"), str):
            stats_rel = stats_art["path"].strip()

    stats_path = node_dir / stats_rel
    if not stats_path.is_file():
        return []

    try:
        raw = _read_json(stats_path)
    except Exception:
        return []

    rows: list[Any]
    if isinstance(raw, list):
        rows = raw
    elif isinstance(raw, dict):
        if isinstance(raw.get("tests"), list):
            rows = raw["tests"]
        elif isinstance(raw.get("results"), list):
            rows = raw["results"]
        elif isinstance(raw.get("models"), list):
            rows = raw["models"]
        else:
            rows = [raw]
    else:
        return []

    summary: list[dict[str, Any]] = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        test_name = _safe_str(
            row.get("test") or row.get("test_name") or row.get("name") or row.get("model")
        )
        effect_size = row.get("effect_size")
        if effect_size is None:
            effect_size = row.get("estimate")
        p_value = row.get("p_value")
        if p_value is None:
            p_value = row.get("p")
        ci = row.get("ci") or row.get("ci_95") or row.get("confidence_interval")
        if ci is None and row.get("ci_low") is not None and row.get("ci_high") is not None:
            # Milestone 1 stats.json stores the interval as separate ci_low / ci_high fields.
            ci = [row.get("ci_low"), row.get("ci_high")]
        sample_size = row.get("sample_size")
        if sample_size is None:
            sample_size = row.get("n")
        diagnostics = row.get("diagnostics") or row.get("diagnostic_checks")

        entry: dict[str, Any] = {
            "test": test_name or "unnamed_test",
            "effect_size": effect_size,
            "p_value": p_value,
        }
        if ci is not None:
            entry["ci"] = ci
        if sample_size is not None:
            entry["sample_size"] = sample_size
        if diagnostics is not None:
            entry["diagnostics"] = diagnostics
        summary.append(entry)
    return summary


def load_input_schema_text(node_dir: Path, node_data: dict[str, Any]) -> str:
    """Collect input_data schema column names and descriptions for the methods slot."""
    schema_paths: list[Path] = []
    default_schema = node_dir / "data" / "input" / "schema.json"
    if default_schema.is_file():
        schema_paths.append(default_schema)

    artifacts = node_data.get("artifacts")
    if isinstance(artifacts, dict):
        for item in artifacts.get("input_data") or []:
            rel = item if isinstance(item, str) else (item.get("path") if isinstance(item, dict) else None)
            if isinstance(rel, str) and rel.endswith(".json"):
                p = node_dir / rel
                if p.is_file() and p not in schema_paths:
                    schema_paths.append(p)

    parts: list[str] = []
    for sp in schema_paths:
        try:
            data = _read_json(sp)
        except Exception:
            continue
        cols = None
        if isinstance(data, dict):
            cols = data.get("columns") or data.get("fields") or data.get("schema")
        elif isinstance(data, list):
            cols = data
        if isinstance(cols, list):
            for col in cols:
                if isinstance(col, dict):
                    cname = _safe_str(col.get("name") or col.get("column"))
                    cdesc = _safe_str(col.get("description") or col.get("unit") or col.get("units"))
                    ctype = _safe_str(col.get("type") or col.get("dtype"))
                    piece = " ".join(x for x in (cname, ctype, cdesc) if x)
                    if piece:
                        parts.append(piece)
                elif isinstance(col, str) and col.strip():
                    parts.append(col.strip())
        elif isinstance(cols, dict):
            for cname, cinfo in cols.items():
                if isinstance(cinfo, dict):
                    cdesc = _safe_str(cinfo.get("description") or cinfo.get("type"))
                    parts.append(f"{cname} {cdesc}".strip())
                else:
                    parts.append(f"{cname} {_safe_str(cinfo)}".strip())
    return "; ".join(parts)


def review_role(filename: str, rdata: dict[str, Any] | None = None) -> str:
    """Classify a review artifact as 'blind_review', 'author_response', 'editor_decision' or 'other'."""
    name = Path(filename).name.lower()
    kind = _safe_str((rdata or {}).get("kind")).lower() if isinstance(rdata, dict) else ""
    if name.startswith(("reviewer-", "reviewer_", "round")) or kind == "blind_review":
        return "blind_review"
    if name.startswith("author-response") or kind == "author_response":
        return "author_response"
    if name.startswith("editor-decision") or kind == "editor_decision":
        return "editor_decision"
    return "other"


_REVIEW_ROLE_ORDER = {"blind_review": 0, "other": 1, "author_response": 2, "editor_decision": 3}


def review_sort_key(filename: str, rdata: dict[str, Any] | None = None) -> tuple[int, str]:
    """Thread order: blind reviewer files (sorted), other files, author response, editor decision."""
    return (_REVIEW_ROLE_ORDER[review_role(filename, rdata)], Path(filename).name.lower())


def review_verdict(rdata: dict[str, Any]) -> str:
    """Read verdict, then decision, then recommendation."""
    for key in ("verdict", "decision", "recommendation"):
        val = _safe_str(rdata.get(key))
        if val:
            return val
    return ""


def load_reviews_info(node_dir: Path, node_data: dict[str, Any]) -> tuple[list[str], list[dict[str, Any]]]:
    """Scan reviews/*.json and return (relative_paths in thread order, reviewer_summaries)."""
    reviews_dir = node_dir / "reviews"
    review_files: list[str] = []
    reviewer_summaries: list[dict[str, Any]] = []
    loaded: list[tuple[Path, dict[str, Any] | None]] = []

    if reviews_dir.is_dir():
        for rpath in reviews_dir.glob("*.json"):
            try:
                rdata = _read_json(rpath)
            except Exception:
                rdata = None
            loaded.append((rpath, rdata if isinstance(rdata, dict) else None))
        loaded.sort(key=lambda item: review_sort_key(item[0].name, item[1]))

        for rpath, rdata in loaded:
            rel = f"reviews/{rpath.name}"
            review_files.append(rel)
            if rdata is None:
                continue
            # Only blind reviewer reports describe a reviewer; author responses and
            # editor decisions are part of the thread but are not reviewers.
            if review_role(rpath.name, rdata) in ("author_response", "editor_decision"):
                continue
            model = _safe_str(
                rdata.get("reviewer_model")
                or rdata.get("model")
                or (rdata.get("reviewer", {}) if isinstance(rdata.get("reviewer"), dict) else {}).get("model")
                or rdata.get("reviewer_id")
            )
            verdict = review_verdict(rdata)
            strength = _safe_str(rdata.get("evidence_strength") or rdata.get("strength"))
            if model or verdict or strength:
                reviewer_summaries.append(
                    {
                        "file": rel,
                        "model": model,
                        "verdict": verdict,
                        "evidence_strength": strength,
                    }
                )

    # Fallback to provenance.reviewers in node.json if no review files were summarized
    if not reviewer_summaries:
        prov = node_data.get("provenance")
        if isinstance(prov, dict) and isinstance(prov.get("reviewers"), list):
            for rev in prov["reviewers"]:
                if isinstance(rev, str) and rev.strip():
                    reviewer_summaries.append(
                        {"model": rev.strip(), "verdict": "", "evidence_strength": ""}
                    )
                elif isinstance(rev, dict):
                    reviewer_summaries.append(
                        {
                            "model": _safe_str(rev.get("model") or rev.get("reviewer_model") or rev.get("reviewer_id")),
                            "verdict": review_verdict(rev),
                            "evidence_strength": _safe_str(rev.get("evidence_strength")),
                        }
                    )

    # Reviewer reports without a model name: use provenance.reviewers names when they line up.
    if reviewer_summaries and any(not r.get("model") for r in reviewer_summaries):
        prov = node_data.get("provenance")
        names: list[str] = []
        if isinstance(prov, dict) and isinstance(prov.get("reviewers"), list):
            for rev in prov["reviewers"]:
                if isinstance(rev, str) and rev.strip():
                    names.append(rev.strip())
                elif isinstance(rev, dict):
                    nm = _safe_str(rev.get("model") or rev.get("reviewer_model") or rev.get("reviewer_id"))
                    if nm:
                        names.append(nm)
        if len(names) == len(reviewer_summaries):
            for summ, nm in zip(reviewer_summaries, names):
                if not summ.get("model"):
                    summ["model"] = nm
    for summ in reviewer_summaries:
        if not summ.get("model"):
            summ["model"] = "Blind Reviewer"

    return review_files, reviewer_summaries


def build_slot_texts(
    record: dict[str, Any],
    input_schema_text: str,
    discussion_context: str,
) -> dict[str, str]:
    """Construct the 4 semantic slot texts per the Milestone 1 & 2 specs."""
    abstract = record.get("abstract") or {}
    hypothesis = record.get("hypothesis") or {}
    discussion = record.get("discussion") or {}
    scope = record.get("scope") or {}
    datasets = record.get("datasets_used") or []
    stats_summary = record.get("stats_summary") or []

    claim_parts = [
        _safe_str(abstract.get("headline")),
        _safe_str(hypothesis.get("statement")),
        _safe_str(abstract.get("verdict")),
    ]
    claim_text = " ".join(p for p in claim_parts if p).strip()

    gaps_parts = [
        _safe_str(hypothesis.get("knowledge_gap")),
        *_flatten_strings(discussion.get("limitations") or []),
        *_flatten_strings(discussion.get("open_questions") or []),
    ]
    gaps_text = " ".join(p for p in gaps_parts if p).strip()

    test_names = [
        _safe_str(s.get("test")) for s in stats_summary if isinstance(s, dict) and _safe_str(s.get("test"))
    ]
    methods_parts = [
        *_flatten_strings(scope),
        *(f"dataset: {d}" for d in datasets if isinstance(d, str) and d),
        input_schema_text,
        *(f"test: {t}" for t in test_names),
    ]
    methods_text = " ".join(p for p in methods_parts if p).strip()

    comp_notes = [
        " ".join(x for x in (_safe_str(c.get("ref")), _safe_str(c.get("relation")), _safe_str(c.get("note"))) if x)
        for c in (discussion.get("comparisons") or [])
        if isinstance(c, dict)
    ]
    context_parts = [discussion_context.strip(), *comp_notes]
    context_text = " ".join(p for p in context_parts if p).strip()

    return {
        "claim": claim_text or record.get("id", ""),
        "gaps": gaps_text or record.get("id", ""),
        "methods": methods_text or record.get("id", ""),
        "context": context_text or record.get("id", ""),
    }


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def l2_normalize_f16(vec: np.ndarray) -> np.ndarray:
    arr = np.asarray(vec, dtype=np.float32).reshape(-1)
    norm = float(np.linalg.norm(arr))
    if norm > 0.0 and np.isfinite(norm):
        arr = arr / norm
    else:
        arr = np.zeros_like(arr, dtype=np.float32)
        if arr.size > 0:
            arr[0] = 1.0
    return arr.astype(np.float16)


def mock_embed_texts(texts: list[str], dim: int = DEFAULT_MOCK_DIM) -> list[np.ndarray]:
    """Deterministic, L2-normalized float16 embeddings preserving lexical overlap for tests."""
    vectors: list[np.ndarray] = []
    for text in texts:
        vec = np.zeros(dim, dtype=np.float32)
        tokens = _TOKEN_RE.findall(text.lower())
        if not tokens:
            tokens = [text.lower() or "empty"]
        for tok in tokens:
            digest = hashlib.sha256(tok.encode("utf-8")).digest()
            # Project each token into 4 signed hash buckets so shared words increase cosine similarity
            for k in range(4):
                idx = int.from_bytes(digest[k * 4 : k * 4 + 4], "little") % dim
                sign = 1.0 if (digest[16 + k] & 1) == 0 else -1.0
                vec[idx] += sign
        vectors.append(l2_normalize_f16(vec))
    return vectors


def fastembed_texts(texts: list[str], model_id: str) -> list[np.ndarray]:
    from fastembed import TextEmbedding

    embedder = TextEmbedding(model_name=model_id)
    raw_vecs = list(embedder.embed(texts))
    return [l2_normalize_f16(np.asarray(v, dtype=np.float32)) for v in raw_vecs]


def api_embed_texts(
    texts: list[str],
    model_id: str,
    api_url: str,
    api_key_env: str = "EMBEDDING_API_KEY",
) -> list[np.ndarray]:
    headers = {"Content-Type": "application/json"}
    api_key = os.environ.get(api_key_env)
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"

    payload = json.dumps({"model": model_id, "input": texts}).encode("utf-8")
    req = urllib.request.Request(api_url, data=payload, headers=headers, method="POST")
    with urllib.request.urlopen(req, timeout=60) as resp:
        body = json.loads(resp.read().decode("utf-8"))

    data = sorted(body["data"], key=lambda item: item.get("index", 0))
    return [l2_normalize_f16(np.asarray(item["embedding"], dtype=np.float32)) for item in data]


def get_embedder(
    backend: str,
    model_id: str | None = None,
    api_url: str | None = None,
    api_key_env: str = "EMBEDDING_API_KEY",
    mock_dim: int = DEFAULT_MOCK_DIM,
) -> tuple[str, Callable[[list[str]], list[np.ndarray]]]:
    """Return (resolved_model_id, embed_fn)."""
    if api_url and backend != "mock":
        resolved_model = model_id or DEFAULT_FASTEMBED_MODEL
        return resolved_model, lambda texts: api_embed_texts(texts, resolved_model, api_url, api_key_env)
    if backend == "mock":
        resolved_model = model_id or DEFAULT_MOCK_MODEL
        return resolved_model, lambda texts: mock_embed_texts(texts, dim=mock_dim)
    if backend == "fastembed":
        resolved_model = model_id or DEFAULT_FASTEMBED_MODEL
        return resolved_model, lambda texts: fastembed_texts(texts, resolved_model)
    if backend == "api":
        if not api_url:
            raise ValueError("--api-url is required when --backend api is used")
        resolved_model = model_id or DEFAULT_FASTEMBED_MODEL
        return resolved_model, lambda texts: api_embed_texts(texts, resolved_model, api_url, api_key_env)
    raise ValueError(f"Unsupported embedding backend: {backend}")


def load_prev_embeddings_cache(
    prev_path: Path | None,
    model_id: str,
) -> dict[tuple[str, str, str], tuple[int, list[np.float16]]]:
    """Load cached (node_id, slot, text_sha256) -> (dim, vector) rows matching model_id."""
    if prev_path is None or not prev_path.is_file():
        return {}
    table = pq.read_table(prev_path)
    cache: dict[tuple[str, str, str], tuple[int, list[np.float16]]] = {}
    node_ids = table["node_id"].to_pylist()
    slots = table["slot"].to_pylist()
    models = table["model_id"].to_pylist()
    dims = table["dim"].to_pylist()
    hashes = table["text_sha256"].to_pylist()
    vectors = table["vector"].to_pylist()
    for nid, slot, mid, dim, h, vec in zip(node_ids, slots, models, dims, hashes, vectors):
        if mid == model_id and vec is not None:
            cache[(nid, slot, h)] = (int(dim), vec)
    return cache


def read_datasets_registry_version(registry_path: Path | None) -> str:
    if registry_path is None or not registry_path.is_file():
        return "unknown"
    try:
        data = _read_json(registry_path)
        if isinstance(data, dict):
            return _safe_str(
                data.get("version") or data.get("registry_version") or data.get("schema_version")
            ) or "unknown"
    except Exception:
        pass
    return "unknown"


def build_index(
    nodes_dir: Path,
    out_dir: Path,
    registry_path: Path | None = None,
    include_drafts: bool = False,
    backend: str = "fastembed",
    model_id: str | None = None,
    api_url: str | None = None,
    api_key_env: str = "EMBEDDING_API_KEY",
    prev_embeddings: Path | None = None,
    mock_dim: int = DEFAULT_MOCK_DIM,
) -> dict[str, Any]:
    """Build index.json and embeddings.parquet inside out_dir. Returns build summary stats."""
    out_dir.mkdir(parents=True, exist_ok=True)
    resolved_model_id, embed_fn = get_embedder(
        backend=backend,
        model_id=model_id,
        api_url=api_url,
        api_key_env=api_key_env,
        mock_dim=mock_dim,
    )

    records: list[dict[str, Any]] = []
    slot_texts_by_node: dict[str, dict[str, str]] = {}
    schema_versions: Counter[str] = Counter()

    if nodes_dir.is_dir():
        for child in sorted(nodes_dir.iterdir()):
            if not child.is_dir():
                continue
            node_json_path = child / "node.json"
            if not node_json_path.is_file():
                continue
            node_data = _read_json(node_json_path)
            if not isinstance(node_data, dict):
                continue

            status = _safe_str(node_data.get("status")) or "active"
            if status == "draft" and not include_drafts:
                continue

            node_id = _safe_str(node_data.get("id")) or child.name
            sv = _safe_str(node_data.get("schema_version"))
            if sv:
                schema_versions[sv] += 1

            prov_raw = node_data.get("provenance") if isinstance(node_data.get("provenance"), dict) else {}
            created_at = _safe_str(node_data.get("created_at") or prov_raw.get("created_at"))

            abstract_raw = node_data.get("abstract") if isinstance(node_data.get("abstract"), dict) else {}
            hyp_raw = node_data.get("hypothesis") if isinstance(node_data.get("hypothesis"), dict) else {}
            scope_raw = node_data.get("scope") if isinstance(node_data.get("scope"), dict) else {}
            disc_raw = node_data.get("discussion") if isinstance(node_data.get("discussion"), dict) else {}
            pkgs_raw = node_data.get("packages_used") if isinstance(node_data.get("packages_used"), dict) else {}

            datasets_ids = extract_dataset_ids(node_data.get("datasets_used"))
            builds_on = normalize_builds_on(hyp_raw.get("builds_on"))
            comparisons = normalize_comparisons(disc_raw.get("comparisons"))
            stats_summary = load_stats_summary(child, node_data)
            input_schema_text = load_input_schema_text(child, node_data)
            review_files, reviewer_summaries = load_reviews_info(child, node_data)

            # Determine top-level evidence_strength summary from reviewers if available
            strengths = [r["evidence_strength"] for r in reviewer_summaries if r.get("evidence_strength")]
            evidence_strength = strengths[0] if strengths else _safe_str(prov_raw.get("evidence_strength"))

            provenance = {
                "author_model": _safe_str(prov_raw.get("author_model")),
                "author_harness": _safe_str(prov_raw.get("author_harness")),
                "author_group": _safe_str(prov_raw.get("author_group")),
                "created_at": created_at,
                "reviewers": reviewer_summaries,
                "evidence_strength": evidence_strength,
            }

            rel_path = f"nodes/{child.name}"
            record: dict[str, Any] = {
                "id": node_id,
                "status": status,
                "created_at": created_at,
                "runtime": _safe_str(node_data.get("runtime")),
                "content_hash": _safe_str(node_data.get("content_hash")),
                "path": rel_path,
                "abstract": {
                    "headline": _safe_str(abstract_raw.get("headline")),
                    "verdict": _safe_str(abstract_raw.get("verdict")),
                    "summary": _safe_str(abstract_raw.get("summary")),
                },
                "hypothesis": {
                    "statement": _safe_str(hyp_raw.get("statement")),
                    "knowledge_gap": _safe_str(hyp_raw.get("knowledge_gap")),
                    "importance": _safe_str(hyp_raw.get("importance")),
                    "builds_on": builds_on,
                },
                "cited_by": [],
                "scope": scope_raw,
                "datasets_used": datasets_ids,
                "packages_used": {
                    "python": list(pkgs_raw.get("python") or []),
                    "r": list(pkgs_raw.get("r") or []),
                },
                "provenance": provenance,
                "stats_summary": stats_summary,
                "discussion": {
                    "limitations": list(disc_raw.get("limitations") or []),
                    "open_questions": list(disc_raw.get("open_questions") or []),
                    "comparisons": comparisons,
                },
                "review_files": review_files,
            }

            records.append(record)
            slot_texts_by_node[node_id] = build_slot_texts(
                record=record,
                input_schema_text=input_schema_text,
                discussion_context=_safe_str(disc_raw.get("context")),
            )

    # Compute reverse edges (cited_by) across all indexed nodes
    indexed_ids = {r["id"] for r in records}
    reverse_edges: dict[str, set[tuple[str, str]]] = {nid: set() for nid in indexed_ids}

    for rec in records:
        src_id = rec["id"]
        for edge in rec["hypothesis"]["builds_on"]:
            target = edge.get("node_id", "")
            rel = edge.get("relation", "extends")
            if target in indexed_ids and target != src_id:
                reverse_edges[target].add((src_id, rel))
        for comp in rec["discussion"]["comparisons"]:
            target = comp.get("ref", "")
            rel = comp.get("relation", "compares")
            if target in indexed_ids and target != src_id:
                reverse_edges[target].add((src_id, rel))

    for rec in records:
        edges = sorted(reverse_edges.get(rec["id"], set()))
        rec["cited_by"] = [{"node_id": nid, "relation": rel} for nid, rel in edges]

    # Sort newest-first by created_at, then id descending
    records.sort(key=lambda r: (r.get("created_at") or "", r.get("id") or ""), reverse=True)

    index_payload = {
        "generated_at": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "node_count": len(records),
        "schema_version": schema_versions.most_common(1)[0][0] if schema_versions else "0.1",
        "datasets_registry_version": read_datasets_registry_version(registry_path),
        "nodes": records,
    }

    index_path = out_dir / "index.json"
    with index_path.open("w", encoding="utf-8") as f:
        json.dump(index_payload, f, indent=2, ensure_ascii=False)
        f.write("\n")

    # Build 4-slot embeddings.parquet with incremental caching
    cache = load_prev_embeddings_cache(prev_embeddings, resolved_model_id)
    pending_keys: list[tuple[str, str, str]] = []
    pending_texts: list[str] = []
    ordered_entries: list[tuple[str, str, str]] = []

    for rec in records:
        nid = rec["id"]
        slots_map = slot_texts_by_node[nid]
        for slot in SLOTS:
            text = slots_map[slot]
            h = sha256_text(text)
            key = (nid, slot, h)
            ordered_entries.append(key)
            if key not in cache:
                pending_keys.append(key)
                pending_texts.append(text)

    cache_hits = len(ordered_entries) - len(pending_keys)
    newly_embedded = len(pending_keys)

    if pending_texts:
        new_vecs = embed_fn(pending_texts)
        for key, vec in zip(pending_keys, new_vecs):
            arr = l2_normalize_f16(vec)
            cache[key] = (int(arr.shape[0]), arr.tolist())

    col_node_id: list[str] = []
    col_slot: list[str] = []
    col_model_id: list[str] = []
    col_dim: list[int] = []
    col_hash: list[str] = []
    col_vec: list[Any] = []

    for nid, slot, h in ordered_entries:
        dim, vec = cache[(nid, slot, h)]
        col_node_id.append(nid)
        col_slot.append(slot)
        col_model_id.append(resolved_model_id)
        col_dim.append(int(dim))
        col_hash.append(h)
        col_vec.append(vec)

    table = pa.table(
        {
            "node_id": pa.array(col_node_id, type=pa.string()),
            "slot": pa.array(col_slot, type=pa.string()),
            "model_id": pa.array(col_model_id, type=pa.string()),
            "dim": pa.array(col_dim, type=pa.int32()),
            "text_sha256": pa.array(col_hash, type=pa.string()),
            "vector": pa.array(col_vec, type=pa.list_(pa.float16())),
        },
        schema=EMBEDDINGS_SCHEMA,
    )
    parquet_path = out_dir / "embeddings.parquet"
    pq.write_table(table, parquet_path)

    return {
        "index_path": str(index_path),
        "embeddings_path": str(parquet_path),
        "node_count": len(records),
        "embedding_rows": len(ordered_entries),
        "cache_hits": cache_hits,
        "newly_embedded": newly_embedded,
        "model_id": resolved_model_id,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build Hyphae Discovery index.json and embeddings.parquet")
    parser.add_argument("--nodes-dir", type=Path, default=Path("nodes"), help="Directory containing Node folders")
    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("registry/datasets.json"),
        help="Path to datasets registry JSON",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("dist"), help="Output directory")
    parser.add_argument(
        "--include-drafts",
        action="store_true",
        help="Include Nodes with status == 'draft' (skipped by default)",
    )
    parser.add_argument(
        "--backend",
        choices=("fastembed", "mock", "api"),
        default="fastembed",
        help="Embedding backend (default: fastembed)",
    )
    parser.add_argument("--model-id", type=str, default=None, help="Override embedding model ID")
    parser.add_argument("--api-url", type=str, default=None, help="OpenAI-compatible embeddings API URL")
    parser.add_argument(
        "--api-key-env",
        type=str,
        default="EMBEDDING_API_KEY",
        help="Env var name holding API bearer token (if using --api-url)",
    )
    parser.add_argument(
        "--prev-embeddings",
        type=Path,
        default=None,
        help="Existing embeddings.parquet for incremental caching",
    )
    parser.add_argument("--mock-dim", type=int, default=DEFAULT_MOCK_DIM, help="Vector dim for mock backend")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = build_index(
        nodes_dir=args.nodes_dir,
        out_dir=args.out_dir,
        registry_path=args.registry,
        include_drafts=args.include_drafts,
        backend=args.backend,
        model_id=args.model_id,
        api_url=args.api_url,
        api_key_env=args.api_key_env,
        prev_embeddings=args.prev_embeddings,
        mock_dim=args.mock_dim,
    )
    print(
        f"Indexed {summary['node_count']} nodes -> {summary['index_path']} "
        f"({summary['embedding_rows']} embedding rows: {summary['cache_hits']} cached, "
        f"{summary['newly_embedded']} embedded with {summary['model_id']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
