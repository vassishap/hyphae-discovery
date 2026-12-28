#!/usr/bin/env python3
"""Hybrid metadata + lexical + semantic search CLI and Python module for Hyphae Discovery."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow.parquet as pq

# Allow running both as `python tools/search_nodes.py` and importing `tools.search_nodes`
try:
    from tools.build_index import SLOTS, get_embedder
except ImportError:  # pragma: no cover
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from tools.build_index import SLOTS, get_embedder

_TOKEN_RE = re.compile(r"[a-z0-9][a-z0-9._-]*", re.IGNORECASE)


def load_index(index_path: Path) -> dict[str, Any]:
    with index_path.open("r", encoding="utf-8") as f:
        return json.load(f)


def load_embeddings(embeddings_path: Path | None) -> tuple[str | None, int | None, dict[tuple[str, str], np.ndarray]]:
    """Return (model_id, dim, {(node_id, slot): float32_unit_vector})."""
    if embeddings_path is None or not embeddings_path.is_file():
        return None, None, {}
    table = pq.read_table(embeddings_path)
    if table.num_rows == 0:
        return None, None, {}
    node_ids = table["node_id"].to_pylist()
    slots = table["slot"].to_pylist()
    models = table["model_id"].to_pylist()
    dims = table["dim"].to_pylist()
    vectors = table["vector"].to_pylist()

    model_id = models[0] if models else None
    dim = int(dims[0]) if dims else None
    mapping: dict[tuple[str, str], np.ndarray] = {}
    for nid, slot, vec in zip(node_ids, slots, vectors):
        if vec is not None:
            arr = np.asarray(vec, dtype=np.float32)
            norm = float(np.linalg.norm(arr))
            if norm > 0.0:
                arr = arr / norm
            mapping[(nid, slot)] = arr
    return model_id, dim, mapping


def _ci_list(val: Any) -> list[str]:
    if isinstance(val, str):
        return [val.strip().lower()] if val.strip() else []
    if isinstance(val, list):
        return [str(x).strip().lower() for x in val if str(x).strip()]
    return []


def matches_filters(
    node: dict[str, Any],
    *,
    status: str | None = None,
    verdict: str | None = None,
    dataset: str | None = None,
    domain: str | None = None,
    taxon: str | None = None,
    marker: str | None = None,
    author_model: str | None = None,
) -> bool:
    if status and (node.get("status") or "").lower() != status.strip().lower():
        return False
    if verdict and ((node.get("abstract") or {}).get("verdict") or "").lower() != verdict.strip().lower():
        return False
    if dataset:
        ds_list = _ci_list(node.get("datasets_used"))
        if dataset.strip().lower() not in ds_list:
            return False

    scope = node.get("scope") or {}
    domain_meta = scope.get("domain_meta") if isinstance(scope.get("domain_meta"), dict) else {}

    if domain and (scope.get("domain") or "").lower() != domain.strip().lower():
        return False
    if taxon:
        t_q = taxon.strip().lower()
        taxa = _ci_list(domain_meta.get("taxa")) + _ci_list(scope.get("subjects"))
        if not any(t_q == t or t_q in t for t in taxa):
            return False
    if marker:
        m_q = marker.strip().lower()
        markers = _ci_list(domain_meta.get("markers"))
        if m_q not in markers:
            return False
    if author_model:
        am_q = author_model.strip().lower()
        am = ((node.get("provenance") or {}).get("author_model") or "").lower()
        if am_q not in am:
            return False
    return True


def _tokenize(text: str) -> list[str]:
    return [t.lower() for t in _TOKEN_RE.findall(text)]


def lexical_score(node: dict[str, Any], query: str) -> tuple[float, bool]:
    """Return (score in [0, 1], has_exact_key_hit)."""
    q_clean = query.strip().lower()
    tokens = _tokenize(q_clean)
    if not tokens:
        return 0.0, False

    scope = node.get("scope") or {}
    domain_meta = scope.get("domain_meta") if isinstance(scope.get("domain_meta"), dict) else {}
    abstract = node.get("abstract") or {}
    hypothesis = node.get("hypothesis") or {}
    discussion = node.get("discussion") or {}

    exact_fields = [
        (node.get("id") or "").lower(),
        *_ci_list(node.get("datasets_used")),
        *_ci_list(domain_meta.get("taxa")),
        *_ci_list(domain_meta.get("markers")),
        *_ci_list(scope.get("subjects")),
        (scope.get("domain") or "").lower(),
    ]
    exact_token_set: set[str] = set()
    for field in exact_fields:
        if field:
            exact_token_set.add(field)
            exact_token_set.update(_tokenize(field))

    body_parts = [
        abstract.get("headline") or "",
        abstract.get("summary") or "",
        abstract.get("verdict") or "",
        hypothesis.get("statement") or "",
        hypothesis.get("knowledge_gap") or "",
        hypothesis.get("importance") or "",
        " ".join(str(x) for x in (discussion.get("limitations") or [])),
        " ".join(str(x) for x in (discussion.get("open_questions") or [])),
        " ".join(
            f"{c.get('ref', '')} {c.get('relation', '')} {c.get('note', '')}"
            for c in (discussion.get("comparisons") or [])
            if isinstance(c, dict)
        ),
        " ".join(str(s.get("test", "")) for s in (node.get("stats_summary") or []) if isinstance(s, dict)),
    ]
    body_text = " ".join(body_parts).lower()
    body_tokens = set(_tokenize(body_text))

    unique_q = list(dict.fromkeys(tokens))
    exact_hits = sum(1 for t in unique_q if t in exact_token_set)
    body_hits = sum(1 for t in unique_q if t in body_tokens or t in exact_token_set)

    # Phrase bonus for exact ID or full query match
    phrase_bonus = 0.0
    if q_clean in exact_fields or q_clean == (node.get("id") or "").lower():
        phrase_bonus = 0.35
    elif q_clean in body_text:
        phrase_bonus = 0.15

    raw = (0.55 * (exact_hits / len(unique_q))) + (0.45 * (body_hits / len(unique_q))) + phrase_bonus
    return min(1.0, raw), (exact_hits > 0 or phrase_bonus >= 0.35)


def search_nodes(
    query: str = "",
    *,
    index_path: Path = Path("dist/index.json"),
    embeddings_path: Path | None = Path("dist/embeddings.parquet"),
    status: str | None = None,
    verdict: str | None = None,
    dataset: str | None = None,
    domain: str | None = None,
    taxon: str | None = None,
    marker: str | None = None,
    author_model: str | None = None,
    slot: str = "all",
    top_k: int = 10,
    backend: str = "auto",
    model_id: str | None = None,
    api_url: str | None = None,
) -> list[dict[str, Any]]:
    """Run hybrid metadata + lexical + semantic search and return compact result dicts."""
    if slot not in (*SLOTS, "all"):
        raise ValueError(f"Invalid slot: {slot!r}. Expected one of {(*SLOTS, 'all')}")

    index_data = load_index(index_path)
    nodes = index_data.get("nodes") or []

    filtered = [
        n
        for n in nodes
        if matches_filters(
            n,
            status=status,
            verdict=verdict,
            dataset=dataset,
            domain=domain,
            taxon=taxon,
            marker=marker,
            author_model=author_model,
        )
    ]

    if not filtered:
        return []

    q = (query or "").strip()
    if not q:
        results = [_compact_result(n, 1.0) for n in filtered[:top_k]]
        return results

    emb_model_id, emb_dim, emb_map = load_embeddings(embeddings_path)
    q_vec: np.ndarray | None = None
    if emb_map:
        resolved_backend = backend
        if resolved_backend == "auto":
            if api_url:
                resolved_backend = "api"
            elif emb_model_id and emb_model_id.startswith("mock"):
                resolved_backend = "mock"
            else:
                resolved_backend = "fastembed"
        _, embed_fn = get_embedder(
            backend=resolved_backend,
            model_id=model_id or emb_model_id,
            api_url=api_url,
            mock_dim=emb_dim or 384,
        )
        q_vec = np.asarray(embed_fn([q])[0], dtype=np.float32)
        q_norm = float(np.linalg.norm(q_vec))
        if q_norm > 0.0:
            q_vec = q_vec / q_norm

    target_slots = SLOTS if slot == "all" else (slot,)
    scored: list[tuple[float, dict[str, Any]]] = []

    for node in filtered:
        lex, has_exact = lexical_score(node, q)
        sem = 0.0
        has_sem = False
        if q_vec is not None:
            sims: list[float] = []
            for s in target_slots:
                vec = emb_map.get((node["id"], s))
                if vec is not None and vec.shape == q_vec.shape:
                    sims.append(max(0.0, float(np.dot(q_vec, vec))))
            if sims:
                has_sem = True
                sem = max(sims)

        if has_sem:
            score = 0.45 * lex + 0.55 * sem + (0.10 if has_exact else 0.0)
        else:
            score = lex
        score = min(1.0, round(score, 4))
        scored.append((score, node))

    scored.sort(key=lambda item: (item[0], item[1].get("created_at") or "", item[1].get("id") or ""), reverse=True)
    return [_compact_result(n, s) for s, n in scored[:top_k]]


def _compact_result(node: dict[str, Any], score: float) -> dict[str, Any]:
    return {
        "id": node.get("id", ""),
        "score": round(float(score), 4),
        "headline": (node.get("abstract") or {}).get("headline", ""),
        "verdict": (node.get("abstract") or {}).get("verdict", ""),
        "status": node.get("status", ""),
        "datasets_used": list(node.get("datasets_used") or []),
        "open_questions": list((node.get("discussion") or {}).get("open_questions") or []),
        "path": node.get("path", ""),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Hybrid search over Hyphae Discovery Nodes")
    parser.add_argument("query", nargs="?", default="", help="Search query text (optional for filter-only search)")
    parser.add_argument("--index", type=Path, default=Path("dist/index.json"), help="Path to index.json")
    parser.add_argument(
        "--embeddings",
        type=Path,
        default=Path("dist/embeddings.parquet"),
        help="Path to embeddings.parquet",
    )
    parser.add_argument("--status", type=str, default=None, help="Filter by status (e.g. active)")
    parser.add_argument("--verdict", type=str, default=None, help="Filter by verdict (supported|refuted|inconclusive)")
    parser.add_argument("--dataset", type=str, default=None, help="Filter by dataset ID")
    parser.add_argument("--domain", type=str, default=None, help="Filter by scope.domain")
    parser.add_argument("--taxon", type=str, default=None, help="Filter by taxon or subject")
    parser.add_argument("--marker", type=str, default=None, help="Filter by marker (e.g. ITS2)")
    parser.add_argument("--author-model", type=str, default=None, help="Filter by provenance.author_model")
    parser.add_argument(
        "--slot",
        choices=(*SLOTS, "all"),
        default="all",
        help="Semantic slot to search (default: all)",
    )
    parser.add_argument("--top-k", type=int, default=10, help="Maximum number of results")
    parser.add_argument(
        "--backend",
        choices=("auto", "fastembed", "mock", "api"),
        default="auto",
        help="Query embedding backend (default: auto-detect from embeddings.parquet)",
    )
    parser.add_argument("--model-id", type=str, default=None, help="Override embedding model ID")
    parser.add_argument("--api-url", type=str, default=None, help="OpenAI-compatible embeddings API URL")
    parser.add_argument("--json", action="store_true", dest="as_json", help="Output compact JSON array")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    results = search_nodes(
        query=args.query,
        index_path=args.index,
        embeddings_path=args.embeddings,
        status=args.status,
        verdict=args.verdict,
        dataset=args.dataset,
        domain=args.domain,
        taxon=args.taxon,
        marker=args.marker,
        author_model=args.author_model,
        slot=args.slot,
        top_k=args.top_k,
        backend=args.backend,
        model_id=args.model_id,
        api_url=args.api_url,
    )
    if args.as_json:
        print(json.dumps(results, indent=2, ensure_ascii=False))
    else:
        if not results:
            print("No matching Nodes found.")
            return 0
        for r in results:
            ds = ", ".join(r["datasets_used"]) or "-"
            print(f"[{r['score']:.4f}] {r['id']} ({r['verdict']} | {r['status']}) — {r['headline']} [datasets: {ds}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
