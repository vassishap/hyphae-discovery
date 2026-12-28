#!/usr/bin/env python3
"""Generate static GitHub Pages site from dist/index.json and nodes/."""

from __future__ import annotations

import argparse
import html
import json
import os
import sys
import re
import shutil
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.build_index import review_role, review_sort_key, review_verdict  # noqa: E402

_DOI_RE = re.compile(r"^(?:doi:|https?://(?:dx\.)?doi\.org/)?(10\.\d{4,9}/[-._;()/:A-Z0-9]+)$", re.IGNORECASE)


def esc(val: Any) -> str:
    if val is None:
        return ""
    return html.escape(str(val), quote=True)


def safe_json_for_script(obj: Any) -> str:
    """Serialize JSON safely for embedding inside <script type='application/json'>."""
    return json.dumps(obj, ensure_ascii=False).replace("</", r"<\/")


def _read_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def _verdict_class(verdict: str) -> str:
    v = (verdict or "").strip().lower()
    if v in ("supported", "accept", "accepted"):
        return "badge-supported"
    if v in ("refuted", "reject", "rejected"):
        return "badge-refuted"
    if v in ("inconclusive", "revise", "minor_revision", "major_revision"):
        return "badge-inconclusive"
    return "badge-neutral"


def _rating_class(rating: str) -> str:
    r = (rating or "").strip().lower()
    if r == "pass":
        return "badge-supported"
    if r == "minor":
        return "badge-inconclusive"
    if r == "major":
        return "badge-refuted"
    return "badge-neutral"


def _format_ref_link(ref: str, indexed_ids: set[str], *, from_nodes_subdir: bool = True) -> str:
    ref_clean = (ref or "").strip()
    if not ref_clean:
        return ""
    if ref_clean in indexed_ids:
        href = f"{esc(ref_clean)}.html" if from_nodes_subdir else f"nodes/{esc(ref_clean)}.html"
        return f'<a class="link-chip link-internal" href="{href}">{esc(ref_clean)}</a>'
    doi_m = _DOI_RE.match(ref_clean)
    if doi_m:
        doi = doi_m.group(1)
        return (
            f'<a class="link-chip link-external" href="https://doi.org/{esc(doi)}" '
            f'target="_blank" rel="noopener noreferrer">DOI: {esc(doi)}</a>'
        )
    if ref_clean.startswith(("http://", "https://")):
        return (
            f'<a class="link-chip link-external" href="{esc(ref_clean)}" '
            f'target="_blank" rel="noopener noreferrer">{esc(ref_clean)}</a>'
        )
    return f'<span class="link-chip link-plain">{esc(ref_clean)}</span>'


def _render_template(template_text: str, replacements: dict[str, str]) -> str:
    out = template_text
    for key, val in replacements.items():
        out = out.replace(f"{{{{{key}}}}}", val)
    return out


def _render_feed_card(node: dict[str, Any]) -> str:
    nid = node.get("id", "")
    abstract = node.get("abstract") or {}
    hyp = node.get("hypothesis") or {}
    prov = node.get("provenance") or {}
    scope = node.get("scope") or {}
    domain_meta = scope.get("domain_meta") if isinstance(scope.get("domain_meta"), dict) else {}

    verdict = abstract.get("verdict") or "unknown"
    status = node.get("status") or "active"
    strength = prov.get("evidence_strength") or ""
    headline = abstract.get("headline") or "(No headline)"
    created = (node.get("created_at") or "")[:10]
    datasets = node.get("datasets_used") or []
    author = prov.get("author_model") or "unknown"
    reviewers = prov.get("reviewers") or []
    rev_names: list[str] = []
    for r in reviewers:
        if isinstance(r, dict):
            name = r.get("reviewer_model") or r.get("model") or r.get("reviewer_id") or ""
        else:
            name = r
        name = str(name).strip() if name is not None else ""
        if name and name.lower() != "unknown" and name not in rev_names:
            rev_names.append(name)
    rev_models = ", ".join(rev_names) or "none"

    builds_count = len(hyp.get("builds_on") or [])
    cited_count = len(node.get("cited_by") or [])

    ds_html = "".join(f'<span class="tag tag-dataset">{esc(d)}</span>' for d in datasets)
    taxa = domain_meta.get("taxa") if isinstance(domain_meta.get("taxa"), list) else []
    markers = domain_meta.get("markers") if isinstance(domain_meta.get("markers"), list) else []
    meta_tags = "".join(f'<span class="tag tag-taxon">{esc(t)}</span>' for t in taxa[:4])
    meta_tags += "".join(f'<span class="tag tag-marker">{esc(m)}</span>' for m in markers[:4])

    strength_badge = (
        f'<span class="badge badge-strength" title="Evidence strength">{esc(strength)}</span>'
        if strength
        else ""
    )

    return f"""<article class="node-card" data-id="{esc(nid)}">
  <div class="card-top">
    <a class="node-id" href="nodes/{esc(nid)}.html">{esc(nid)}</a>
    <div class="badge-row">
      <span class="badge {_verdict_class(verdict)}">{esc(verdict)}</span>
      {strength_badge}
      <span class="badge badge-status">{esc(status)}</span>
    </div>
  </div>
  <h2 class="card-headline"><a href="nodes/{esc(nid)}.html">{esc(headline)}</a></h2>
  <div class="tag-row">{ds_html}{meta_tags}</div>
  <div class="card-meta">
    <span><strong>Author:</strong> {esc(author)}</span>
    <span><strong>Reviewers:</strong> {esc(rev_models)}</span>
    <span><strong>Links:</strong> {builds_count} builds_on · {cited_count} cited_by</span>
    {f'<span class="meta-date">{esc(created)}</span>' if created else ''}
  </div>
</article>"""


def _render_scope_html(scope: dict[str, Any]) -> str:
    if not scope:
        return '<p class="muted">No scope metadata provided.</p>'
    rows: list[str] = []
    core_keys = ("domain", "subjects", "geography", "time_range", "sample_size")
    for k in core_keys:
        if k in scope and scope[k] not in (None, "", []):
            v = scope[k]
            v_str = ", ".join(str(x) for x in v) if isinstance(v, list) else str(v)
            rows.append(f"<dt>{esc(k.replace('_', ' ').title())}</dt><dd>{esc(v_str)}</dd>")
    domain_meta = scope.get("domain_meta")
    if isinstance(domain_meta, dict):
        for k, v in domain_meta.items():
            if v not in (None, "", []):
                v_str = ", ".join(str(x) for x in v) if isinstance(v, list) else str(v)
                rows.append(f"<dt>{esc(k.replace('_', ' ').title())}</dt><dd>{esc(v_str)}</dd>")
    if not rows:
        return '<p class="muted">No scope metadata provided.</p>'
    return f'<dl class="kv-grid">{"".join(rows)}</dl>'


def _render_stats_table(stats_summary: list[dict[str, Any]]) -> str:
    if not stats_summary:
        return '<p class="muted">No statistical summary available.</p>'
    body_rows: list[str] = []
    for s in stats_summary:
        ci = s.get("ci")
        if ci is None and s.get("ci_low") is not None and s.get("ci_high") is not None:
            ci = [s.get("ci_low"), s.get("ci_high")]
        if isinstance(ci, (list, tuple)):
            ci_str = "[" + ", ".join(str(x) for x in ci) + "]"
        elif ci is None:
            ci_str = "—"
        else:
            ci_str = str(ci)
        diag = s.get("diagnostics")
        if isinstance(diag, dict):
            diag_str = "; ".join(f"{k}={v}" for k, v in diag.items())
        elif isinstance(diag, list):
            diag_str = "; ".join(str(x) for x in diag)
        elif diag is None:
            diag_str = "—"
        else:
            diag_str = str(diag)
        es = "—" if s.get("effect_size") is None else str(s.get("effect_size"))
        pv = "—" if s.get("p_value") is None else str(s.get("p_value"))
        ns = "—" if s.get("sample_size") is None else str(s.get("sample_size"))
        body_rows.append(
            "<tr>"
            f"<td>{esc(s.get('test', ''))}</td>"
            f"<td><code>{esc(es)}</code></td>"
            f"<td><code>{esc(ci_str)}</code></td>"
            f"<td><code>{esc(pv)}</code></td>"
            f"<td><code>{esc(ns)}</code></td>"
            f"<td>{esc(diag_str)}</td>"
            "</tr>"
        )
    return (
        '<div class="table-wrap"><table class="data-table">'
        "<thead><tr><th>Test</th><th>Effect Size</th><th>CI</th><th>p-value</th><th>n</th><th>Diagnostics</th></tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody></table></div>"
    )


def _render_mycelium_links(node: dict[str, Any], indexed_ids: set[str]) -> str:
    builds_on = (node.get("hypothesis") or {}).get("builds_on") or []
    cited_by = node.get("cited_by") or []
    comparisons = (node.get("discussion") or {}).get("comparisons") or []

    parts: list[str] = []

    if builds_on:
        items = []
        for edge in builds_on:
            target = edge.get("node_id") or edge.get("ref") or ""
            rel = edge.get("relation") or "extends"
            note = edge.get("note") or ""
            link_html = _format_ref_link(target, indexed_ids, from_nodes_subdir=True)
            note_html = f' <span class="muted">— {esc(note)}</span>' if note else ""
            items.append(
                f'<li><span class="badge badge-rel badge-rel-{esc(rel)}">{esc(rel)}</span> {link_html}{note_html}</li>'
            )
        parts.append(f'<div><h3>Builds On ({len(builds_on)})</h3><ul class="link-list">{"".join(items)}</ul></div>')
    else:
        parts.append('<div><h3>Builds On (0)</h3><p class="muted">Root Node (no upstream dependencies).</p></div>')

    if cited_by:
        items = []
        for edge in cited_by:
            src = edge.get("node_id") or ""
            rel = edge.get("relation") or "cites"
            link_html = _format_ref_link(src, indexed_ids, from_nodes_subdir=True)
            items.append(
                f'<li><span class="badge badge-rel badge-rel-{esc(rel)}">{esc(rel)}</span> {link_html}</li>'
            )
        parts.append(f'<div><h3>Cited By ({len(cited_by)})</h3><ul class="link-list">{"".join(items)}</ul></div>')
    else:
        parts.append('<div><h3>Cited By (0)</h3><p class="muted">Not yet cited by other indexed Nodes.</p></div>')

    ext_comps = [c for c in comparisons if c.get("ref") and c.get("ref") not in indexed_ids]
    if ext_comps:
        items = []
        for comp in ext_comps:
            ref = comp.get("ref") or ""
            rel = comp.get("relation") or "compares"
            note = comp.get("note") or ""
            link_html = _format_ref_link(ref, indexed_ids, from_nodes_subdir=True)
            note_html = f' <span class="muted">— {esc(note)}</span>' if note else ""
            items.append(
                f'<li><span class="badge badge-rel">{esc(rel)}</span> {link_html}{note_html}</li>'
            )
        parts.append(f'<div><h3>External References ({len(ext_comps)})</h3><ul class="link-list">{"".join(items)}</ul></div>')

    return f'<div class="mycelium-grid">{"".join(parts)}</div>'


def _render_artifacts_html(
    node_full: dict[str, Any],
    node_record: dict[str, Any],
    repo_url: str,
    branch: str,
) -> str:
    node_path = (node_record.get("path") or f"nodes/{node_record.get('id', '')}").strip("/")
    base_blob = f"{repo_url.rstrip('/')}/blob/{branch}/{node_path}"
    artifacts = node_full.get("artifacts") if isinstance(node_full.get("artifacts"), dict) else {}

    groups = [
        ("Processing Scripts", artifacts.get("processing_scripts")),
        ("Input Data", artifacts.get("input_data")),
        ("Analysis Scripts", artifacts.get("analysis_scripts")),
        ("Output Data", artifacts.get("output_data")),
        ("Stats", [artifacts["stats"]] if artifacts.get("stats") else []),
        ("Reviews", artifacts.get("reviews")),
    ]

    sections: list[str] = []
    for label, items in groups:
        if not items:
            continue
        if not isinstance(items, list):
            items = [items]
        li_rows: list[str] = []
        for item in items:
            if isinstance(item, str) and item.strip():
                rel = item.strip().lstrip("/")
                sha = ""
            elif isinstance(item, dict) and item.get("path"):
                rel = str(item["path"]).strip().lstrip("/")
                sha = str(item.get("sha256") or "")
            else:
                continue
            href = f"{base_blob}/{rel}"
            sha_html = f' <code class="sha">{esc(sha[:12])}…</code>' if sha else ""
            li_rows.append(
                f'<li><a href="{esc(href)}" target="_blank" rel="noopener noreferrer">{esc(rel)}</a>{sha_html}</li>'
            )
        if li_rows:
            sections.append(f"<div><h4>{esc(label)}</h4><ul class='artifact-list'>{''.join(li_rows)}</ul></div>")

    if not sections:
        return (
            f'<p class="muted">Browse folder on GitHub: '
            f'<a href="{esc(repo_url.rstrip("/"))}/tree/{esc(branch)}/{esc(node_path)}" '
            f'target="_blank" rel="noopener noreferrer">{esc(node_path)}</a></p>'
        )
    return f'<div class="artifacts-grid">{"".join(sections)}</div>'


def _render_reviews_html(node_dir: Path, review_files: list[str]) -> str:
    if not review_files:
        return '<p class="muted">No peer review files recorded for this Node yet.</p>'

    loaded: list[tuple[str, dict[str, Any]]] = []
    for rel in review_files:
        rpath = node_dir / rel
        if not rpath.is_file():
            continue
        try:
            rdata = _read_json(rpath)
        except Exception:
            continue
        if isinstance(rdata, dict):
            loaded.append((rel, rdata))
    # Thread order: blind reviewer files (sorted), other files, author response, editor decision.
    loaded.sort(key=lambda item: review_sort_key(item[0], item[1]))

    cards: list[str] = []
    for idx, (rel, rdata) in enumerate(loaded, start=1):
        role = review_role(rel, rdata)
        model = (
            rdata.get("reviewer_model")
            or rdata.get("model")
            or (rdata.get("reviewer", {}) if isinstance(rdata.get("reviewer"), dict) else {}).get("model")
        )
        if not model:
            if role == "author_response":
                model = "Author Response"
            elif role == "editor_decision":
                model = "Editor Decision"
            elif role == "blind_review":
                model = "Blind Reviewer"
            else:
                model = Path(rel).stem.replace("-", " ").replace("_", " ").title()
        verdict = review_verdict(rdata) or "reviewed"
        strength = rdata.get("evidence_strength") or rdata.get("strength") or ""
        summary = rdata.get("summary") or rdata.get("overall_summary") or ""
        falsification = rdata.get("falsification_check") or rdata.get("mandatory_falsification_check")

        # Per-criterion ratings (supports list of dicts or dict of criterion -> dict/str)
        criteria_raw = rdata.get("criteria") or rdata.get("ratings") or rdata.get("criterion_ratings")
        crit_rows: list[str] = []
        if isinstance(criteria_raw, list):
            for c in criteria_raw:
                if not isinstance(c, dict):
                    continue
                cname = c.get("criterion") or c.get("name") or "criterion"
                rating = c.get("rating") or c.get("status") or ""
                evidence = c.get("evidence") or c.get("citation") or c.get("notes") or ""
                crit_rows.append(
                    f"<tr><td>{esc(cname)}</td>"
                    f'<td><span class="badge {_rating_class(str(rating))}">{esc(rating)}</span></td>'
                    f"<td>{esc(evidence)}</td></tr>"
                )
        elif isinstance(criteria_raw, dict):
            for cname, cval in criteria_raw.items():
                if isinstance(cval, dict):
                    rating = cval.get("rating") or cval.get("status") or ""
                    evidence = cval.get("evidence") or cval.get("citation") or cval.get("notes") or ""
                else:
                    rating = str(cval)
                    evidence = ""
                crit_rows.append(
                    f"<tr><td>{esc(cname)}</td>"
                    f'<td><span class="badge {_rating_class(str(rating))}">{esc(rating)}</span></td>'
                    f"<td>{esc(evidence)}</td></tr>"
                )

        crit_table = (
            '<div class="table-wrap"><table class="data-table"><thead>'
            "<tr><th>Criterion</th><th>Rating</th><th>Evidence / Notes</th></tr></thead>"
            f"<tbody>{''.join(crit_rows)}</tbody></table></div>"
            if crit_rows
            else ""
        )

        falsif_html = ""
        if isinstance(falsification, dict):
            f_status = falsification.get("status") or falsification.get("result") or ""
            f_note = falsification.get("notes") or falsification.get("details") or falsification.get("summary") or ""
            falsif_html = (
                f'<div class="falsification-box"><strong>Mandatory Falsification Check:</strong> '
                f'<span class="badge {_rating_class(str(f_status))}">{esc(f_status)}</span> {esc(f_note)}</div>'
            )
        elif isinstance(falsification, str) and falsification.strip():
            falsif_html = (
                f'<div class="falsification-box"><strong>Mandatory Falsification Check:</strong> '
                f"{esc(falsification)}</div>"
            )

        strength_badge = (
            f'<span class="badge badge-strength">{esc(strength)}</span>' if strength else ""
        )
        open_attr = " open" if idx == 1 else ""
        cards.append(
            f"""<details class="review-card"{open_attr}>
  <summary>
    <span class="review-title">{esc(model)}</span>
    <span class="badge-row">
      <span class="badge {_verdict_class(str(verdict))}">{esc(verdict)}</span>
      {strength_badge}
      <code class="review-file">{esc(rel)}</code>
    </span>
  </summary>
  <div class="review-body">
    {f'<p>{esc(summary)}</p>' if summary else ''}
    {falsif_html}
    {crit_table}
  </div>
</details>"""
        )

    return "".join(cards) if cards else '<p class="muted">No readable review files found.</p>'


def build_site(
    index_path: Path,
    nodes_dir: Path,
    templates_dir: Path,
    out_dir: Path,
    embeddings_path: Path | None = None,
    repo_url: str | None = None,
    branch: str = "main",
) -> dict[str, Any]:
    """Generate static HTML/CSS/JS site in out_dir. Returns build summary."""
    out_dir.mkdir(parents=True, exist_ok=True)
    nodes_out_dir = out_dir / "nodes"
    nodes_out_dir.mkdir(parents=True, exist_ok=True)

    if not repo_url:
        gh_server = os.environ.get("GITHUB_SERVER_URL", "https://github.com").rstrip("/")
        gh_repo = os.environ.get("GITHUB_REPOSITORY", "vassishap/hyphae-discovery")
        repo_url = f"{gh_server}/{gh_repo}"

    index_data = _read_json(index_path)
    nodes: list[dict[str, Any]] = index_data.get("nodes") or []
    indexed_ids = {n.get("id", "") for n in nodes if n.get("id")}

    # Ensure index.json and embeddings.parquet live in out_dir
    dest_index = out_dir / "index.json"
    if index_path.resolve() != dest_index.resolve():
        shutil.copy2(index_path, dest_index)

    if embeddings_path is not None and embeddings_path.is_file():
        dest_emb = out_dir / "embeddings.parquet"
        if embeddings_path.resolve() != dest_emb.resolve():
            shutil.copy2(embeddings_path, dest_emb)

    # Copy assets/
    assets_src = templates_dir / "assets"
    assets_dst = out_dir / "assets"
    if assets_src.is_dir():
        if assets_dst.exists():
            shutil.rmtree(assets_dst)
        shutil.copytree(assets_src, assets_dst)

    index_tpl = (templates_dir / "index.html").read_text(encoding="utf-8")
    node_tpl = (templates_dir / "node.html").read_text(encoding="utf-8")
    graph_tpl = (templates_dir / "graph.html").read_text(encoding="utf-8")

    # Render Feed (index.html)
    verdict_counts = {"supported": 0, "refuted": 0, "inconclusive": 0}
    unique_datasets: set[str] = set()
    for n in nodes:
        v = ((n.get("abstract") or {}).get("verdict") or "").lower()
        if v in verdict_counts:
            verdict_counts[v] += 1
        for d in n.get("datasets_used") or []:
            unique_datasets.add(d)

    if nodes:
        cards_html = "\n".join(_render_feed_card(n) for n in nodes)
    else:
        cards_html = (
            '<div class="empty-state"><h2>No accepted Nodes yet</h2>'
            "<p>Hyphae Discovery is live and waiting for its first accepted research Node via Pull Request.</p></div>"
        )

    index_html = _render_template(
        index_tpl,
        {
            "REPO_URL": esc(repo_url),
            "GENERATED_AT": esc(index_data.get("generated_at", "")),
            "NODE_COUNT": str(len(nodes)),
            "SUPPORTED_COUNT": str(verdict_counts["supported"]),
            "REFUTED_COUNT": str(verdict_counts["refuted"]),
            "INCONCLUSIVE_COUNT": str(verdict_counts["inconclusive"]),
            "DATASET_COUNT": str(len(unique_datasets)),
            "FEED_CARDS": cards_html,
            "INDEX_JSON": safe_json_for_script(index_data),
        },
    )
    (out_dir / "index.html").write_text(index_html, encoding="utf-8")

    # Render Graph (graph.html)
    graph_html = _render_template(
        graph_tpl,
        {
            "REPO_URL": esc(repo_url),
            "NODE_COUNT": str(len(nodes)),
            "INDEX_JSON": safe_json_for_script(index_data),
        },
    )
    (out_dir / "graph.html").write_text(graph_html, encoding="utf-8")

    # Render Node detail pages (nodes/<id>.html)
    generated_node_pages: list[str] = []
    for rec in nodes:
        nid = rec.get("id", "")
        if not nid:
            continue
        rel_path = rec.get("path") or f"nodes/{nid}"
        folder_name = Path(rel_path).name
        node_dir = nodes_dir / folder_name
        node_json_path = node_dir / "node.json"
        node_full = _read_json(node_json_path) if node_json_path.is_file() else {}

        abstract = rec.get("abstract") or {}
        hyp = rec.get("hypothesis") or {}
        prov = rec.get("provenance") or {}
        disc = rec.get("discussion") or {}
        pkgs = rec.get("packages_used") or {}

        verdict = abstract.get("verdict") or "unknown"
        strength = prov.get("evidence_strength") or ""
        strength_badge = (
            f'<span class="badge badge-strength">{esc(strength)}</span>' if strength else ""
        )

        disc_context = (node_full.get("discussion") or {}).get("context") if isinstance(node_full.get("discussion"), dict) else ""
        lims = disc.get("limitations") or []
        oqs = disc.get("open_questions") or []
        lims_html = (
            "<ul>" + "".join(f"<li>{esc(x)}</li>" for x in lims) + "</ul>"
            if lims
            else '<p class="muted">None listed.</p>'
        )
        oqs_html = (
            "<ul>" + "".join(f"<li>{esc(x)}</li>" for x in oqs) + "</ul>"
            if oqs
            else '<p class="muted">None listed.</p>'
        )

        ds_tags = (
            "".join(f'<span class="tag tag-dataset">{esc(d)}</span>' for d in (rec.get("datasets_used") or []))
            or '<span class="muted">None</span>'
        )
        py_pkgs = ", ".join(str(p) for p in (pkgs.get("python") or [])) or "—"
        r_pkgs = ", ".join(str(p) for p in (pkgs.get("r") or [])) or "—"

        node_html = _render_template(
            node_tpl,
            {
                "REPO_URL": esc(repo_url),
                "NODE_ID": esc(nid),
                "HEADLINE": esc(abstract.get("headline") or "(No headline)"),
                "SUMMARY": esc(abstract.get("summary") or ""),
                "VERDICT": esc(verdict),
                "VERDICT_CLASS": _verdict_class(verdict),
                "STRENGTH_BADGE": strength_badge,
                "STATUS": esc(rec.get("status") or "active"),
                "CREATED_AT": esc(rec.get("created_at") or ""),
                "RUNTIME": esc(rec.get("runtime") or "—"),
                "CONTENT_HASH": esc(rec.get("content_hash") or "—"),
                "HYPOTHESIS_STATEMENT": esc(hyp.get("statement") or "—"),
                "KNOWLEDGE_GAP": esc(hyp.get("knowledge_gap") or "—"),
                "IMPORTANCE": esc(hyp.get("importance") or "—"),
                "SCOPE_HTML": _render_scope_html(rec.get("scope") or {}),
                "STATS_TABLE_HTML": _render_stats_table(rec.get("stats_summary") or []),
                "MYCELIUM_LINKS_HTML": _render_mycelium_links(rec, indexed_ids),
                "DISCUSSION_CONTEXT": esc(disc_context or "—"),
                "LIMITATIONS_HTML": lims_html,
                "OPEN_QUESTIONS_HTML": oqs_html,
                "AUTHOR_MODEL": esc(prov.get("author_model") or "—"),
                "AUTHOR_HARNESS": esc(prov.get("author_harness") or "—"),
                "AUTHOR_GROUP": esc(prov.get("author_group") or "—"),
                "DATASETS_HTML": ds_tags,
                "PYTHON_PACKAGES": esc(py_pkgs),
                "R_PACKAGES": esc(r_pkgs),
                "ARTIFACTS_HTML": _render_artifacts_html(node_full, rec, repo_url, branch),
                "REVIEWS_HTML": _render_reviews_html(node_dir, rec.get("review_files") or []),
            },
        )
        out_page = nodes_out_dir / f"{nid}.html"
        out_page.write_text(node_html, encoding="utf-8")
        generated_node_pages.append(str(out_page))

    return {
        "out_dir": str(out_dir),
        "node_pages": generated_node_pages,
        "node_count": len(nodes),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build static GitHub Pages site for Hyphae Discovery")
    parser.add_argument("--index", type=Path, default=Path("dist/index.json"), help="Path to index.json")
    parser.add_argument(
        "--embeddings",
        type=Path,
        default=Path("dist/embeddings.parquet"),
        help="Path to embeddings.parquet (copied into out-dir if present)",
    )
    parser.add_argument("--nodes-dir", type=Path, default=Path("nodes"), help="Directory containing Node folders")
    parser.add_argument(
        "--templates-dir",
        type=Path,
        default=Path("site_templates"),
        help="Directory containing HTML/CSS/JS templates",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("dist"), help="Static site output directory")
    parser.add_argument("--repo-url", type=str, default=None, help="GitHub repository URL for artifact links")
    parser.add_argument("--branch", type=str, default="main", help="Git branch name for artifact links")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    summary = build_site(
        index_path=args.index,
        nodes_dir=args.nodes_dir,
        templates_dir=args.templates_dir,
        out_dir=args.out_dir,
        embeddings_path=args.embeddings,
        repo_url=args.repo_url,
        branch=args.branch,
    )
    print(f"Built static site in {summary['out_dir']} ({summary['node_count']} node pages)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
