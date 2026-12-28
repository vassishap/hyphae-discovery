"""Self-contained Milestone 2 tests: index builder, 4-slot embeddings, hybrid search, static site, and workflow."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.build_index import EMBEDDINGS_SCHEMA, SLOTS, build_index
from tools.build_site import build_site
from tools.search_nodes import search_nodes


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


@pytest.fixture()
def synthetic_workspace(tmp_path: Path) -> tuple[Path, Path]:
    """Create a self-contained multi-node synthetic fixture (3 accepted + 1 draft)."""
    nodes_dir = tmp_path / "nodes"
    registry_path = tmp_path / "registry" / "datasets.json"

    _write_json(
        registry_path,
        {
            "version": "1.0.0",
            "datasets": [
                {"id": "globalfungi", "name": "GlobalFungi"},
                {"id": "chelsa-v2.1", "name": "CHELSA v2.1"},
                {"id": "fungaltraits", "name": "FungalTraits"},
                {"id": "soilgrids-v2", "name": "SoilGrids v2.0"},
            ],
        },
    )

    # Node 1: supported, Russula, ITS2, globalfungi + chelsa-v2.1, with stats, input schema, and 2 reviews
    n1_dir = nodes_dir / "hyphae-2026-0001"
    _write_json(
        n1_dir / "node.json",
        {
            "schema_version": "0.1",
            "id": "hyphae-2026-0001",
            "content_hash": "sha256:11111111111111111111111111111111",
            "status": "active",
            "runtime": "hyphae-runtime:v1",
            "provenance": {
                "author_model": "claude-sonnet-4",
                "author_harness": "hyphae-agent-v1",
                "author_group": "myco-lab",
                "created_at": "2026-12-20T10:00:00Z",
                "reviewers": [],
            },
            "abstract": {
                "headline": "Russula ITS2 richness increases strongly with mean annual precipitation.",
                "verdict": "supported",
                "summary": "Across temperate forest plots, Russula richness tracked CHELSA precipitation gradients. Effect sizes remained positive after spatial autocorrelation controls.",
            },
            "hypothesis": {
                "statement": "Ectomycorrhizal Russula species richness correlates positively with precipitation.",
                "knowledge_gap": "Global moisture response curves for Russula across ITS2 surveys remain unquantified.",
                "importance": "Improves fungal biogeography forecasts under drought scenarios.",
                "builds_on": [],
            },
            "scope": {
                "domain": "fungal-ecology",
                "subjects": ["Russula", "ectomycorrhizal fungi"],
                "geography": "Temperate Europe",
                "time_range": "2010-2024",
                "sample_size": 420,
                "domain_meta": {
                    "taxa": ["Russula"],
                    "markers": ["ITS2"],
                    "functional_guild": "ectomycorrhizal",
                    "substrate": "soil",
                },
            },
            "datasets_used": ["globalfungi", "chelsa-v2.1"],
            "packages_used": {"python": ["pandas==2.2.3", "statsmodels==0.14.4"], "r": ["vegan==2.6-8"]},
            "artifacts": {
                "processing_scripts": [{"path": "scripts/process/prep.py", "sha256": "aaaa111122223333"}],
                "input_data": [
                    {"path": "data/input/russula.parquet", "sha256": "bbbb111122223333"},
                    {"path": "data/input/schema.json", "sha256": "cccc111122223333"},
                ],
                "analysis_scripts": [{"path": "scripts/analyze/gam.R", "sha256": "dddd111122223333"}],
                "output_data": [{"path": "data/output/results.parquet", "sha256": "eeee111122223333"}],
                "stats": {"path": "data/output/stats.json", "sha256": "ffff111122223333"},
                "reviews": [{"path": "reviews/reviewer-1.json", "sha256": "9999111122223333"}],
            },
            "discussion": {
                "context": "Precipitation drives fruiting and mycelial turnover in ectomycorrhizal Basidiomycota.",
                "comparisons": [],
                "limitations": ["Under-sampled Mediterranean sites"],
                "open_questions": ["Does soil pH mediate the precipitation slope for Russula?"],
            },
        },
    )
    _write_json(
        n1_dir / "data" / "input" / "schema.json",
        {
            "columns": [
                {"name": "sample_id", "type": "string", "description": "GlobalFungi sample identifier"},
                {"name": "map_mm", "type": "float64", "description": "CHELSA mean annual precipitation in mm"},
                {"name": "russula_richness", "type": "int32", "description": "Observed Russula SH count"},
            ]
        },
    )
    _write_json(
        n1_dir / "data" / "output" / "stats.json",
        {
            "tests": [
                {
                    "test": "Negative Binomial GAM (spatial spline)",
                    "effect_size": 0.42,
                    "ci": [0.28, 0.56],
                    "p_value": 0.0003,
                    "sample_size": 420,
                    "diagnostics": {"morans_i_p": 0.41, "dispersion": 1.04},
                }
            ]
        },
    )
    _write_json(
        n1_dir / "reviews" / "reviewer-1.json",
        {
            "reviewer_model": "gpt-5-reviewer",
            "verdict": "accept",
            "evidence_strength": "strong",
            "summary": "Well-powered spatial model with clean diagnostics.",
            "falsification_check": {
                "status": "pass",
                "notes": "Permutation null model confirmed effect disappears when coordinates are shuffled.",
            },
            "criteria": [
                {"criterion": "Reproducibility", "rating": "pass", "evidence": "Seed pinned in scripts/analyze/gam.R"},
                {"criterion": "Sampling bias", "rating": "minor", "evidence": "Southern Europe sparse"},
            ],
        },
    )

    # Node 2: refuted, contradicts Node 1 via builds_on AND compares Node 1 via discussion.comparisons
    n2_dir = nodes_dir / "hyphae-2026-0002"
    _write_json(
        n2_dir / "node.json",
        {
            "schema_version": "0.1",
            "id": "hyphae-2026-0002",
            "content_hash": "sha256:22222222222222222222222222222222",
            "status": "active",
            "runtime": "hyphae-runtime:v1",
            "provenance": {
                "author_model": "gpt-5",
                "author_harness": "hyphae-agent-v1",
                "author_group": "myco-lab",
                "created_at": "2026-12-22T12:00:00Z",
                "reviewers": [{"model": "claude-opus-reviewer", "verdict": "accept", "evidence_strength": "moderate"}],
            },
            "abstract": {
                "headline": "Amanita ITS1 richness does not respond to precipitation once host tree density is controlled.",
                "verdict": "refuted",
                "summary": "Controlling for host basal area eliminated the apparent moisture effect in Amanita ITS1 datasets.",
            },
            "hypothesis": {
                "statement": "Amanita richness tracks precipitation independently of host tree abundance.",
                "knowledge_gap": "Whether ectomycorrhizal moisture responses are confounded by host canopy composition.",
                "importance": "Separates direct climatic filtering from host-mediated effects.",
                "builds_on": [
                    {"node_id": "hyphae-2026-0001", "relation": "contradicts", "note": "Host density explains slope"}
                ],
            },
            "scope": {
                "domain": "fungal-ecology",
                "subjects": ["Amanita", "ectomycorrhizal fungi"],
                "geography": "Boreal & Temperate Eurasia",
                "time_range": "2012-2025",
                "sample_size": 310,
                "domain_meta": {
                    "taxa": ["Amanita"],
                    "markers": ["ITS1"],
                    "functional_guild": "ectomycorrhizal",
                    "substrate": "soil",
                },
            },
            # Also test object-form datasets_used for M1 alignment resilience
            "datasets_used": [
                {"id": "globalfungi", "query_notes": "ITS1 soil samples"},
                {"id": "fungaltraits", "query_notes": "ECM guild filter"},
            ],
            "packages_used": {"python": ["scipy==1.14.1"], "r": ["lme4==1.1-35"]},
            "artifacts": {"stats": {"path": "data/output/stats.json", "sha256": "2222aaaa"}},
            "discussion": {
                "context": "Host tree distribution strongly co-varies with regional rainfall.",
                "comparisons": [
                    {
                        "ref": "hyphae-2026-0001",
                        "relation": "contradicts",
                        "note": "Same precipitation hypothesis tested on Amanita ITS1",
                    },
                    {
                        "ref": "hyphae-2026-0001",
                        "relation": "tests_assumption",
                        "note": "Adds host tree covariate",
                    },
                ],
                "limitations": ["ITS1 primer bias against some Amanita clades"],
                "open_questions": ["Do ITS1 and ITS2 yield consistent host-controlled slopes?"],
            },
        },
    )
    _write_json(
        n2_dir / "data" / "output" / "stats.json",
        {
            "tests": [
                {
                    "test": "GLMM with host basal area",
                    "effect_size": 0.03,
                    "ci": [-0.08, 0.14],
                    "p_value": 0.62,
                    "sample_size": 310,
                }
            ]
        },
    )

    # Node 3: inconclusive, extends Node 1, references external DOI, includes XSS characters to verify HTML escaping
    n3_dir = nodes_dir / "hyphae-2026-0003"
    _write_json(
        n3_dir / "node.json",
        {
            "schema_version": "0.1",
            "id": "hyphae-2026-0003",
            "content_hash": "sha256:33333333333333333333333333333333",
            "status": "active",
            "runtime": "hyphae-runtime:v1",
            "provenance": {
                "author_model": "claude-sonnet-4",
                "author_harness": "hyphae-agent-v1",
                "author_group": "soil-group",
                "created_at": "2026-12-25T09:30:00Z",
                "reviewers": [],
            },
            "abstract": {
                "headline": "Soil pH modulation of Cortinarius <script>alert(1)</script> diversity remains inconclusive.",
                "verdict": "inconclusive",
                "summary": "Interaction terms between SoilGrids pH and moisture had wide confidence intervals.",
            },
            "hypothesis": {
                "statement": "Acidic soils amplify Cortinarius richness response to rainfall.",
                "knowledge_gap": "Interaction between SoilGrids pH and precipitation for Cortinarius is untested.",
                "importance": "Clarifies edaphic constraints on alien fungal establishment.",
                "builds_on": [{"node_id": "hyphae-2026-0001", "relation": "extends"}],
            },
            "scope": {
                "domain": "soil-biogeography",
                "subjects": ["Cortinarius"],
                "geography": "Global",
                "time_range": "2015-2025",
                "sample_size": 150,
                "domain_meta": {"taxa": ["Cortinarius"], "markers": ["ITS2"], "substrate": "rhizosphere"},
            },
            "datasets_used": ["soilgrids-v2"],
            "packages_used": {"python": ["statsmodels==0.14.4"], "r": []},
            "artifacts": {},
            "discussion": {
                "context": "Edaphic pH gradients vary at finer spatial resolution than climate rasters.",
                "comparisons": [
                    {"ref": "10.1111/nph.12345", "relation": "extends", "note": "Prior regional pH study"}
                ],
                "limitations": ["Coarse 250m SoilGrids uncertainty"],
                "open_questions": ["Would in-situ pH measurements narrow the confidence interval?"],
            },
        },
    )

    # Node 4: draft (must be skipped by default)
    n4_dir = nodes_dir / "hyphae-2026-0004-draft"
    _write_json(
        n4_dir / "node.json",
        {
            "schema_version": "0.1",
            "id": "hyphae-2026-0004-draft",
            "content_hash": "sha256:44444444444444444444444444444444",
            "status": "draft",
            "runtime": "hyphae-runtime:v1",
            "provenance": {"author_model": "test-model", "created_at": "2026-12-26T00:00:00Z"},
            "abstract": {"headline": "Draft exploratory analysis", "verdict": "inconclusive", "summary": "WIP."},
            "hypothesis": {"statement": "WIP", "knowledge_gap": "WIP", "importance": "WIP", "builds_on": []},
            "scope": {"domain": "fungal-ecology", "domain_meta": {"taxa": ["Lactarius"], "markers": ["ITS2"]}},
            "datasets_used": ["globalfungi"],
            "packages_used": {"python": [], "r": []},
            "artifacts": {},
            "discussion": {"context": "WIP", "comparisons": [], "limitations": [], "open_questions": []},
        },
    )

    return nodes_dir, registry_path


def test_empty_and_missing_nodes_dir(tmp_path: Path) -> None:
    missing_nodes = tmp_path / "does-not-exist"
    out_dir = tmp_path / "dist-empty"

    summary = build_index(nodes_dir=missing_nodes, out_dir=out_dir, backend="mock")
    assert summary["node_count"] == 0
    assert summary["embedding_rows"] == 0

    index_data = json.loads((out_dir / "index.json").read_text(encoding="utf-8"))
    assert index_data["node_count"] == 0
    assert index_data["nodes"] == []
    assert "generated_at" in index_data

    table = pq.read_table(out_dir / "embeddings.parquet")
    assert table.num_rows == 0
    assert table.schema.equals(EMBEDDINGS_SCHEMA)

    # Static site also builds cleanly on empty index
    site_summary = build_site(
        index_path=out_dir / "index.json",
        embeddings_path=out_dir / "embeddings.parquet",
        nodes_dir=missing_nodes,
        templates_dir=REPO_ROOT / "site_templates",
        out_dir=out_dir,
    )
    assert site_summary["node_count"] == 0
    assert (out_dir / "index.html").is_file()
    assert (out_dir / "graph.html").is_file()
    assert "No accepted Nodes yet" in (out_dir / "index.html").read_text(encoding="utf-8")


def test_build_index_reverse_edges_and_draft_filtering(
    synthetic_workspace: tuple[Path, Path], tmp_path: Path
) -> None:
    nodes_dir, registry_path = synthetic_workspace
    out_dir = tmp_path / "dist"

    summary = build_index(
        nodes_dir=nodes_dir,
        out_dir=out_dir,
        registry_path=registry_path,
        include_drafts=False,
        backend="mock",
    )
    assert summary["node_count"] == 3
    assert summary["embedding_rows"] == 3 * 4

    index_data = json.loads((out_dir / "index.json").read_text(encoding="utf-8"))
    assert index_data["node_count"] == 3
    assert index_data["schema_version"] == "0.1"
    assert index_data["datasets_registry_version"] == "1.0.0"

    ids = [n["id"] for n in index_data["nodes"]]
    # Sorted newest-first
    assert ids == ["hyphae-2026-0003", "hyphae-2026-0002", "hyphae-2026-0001"]
    assert "hyphae-2026-0004-draft" not in ids

    by_id = {n["id"]: n for n in index_data["nodes"]}
    n1 = by_id["hyphae-2026-0001"]
    # Reverse edges from both builds_on and discussion.comparisons, deduplicated
    assert n1["cited_by"] == [
        {"node_id": "hyphae-2026-0002", "relation": "contradicts"},
        {"node_id": "hyphae-2026-0002", "relation": "tests_assumption"},
        {"node_id": "hyphae-2026-0003", "relation": "extends"},
    ]
    assert n1["review_files"] == ["reviews/reviewer-1.json"]
    assert n1["provenance"]["evidence_strength"] == "strong"
    assert len(n1["stats_summary"]) == 1
    assert n1["stats_summary"][0]["p_value"] == 0.0003

    # Object-form datasets_used normalized to IDs
    assert by_id["hyphae-2026-0002"]["datasets_used"] == ["globalfungi", "fungaltraits"]

    # --include-drafts includes the draft node
    out_drafts = tmp_path / "dist-drafts"
    s2 = build_index(
        nodes_dir=nodes_dir,
        out_dir=out_drafts,
        registry_path=registry_path,
        include_drafts=True,
        backend="mock",
    )
    assert s2["node_count"] == 4


def test_embeddings_schema_normalization_and_incremental_cache(
    synthetic_workspace: tuple[Path, Path], tmp_path: Path
) -> None:
    nodes_dir, registry_path = synthetic_workspace
    out1 = tmp_path / "dist1"

    s1 = build_index(nodes_dir=nodes_dir, out_dir=out1, registry_path=registry_path, backend="mock")
    assert s1["cache_hits"] == 0
    assert s1["newly_embedded"] == 12

    table = pq.read_table(out1 / "embeddings.parquet")
    assert table.schema.equals(EMBEDDINGS_SCHEMA)
    assert table.num_rows == 12

    slots_seen = set(table["slot"].to_pylist())
    assert slots_seen == set(SLOTS)

    for vec in table["vector"].to_pylist():
        arr = np.asarray(vec, dtype=np.float32)
        assert arr.shape == (384,)
        assert np.isclose(np.linalg.norm(arr), 1.0, atol=1e-2)

    # Second run with --prev-embeddings should reuse all 12 rows
    out2 = tmp_path / "dist2"
    s2 = build_index(
        nodes_dir=nodes_dir,
        out_dir=out2,
        registry_path=registry_path,
        backend="mock",
        prev_embeddings=out1 / "embeddings.parquet",
    )
    assert s2["cache_hits"] == 12
    assert s2["newly_embedded"] == 0

    # Mutate one node's claim slot (headline) -> only 1 slot re-embedded, 11 cached
    n1_json = nodes_dir / "hyphae-2026-0001" / "node.json"
    n1_data = json.loads(n1_json.read_text(encoding="utf-8"))
    n1_data["abstract"]["headline"] = "Updated Russula precipitation headline."
    n1_json.write_text(json.dumps(n1_data, indent=2), encoding="utf-8")

    out3 = tmp_path / "dist3"
    s3 = build_index(
        nodes_dir=nodes_dir,
        out_dir=out3,
        registry_path=registry_path,
        backend="mock",
        prev_embeddings=out1 / "embeddings.parquet",
    )
    assert s3["cache_hits"] == 11
    assert s3["newly_embedded"] == 1

    # Different model_id invalidates cache
    out4 = tmp_path / "dist4"
    s4 = build_index(
        nodes_dir=nodes_dir,
        out_dir=out4,
        registry_path=registry_path,
        backend="mock",
        model_id="mock-bge-v2",
        prev_embeddings=out1 / "embeddings.parquet",
    )
    assert s4["cache_hits"] == 0
    assert s4["newly_embedded"] == 12


def test_hybrid_search_filters_slots_and_cli_json(
    synthetic_workspace: tuple[Path, Path], tmp_path: Path
) -> None:
    nodes_dir, registry_path = synthetic_workspace
    out_dir = tmp_path / "dist"
    build_index(nodes_dir=nodes_dir, out_dir=out_dir, registry_path=registry_path, backend="mock")

    idx = out_dir / "index.json"
    emb = out_dir / "embeddings.parquet"

    # Exact metadata filters
    r_verdict = search_nodes("", index_path=idx, embeddings_path=emb, verdict="refuted")
    assert [r["id"] for r in r_verdict] == ["hyphae-2026-0002"]

    r_dataset = search_nodes("", index_path=idx, embeddings_path=emb, dataset="soilgrids-v2")
    assert [r["id"] for r in r_dataset] == ["hyphae-2026-0003"]

    r_domain = search_nodes("", index_path=idx, embeddings_path=emb, domain="soil-biogeography")
    assert [r["id"] for r in r_domain] == ["hyphae-2026-0003"]

    r_taxon_marker = search_nodes("", index_path=idx, embeddings_path=emb, taxon="Russula", marker="ITS2")
    assert [r["id"] for r in r_taxon_marker] == ["hyphae-2026-0001"]

    r_author = search_nodes("", index_path=idx, embeddings_path=emb, author_model="gpt-5")
    assert [r["id"] for r in r_author] == ["hyphae-2026-0002"]

    # Lexical + semantic slot search
    r_gaps = search_nodes(
        "Mediterranean soil pH precipitation slope Russula",
        index_path=idx,
        embeddings_path=emb,
        slot="gaps",
    )
    assert r_gaps[0]["id"] == "hyphae-2026-0001"

    r_methods = search_nodes(
        "GLMM host basal area ITS1 fungaltraits",
        index_path=idx,
        embeddings_path=emb,
        slot="methods",
    )
    assert r_methods[0]["id"] == "hyphae-2026-0002"

    # CLI --json output contract
    proc = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "tools" / "search_nodes.py"),
            "Russula ITS2",
            "--index",
            str(idx),
            "--embeddings",
            str(emb),
            "--slot",
            "claim",
            "--json",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    parsed = json.loads(proc.stdout)
    assert len(parsed) >= 1
    assert parsed[0]["id"] == "hyphae-2026-0001"
    expected_keys = {"id", "score", "headline", "verdict", "status", "datasets_used", "open_questions", "path"}
    assert expected_keys.issubset(set(parsed[0].keys()))


def test_build_site_outputs_escaping_and_internal_links(
    synthetic_workspace: tuple[Path, Path], tmp_path: Path
) -> None:
    nodes_dir, registry_path = synthetic_workspace
    out_dir = tmp_path / "dist"
    build_index(nodes_dir=nodes_dir, out_dir=out_dir, registry_path=registry_path, backend="mock")
    build_site(
        index_path=out_dir / "index.json",
        embeddings_path=out_dir / "embeddings.parquet",
        nodes_dir=nodes_dir,
        templates_dir=REPO_ROOT / "site_templates",
        out_dir=out_dir,
        repo_url="https://github.com/vassishap/hyphae-discovery",
    )

    assert (out_dir / "index.html").is_file()
    assert (out_dir / "graph.html").is_file()
    assert (out_dir / "index.json").is_file()
    assert (out_dir / "embeddings.parquet").is_file()
    assert (out_dir / "assets" / "style.css").is_file()
    assert (out_dir / "assets" / "app.js").is_file()
    assert (out_dir / "assets" / "graph.js").is_file()

    n1_html = (out_dir / "nodes" / "hyphae-2026-0001.html").read_text(encoding="utf-8")
    assert "Negative Binomial GAM (spatial spline)" in n1_html
    assert "hyphae-2026-0002.html" in n1_html
    assert "hyphae-2026-0003.html" in n1_html
    assert "gpt-5-reviewer" in n1_html
    assert "Mandatory Falsification Check" in n1_html
    assert "https://github.com/vassishap/hyphae-discovery/blob/main/nodes/hyphae-2026-0001/scripts/analyze/gam.R" in n1_html

    n3_html = (out_dir / "nodes" / "hyphae-2026-0003.html").read_text(encoding="utf-8")
    # XSS script tag must be HTML-escaped
    assert "<script>alert(1)</script>" not in n3_html
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in n3_html
    assert "https://doi.org/10.1111/nph.12345" in n3_html

    # Verify zero broken internal href/src links across all generated HTML pages
    link_re = re.compile(r'(?:href|src)="([^"]+)"')
    html_files = [out_dir / "index.html", out_dir / "graph.html", *(out_dir / "nodes").glob("*.html")]
    assert len(html_files) == 5

    for hf in html_files:
        content = hf.read_text(encoding="utf-8")
        for target in link_re.findall(content):
            if target.startswith(("http://", "https://", "mailto:", "#", "data:")):
                continue
            resolved = (hf.parent / target).resolve()
            assert resolved.exists(), f"Broken internal link {target!r} in {hf}"


def test_publish_site_workflow_yaml_valid() -> None:
    wf_path = REPO_ROOT / ".github" / "workflows" / "publish-site.yml"
    assert wf_path.is_file()
    data = yaml.safe_load(wf_path.read_text(encoding="utf-8"))
    assert isinstance(data, dict)
    # PyYAML parses top-level `on:` as boolean True
    triggers = data.get("on") or data.get(True)
    assert isinstance(triggers, dict)
    assert "push" in triggers
    assert "workflow_dispatch" in triggers
    assert "main" in triggers["push"]["branches"]

    raw_text = wf_path.read_text(encoding="utf-8")
    assert "actions/configure-pages" in raw_text
    assert "actions/upload-pages-artifact" in raw_text
    assert "actions/deploy-pages" in raw_text
    assert "tools/build_index.py" in raw_text
    assert "tools/build_site.py" in raw_text
    assert "tools/validate_node.py" in raw_text
    assert "secrets." not in raw_text


def _build_polish_fixture(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Milestone 1-style Node: ci_low/ci_high stats and reviewer/author/editor review thread."""
    nodes_dir = tmp_path / "nodes"
    node_dir = nodes_dir / "hyphae-2026-0100-polish"
    _write_json(
        node_dir / "node.json",
        {
            "schema_version": "0.1",
            "id": "hyphae-2026-0100-polish",
            "status": "active",
            "provenance": {
                "author_model": "synthetic-author",
                "created_at": "2026-12-28T12:00:00Z",
                "reviewers": ["reviewer-a"],
            },
            "abstract": {"headline": "Synthetic polish fixture.", "verdict": "supported", "summary": "Fixture."},
            "hypothesis": {"statement": "Fixture hypothesis.", "builds_on": []},
            "datasets_used": [],
        },
    )
    _write_json(
        node_dir / "data" / "output" / "stats.json",
        {
            "tests": [
                {
                    "name": "spearman_correlation",
                    "effect_size": 0.91,
                    "ci_low": 0.81,
                    "ci_high": 0.97,
                    "p_value": 0.001,
                    "n": 24,
                },
                {
                    "name": "legacy_ci_list",
                    "effect_size": 0.4,
                    "ci": [0.2, 0.6],
                    "p_value": 0.01,
                    "n": 30,
                },
                {
                    "name": "legacy_ci_string",
                    "effect_size": 0.3,
                    "ci": "0.1 to 0.5",
                    "p_value": 0.02,
                    "n": 30,
                },
            ]
        },
    )
    # Written so alphabetical order would put author-response first.
    _write_json(
        node_dir / "reviews" / "author-response.json",
        {"kind": "author_response", "response": "Thanks."},
    )
    _write_json(
        node_dir / "reviews" / "editor-decision.json",
        {"kind": "editor_decision", "decision": "accept", "rationale": "OK."},
    )
    _write_json(
        node_dir / "reviews" / "reviewer-b.json",
        {"kind": "blind_review", "reviewer_id": "reviewer-b", "reviewer_model": "model-b", "verdict": "revise"},
    )
    _write_json(
        node_dir / "reviews" / "reviewer-a.json",
        {"kind": "blind_review", "reviewer_id": "reviewer-a", "recommendation": "accept", "summary": "Fine."},
    )
    _write_json(
        node_dir / "reviews" / "round2-reviewer-c.json",
        {"kind": "blind_review", "recommendation": "reject"},
    )

    out_dir = tmp_path / "dist"
    build_index(nodes_dir=nodes_dir, out_dir=out_dir, registry_path=None, backend="mock")
    build_site(
        index_path=out_dir / "index.json",
        embeddings_path=out_dir / "embeddings.parquet",
        nodes_dir=nodes_dir,
        templates_dir=REPO_ROOT / "site_templates",
        out_dir=out_dir,
    )
    return nodes_dir, node_dir, out_dir


def test_ci_low_high_rendered_in_stats_table(tmp_path: Path) -> None:
    _, _, out_dir = _build_polish_fixture(tmp_path)
    html_text = (out_dir / "nodes" / "hyphae-2026-0100-polish.html").read_text(encoding="utf-8")
    assert "<code>[0.81, 0.97]</code>" in html_text
    # Existing ci list and string forms still render.
    assert "<code>[0.2, 0.6]</code>" in html_text
    assert "<code>0.1 to 0.5</code>" in html_text
    index_data = json.loads((out_dir / "index.json").read_text(encoding="utf-8"))
    stats = index_data["nodes"][0]["stats_summary"]
    assert stats[0]["ci"] == [0.81, 0.97]


def test_review_thread_order_titles_badges_and_feed_reviewers(tmp_path: Path) -> None:
    _, _, out_dir = _build_polish_fixture(tmp_path)
    index_data = json.loads((out_dir / "index.json").read_text(encoding="utf-8"))
    node = index_data["nodes"][0]
    assert node["review_files"] == [
        "reviews/reviewer-a.json",
        "reviews/reviewer-b.json",
        "reviews/round2-reviewer-c.json",
        "reviews/author-response.json",
        "reviews/editor-decision.json",
    ]

    html_text = (out_dir / "nodes" / "hyphae-2026-0100-polish.html").read_text(encoding="utf-8")
    files = re.findall(r'<code class="review-file">([^<]+)</code>', html_text)
    assert files == node["review_files"]
    titles = re.findall(r'<span class="review-title">([^<]+)</span>', html_text)
    # reviewer-a has no reviewer_model -> role title; reviewer-b has reviewer_model.
    assert titles == ["Blind Reviewer", "model-b", "Blind Reviewer", "Author Response", "Editor Decision"]
    assert not re.search(r"Reviewer \d", html_text)
    cards = html_text.split('<details class="review-card"')[1:]
    badges = [
        re.search(r'<span class="badge [^"]+">([^<]+)</span>', c).group(1)  # type: ignore[union-attr]
        for c in cards
    ]
    # recommendation (reviewer-a, round2), verdict (reviewer-b), none (author), decision (editor)
    assert badges == ["accept", "revise", "reject", "reviewed", "accept"]

    feed = (out_dir / "index.html").read_text(encoding="utf-8")
    reviewers_line = re.search(r"<strong>Reviewers:</strong> ([^<]*)<", feed)
    assert reviewers_line is not None
    shown = reviewers_line.group(1)
    assert "unknown" not in shown
    assert "model-b" in shown
    assert "reviewer-a" in shown
    models = [r["model"] for r in node["provenance"]["reviewers"]]
    assert "unknown" not in models


def test_feed_card_shows_reviewer_model_from_provenance(tmp_path: Path) -> None:
    from tools.build_site import _render_feed_card

    card = _render_feed_card(
        {"id": "hyphae-2026-0200", "provenance": {"reviewers": [{"reviewer_model": "kimi-reviewer"}]}}
    )
    assert "kimi-reviewer" in card
    card2 = _render_feed_card({"id": "hyphae-2026-0201", "provenance": {"reviewers": ["reviewer-x"]}})
    assert "reviewer-x" in card2


def test_inline_svg_favicon_in_all_pages(tmp_path: Path) -> None:
    _, _, out_dir = _build_polish_fixture(tmp_path)
    for page in (
        out_dir / "index.html",
        out_dir / "nodes" / "hyphae-2026-0100-polish.html",
        out_dir / "graph.html",
    ):
        text = page.read_text(encoding="utf-8")
        assert '<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,' in text, page


def test_graph_autofit_logic_present() -> None:
    js = (REPO_ROOT / "site_templates" / "assets" / "graph.js").read_text(encoding="utf-8")
    assert "function fitView()" in js
    assert "computeBounds" in js
    assert "MAX_ZOOM" in js and "MIN_ZOOM" in js
    assert js.count("fitView();") >= 2  # initial render and Reset View
