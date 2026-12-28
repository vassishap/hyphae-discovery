(() => {
  const dataEl = document.getElementById("index-data");
  const feedEl = document.getElementById("feed-list");
  const searchEl = document.getElementById("search-input");
  const filtersEl = document.getElementById("filter-groups");
  const countEl = document.getElementById("result-count");
  const clearBtn = document.getElementById("clear-filters");

  if (!dataEl || !feedEl) return;

  let indexData = { nodes: [] };
  try {
    indexData = JSON.parse(dataEl.textContent || "{}");
  } catch (_) {
    return;
  }

  const nodes = Array.isArray(indexData.nodes) ? indexData.nodes : [];
  if (nodes.length === 0) return;

  const state = {
    query: "",
    verdict: null,
    status: null,
    dataset: null,
    domain: null,
    taxonMarker: null,
  };

  function escHtml(str) {
    return String(str == null ? "" : str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function getTaxaMarkers(node) {
    const scope = node.scope || {};
    const dm = scope.domain_meta || {};
    const out = [];
    for (const key of ["taxa", "markers"]) {
      if (Array.isArray(dm[key])) {
        for (const v of dm[key]) if (v) out.push(String(v));
      }
    }
    return out;
  }

  function collectFacets() {
    const verdicts = new Set();
    const statuses = new Set();
    const datasets = new Set();
    const domains = new Set();
    const taxaMarkers = new Set();

    for (const n of nodes) {
      if (n.abstract && n.abstract.verdict) verdicts.add(n.abstract.verdict);
      if (n.status) statuses.add(n.status);
      for (const d of n.datasets_used || []) datasets.add(d);
      if (n.scope && n.scope.domain) domains.add(n.scope.domain);
      for (const tm of getTaxaMarkers(n)) taxaMarkers.add(tm);
    }

    return [
      { key: "verdict", label: "Verdict", values: [...verdicts].sort() },
      { key: "status", label: "Status", values: [...statuses].sort() },
      { key: "dataset", label: "Dataset", values: [...datasets].sort() },
      { key: "domain", label: "Domain", values: [...domains].sort() },
      { key: "taxonMarker", label: "Taxon / Marker", values: [...taxaMarkers].sort().slice(0, 16) },
    ];
  }

  function renderFilters() {
    const facets = collectFacets();
    filtersEl.innerHTML = "";
    for (const f of facets) {
      if (f.values.length === 0) continue;
      const group = document.createElement("div");
      group.className = "filter-group";
      const lbl = document.createElement("span");
      lbl.className = "filter-label";
      lbl.textContent = f.label;
      group.appendChild(lbl);

      for (const val of f.values) {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "pill" + (state[f.key] === val ? " active" : "");
        btn.textContent = val;
        btn.addEventListener("click", () => {
          state[f.key] = state[f.key] === val ? null : val;
          renderFilters();
          applyFilters();
        });
        group.appendChild(btn);
      }
      filtersEl.appendChild(group);
    }
  }

  function nodeMatches(n) {
    if (state.verdict && (!n.abstract || n.abstract.verdict !== state.verdict)) return false;
    if (state.status && n.status !== state.status) return false;
    if (state.dataset && !(n.datasets_used || []).includes(state.dataset)) return false;
    if (state.domain && (!n.scope || n.scope.domain !== state.domain)) return false;
    if (state.taxonMarker && !getTaxaMarkers(n).includes(state.taxonMarker)) return false;

    if (state.query) {
      const q = state.query.toLowerCase();
      const hay = [
        n.id,
        n.status,
        n.abstract && n.abstract.headline,
        n.abstract && n.abstract.summary,
        n.abstract && n.abstract.verdict,
        n.hypothesis && n.hypothesis.statement,
        n.hypothesis && n.hypothesis.knowledge_gap,
        (n.datasets_used || []).join(" "),
        getTaxaMarkers(n).join(" "),
        n.scope && n.scope.domain,
        n.provenance && n.provenance.author_model,
        ((n.discussion && n.discussion.open_questions) || []).join(" "),
      ]
        .filter(Boolean)
        .join(" ")
        .toLowerCase();
      const terms = q.split(/\s+/).filter(Boolean);
      for (const t of terms) {
        if (!hay.includes(t)) return false;
      }
    }
    return true;
  }

  function applyFilters() {
    const matchedIds = new Set(nodes.filter(nodeMatches).map((n) => n.id));
    const cards = feedEl.querySelectorAll(".node-card");
    let visible = 0;
    cards.forEach((card) => {
      const id = card.getAttribute("data-id");
      const show = matchedIds.has(id);
      card.hidden = !show;
      if (show) visible += 1;
    });
    if (countEl) {
      countEl.textContent = "Showing " + visible + " of " + nodes.length + " Nodes";
    }
  }

  if (searchEl) {
    searchEl.addEventListener("input", (e) => {
      state.query = e.target.value.trim();
      applyFilters();
    });
  }

  if (clearBtn) {
    clearBtn.addEventListener("click", () => {
      state.query = "";
      state.verdict = null;
      state.status = null;
      state.dataset = null;
      state.domain = null;
      state.taxonMarker = null;
      if (searchEl) searchEl.value = "";
      renderFilters();
      applyFilters();
    });
  }

  renderFilters();
  applyFilters();
})();
