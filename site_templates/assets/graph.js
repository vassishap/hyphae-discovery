(() => {
  const canvas = document.getElementById("graph-canvas");
  const container = document.getElementById("graph-container");
  const tooltip = document.getElementById("graph-tooltip");
  const emptyEl = document.getElementById("graph-empty");
  const resetBtn = document.getElementById("graph-reset");
  const embeddedEl = document.getElementById("index-data");

  if (!canvas || !container) return;

  const VERDICT_COLORS = {
    supported: "#15803d",
    refuted: "#b91c1c",
    inconclusive: "#b45309",
  };
  const REL_COLORS = {
    extends: "#1f6f54",
    contradicts: "#dc2626",
    replicates: "#4f46e5",
    tests_assumption: "#0284c7",
    uses_data: "#7c3aed",
    uses_method: "#0d9488",
  };

  async function loadIndex() {
    try {
      const resp = await fetch("index.json");
      if (resp.ok) return await resp.json();
    } catch (_) {
      // Fallback to embedded JSON (works under file://)
    }
    if (embeddedEl && embeddedEl.textContent) {
      try {
        return JSON.parse(embeddedEl.textContent);
      } catch (_) {}
    }
    return { nodes: [] };
  }

  loadIndex().then((data) => {
    const rawNodes = Array.isArray(data.nodes) ? data.nodes : [];
    if (rawNodes.length === 0) {
      canvas.hidden = true;
      if (emptyEl) emptyEl.hidden = false;
      return;
    }

    const ctx = canvas.getContext("2d");
    let width = container.clientWidth;
    let height = container.clientHeight;
    const dpr = window.devicePixelRatio || 1;

    function resize() {
      width = container.clientWidth;
      height = container.clientHeight;
      canvas.width = width * dpr;
      canvas.height = height * dpr;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }
    resize();
    window.addEventListener("resize", () => { resize(); draw(); });

    const nodeMap = new Map();
    const gNodes = rawNodes.map((n, i) => {
      const angle = (2 * Math.PI * i) / Math.max(rawNodes.length, 1);
      const r = Math.min(width, height) * 0.3;
      const obj = {
        id: n.id,
        headline: (n.abstract && n.abstract.headline) || "",
        verdict: ((n.abstract && n.abstract.verdict) || "inconclusive").toLowerCase(),
        x: width / 2 + r * Math.cos(angle),
        y: height / 2 + r * Math.sin(angle),
        vx: 0,
        vy: 0,
        degree: ((n.hypothesis && n.hypothesis.builds_on) || []).length + (n.cited_by || []).length,
      };
      nodeMap.set(n.id, obj);
      return obj;
    });

    const edges = [];
    const seen = new Set();
    for (const n of rawNodes) {
      const src = nodeMap.get(n.id);
      if (!src) continue;
      for (const b of (n.hypothesis && n.hypothesis.builds_on) || []) {
        const tgt = nodeMap.get(b.node_id);
        if (tgt && tgt !== src) {
          const key = src.id + "->" + tgt.id + ":" + b.relation;
          if (!seen.has(key)) {
            seen.add(key);
            edges.push({ source: src, target: tgt, relation: b.relation || "extends" });
          }
        }
      }
      for (const c of (n.discussion && n.discussion.comparisons) || []) {
        const tgt = nodeMap.get(c.ref);
        if (tgt && tgt !== src) {
          const key = src.id + "->" + tgt.id + ":" + c.relation;
          if (!seen.has(key)) {
            seen.add(key);
            edges.push({ source: src, target: tgt, relation: c.relation || "compares" });
          }
        }
      }
    }

    function nodeRadius(n) {
      return Math.min(24, 12 + n.degree * 2.2);
    }

    function simulate(steps) {
      for (let s = 0; s < steps; s++) {
        for (let i = 0; i < gNodes.length; i++) {
          for (let j = i + 1; j < gNodes.length; j++) {
            const a = gNodes[i];
            const b = gNodes[j];
            const dx = b.x - a.x || 0.01;
            const dy = b.y - a.y || 0.01;
            const dist = Math.hypot(dx, dy) || 1;
            const force = 3600 / (dist * dist);
            const fx = (dx / dist) * force;
            const fy = (dy / dist) * force;
            a.vx -= fx; a.vy -= fy;
            b.vx += fx; b.vy += fy;
          }
        }
        for (const e of edges) {
          const dx = e.target.x - e.source.x;
          const dy = e.target.y - e.source.y;
          const dist = Math.hypot(dx, dy) || 1;
          const desired = 140;
          const force = (dist - desired) * 0.03;
          const fx = (dx / dist) * force;
          const fy = (dy / dist) * force;
          e.source.vx += fx; e.source.vy += fy;
          e.target.vx -= fx; e.target.vy -= fy;
        }
        for (const n of gNodes) {
          n.vx += (width / 2 - n.x) * 0.004;
          n.vy += (height / 2 - n.y) * 0.004;
          n.vx *= 0.82;
          n.vy *= 0.82;
          n.x = Math.max(40, Math.min(width - 40, n.x + n.vx));
          n.y = Math.max(40, Math.min(height - 40, n.y + n.vy));
        }
      }
    }

    let hovered = null;
    let dragged = null;
    let didDrag = false;

    function drawArrow(e) {
      const color = REL_COLORS[e.relation] || "#64748b";
      const dx = e.target.x - e.source.x;
      const dy = e.target.y - e.source.y;
      const dist = Math.hypot(dx, dy) || 1;
      const rSrc = nodeRadius(e.source) + 2;
      const rTgt = nodeRadius(e.target) + 5;
      const sx = e.source.x + (dx / dist) * rSrc;
      const sy = e.source.y + (dy / dist) * rSrc;
      const tx = e.target.x - (dx / dist) * rTgt;
      const ty = e.target.y - (dy / dist) * rTgt;

      ctx.save();
      ctx.strokeStyle = color;
      ctx.fillStyle = color;
      ctx.lineWidth = e.relation === "contradicts" ? 2.4 : 1.8;
      if (e.relation === "contradicts") ctx.setLineDash([6, 4]);
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.lineTo(tx, ty);
      ctx.stroke();

      ctx.setLineDash([]);
      const angle = Math.atan2(dy, dx);
      const headLen = 9;
      ctx.beginPath();
      ctx.moveTo(tx, ty);
      ctx.lineTo(tx - headLen * Math.cos(angle - Math.PI / 6), ty - headLen * Math.sin(angle - Math.PI / 6));
      ctx.lineTo(tx - headLen * Math.cos(angle + Math.PI / 6), ty - headLen * Math.sin(angle + Math.PI / 6));
      ctx.closePath();
      ctx.fill();
      ctx.restore();
    }

    function draw() {
      ctx.clearRect(0, 0, width, height);
      for (const e of edges) drawArrow(e);

      for (const n of gNodes) {
        const r = nodeRadius(n);
        const color = VERDICT_COLORS[n.verdict] || "#475569";
        ctx.save();
        ctx.beginPath();
        ctx.arc(n.x, n.y, r, 0, Math.PI * 2);
        ctx.fillStyle = color;
        ctx.fill();
        ctx.lineWidth = hovered === n ? 3 : 2;
        ctx.strokeStyle = hovered === n ? "#0f172a" : "#ffffff";
        ctx.stroke();

        ctx.fillStyle = "#1b2420";
        ctx.font = "600 11px ui-monospace, SFMono-Regular, monospace";
        ctx.textAlign = "center";
        ctx.fillText(n.id, n.x, n.y + r + 14);
        ctx.restore();
      }
    }

    function hitTest(x, y) {
      for (let i = gNodes.length - 1; i >= 0; i--) {
        const n = gNodes[i];
        if (Math.hypot(x - n.x, y - n.y) <= nodeRadius(n) + 4) return n;
      }
      return null;
    }

    function getPos(evt) {
      const rect = canvas.getBoundingClientRect();
      return { x: evt.clientX - rect.left, y: evt.clientY - rect.top };
    }

    canvas.addEventListener("mousemove", (evt) => {
      const { x, y } = getPos(evt);
      if (dragged) {
        didDrag = true;
        dragged.x = Math.max(30, Math.min(width - 30, x));
        dragged.y = Math.max(30, Math.min(height - 30, y));
        draw();
        return;
      }
      const hit = hitTest(x, y);
      if (hit !== hovered) {
        hovered = hit;
        canvas.style.cursor = hit ? "pointer" : "grab";
        draw();
      }
      if (hit && tooltip) {
        tooltip.hidden = false;
        tooltip.style.left = Math.min(width - 260, x + 14) + "px";
        tooltip.style.top = Math.max(10, y - 10) + "px";
        tooltip.textContent = hit.id + " (" + hit.verdict + "): " + hit.headline;
      } else if (tooltip) {
        tooltip.hidden = true;
      }
    });

    canvas.addEventListener("mousedown", (evt) => {
      const { x, y } = getPos(evt);
      dragged = hitTest(x, y);
      didDrag = false;
    });

    window.addEventListener("mouseup", () => {
      dragged = null;
    });

    canvas.addEventListener("click", (evt) => {
      if (didDrag) return;
      const { x, y } = getPos(evt);
      const hit = hitTest(x, y);
      if (hit) {
        window.location.href = "nodes/" + encodeURIComponent(hit.id) + ".html";
      }
    });

    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        gNodes.forEach((n, i) => {
          const angle = (2 * Math.PI * i) / Math.max(gNodes.length, 1);
          const r = Math.min(width, height) * 0.3;
          n.x = width / 2 + r * Math.cos(angle);
          n.y = height / 2 + r * Math.sin(angle);
          n.vx = 0; n.vy = 0;
        });
        simulate(120);
        draw();
      });
    }

    simulate(140);
    draw();
  });
})();
