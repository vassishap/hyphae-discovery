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
    window.addEventListener("resize", () => { resize(); fitView(); draw(); });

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

    // Camera: screen = world * view.scale + (view.tx, view.ty).
    const view = { scale: 1, tx: 0, ty: 0 };
    const MIN_ZOOM = 0.25;
    const MAX_ZOOM = 3.0;
    const FIT_PADDING = 48;

    function computeBounds() {
      let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
      ctx.save();
      ctx.font = "600 11px ui-monospace, SFMono-Regular, monospace";
      for (const n of gNodes) {
        const r = nodeRadius(n);
        const labelHalf = Math.max(r, ctx.measureText(n.id || "").width / 2) + 4;
        minX = Math.min(minX, n.x - labelHalf);
        maxX = Math.max(maxX, n.x + labelHalf);
        minY = Math.min(minY, n.y - r - 4);
        maxY = Math.max(maxY, n.y + r + 20); // room for the id label under the circle
      }
      ctx.restore();
      return { minX, minY, maxX, maxY };
    }

    // Auto-fit the camera around the Nodes' bounding box with comfortable padding.
    // Zoom is clamped so a single Node or a small (3-10 Node) graph fills the
    // viewport cleanly instead of sitting tiny, without blowing up past MAX_ZOOM.
    function fitView() {
      if (!gNodes.length || width <= 0 || height <= 0) return;
      const b = computeBounds();
      const bw = Math.max(b.maxX - b.minX, 1);
      const bh = Math.max(b.maxY - b.minY, 1);
      const pad = Math.min(FIT_PADDING, width / 6, height / 6);
      let scale = Math.min((width - 2 * pad) / bw, (height - 2 * pad) / bh);
      if (!isFinite(scale) || scale <= 0) scale = 1;
      scale = Math.max(MIN_ZOOM, Math.min(MAX_ZOOM, scale));
      const cx = (b.minX + b.maxX) / 2;
      const cy = (b.minY + b.maxY) / 2;
      view.scale = scale;
      view.tx = width / 2 - cx * scale;
      view.ty = height / 2 - cy * scale;
    }

    function toWorld(pt) {
      return { x: (pt.x - view.tx) / view.scale, y: (pt.y - view.ty) / view.scale };
    }

    function zoomAt(sx, sy, factor) {
      const next = Math.max(MIN_ZOOM, Math.min(MAX_ZOOM * 2, view.scale * factor));
      const k = next / view.scale;
      view.tx = sx - (sx - view.tx) * k;
      view.ty = sy - (sy - view.ty) * k;
      view.scale = next;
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
    let panning = null; // {x, y, tx, ty} screen start + camera start while panning the background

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
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, width, height);
      ctx.setTransform(dpr * view.scale, 0, 0, dpr * view.scale, dpr * view.tx, dpr * view.ty);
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
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }

    function hitTest(sx, sy) {
      const { x, y } = toWorld({ x: sx, y: sy });
      const tol = 4 / view.scale;
      for (let i = gNodes.length - 1; i >= 0; i--) {
        const n = gNodes[i];
        if (Math.hypot(x - n.x, y - n.y) <= nodeRadius(n) + tol) return n;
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
        const w = toWorld({ x, y });
        dragged.x = w.x;
        dragged.y = w.y;
        draw();
        return;
      }
      if (panning) {
        if (Math.hypot(x - panning.x, y - panning.y) > 3) didDrag = true;
        view.tx = panning.tx + (x - panning.x);
        view.ty = panning.ty + (y - panning.y);
        canvas.style.cursor = "grabbing";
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
      if (!dragged) panning = { x, y, tx: view.tx, ty: view.ty };
    });

    window.addEventListener("mouseup", () => {
      dragged = null;
      panning = null;
      canvas.style.cursor = "grab";
    });

    // Wheel / trackpad zoom around the pointer.
    canvas.addEventListener("wheel", (evt) => {
      evt.preventDefault();
      const { x, y } = getPos(evt);
      const factor = Math.exp(-evt.deltaY * 0.0015);
      zoomAt(x, y, factor);
      draw();
    }, { passive: false });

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
        fitView();
        draw();
      });
    }

    simulate(140);
    fitView();
    draw();
  });
})();
