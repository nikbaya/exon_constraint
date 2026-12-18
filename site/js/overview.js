// Landing-page overview: (1) all genes, gene-level vs most-constrained-exon missense constraint, to find genes whose
// constraint is concentrated in particular exons; (2) a pasted gene panel as rows of exon strips.
import * as d3 from "https://cdn.jsdelivr.net/npm/d3@7/+esm";
import { colors, oeColor, esc, f2, showTip, hideTip, tipRow } from "./util.js";
import { findGene } from "./model.js";

const Q = "0123456789abcdef";
const EXAMPLE = "SCN1A SCN2A SCN8A KCNQ2 STXBP1 CDKL5 SLC2A1 PCDH19 GRIN2A GRIN2B SYNGAP1 CACNA1A KCNT1 GABRA1 DNM1 MECP2 FOXG1 TSC1 TSC2 DEPDC5";
let OV = null;

async function loadOverview() {
  if (OV) return OV;
  const d = await (await fetch("data/overview.json")).json();
  const ix = Object.fromEntries(d.cols.map((c, i) => [c, i]));
  const rows = d.rows.map((r) => ({
    gene: r[ix.gene], misoeuf: r[ix.misoeuf], loeuf: r[ix.loeuf], best: r[ix.best_exon], bestOe: r[ix.best_oe], bestUp: r[ix.best_up],
    nCon: r[ix.n_constrained], q: r[ix.q], w: r[ix.w].split(".").map((x) => parseInt(x, 36)), first: r[ix.first_exon],
  }));
  OV = { rows, by: new Map(rows.map((r) => [r.gene, r])) };
  return OV;
}
const qVal = (ch) => (ch === "." ? null : ((Q.indexOf(ch) + 0.5) / 16) * 1.5);

// exon strip as inline SVG (proportional widths); clicking an exon opens it
export function stripSVG(r, { height = 14, link = true } = {}) {
  const C = colors(), tot = r.w.reduce((a, b) => a + b, 0), gap = r.w.length > 60 ? 0.15 : 0.35;
  let x = 0, s = `<svg class="strip" viewBox="0 0 100 ${height}" preserveAspectRatio="none" width="100%" height="${height}">`;
  r.w.forEach((w, i) => {
    const ww = (w / tot) * 100, v = qVal(r.q[i]), num = r.first + i;
    const fill = v == null ? C.bg3 : oeColor(v);
    const rect = `<rect x="${x}" y="0" width="${Math.max(0.12, ww - gap)}" height="${height}" fill="${fill}" data-exon="${num}"${r.best === num ? ` stroke="${C.fg}" stroke-width="1.2" vector-effect="non-scaling-stroke"` : ""}/>`;
    s += link ? `<a href="#/${encodeURIComponent(r.gene)}?e=${num}">${rect}</a>` : rect;
    x += ww;
  });
  return s + "</svg>";
}

export async function renderOverview(root) {
  const ov = await loadOverview();
  root.innerHTML = `
  <div class="ov-grid">
    <section class="panel">
      <div class="panel-h"><h2>Where is constraint concentrated in particular exons?</h2></div>
      <div class="panel-b" style="padding-top:6px">
        <div class="note" style="margin-bottom:6px">Each dot is a gene (${ov.rows.length.toLocaleString()}). Genes far below the diagonal look tolerant at the gene level but have a strongly constrained exon. Hover for the exon strip; click to open the gene at that exon. Genes with many exons have more chances of one low exon by chance.</div>
        <div id="ovScatter" class="ov-scatter"></div>
      </div>
    </section>
    <section class="panel">
      <div class="panel-h"><h2>Gene list</h2><span class="muted">one row per gene, exons coloured by missense O/E</span></div>
      <div class="panel-b">
        <textarea id="ovPanel" class="ov-input" rows="2" spellcheck="false" placeholder="Paste gene symbols (any separator)"></textarea>
        <div class="ov-tools"><span class="muted" id="ovMsg"></span><span class="spacer"></span>
          <label class="muted">Sort <select id="ovSort"><option value="input">as entered</option><option value="best">most constrained exon</option><option value="loeuf">gene LOEUF</option></select></label>
          <button class="btn" id="ovExample">Example</button></div>
        <div id="ovRows" class="ov-rows"></div>
      </div>
    </section>
  </div>`;
  const ta = root.querySelector("#ovPanel"), sortSel = root.querySelector("#ovSort");
  let saved = null; try { saved = localStorage.getItem("ec-panel"); } catch (e) {}
  ta.value = saved ?? EXAMPLE;
  sortSel.value = (() => { try { return localStorage.getItem("ec-panel-sort") || "input"; } catch (e) { return "input"; } })();
  let prev = null;
  onRegion = (genes) => { prev = ta.value; ta.value = genes.join(" "); sortSel.value = "best"; update(); };
  const scatter = drawScatter(root.querySelector("#ovScatter"), ov);
  const update = () => {
    const toks = [...new Set(ta.value.split(/[\s,;|]+/).map((t) => t.trim()).filter(Boolean))];
    const found = [], missing = [];
    for (const t of toks) { const gi = findGene(t); const r = gi && ov.by.get(gi.gene); if (r) found.push(r); else missing.push(t); }
    const uniq = [...new Map(found.map((r) => [r.gene, r])).values()];
    if (sortSel.value === "best") uniq.sort((a, b) => (a.bestUp ?? 9) - (b.bestUp ?? 9));
    if (sortSel.value === "loeuf") uniq.sort((a, b) => (a.loeuf ?? 9) - (b.loeuf ?? 9));
    const msg = root.querySelector("#ovMsg");
    msg.innerHTML = `${uniq.length} gene${uniq.length === 1 ? "" : "s"}${missing.length ? ` · not found: ${esc(missing.slice(0, 6).join(", "))}${missing.length > 6 ? "…" : ""}` : ""}${prev != null ? ` · <a href="javascript:void 0" id="ovRestore">restore previous list</a>` : ""}`;
    const rb = msg.querySelector("#ovRestore"); if (rb) rb.addEventListener("click", () => { ta.value = prev; prev = null; update(); });
    root.querySelector("#ovRows").innerHTML = uniq.length ? `<div class="ov-row ov-head"><span>Gene</span><span title="Gene-level missense O/E, upper 90% CI">misOEUF</span><span>Coding exons (width ∝ length; outlined = most constrained)</span><span title="Most constrained exon: missense O/E upper 90% CI">Best exon</span></div>`
      + uniq.map((r) => `<div class="ov-row"><a href="#/${encodeURIComponent(r.gene)}" class="ov-gene">${esc(r.gene)}</a><span class="num">${f2(r.misoeuf)}</span>${stripSVG(r)}<span class="num">${r.best != null ? `<a href="#/${encodeURIComponent(r.gene)}?e=${r.best}">ex ${r.best}</a> <span class="muted">${f2(r.bestUp)}</span>` : `<span class="faint">–</span>`}</span></div>`).join("")
      : `<div class="note">Paste gene symbols above.</div>`;
    root.querySelectorAll("#ovRows svg.strip rect").forEach((el) => {
      el.addEventListener("mousemove", (ev) => {
        const row = el.closest(".ov-row").querySelector(".ov-gene").textContent, r = ov.by.get(row), i = +el.dataset.exon - r.first, v = qVal(r.q[i]);
        showTip(ev, `<div class="t-h">${esc(row)} exon ${el.dataset.exon}</div>${tipRow("Missense O/E", v == null ? "low power / flagged" : `≈ ${v.toFixed(2)}`)}${tipRow("Length", `${r.w[i]} aa`)}`);
      });
      el.addEventListener("mouseleave", hideTip);
    });
    scatter.highlight(uniq.map((r) => r.gene));
    try { localStorage.setItem("ec-panel", ta.value); localStorage.setItem("ec-panel-sort", sortSel.value); } catch (e) {}
  };
  ta.addEventListener("input", update); sortSel.addEventListener("change", update);
  root.querySelector("#ovExample").addEventListener("click", () => { ta.value = EXAMPLE; update(); });
  update();
}

// --------------------------------------------------------------------------------------------------------------
let onRegion = null;
function drawScatter(el, ov) {
  const C = colors();
  const XMAX = 1.5, YMAX = 1.5;
  const all = ov.rows.filter((r) => r.misoeuf != null && r.bestUp != null);
  const pts = all.filter((r) => r.misoeuf <= XMAX && r.bestUp <= YMAX);
  const region = all.filter((r) => r.misoeuf > 0.8 && r.bestUp < 0.6).sort((a, b) => a.bestUp - b.bestUp);
  const canvas = document.createElement("canvas"), svg = d3.select(el).append("svg").attr("class", "ov-svg");
  el.prepend(canvas);
  let hl = new Set(), W, H, x, y, qt;
  const M = { l: 44, r: 12, t: 10, b: 38 };
  function draw() {
    W = el.clientWidth; H = Math.max(320, Math.min(520, Math.round(W * 0.78)));
    const dpr = window.devicePixelRatio || 1;
    canvas.width = W * dpr; canvas.height = H * dpr; canvas.style.width = `${W}px`; canvas.style.height = `${H}px`;
    svg.attr("width", W).attr("height", H);
    x = d3.scaleLinear().domain([0.2, XMAX]).range([M.l, W - M.r]).clamp(true);
    y = d3.scaleLinear().domain([0, YMAX]).range([H - M.b, M.t]).clamp(true);
    const ctx = canvas.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, H);
    // region: tolerant gene, constrained exon
    ctx.fillStyle = "rgba(178,24,43,0.05)";
    ctx.fillRect(x(0.8), y(0.6), x(XMAX) - x(0.8), y(0) - y(0.6));
    ctx.fillStyle = "rgba(90,96,108,0.28)";
    for (const r of pts) { ctx.beginPath(); ctx.arc(x(r.misoeuf), y(r.bestUp), 1.5, 0, 6.283); ctx.fill(); }
    // highlighted (panel) genes on top
    for (const r of pts) if (hl.has(r.gene)) {
      ctx.beginPath(); ctx.arc(x(r.misoeuf), y(r.bestUp), 4, 0, 6.283); ctx.fillStyle = C.accent; ctx.fill(); ctx.lineWidth = 1.5; ctx.strokeStyle = "#fff"; ctx.stroke();
    }
    qt = d3.quadtree().x((r) => x(r.misoeuf)).y((r) => y(r.bestUp)).addAll(pts);
    // axes and labels (SVG)
    svg.selectAll("*").remove();
    const ax = svg.append("g").attr("class", "axis");
    ax.append("g").attr("transform", `translate(0,${H - M.b})`).call(d3.axisBottom(x).ticks(6).tickSizeOuter(0));
    ax.append("g").attr("transform", `translate(${M.l},0)`).call(d3.axisLeft(y).ticks(7).tickSizeOuter(0));
    svg.append("line").attr("x1", x(0.2)).attr("y1", y(0.2)).attr("x2", x(YMAX)).attr("y2", y(YMAX)).attr("stroke", C.line2).attr("stroke-dasharray", "4,4");
    svg.append("text").attr("class", "ax-label").attr("x", (M.l + W - M.r) / 2).attr("y", H - 6).attr("text-anchor", "middle").text("Gene missense O/E (upper 90% CI)  →  more tolerant");
    svg.append("text").attr("class", "ax-label").attr("transform", `translate(12,${(M.t + H - M.b) / 2}) rotate(-90)`).attr("text-anchor", "middle").text("Most constrained exon, missense O/E (upper CI)");
    const lt = svg.append("text").attr("class", "ax-label region-link").attr("x", x(XMAX) - 6).attr("y", y(0.6) + 14).attr("text-anchor", "end").attr("fill", C["oe-0"]).style("cursor", "pointer")
      .style("paint-order", "stroke").attr("stroke", "#fff").attr("stroke-width", 3).attr("stroke-linejoin", "round");
    lt.append("tspan").attr("font-weight", 650).text(`${region.length} genes: tolerant overall, a constrained exon`);
    lt.append("tspan").attr("x", x(XMAX) - 6).attr("dy", 13).attr("text-decoration", "underline").text("show in panel ›");
    lt.on("click", () => onRegion && onRegion(region.map((r) => r.gene)));
    // labels for highlighted genes, only for small panels (a larger set would be an arbitrary, overlapping subset)
    const lab = hl.size <= 25 ? pts.filter((r) => hl.has(r.gene)) : [];
    svg.selectAll("text.hl").data(lab).join("text").attr("class", "hl").attr("x", (r) => x(r.misoeuf) + 6).attr("y", (r) => y(r.bestUp) + 3.5).attr("font-size", 10.5).attr("font-weight", 600).attr("fill", C.fg2).style("paint-order", "stroke").attr("stroke", "#fff").attr("stroke-width", 3).text((r) => r.gene);
    const hov = svg.append("circle").attr("r", 5).attr("fill", "none").attr("stroke", C.fg).attr("stroke-width", 1.5).style("display", "none");
    svg.append("rect").attr("x", M.l).attr("y", M.t).attr("width", W - M.l - M.r).attr("height", H - M.t - M.b).attr("fill", "transparent").style("cursor", "crosshair")
      .on("mousemove", (ev) => {
        const [mx, my] = d3.pointer(ev), r = qt.find(mx, my, 10);
        if (!r) { hov.style("display", "none"); hideTip(); return; }
        hov.style("display", null).attr("cx", x(r.misoeuf)).attr("cy", y(r.bestUp));
        showTip(ev, `<div class="t-h">${esc(r.gene)}</div>${tipRow("Gene misOEUF", f2(r.misoeuf))}${tipRow("LOEUF", f2(r.loeuf))}${tipRow(`Exon ${r.best} missense O/E`, `${f2(r.bestOe)} (up ${f2(r.bestUp)})`)}${tipRow("Constrained exons (up < 0.6)", `${r.nCon} of ${r.w.length}`)}<div style="width:260px;margin-top:6px">${stripSVG(r, { link: false })}</div>`);
        d3.select(ev.currentTarget).style("cursor", "pointer");
      })
      .on("mouseleave", () => { hov.style("display", "none"); hideTip(); })
      .on("click", (ev) => { const [mx, my] = d3.pointer(ev), r = qt.find(mx, my, 10); if (r) location.hash = `#/${encodeURIComponent(r.gene)}?e=${r.best}`; });
    lt.raise(); // above the hover/click overlay, otherwise the overlay swallows the link's clicks
  }
  draw();
  const ro = new ResizeObserver(() => { if (Math.abs(el.clientWidth - W) > 2) draw(); }); ro.observe(el);
  return { highlight: (genes) => { hl = new Set(genes); draw(); } };
}
