// Gene track: exons along the coding sequence, with lanes for missense / stop-gained / synonymous O/E, isoform
// usage, pext and ClinVar. Drag on the track to zoom, double-click to reset; click an exon to open its card.
import * as d3 from "https://cdn.jsdelivr.net/npm/d3@7/+esm";
import { colors, oeColor, oeTextColor, pextColor, showTip, hideTip, tipRow, f2, f0, esc, CV_CAT, cvSymbol, ci, tissueGroups } from "./util.js";

const ML = 112, MR = 12;
// height of one compared-tissue row for n rows (main.js uses it for the legend)
export const cmpRowH = (n) => Math.max(7, Math.min(24, Math.floor(240 / n)));

export function renderTrack(root, g, S, { onSelect, onState, onCmp }) {
  const TG = tissueGroups(S.meta);
  root.innerHTML = "";
  const C = colors();
  const wrap = document.createElement("div"); wrap.className = "track-wrap"; root.appendChild(wrap);
  const svg = d3.select(wrap).append("svg");
  let W = Math.max(320, wrap.clientWidth);

  // ---- base x: c. position -> [0, 1], proportional or one equal slot per exon ----------------------------
  function baseScale() {
    if (S.scale === "exon") {
      const dom = [g.exons[0].cs - 0.5], rng = [0];
      g.exons.forEach((e, i) => { dom.push(e.ce + 0.5); rng.push((i + 1) / g.n); });
      return d3.scaleLinear().domain(dom).range(rng).clamp(true);
    }
    return d3.scaleLinear().domain([0.5, g.cds_len + 0.5]).range([0, 1]).clamp(true);
  }
  let base = baseScale();
  const view = () => S.view || [0, 1];
  const X = (c) => ML + ((base(c) - view()[0]) / (view()[1] - view()[0])) * (W - ML - MR);
  const invBase = (px) => view()[0] + ((px - ML) / (W - ML - MR)) * (view()[1] - view()[0]);

  // ---- lanes ----------------------------------------------------------------------------------------------
  function lanes() {
    const L = [];
    L.push({ id: "axis", h: 22 });
    L.push({ id: "exons", h: 30, label: "Exons", strong: true });
    if (S.lanes.mis) L.push({ id: "mis", h: 66, label: "Missense O/E", key: "mis", color: C.mis, gene: g.gene_oe.mis?.[0], geneLabel: "gene" });
    if (S.lanes.stop) L.push({ id: "stop", h: 54, label: "Stop-gained O/E", key: "stop", color: C.stop, gene: g.gene_oe.lof?.[0], geneLabel: "gene pLoF" });
    if (S.lanes.syn) L.push({ id: "syn", h: 44, label: "Synonymous O/E", key: "syn", color: C.syn, gene: 1 });
    if (S.lanes.iso) L.push({ id: "iso", h: 16, label: "In isoforms" });
    if (S.lanes.pext) L.push({ id: "pext", h: S.cmp.length ? 22 : 16, label: "pext", sub: S.cmp.length ? (S.tissue >= 0 ? clip(S.meta.tissue_labels[S.tissue].replace(/\s*\(.*?\)/g, ""), 20) : "mean over tissues") : null });
    // tissues picked for comparison: one bar row each, in GTEx order so organ groups stay together; rows get
    // thinner as more are added (24 px for a few, down to 7 px for all 50), with a wider gap between organ groups
    if (S.lanes.pext && g.exons[0].pt && S.cmp.length) {
      const T = [...S.cmp].sort((a, b) => a - b), h = cmpRowH(T.length);
      T.forEach((t, k) => {
        const nx = T[k + 1], same = nx != null && TG.groupOf[t] && TG.groupOf[t] === TG.groupOf[nx];
        L.push({ id: `cmp${t}`, h, cmp: t, gap: nx == null ? 6 : same ? (h >= 12 ? 2 : 1) : (h >= 12 ? 5 : 3) });
      });
    }
    if (S.lanes.clinvar) L.push({ id: "clinvar", h: 74, label: "ClinVar" });
    let y = 0; for (const l of L) { l.y = y; y += l.h + (l.gap ?? (l.id === "axis" ? 2 : 6)); }
    return { L, H: y + 4 };
  }

  let hoverIdx = -1;
  function exonAtPx(px) {
    const c = base.invert(invBase(px));
    let best = -1, bd = Infinity;
    for (const e of g.exons) {
      if (c >= e.cs - 0.5 && c <= e.ce + 0.5) return e.i;
      const d = Math.min(Math.abs(X(e.cs) - px), Math.abs(X(e.ce) - px));
      if (d < bd) { bd = d; best = e.i; }
    }
    return bd < 4 ? best : -1;
  }

  function draw() {
    W = Math.max(320, wrap.clientWidth);
    const { L, H } = lanes();
    svg.attr("viewBox", `0 0 ${W} ${H}`).attr("height", H);
    svg.selectAll("*").remove();
    const defs = svg.append("defs");
    defs.append("clipPath").attr("id", "clip").append("rect").attr("x", ML).attr("y", 0).attr("width", W - ML - MR).attr("height", H);
    const hatch = defs.append("pattern").attr("id", "hatch").attr("width", 5).attr("height", 5).attr("patternUnits", "userSpaceOnUse").attr("patternTransform", "rotate(45)");
    hatch.append("rect").attr("width", 5).attr("height", 5).attr("fill", C.bg2);
    hatch.append("line").attr("x1", 0).attr("y1", 0).attr("x2", 0).attr("y2", 5).attr("stroke", C.line2).attr("stroke-width", 2);
    const nmdH = defs.append("pattern").attr("id", "nmdhatch").attr("width", 6).attr("height", 6).attr("patternUnits", "userSpaceOnUse").attr("patternTransform", "rotate(-45)");
    nmdH.append("line").attr("x1", 0).attr("y1", 0).attr("x2", 0).attr("y2", 6).attr("stroke", C.line).attr("stroke-width", 2.5);

    const lane = Object.fromEntries(L.map((l) => [l.id, l]));
    const top = L[1].y, bottom = H - 4;
    const bgG = svg.append("g");
    const body = svg.append("g").attr("clip-path", "url(#clip)");
    const vis = g.exons.filter((e) => X(e.ce + 0.5) >= ML - 1 && X(e.cs - 0.5) <= W - MR + 1);

    // NMD escape region
    if (g.nmd_from != null && g.nmd_from <= g.cds_len) {
      const x0 = X(Math.max(0.5, g.nmd_from - 0.5)), x1 = X(g.cds_len + 0.5);
      body.append("rect").attr("x", x0).attr("y", top).attr("width", Math.max(0, x1 - x0)).attr("height", bottom - top).attr("fill", "url(#nmdhatch)").attr("opacity", 0.9);
      svg.append("text").attr("x", Math.min(W - MR - 3, x1 - 3)).attr("y", bottom - 3).attr("text-anchor", "end")
        .attr("font-size", 10).attr("fill", C.muted).text("NMD escape").style("display", x1 < ML ? "none" : null)
        .on("mousemove", (ev) => showTip(ev, `<div class="t-h">NMD-escape region</div>Premature stops after c.${g.nmd_from - 1} (last exon, or the last 50 nt of the penultimate exon) are not predicted to trigger nonsense-mediated decay.`)).on("mouseleave", hideTip);
    }
    // selected + hover columns
    const colG = body.append("g");
    const selE = S.sel != null ? g.exons[S.sel] : null;
    if (selE) colG.append("rect").attr("class", "sel-col").attr("x", X(selE.cs - 0.5)).attr("y", top).attr("width", Math.max(2, X(selE.ce + 0.5) - X(selE.cs - 0.5))).attr("height", bottom - top);
    const hoverRect = colG.append("rect").attr("class", "hover-col").attr("y", top).attr("height", bottom - top).attr("width", 0);

    // lane labels
    for (const l of L) if (l.cmp != null) {
      // two lines when rows are tall; one line ("Brain · Cortex"), with the font shrinking to the row, otherwise
      const [a, b] = TG.short(l.cmp), fs = Math.max(8, Math.min(10.5, l.h + 1.5));
      const t = svg.append("text").attr("class", "lane-label cmp-label" + (l.cmp === S.tissue ? " strong" : "")).attr("x", 8).style("font-size", `${fs}px`)
        .on("mousemove", (ev) => showTip(ev, `<div class="t-h">${esc(S.meta.tissue_labels[l.cmp])}</div><span class="muted">Click to remove from the map</span>`))
        .on("mouseleave", hideTip).on("click", () => { hideTip(); onCmp(S.cmp.filter((x) => x !== l.cmp)); });
      if (l.h >= 20 && b) { t.attr("y", l.y + 10); t.append("tspan").text(clip(a, 19)); t.append("tspan").attr("x", 8).attr("dy", 11).text(clip(b, 19)); }
      else {
        // one line: the first row of an organ group reads "Brain · Amygdala", the rest just "Cortex", indented
        // under a thin bracket
        const prev = L[L.indexOf(l) - 1], cont = b && prev?.cmp != null && TG.groupOf[prev.cmp] === TG.groupOf[l.cmp];
        const x = cont ? 16 : 8, txt = cont ? b : b ? `${a} · ${b}` : a;
        t.attr("x", x).attr("y", l.y + l.h / 2 + fs * 0.36).text(clip(txt, Math.floor((ML - 6 - x) / (fs * 0.53))));
        if (cont) svg.append("line").attr("x1", 10.5).attr("x2", 10.5).attr("y1", prev.y + prev.h - 1).attr("y2", l.y + l.h / 2).attr("stroke", C.line2);
      }
    } else if (l.label) {
      const two = l.label.endsWith(" O/E");
      const t = svg.append("text").attr("class", "lane-label" + (l.strong ? " strong" : "")).attr("x", 8).attr("y", l.y + (two ? 12 : Math.min(l.h, 30) / 2 + 4));
      if (l.sub) { t.attr("y", l.y + 9); t.append("tspan").text(l.label); t.append("tspan").attr("x", 8).attr("dy", 11).attr("class", "faint").text(l.sub); }
      else if (two) { t.append("tspan").text(l.label.replace(" O/E", "")); t.append("tspan").attr("x", 8).attr("dy", 12).attr("class", "faint").text("O/E (90% CI)"); }
      else t.text(l.label);
    }

    // ---- axis (residues) ----
    {
      const l = lane.axis, ax = svg.append("g").attr("class", "axis");
      const c0 = base.invert(view()[0]), c1 = base.invert(view()[1]);
      if (S.scale === "coding") {
        const a0 = Math.max(1, Math.ceil(c0 / 3)), a1 = Math.min(g.prot_len, Math.floor(c1 / 3));
        const ticks = d3.ticks(a0, a1, Math.max(2, Math.floor((W - ML) / 90)));
        for (const t of ticks) {
          const x = X(3 * t - 1);
          ax.append("line").attr("x1", x).attr("x2", x).attr("y1", l.y + 14).attr("y2", l.y + 19);
          ax.append("text").attr("x", x).attr("y", l.y + 11).attr("text-anchor", "middle").text(t === ticks[0] ? `aa ${t}` : t);
        }
      } else ax.append("text").attr("x", ML).attr("y", l.y + 11).text("equal width per exon (not to scale)");
      ax.append("line").attr("x1", ML).attr("x2", W - MR).attr("y1", l.y + 19).attr("y2", l.y + 19);
    }

    // ---- exons ----
    {
      const l = lane.exons, gE = body.append("g");
      const val = (e) => (S.colorBy === "stop" ? e.stop?.oe : S.colorBy === "pext" ? tissueP(e) : e.mis?.oe);
      for (const e of vis) {
        const x0 = X(e.cs - 0.5), x1 = X(e.ce + 0.5), w = Math.max(1, x1 - x0 - (x1 - x0 > 4 ? 1.5 : 0));
        const v = val(e), fill = S.colorBy === "pext" ? pextColor(v) : oeColor(v);
        const grp = gE.append("g").attr("class", "exon" + (e.i === S.sel ? " sel" : ""));
        const lowp = S.colorBy !== "pext" && (S.colorBy === "stop" ? (e.stop?.e ?? 0) < 5 : e.low);
        grp.append("rect").attr("class", "box").attr("x", x0).attr("y", l.y + 3).attr("width", w).attr("height", l.h - 6).attr("rx", Math.min(3, w / 3))
          .attr("fill", lowp ? "url(#hatch)" : fill).attr("stroke", lowp ? fill : "none").attr("stroke-width", lowp ? 1.5 : 0);
        if (e.synout) grp.append("rect").attr("x", x0).attr("y", l.y + l.h - 5).attr("width", w).attr("height", 2.5).attr("fill", C.warn);
        const label = String(e.num);
        if (w > label.length * 6.2 + 4) grp.append("text").attr("x", x0 + w / 2).attr("y", l.y + l.h / 2 + 4).attr("text-anchor", "middle").attr("font-size", 10.5).attr("font-weight", 600)
          .attr("fill", lowp ? C.fg2 : S.colorBy === "pext" ? (v > 0.55 ? "#fff" : C.fg) : oeTextColor(v)).style("pointer-events", "none").text(label);
      }
      // alternative coding exons (not in MANE): triangles at the junction where they would sit
      if (S.lanes.iso) for (const a of g.alt || []) {
        const mid = (a[0] + a[1]) / 2, L_ = locateAlt(mid);
        if (L_ == null) continue;
        const x = X(L_);
        body.append("path").attr("d", `M${x},${l.y + 1}l4,-5h-8z`).attr("fill", C.accent).attr("opacity", 0.85)
          .on("mousemove", (ev) => showTip(ev, `<div class="t-h">Alternative coding exon (not in MANE)</div>${tipRow("Genomic", `${g.chrom}:${a[0].toLocaleString()}-${a[1].toLocaleString()}`)}${tipRow("Coding length", `${a[1] - a[0] + 1} nt`)}${tipRow("In isoforms", `${a[2]} (e.g. ${a[3]})`)}${a[4] ? tipRow("MANE Plus Clinical", "yes") : ""}<div class="muted" style="margin-top:4px">Constraint for exons outside MANE needs the all-transcript (Phase 2) run.</div>`))
          .on("mouseleave", hideTip);
      }
    }

    // ---- O/E lanes ----
    for (const id of ["mis", "stop", "syn"]) {
      const l = lane[id]; if (!l) continue;
      const ymax = 1.5, y = d3.scaleLinear().domain([0, ymax]).range([l.y + l.h, l.y + 2]).clamp(true);
      const gL = bgG;
      gL.append("rect").attr("x", ML).attr("y", l.y).attr("width", W - ML - MR).attr("height", l.h).attr("fill", C.bg2).attr("opacity", 0.6).attr("rx", 3);
      for (const t of [0.5, 1]) gL.append("line").attr("x1", ML).attr("x2", W - MR).attr("y1", y(t)).attr("y2", y(t)).attr("stroke", t === 1 ? C.line2 : C.line).attr("stroke-dasharray", t === 1 ? null : "2,3");
      svg.append("text").attr("class", "lane-label").attr("x", ML - 4).attr("y", y(1) + 3).attr("text-anchor", "end").text("1");
      svg.append("text").attr("class", "lane-label").attr("x", ML - 4).attr("y", y(0) - 1).attr("text-anchor", "end").text("0");
      const b = body.append("g");
      if (l.gene != null && isFinite(l.gene)) {
        b.append("line").attr("x1", ML).attr("x2", W - MR).attr("y1", y(l.gene)).attr("y2", y(l.gene)).attr("stroke", l.color).attr("stroke-dasharray", "5,3").attr("opacity", 0.7);
      }
      for (const e of vis) {
        const v = e[l.key]; if (!v || v.oe == null) continue;
        const x0 = X(e.cs - 0.5) + 0.5, x1 = X(e.ce + 0.5) - 0.5, w = Math.max(1.5, x1 - x0);
        const weak = id === "stop" ? v.e < 5 : v.e < 10;
        b.append("rect").attr("x", x0).attr("y", y(Math.min(ymax, v.up))).attr("width", w).attr("height", Math.max(1, y(v.lo) - y(Math.min(ymax, v.up)))).attr("fill", l.color).attr("opacity", weak ? 0.1 : 0.22);
        b.append("line").attr("x1", x0).attr("x2", x0 + w).attr("y1", y(v.oe)).attr("y2", y(v.oe)).attr("stroke", l.color).attr("stroke-width", 2).attr("opacity", weak ? 0.45 : 1);
        if (v.oe > ymax) b.append("path").attr("d", `M${x0 + w / 2},${l.y + 1}l3,5h-6z`).attr("fill", l.color);
      }
    }

    // ---- isoforms lane: fraction of protein-coding isoforms containing the exon ----
    if (lane.iso) {
      const l = lane.iso, b = body.append("g");
      for (const e of vis) {
        const frac = e.ntx ? 1 - e.skipN / e.ntx : 1;
        const x0 = X(e.cs - 0.5), w = Math.max(1, X(e.ce + 0.5) - x0 - 1);
        b.append("rect").attr("x", x0).attr("y", l.y + 3).attr("width", w).attr("height", l.h - 6).attr("rx", 2)
          .attr("fill", e.skipN === 0 ? C.line2 : C.accent).attr("opacity", e.skipN === 0 ? 0.6 : 0.25 + 0.75 * (1 - frac));
      }
    }
    // ---- pext ----
    if (lane.pext) {
      const l = lane.pext, b = body.append("g");
      for (const e of vis) {
        const x0 = X(e.cs - 0.5), w = Math.max(1, X(e.ce + 0.5) - x0 - 1);
        b.append("rect").attr("x", x0).attr("y", l.y + 2).attr("width", w).attr("height", l.h - 4).attr("rx", 2).attr("fill", pextColor(tissueP(e)));
      }
    }
    for (const l of L) if (l.cmp != null) {
      // rows of 12 px or more: bar height = pext (colour too); thinner rows: full-height cells, colour only
      const bars = l.h >= 12, y = d3.scaleLinear().domain([0, 1]).range([l.y + l.h, l.y + 1]).clamp(true);
      bgG.append("rect").attr("x", ML).attr("y", l.y).attr("width", W - ML - MR).attr("height", l.h).attr("fill", C.bg2).attr("opacity", 0.6).attr("rx", Math.min(3, l.h / 3));
      if (l.h >= 14) bgG.append("line").attr("x1", ML).attr("x2", W - MR).attr("y1", y(0.1)).attr("y2", y(0.1)).attr("stroke", C.line2).attr("stroke-dasharray", "2,3");
      const b = body.append("g");
      for (const e of vis) {
        const v = e.pt?.[l.cmp]; if (v == null) continue;
        const x0 = X(e.cs - 0.5) + 0.5, w = Math.max(1, X(e.ce + 0.5) - x0 - 1);
        if (bars) b.append("rect").attr("x", x0).attr("y", y(v / 100)).attr("width", w).attr("height", Math.max(1, y(0) - y(v / 100))).attr("fill", pextColor(Math.max(0.25, v / 100)));
        else b.append("rect").attr("x", x0).attr("y", l.y).attr("width", w).attr("height", l.h).attr("fill", pextColor(v / 100));
      }
    }
    // ---- ClinVar ----
    let cvNodes = [];
    if (lane.clinvar) {
      const l = lane.clinvar, mid = l.y + l.h / 2, b = body.append("g");
      svg.append("text").attr("class", "lane-label").attr("x", ML - 4).attr("y", l.y + 12).attr("text-anchor", "end").attr("fill", C.plp).text("P/LP");
      svg.append("text").attr("class", "lane-label").attr("x", ML - 4).attr("y", l.y + l.h - 4).attr("text-anchor", "end").text("B/LB");
      b.append("line").attr("x1", ML).attr("x2", W - MR).attr("y1", mid).attr("y2", mid).attr("stroke", C.line2);
      // stack by pixel bin
      const bins = new Map();
      const recs = g.cv.filter((r) => r.x != null && S.cvShow[CV_CAT[r.cat]?.group || "other"]);
      for (const r of recs) {
        const px = X(r.x); if (px < ML - 2 || px > W - MR + 2) continue;
        const key = `${r.sig}:${Math.round(px / 4)}`; const n = bins.get(key) || 0; bins.set(key, n + 1);
        const up = r.sig === "P", step = 6.2, maxN = Math.floor((l.h / 2 - 6) / step);
        if (n > maxN) continue;
        const yy = up ? mid - 6 - n * step : mid + 6 + n * step;
        cvNodes.push({ r, px, yy });
      }
      b.selectAll("path.cv").data(cvNodes).join("path").attr("class", "cv")
        .attr("transform", (d) => `translate(${d.px},${d.yy})`)
        .attr("d", (d) => cvSymbol(CV_CAT[d.r.cat]?.group || "other", cvNodes.length > 1500 ? 14 : cvNodes.length > 500 ? 20 : 28))
        .attr("fill", (d) => (d.r.sig === "P" ? C.plp : C.blb)).attr("fill-opacity", (d) => (d.r.stars >= 2 ? 0.95 : 0.6))
        .attr("stroke", C.panel).attr("stroke-width", 0.8);
    }

    // ---- brush (zoom) + hover/click overlay ----
    const overlay = svg.append("rect").attr("x", ML).attr("y", top).attr("width", W - ML - MR).attr("height", bottom - top).attr("fill", "transparent").style("cursor", "crosshair");
    let drag = null;
    const brushRect = svg.append("rect").attr("class", "brush-sel").attr("y", top).attr("height", bottom - top).attr("fill", C.accent).attr("fill-opacity", 0.1).attr("stroke", C.accent).attr("width", 0).style("pointer-events", "none");
    overlay.on("pointerdown", (ev) => { const [px] = d3.pointer(ev); drag = { x0: px, x1: px }; overlay.node().setPointerCapture(ev.pointerId); })
      .on("pointermove", (ev) => {
        const [px, py] = d3.pointer(ev);
        if (drag) { drag.x1 = px; brushRect.attr("x", Math.min(drag.x0, drag.x1)).attr("width", Math.abs(drag.x1 - drag.x0)); hideTip(); return; }
        // ClinVar hit-test first
        if (lane.clinvar && py >= lane.clinvar.y && py <= lane.clinvar.y + lane.clinvar.h) {
          let best = null, bd = 49;
          for (const n of cvNodes) { const d = (n.px - px) ** 2 + (n.yy - py) ** 2; if (d < bd) { bd = d; best = n; } }
          if (best) { hoverRect.attr("width", 0); showTip(ev, cvTip(best.r)); overlay.style("cursor", "pointer"); return; }
        }
        overlay.style("cursor", "crosshair");
        const i = exonAtPx(px);
        if (i !== hoverIdx) { hoverIdx = i; }
        if (i < 0) { hoverRect.attr("width", 0); hideTip(); return; }
        const e = g.exons[i];
        hoverRect.attr("x", X(e.cs - 0.5)).attr("width", Math.max(2, X(e.ce + 0.5) - X(e.cs - 0.5)));
        let tlane = null; for (const l of L) if (py >= l.y && py <= l.y + l.h) tlane = l;
        showTip(ev, exonTip(e, tlane, py));
      })
      .on("pointerleave", () => { hoverRect.attr("width", 0); hideTip(); })
      .on("pointerup", (ev) => {
        const [px, py] = d3.pointer(ev);
        if (drag && Math.abs(drag.x1 - drag.x0) > 6) {
          const a = invBase(Math.min(drag.x0, drag.x1)), b = invBase(Math.max(drag.x0, drag.x1));
          S.view = [Math.max(0, a), Math.min(1, b)]; drag = null; brushRect.attr("width", 0); onState(); draw(); return;
        }
        drag = null; brushRect.attr("width", 0);
        if (lane.clinvar && py >= lane.clinvar.y && py <= lane.clinvar.y + lane.clinvar.h) {
          let best = null, bd = 49;
          for (const n of cvNodes) { const d = (n.px - px) ** 2 + (n.yy - py) ** 2; if (d < bd) { bd = d; best = n; } }
          if (best) { window.open(`https://www.ncbi.nlm.nih.gov/clinvar/variation/${best.r.vid}/`, "_blank", "noopener"); return; }
        }
        const i = exonAtPx(px); if (i >= 0) onSelect(i);
      })
      .on("dblclick", () => { S.view = null; onState(); draw(); });
  }

  function tissueP(e) { return S.tissue >= 0 && e.pt ? (e.pt[S.tissue] == null ? null : e.pt[S.tissue] / 100) : e.pext; }
  function clip(x, n) { return x.length > n ? x.slice(0, n - 1) + "…" : x; }
  function locateAlt(gpos) {
    // c. coordinate of the junction nearest an alternative exon (it sits in a MANE intron)
    let best = null;
    for (let i = 0; i < g.n - 1; i++) {
      const a = g.exons[i], b = g.exons[i + 1];
      const lo = Math.min(a.ge, b.ge, a.gs, b.gs), hi = Math.max(a.ge, b.ge, a.gs, b.gs);
      if (gpos > lo && gpos < hi) { best = a.ce + 0.5; break; }
    }
    return best;
  }
  function exonTip(e, l, py) {
    const laneId = l?.id, tn = S.tissue >= 0 ? S.meta.tissue_labels[S.tissue] : "mean";
    let s = `<div class="t-h">Exon ${e.num} <span class="muted">· coding ${e.rank + 1}/${g.n} · c.${e.cs}–${e.ce} · ${e.len} nt</span></div>`;
    s += tipRow("Missense O/E", ci(e.mis)) + tipRow("Stop-gained O/E", ci(e.stop));
    if (laneId === "syn") s += tipRow("Synonymous O/E", ci(e.syn));
    s += tipRow(`pext (${esc(tn)})`, f2(tissueP(e)));
    const pt = (t) => (e.pt?.[t] == null ? null : e.pt[t] / 100);
    // compared tissues: all of them when there are a few, otherwise just the row under the cursor
    const T = S.cmp.length <= 6 ? [...S.cmp].sort((a, b) => a - b) : l?.cmp != null ? [l.cmp] : [];
    for (const t of T) if (t !== S.tissue) s += tipRow(`pext (${esc(S.meta.tissue_labels[t])})`, l?.cmp === t ? `<b>${f2(pt(t))}</b>` : f2(pt(t)));
    s += tipRow("Frame if skipped", e.pos === "internal" ? (e.len % 3 ? "frameshift" : "in-frame") : e.pos === "first" ? "first coding exon" : e.pos === "last" ? "last coding exon" : "single exon");
    s += tipRow("Isoforms skipping", `${e.skipN} of ${e.ntx}`);
    const plp = e.cv.filter((r) => r.sig === "P").length + e.cvSplice.filter((r) => r.sig === "P").length;
    if (plp) s += tipRow("ClinVar P/LP", plp);
    if (e.low) s += `<div class="muted" style="margin-top:3px">Low power (expected missense &lt; 10)</div>`;
    if (e.synout) s += `<div style="color:var(--warn);margin-top:3px">Synonymous outlier (${e.synout}): likely data artefact</div>`;
    return s;
  }
  function cvTip(r) {
    const cat = CV_CAT[r.cat]?.label || r.cat;
    return `<div class="t-h">${r.sig === "P" ? '<span style="color:var(--plp)">Pathogenic / likely pathogenic</span>' : '<span style="color:var(--blb)">Benign / likely benign</span>'}</div>
      <div class="mono">${esc(r.label)}</div>${tipRow("Type", cat)}${tipRow("Review", "★".repeat(r.stars) + "☆".repeat(4 - r.stars))}${tipRow("Position", `${g.chrom}:${r.pos.toLocaleString()}`)}
      <div class="muted" style="margin-top:3px">Click to open in ClinVar</div>`;
  }

  draw();
  const ro = new ResizeObserver(() => { if (Math.abs(wrap.clientWidth - W) > 2) draw(); });
  ro.observe(wrap);
  return { redraw: () => { base = baseScale(); draw(); }, destroy: () => ro.disconnect() };
}
