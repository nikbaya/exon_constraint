// App: routing (#/GENE?e=7&v=c.375+1G>A), state, page rendering.
import { loadMeta, loadIndex, findGene, loadGene } from "./model.js";
import { initSearch, parseQuery, hrefFor, resolveVariant } from "./search.js";
import { renderTrack, cmpRowH } from "./track.js";
import { renderCard } from "./card.js";
import { renderTable } from "./table.js";
import { renderOverview } from "./overview.js";
import { $, esc, f2, toast, CV_GROUPS, cvSymbol, colors, hideTip, tissueGroups } from "./util.js";

const app = $("#app");
const saved = (() => { try { return JSON.parse(localStorage.getItem("ec-state") || "{}"); } catch (e) { return {}; } })();
const S = {
  meta: null, tissue: saved.tissue ?? -1, colorBy: saved.colorBy || "mis", scale: saved.scale || "coding",
  lanes: { mis: true, stop: true, syn: !!saved.lanes?.syn, iso: true, pext: true, clinvar: true },
  cvShow: { mis: true, lof: true, splice: true, inframe: true, other: true },
  sel: null, view: null, sort: null, open: saved.open || {},
  cmp: Array.isArray(saved.cmp) ? saved.cmp.filter(Number.isInteger) : [],   // tissues compared on the map (GTEx order)
};
const persist = () => { try { localStorage.setItem("ec-state", JSON.stringify({ tissue: S.tissue, colorBy: S.colorBy, scale: S.scale, lanes: S.lanes, open: S.open, cmp: S.cmp })); } catch (e) {} };
let cur = null;   // { g, track, variant }

async function init() {
  S.meta = await loadMeta();
  S.cmp = S.cmp.filter((t) => t < S.meta.tissues.length);
  if (!S.cmp.length && saved.lanes?.tissues) S.cmp = S.meta.tissues.map((_, i) => i);   // old "All tissues" heatmap
  await loadIndex();
  const sel = $("#tissue");
  sel.innerHTML = `<option value="-1">Mean over tissues</option>` + S.meta.tissue_labels.map((t, i) => `<option value="${i}">${esc(t)}</option>`).join("");
  sel.value = String(S.tissue);
  sel.addEventListener("change", () => { S.tissue = +sel.value; persist(); if (cur) renderGenePanels(true); });
  initSearch($("#q"), $("#suggest"), (href) => { if (href) location.hash = href; });
  document.addEventListener("keydown", (ev) => {
    if (ev.target.matches("input, select, textarea")) return;
    if (ev.key === "/") { ev.preventDefault(); $("#q").focus(); $("#q").select(); }
    if (!cur) return;
    if (ev.key === "ArrowRight" || ev.key === "j") selectExon(Math.min(cur.g.n - 1, (S.sel ?? -1) + 1));
    if (ev.key === "ArrowLeft" || ev.key === "k") selectExon(Math.max(0, (S.sel ?? 1) - 1));
    if (ev.key === "Escape" && S.view) { S.view = null; cur.track.redraw(); }
  });
  // dropdowns (<details class="dd">) close on an outside click
  document.addEventListener("pointerdown", (ev) => document.querySelectorAll("details.dd[open]").forEach((d) => { if (!d.contains(ev.target)) d.open = false; }));
  window.addEventListener("hashchange", route);
  window.addEventListener("pagehide", persist);
  route();
}

function parseHash() {
  const h = location.hash.replace(/^#\/?/, "");
  const [path, qs] = h.split("?");
  return { path: decodeURIComponent(path || ""), params: new URLSearchParams(qs || "") };
}

async function route() {
  hideTip();                       // the hovered element may be torn down before it gets a mouseleave
  const { path, params } = parseHash();
  if (!path) return landing();
  if (path === "about") return about();
  const gi = findGene(path);
  if (!gi) { app.innerHTML = `<div class="panel empty">No exon constraint for “${esc(path)}”. Try a gene symbol, e.g. <a href="#/SCN2A">SCN2A</a>.</div>`; return; }
  const sameGene = cur && cur.g.gene_id === gi.gene_id;
  if (!sameGene) {
    app.innerHTML = `<div class="skeleton"></div>`;
    document.title = `${gi.gene} · Exon constraint`;
    const g = await loadGene(gi.gene_id);
    cur = { g, track: null, variant: null };
    S.view = null; S.sort = null;
  }
  const g = cur.g;
  // compared tissues: a shared link (t=Brain_Cortex.WholeBlood, or t=all) wins over this browser's saved choice
  if (params.has("t")) { S.cmp = parseCmp(params.get("t")); persist(); } else syncCmpURL();
  // variant
  const v = params.get("v");
  cur.variant = v ? { raw: v, ...resolveVariant(g, v) } : null;
  // selected exon: explicit e=, else the variant's exon, else the most constrained powered exon
  let sel = null;
  const e = params.get("e");
  if (e && g.byNum.has(+e)) sel = g.byNum.get(+e).i;
  else if (e) toast(`Exon ${e} is not a coding exon of ${g.gene}`);
  if (sel == null && cur.variant && !cur.variant.error && cur.variant.loc?.exon) sel = cur.variant.loc.exon.i;
  if (sel == null) sel = sameGene && S.sel != null ? S.sel : defaultExon(g);
  S.sel = sel;
  if (!sameGene) renderGenePage(); else renderGenePanels(false);
  $("#q").value = "";
}

// t= URL parameter <-> S.cmp ("." separates GTEx keys; it is not escaped by URLSearchParams, unlike ",")
function parseCmp(t) {
  if (t === "all") return S.meta.tissues.map((_, i) => i);
  return [...new Set(t.split(".").map((k) => S.meta.tissues.indexOf(k)).filter((i) => i >= 0))].sort((a, b) => a - b);
}
function syncCmpURL() {
  const { path, params } = parseHash();
  if (!path || path === "about") return;
  const t = S.cmp.length === S.meta.tissues.length ? "all" : S.cmp.map((i) => S.meta.tissues[i]).join(".");
  if ((params.get("t") || "") === t) return;
  if (t) params.set("t", t); else params.delete("t");
  history.replaceState(null, "", `#/${encodeURIComponent(path)}${`${params}` ? `?${params}` : ""}`);
}
function setCmp(list) {
  S.cmp = [...new Set(list)].sort((a, b) => a - b);
  persist(); syncCmpURL();
  if (!cur) return;
  cur.track.redraw(); cur.picker?.draw(); renderLegend();
  const card = $("#card"), top = card.scrollTop;   // keep the card where it was (the click may come from it)
  renderCard(card, cur.g, S, { onSelect: selectExon, onCmp: setCmp });
  card.scrollTop = top;
}

function defaultExon(g) {
  const p = g.exons.filter((x) => x.mis?.oe != null && !x.low && !x.synout);
  return p.length ? p.reduce((a, b) => (b.mis.up < a.mis.up ? b : a)).i : 0;
}

function selectExon(i, opts = {}) {
  const { path, params } = parseHash();
  params.set("e", cur.g.exons[i].num);
  history.replaceState(null, "", `#/${encodeURIComponent(path)}?${params}`);
  S.sel = i; S.scrollTable = !opts.fromTable;   // a row the user just clicked is already in view
  renderGenePanels(false);
}

// ---------------------------------------------------------------------------------------------------------------
function renderGenePage() {
  const g = cur.g;
  const go = g.gene_oe;
  const links = [
    ["gnomAD", `https://gnomad.broadinstitute.org/gene/${g.gene_id}?dataset=gnomad_r4`],
    ["ClinVar", `https://www.ncbi.nlm.nih.gov/clinvar/?term=${g.gene}%5Bgene%5D`],
    ["ClinGen", `https://search.clinicalgenome.org/kb/genes?search=${g.gene}`],
    ["OMIM", `https://www.omim.org/search?search=${g.gene}`],
    ["GTEx", `https://gtexportal.org/home/gene/${g.gene}`],
    ["Ensembl", `https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${g.transcript}`],
  ];
  if (g.vis) links.push(["Interface constraint", `https://nikbaya.github.io/interface_constraint_visualiser/#/${g.vis}`]);
  app.innerHTML = `
    <section class="panel gene-head">
      <div class="gene-title"><h1>${esc(g.gene)}</h1><span class="gname">${esc(g.name || "")}</span></div>
      <div class="tx-line"><span class="mono">${esc(g.tx_version)}</span>${g.refseq ? `<span class="mono">${esc(g.refseq)}</span>` : ""}<span class="chip">${g.mane ? "MANE Select" : "Canonical"}</span>
        <span class="muted">${g.chrom}${g.strand === "+" ? " (+)" : " (−)"} · ${g.tx_exons.length} exons, ${g.n} coding · ${g.prot_len} aa</span></div>
      <div class="metrics">
        <div class="metric" title="Gene-level missense O/E and 90% CI (gnomAD v4.1)"><span class="k">Missense O/E</span><span class="v">${f2(go.mis?.[0])} <small>${f2(go.mis?.[1])}–${f2(go.mis?.[2])}</small></span></div>
        <div class="metric" title="Gene-level pLoF O/E and 90% CI; upper bound = LOEUF"><span class="k">pLoF O/E · LOEUF</span><span class="v">${f2(go.lof?.[0])} <small>LOEUF ${f2(go.lof?.[2])}</small></span></div>
        <div class="metric"><span class="k">pLI</span><span class="v">${f2(go.pLI)}</span></div>
      </div>
      <span class="spacer"></span>
      <div class="links">${links.map(([k, u]) => `<a href="${u}" target="_blank" rel="noopener">${k}</a>`).join("")}</div>
    </section>
    <div id="vbanner"></div>
    <div class="gene-grid" style="margin-top:12px">
      <div class="left">
        <section class="panel" id="trackPanel">
          <div class="panel-h track-tools">
            <h2>Exon map</h2>
            <span class="seg" data-seg="colorBy" title="Exon colour">${[["mis", "Missense O/E"], ["stop", "Stop O/E"], ["pext", "pext"]].map(([k, l]) => `<button data-v="${k}" aria-pressed="${S.colorBy === k}">${l}</button>`).join("")}</span>
            <span class="seg" data-seg="scale">${[["coding", "To scale"], ["exon", "Equal exons"]].map(([k, l]) => `<button data-v="${k}" aria-pressed="${S.scale === k}">${l}</button>`).join("")}</span>
            <span class="spacer"></span>
            ${g.exons[0].pt ? `<details class="dd" id="cmpPick"><summary class="btn" title="Show pext for chosen tissues as rows under the exon map"></summary><div class="dd-menu"></div></details>` : ""}
            ${[["syn", "Synonymous"]].map(([k, l]) => `<label class="toggle"><input type="checkbox" data-lane="${k}" ${S.lanes[k] ? "checked" : ""}>${l}</label>`).join("")}
            <button class="btn" data-act="reset" style="padding:2px 8px" hidden>Reset zoom</button>
          </div>
          <div id="track"></div>
          <div class="legend" id="legend"></div>
        </section>
        <div id="table"></div>
      </div>
      <aside class="right" id="card"></aside>
    </div>`;
  const tp = $("#trackPanel");
  tp.querySelectorAll("[data-seg]").forEach((seg) => seg.querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
    S[seg.dataset.seg] = b.dataset.v; if (seg.dataset.seg === "scale") S.view = null; persist();
    seg.querySelectorAll("button").forEach((x) => x.setAttribute("aria-pressed", x === b)); cur.track.redraw(); renderLegend();
  })));
  tp.querySelectorAll("[data-lane]").forEach((cb) => cb.addEventListener("change", () => { S.lanes[cb.dataset.lane] = cb.checked; persist(); cur.track.redraw(); renderLegend(); }));
  cur.picker = initCmpPicker(tp.querySelector("#cmpPick"));
  const resetBtn = tp.querySelector("[data-act=reset]");
  const syncReset = () => { resetBtn.hidden = !S.view; };
  resetBtn.addEventListener("click", () => { S.view = null; cur.track.redraw(); syncReset(); });
  if (cur.track) cur.track.destroy();
  cur.track = renderTrack($("#track"), g, S, { onSelect: selectExon, onState: syncReset, onCmp: setCmp });
  renderLegend();
  renderGenePanels(false, true);
}

// "Compare tissues" dropdown: search, presets, organ groups (tri-state) and single tissues. Each ticked tissue gets
// a pext row on the map.
function initCmpPicker(dd) {
  if (!dd) return null;
  const TG = tissueGroups(S.meta), sum = dd.querySelector("summary"), menu = dd.querySelector(".dd-menu");
  menu.innerHTML = `<div class="dd-h"><input type="search" class="dd-q" placeholder="Filter tissues" aria-label="Filter tissues" spellcheck="false"><button class="linkish" data-act="clear">Clear</button></div>
    <div class="dd-presets">${TG.presets.map((p, k) => `<button class="pchip" data-p="${k}" title="${esc(p.title)}">${esc(p.name)}</button>`).join("")}</div>
    <div class="dd-list"></div><div class="dd-f muted"></div>`;
  const q = menu.querySelector(".dd-q"), list = menu.querySelector(".dd-list"), foot = menu.querySelector(".dd-f");
  const has = (i) => S.cmp.includes(i), all = (m) => m.length && m.every(has);
  const toggle = (m) => setCmp(all(m) ? S.cmp.filter((i) => !m.includes(i)) : [...S.cmp, ...m]);
  let shown = [];
  const box = (on, part) => `<input type="checkbox" ${on ? "checked" : ""} ${part ? 'data-part="1"' : ""} tabindex="-1">`;
  function draw() {
    sum.innerHTML = `Compare tissues${S.cmp.length ? ` <b>${S.cmp.length}</b>` : ""} <span class="faint">▾</span>`;
    menu.querySelector("[data-act=clear]").disabled = !S.cmp.length;
    menu.querySelectorAll(".pchip").forEach((b) => b.setAttribute("aria-pressed", all(TG.presets[+b.dataset.p].members)));
    const f = q.value.trim().toLowerCase(), hit = (i) => !f || S.meta.tissue_labels[i].toLowerCase().includes(f) || S.meta.tissues[i].toLowerCase().includes(f);
    shown = []; let html = "";
    for (const gr of TG.groups) {
      const gHit = f && gr.name && gr.name.toLowerCase().includes(f), m = gr.members.filter((i) => gHit || hit(i));
      if (!m.length) continue;
      shown.push(...m);
      if (gr.name) {
        const n = gr.members.filter(has).length;
        html += `<label class="grp" data-g="${gr.key}">${box(n === gr.members.length, n > 0 && n < gr.members.length)}<b>${esc(gr.name)}</b><span class="faint">${n ? `${n}/` : ""}${gr.members.length}</span></label>`;
      }
      for (const i of m) html += `<label class="${gr.name ? "sub" : ""}" data-t="${i}">${box(has(i))}${esc(gr.name ? TG.short(i)[1] || S.meta.tissue_labels[i] : S.meta.tissue_labels[i])}</label>`;
    }
    list.innerHTML = html || `<div class="muted" style="padding:6px 10px">No tissue matches “${esc(q.value)}”</div>`;
    list.querySelectorAll("[data-part]").forEach((c) => (c.indeterminate = true));
    foot.innerHTML = f && shown.length ? `<button class="linkish" data-act="shown">${all(shown) ? "Remove" : "Add"} the ${shown.length} shown</button> <span class="faint">(Enter)</span>` : "Rows get thinner as you add tissues. Click a row label on the map to remove it.";
  }
  // labels wrap checkboxes: handle the click on the label and stop the native toggle, so state lives in S.cmp only
  list.addEventListener("click", (ev) => {
    const el = ev.target.closest("label"); if (!el) return;
    ev.preventDefault();
    if (el.dataset.g) toggle(TG.groups.find((gr) => gr.key === el.dataset.g).members);
    else { const i = +el.dataset.t; setCmp(has(i) ? S.cmp.filter((x) => x !== i) : [...S.cmp, i]); }
  });
  menu.addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    if (b.dataset.p) toggle(TG.presets[+b.dataset.p].members);
    if (b.dataset.act === "clear") setCmp([]);
    if (b.dataset.act === "shown") toggle(shown);
  });
  q.addEventListener("input", draw);
  q.addEventListener("keydown", (ev) => { if (ev.key === "Enter" && q.value.trim() && shown.length) { ev.preventDefault(); toggle(shown); } });
  dd.addEventListener("toggle", () => { if (dd.open) { q.value = ""; draw(); q.focus(); } });
  dd.addEventListener("keydown", (ev) => { if (ev.key === "Escape") { dd.open = false; sum.focus(); } });
  draw();
  return { draw };
}

function renderGenePanels(full, skipTrack) {
  const g = cur.g;
  if (full) { renderGenePage(); return; }
  if (!skipTrack) cur.track.redraw();
  renderBanner();
  renderCard($("#card"), g, S, { onSelect: selectExon, onCmp: setCmp });
  renderTable($("#table"), g, S, { onSelect: selectExon });
}

function renderLegend() {
  const C = colors();
  const shapes = CV_GROUPS.filter(([k]) => k !== "other").map(([k, l]) => `<span class="item"><svg width="11" height="11" viewBox="-6 -6 12 12"><path d="${cvSymbol(k, 50)}" fill="${C.muted}"/></svg>${l}</span>`).join("");
  $("#legend").innerHTML = `
    ${S.colorBy === "pext" ? `<span class="item">pext 0 <span class="pext-grad"></span> 1</span>` : `<span class="item">O/E 0 <span class="oe-grad"></span> 1.5</span>`}
    ${S.cmp.length && S.colorBy !== "pext" ? `<span class="item">pext 0 <span class="pext-grad"></span> 1</span>` : ""}
    ${S.cmp.length && cmpRowH(S.cmp.length) >= 14 ? `<span class="item"><svg width="14" height="8"><line x1="0" x2="14" y1="4" y2="4" stroke="${C.line2}" stroke-dasharray="2,3"/></svg>pext 0.1</span>` : ""}
    <span class="item"><span class="swatch" style="background:repeating-linear-gradient(45deg,${C.bg2},${C.bg2} 2px,${C.line2} 2px,${C.line2} 4px)"></span>low power</span>
    <span class="item"><span class="swatch" style="background:repeating-linear-gradient(-45deg,transparent,transparent 2px,${C.line2} 2px,${C.line2} 4px)"></span>NMD escape</span>
    <span class="item"><svg width="10" height="8"><path d="M5,8l4,-7h-8z" fill="${C.accent}"/></svg>exon not in MANE</span>
    <span class="item">ClinVar: <span style="color:${C.plp}">P/LP above</span>, <span style="color:${C.blb}">B/LB below</span></span>${shapes}
    <span class="spacer"></span><span class="zoom-note">Drag to zoom, double-click to reset</span>`;
}

// ---------------------------------------------------------------------------------------------------------------
function variantLinks(v, g) {
  const L = [];
  if (v.pos && v.ref && v.alt) {
    const id = `${g.chrom.replace("chr", "")}-${v.pos}-${v.ref}-${v.alt}`;
    L.push(["SpliceAI-lookup", `https://spliceailookup.broadinstitute.org/#variant=${g.chrom}-${v.pos}-${v.ref}-${v.alt}&hg=38&distance=500&mask=0&precomputed=0`]);
    L.push(["gnomAD", `https://gnomad.broadinstitute.org/variant/${id}?dataset=gnomad_r4`]);
  } else if (v.pos) L.push(["SpliceAI-lookup", `https://spliceailookup.broadinstitute.org/`]);
  if (v.pos) {
    if (!(v.ref && v.alt)) L.push(["gnomAD", `https://gnomad.broadinstitute.org/region/${g.chrom.replace("chr", "")}-${v.pos - 30}-${v.pos + 30}?dataset=gnomad_r4`]);
    L.push(["UCSC", `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${g.chrom}:${v.pos - 60}-${v.pos + 60}`]);
    L.push(["ClinVar", `https://www.ncbi.nlm.nih.gov/clinvar/?term=${g.chrom.replace("chr", "")}%5Bchr%5D+AND+${v.pos}%5Bchrpos38%5D`]);
  }
  return L;
}
const comp1 = (s) => s.split("").map((c) => ({ A: "T", C: "G", G: "C", T: "A" }[c] || c)).join("");

function interpretVariant(v, g) {
  const L = v.loc;
  if (!L) return { text: "" };
  const ex = L.exon;
  const exTxt = (e) => `exon ${e.num}`;
  if (L.kind === "cds") {
    const e = ex, fromEnd = e.ce - L.c, fromStart = L.c - e.cs;
    let s = `In <b>coding exon ${e.num}</b> (${L.hgvs}${v.protein ? "" : `, residue ${Math.ceil(L.c / 3)}`}).`;
    if (e.pos !== "first" && fromStart === 0 || e.pos !== "last" && fromEnd <= 2 && e.pos !== "only")
      s += ` <b>Exonic splice region</b> (${fromStart === 0 ? "first base" : `last ${fromEnd + 1 === 1 ? "base" : "3 bases"}`} of the exon): may disrupt splicing; see the skipping consequence.`;
    if (g.nmd_from != null) s += L.c >= g.nmd_from ? ` If truncating (nonsense / frameshift), predicted to <b>escape NMD</b> (last exon or last 50 nt of the penultimate exon).` : ` If truncating (nonsense / frameshift), predicted to <b>trigger NMD</b>.`;
    return { text: s, exon: e };
  }
  if (L.kind === "intron") {
    const side = L.side === "donor" ? "donor (5′ splice site)" : "acceptor (3′ splice site)";
    if (!ex) return { text: `Intronic (${L.hgvs}), ${L.dist} nt from exon ${L.exonNum}, which is non-coding in MANE.` };
    if (L.dist <= 2) return { text: `<b>Canonical splice ${side} of exon ${ex.num}</b> (${L.hgvs}). Usual outcome: skipping of exon ${ex.num} or use of a nearby cryptic site; see the skipping consequence and PVS1 context.`, exon: ex, splice: true };
    if (L.dist <= (L.side === "donor" ? 6 : 20)) return { text: `<b>Splice region</b> near the ${side} of exon ${ex.num} (${L.hgvs}). Check SpliceAI; if splicing is disrupted, exon ${ex.num} skipping is a likely outcome.`, exon: ex, splice: true };
    const alt = (g.alt || []).find((a) => v.pos >= a[0] - 50 && v.pos <= a[1] + 50);
    return { text: `<b>Deep intronic</b> (${L.hgvs}), ${L.dist} nt from exon ${ex.num}. Exon constraint is not directly informative; consider pseudoexon creation (SpliceAI).${alt ? ` Near an alternative coding exon used by ${alt[2]} isoform(s) (${alt[3]}).` : ""}`, exon: ex };
  }
  if (L.kind === "utr5" || L.kind === "utr3") return { text: `${L.kind === "utr5" ? "5′" : "3′"} UTR of exon ${L.exonNum} (${L.hgvs}). Not covered by coding constraint.`, exon: L.codingExonNear };
  return { text: `Outside the MANE transcript of ${g.gene} (${L.kind}).` };
}

function renderBanner() {
  const el = $("#vbanner"), v = cur.variant, g = cur.g;
  if (!v) { el.innerHTML = ""; return; }
  if (v.error) { el.innerHTML = `<div class="panel vbanner err" style="margin-top:12px"><span class="vid">${esc(v.raw)}</span><span class="vtext">${esc(v.error)}</span><a class="btn" href="#/${encodeURIComponent(g.gene)}">Clear</a></div>`; return; }
  const it = interpretVariant(v, g);
  cur.variantInfo = it;
  const links = variantLinks(v, g);
  el.innerHTML = `<div class="panel vbanner" style="margin-top:12px">
    <span class="vid">${esc(v.label)}</span>
    <span class="vtext">${it.text} <span class="muted mono">${g.chrom}:${v.pos.toLocaleString()}${v.ref ? ` ${v.ref}>${v.alt}` : ""}${v.loc?.hgvs && !String(v.label).includes(v.loc.hgvs) ? ` · ${v.loc.hgvs}` : ""}</span></span>
    <span class="links">${links.map(([k, u]) => `<a href="${u}" target="_blank" rel="noopener">${k}</a>`).join("")}<a href="#/${encodeURIComponent(g.gene)}" title="Clear variant">clear</a></span></div>`;
}

// ---------------------------------------------------------------------------------------------------------------
function landing() {
  cur = null; document.title = "Exon constraint · gnomAD v4.1";
  const ex = [["SCN2A", "#/SCN2A"], ["DMD exon 45", "#/DMD?e=45"], ["NM_000546.6:c.375+1G>A", "#/TP53?v=c.375%2B1G%3EA"], ["TSC1 exon 20", "#/TSC1?e=20"], ["17-7673700-C-T", "#/TP53?v=17-7673700-C-T"], ["CFTR p.Phe508del", "#/CFTR?v=p.Phe508del"], ["MECP2", "#/MECP2"], ["NF1", "#/NF1"]];
  app.innerHTML = `<div class="landing wide">
    <div class="hero">
      <h1>Exon-level constraint for variant interpretation</h1>
      <p class="lead">Missense and stop-gained constraint per exon (gnomAD v4.1), the protein consequence of skipping each exon, its expression by tissue, and ClinVar, for ${S.meta.n_genes.toLocaleString()} genes.</p>
      <div class="examples">${ex.map(([t, h]) => `<a href="${h}">${esc(t)}</a>`).join("")}</div>
    </div>
    <div id="overview"><div class="skeleton" style="height:420px"></div></div>
    <p class="footer-note">gnomAD v4.1 constraint · GENCODE v39 (MANE Select) · ClinVar ${esc(S.meta.clinvar)} · ${esc(S.meta.pext)} · built ${esc(S.meta.built)} · <a href="#/about">How to read this</a>${S.meta.download ? ` · ${fullTableLink()}` : ""}</p>
  </div>`;
  $("#q").focus();
  renderOverview($("#overview")).catch((e) => { $("#overview").innerHTML = `<div class="note">Overview unavailable: ${esc(e.message)}</div>`; });
}

function fullTableLink(label = "Download all exons") {
  const d = S.meta.download;
  return `<a href="${d.file}" download>${label}</a> (TSV, ${d.mb} MB)`;
}

function about() {
  cur = null;
  app.innerHTML = `<div class="prose">
  <h1>How to read exon constraint</h1>
  <p><b>Observed / expected (O/E)</b> compares the rare variants seen in gnomAD v4.1 (exomes + genomes) with the number expected from a mutational model, summed over the codons of one exon of the MANE Select transcript. O/E well below 1 means variation of that class has been removed by selection. The 90% interval matters as much as the point estimate: short exons have few expected variants.</p>
  <table>
    <tr><th>Column</th><th>Meaning</th></tr>
    <tr><td>Missense O/E</td><td>missense_variant only (as gnomAD's gene-level <code>mis</code>). Exons with fewer than 10 expected are shown hatched (low power).</td></tr>
    <tr><td>Stop-gained O/E</td><td>stop_gained only. Splice-site variants can't be assigned to one exon from the residue table, so this is not the full pLoF class.</td></tr>
    <tr><td>Genome-wide percentile</td><td>Against all well-powered exons (expected ≥ 10 missense / ≥ 5 stop-gained), excluding synonymous outliers.</td></tr>
    <tr><td>If skipped</td><td>The CDS is re-translated without the exon: in-frame deletion (exact HGVS p.) or frameshift with the new stop. NMD is predicted when the new stop lies more than 50 nt upstream of the last exon–exon junction.</td></tr>
    <tr><td>pext</td><td>Fraction of a gene's expression (GTEx v10) from transcripts that contain the exon, averaged over its coding bases. Below 0.1 suggests the exon is rarely used in that tissue.</td></tr>
    <tr><td>Isoforms</td><td>GENCODE v39 protein-coding transcripts of the gene that contain, or skip, the exon.</td></tr>
    <tr><td>Synonymous outlier</td><td>Synonymous O/E interval entirely below 0.6 (or above 1.5). Usually segmental duplications where gnomAD calls are missing; the low missense O/E there is then an artefact.</td></tr>
  </table>
  <h2>PVS1 context</h2>
  <p>For exons that a splice variant may skip, the card walks the splicing branch of the ClinGen SVI PVS1 decision tree (Abou Tayoun et al. 2018; Walker et al. 2023): frame, NMD, whether the region is critical (here: exon missense O/E upper bound &lt; 0.6, or ≥ 2 ClinVar P/LP missense) and the share of the protein removed. It assumes the variant causes skipping of that exon; it is a decision aid, not a classification.</p>
  <h2>Limits</h2>
  <ul>
    <li>Only exons of the MANE Select transcript have constraint values. Exons used only by other isoforms are marked ▲ on the map; their constraint needs the all-transcript build.</li>
    <li>About 0.9% of residues (mostly segmental duplications) have no gnomAD data; such exons are flagged.</li>
    <li>Synonymous O/E runs up to ~1.1 in the least constrained genes; this comes from the gnomAD model.</li>
    <li>Exon O/E describes tolerance of variation in a region; it is not evidence about any single variant on its own.</li>
  </ul>
${S.meta.download ? `<h2>Download</h2>
  <p>${fullTableLink("The full exon table")}: one row per coding exon of the MANE Select transcript (${S.meta.download.n_exons.toLocaleString()} exons, ${S.meta.n_genes.toLocaleString()} genes), tab-separated, gzipped. Main columns:</p>
  <ul>
    <li>Identity: <code>gene</code>, <code>gene_id</code>, <code>transcript</code>, <code>exon_id</code>, <code>exon_number</code> (GENCODE, counts UTR-only exons), <code>coding_exon_rank</code> (0-based), <code>position</code> (first / internal / last / only), <code>frame_class</code> (in-frame = skipping keeps the frame).</li>
    <li>Coordinates (GRCh38, 1-based): <code>chrom</code>, <code>strand</code>, <code>exon_start/end</code>, <code>cds_start/end</code>, <code>c_start/end</code>, <code>res_first/res_last</code> (protein positions).</li>
    <li>Isoforms: <code>n_pc_tx_gene</code> (protein-coding transcripts), <code>n_pc_tx_skipping</code>, <code>constitutive</code> (no isoform skips the exon).</li>
    <li>Per class <code>g</code> in <code>mis</code>, <code>syn</code>, <code>stop_gained</code>, <code>start_lost</code>, <code>syn_splice_region</code>: <code>obs_g</code>, <code>exp_g</code>, <code>oe_g</code>, <code>oe_ci_lower_g</code> / <code>oe_ci_upper_g</code> (90% interval, gnomAD's method, as LOEUF / misOEUF), <code>oe_ci_lower_gamma_g</code> / <code>oe_ci_upper_gamma_g</code> (untruncated), <code>z_raw_g</code>.</li>
    <li>Flags: <code>low_power</code> (expected missense &lt; 10), <code>syn_outlier</code> (<code>low</code> / <code>high</code>; exclude or treat with caution), <code>frac_residues_present</code>.</li>
  </ul>
  <p>The table has no pext, ClinVar or skipping consequence; the per-gene “Download TSV” button includes those for one gene.</p>` : ""}
  <h2>Data</h2>
  <p>gnomAD v4.1 per-residue constraint (coverage-corrected), summed per exon; GENCODE v39 (MANE Select = gnomAD canonical); ClinVar ${esc(S.meta.clinvar)} (P/LP and B/LB; review stars shown); ${esc(S.meta.pext)}. Codons split by an intron are assigned to the exon holding their middle base. Built ${esc(S.meta.built)}.</p>
  </div>`;
}

init().catch((e) => { app.innerHTML = `<div class="panel empty">Failed to load: ${esc(e.message)}</div>`; console.error(e); });
