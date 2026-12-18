// Formatting, colours, tooltip, small DOM helpers.

export const $ = (sel, root = document) => root.querySelector(sel);
export const h = (html) => { const t = document.createElement("template"); t.innerHTML = html.trim(); return t.content.firstElementChild; };
export const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

export const f2 = (x) => (x == null || !isFinite(x) ? "–" : x.toFixed(2));
export const f1 = (x) => (x == null || !isFinite(x) ? "–" : x.toFixed(1));
export const f0 = (x) => (x == null || !isFinite(x) ? "–" : Math.round(x).toLocaleString());
export const pct = (x, d = 0) => (x == null || !isFinite(x) ? "–" : `${(100 * x).toFixed(d)}%`);
export const ci = (g) => (g && g.oe != null ? `${f2(g.oe)} <span class="muted">(${f2(g.lo)}–${f2(g.up)})</span>` : `<span class="muted">–</span>`);
export const ciText = (g) => (g && g.oe != null ? `${f2(g.oe)} (90% CI ${f2(g.lo)}–${f2(g.up)})` : "n/a");
export const plural = (n, w, p = w + "s") => `${n.toLocaleString()} ${n === 1 ? w : p}`;

// --- colours -------------------------------------------------------------------------------------------------
const cssVar = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
let C = null;
export function colors() { if (!C) refreshColors(); return C; }
export function refreshColors() {
  C = {};
  for (const k of ["oe-0", "oe-mid", "oe-hi", "mis", "stop", "syn", "plp", "blb", "pext-0", "pext-1", "fg", "fg2", "muted", "faint", "line", "line2", "bg", "bg2", "bg3", "panel", "accent", "sel", "good", "warn", "bad"])
    C[k] = cssVar(`--${k}`);
  return C;
}
function hex2rgb(h) { h = h.replace("#", ""); if (h.length === 3) h = h.split("").map((c) => c + c).join(""); const n = parseInt(h, 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
function mix(a, b, t) { const A = hex2rgb(a), B = hex2rgb(b); return `rgb(${A.map((v, i) => Math.round(v + (B[i] - v) * t)).join(",")})`; }
// O/E -> colour: 0 = strongly depleted (red), 1 = neutral, >= 1.5 = blue
export function oeColor(oe) {
  const c = colors();
  if (oe == null || !isFinite(oe)) return c.bg3;
  if (oe <= 1) return mix(c["oe-0"], c["oe-mid"], Math.pow(Math.max(0, oe), 1.15));
  return mix(c["oe-mid"], c["oe-hi"], Math.min(1, (oe - 1) / 0.5));
}
export function oeTextColor(oe) { return oe != null && oe < 0.45 ? "#fff" : colors().fg; }
export function pextColor(p) { const c = colors(); if (p == null || !isFinite(p)) return c.bg3; return mix(c["pext-0"], c["pext-1"], Math.max(0, Math.min(1, p))); }

// --- percentile vs all exons -------------------------------------------------------------------------------
export function percentile(q, x) {   // q: 101 quantiles; returns the fraction of exons with O/E <= x
  if (!q || x == null) return null;
  const n = q.length - 1;
  if (x < q[0]) return 0;
  if (x >= q[n]) return 1;
  let i = n; while (i > 0 && q[i] > x) i--;          // q[i] <= x < q[i+1]
  let j = i; while (j < n && q[j + 1] <= x) j++;     // ties at the top of the run
  const frac = q[j + 1] > q[j] ? (x - q[j]) / (q[j + 1] - q[j]) : 0;
  return Math.min(1, (j + frac) / n);
}

// --- tooltip --------------------------------------------------------------------------------------------
const tipEl = () => document.getElementById("tip");
export function showTip(evt, html) {
  const t = tipEl(); t.innerHTML = html; t.hidden = false;
  const pad = 14, w = t.offsetWidth, hh = t.offsetHeight;
  let x = evt.clientX + pad, y = evt.clientY + pad;
  if (x + w > window.innerWidth - 6) x = evt.clientX - w - pad;
  if (y + hh > window.innerHeight - 6) y = evt.clientY - hh - pad;
  t.style.left = `${Math.max(6, x)}px`; t.style.top = `${Math.max(6, y)}px`;
}
export function hideTip() { tipEl().hidden = true; }
export const tipRow = (k, v) => `<div class="t-row"><span>${k}</span><span>${v}</span></div>`;

export function toast(msg) {
  const t = document.getElementById("toast"); t.textContent = msg; t.hidden = false;
  clearTimeout(toast._t); toast._t = setTimeout(() => (t.hidden = true), 1800);
}
export async function copy(text, what = "Copied") {
  try { await navigator.clipboard.writeText(text); toast(what); } catch (e) { toast("Copy failed"); }
}
export function download(name, text, type = "text/tab-separated-values") {
  const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type })); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
export const debounce = (fn, ms) => { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; };

// ClinVar categories: label, group (for shape) and order
export const CV_CAT = {
  mis: { label: "Missense", group: "mis" }, syn: { label: "Synonymous", group: "other" },
  non: { label: "Nonsense", group: "lof" }, fs: { label: "Frameshift", group: "lof" }, start: { label: "Start loss", group: "lof" },
  splice: { label: "Canonical splice (±1–2)", group: "splice" }, splreg: { label: "Splice region (intronic 3–20)", group: "splice" },
  inframe: { label: "In-frame indel", group: "inframe" }, deep: { label: "Deep intronic", group: "other" },
  utr: { label: "UTR", group: "other" }, other: { label: "Other", group: "other" },
};
export const CV_GROUPS = [["mis", "Missense"], ["lof", "Nonsense / frameshift"], ["splice", "Splice"], ["inframe", "In-frame indel"], ["other", "Other"]];
// d3 symbol path for a ClinVar group at area a
export function cvSymbol(group, size) {
  const r = Math.sqrt(size) / 2;
  switch (group) {
    case "lof": return `M${-r},${-r}h${2 * r}v${2 * r}h${-2 * r}Z`;
    case "splice": return `M0,${-r * 1.3}L${r * 1.3},0L0,${r * 1.3}L${-r * 1.3},0Z`;
    case "inframe": return `M0,${-r * 1.25}L${r * 1.2},${r}L${-r * 1.2},${r}Z`;
    default: return `M${r},0A${r},${r} 0 1,1 ${-r},0A${r},${r} 0 1,1 ${r},0`;
  }
}

// --- GTEx tissues: organ groups, presets, short labels -------------------------------------------------------
// Groups come from the tissue key prefix ("Brain_Cortex" -> Brain) when two or more tissues share it.
const GROUP_NAME = { Cells: "Cell lines" };
let TG = null;
export function tissueGroups(meta) {
  if (TG && TG.meta === meta) return TG;
  const by = new Map();
  meta.tissues.forEach((k, i) => { const p = k.split("_")[0]; if (!by.has(p)) by.set(p, []); by.get(p).push(i); });
  const groups = [], groupOf = [];
  for (const [p, members] of by) {
    const multi = members.length > 1;
    const name = multi ? GROUP_NAME[p] || meta.tissue_labels[members[0]].split(" - ")[0] : null;
    if (multi) groups.push({ key: p, name, members });
    for (const i of members) groupOf[i] = multi ? p : null;
    if (!multi) groups.push({ key: null, name: null, members });
  }
  // short label for tissue i: [group or name, member] (parentheticals dropped)
  const short = (i) => {
    const l = meta.tissue_labels[i].replace(/\s*\(.*?\)/g, "");
    if (groupOf[i] === "Cells") return ["Cells", /fibroblast/i.test(l) ? "Fibroblasts" : /lymphocyte/i.test(l) ? "Lymphocytes (EBV)" : l];
    const [a, b] = l.includes(" - ") ? l.split(" - ") : [l, ""];
    return [a, b ? b[0].toUpperCase() + b.slice(1) : ""];
  };
  const idx = (keys) => keys.map((k) => meta.tissues.indexOf(k)).filter((i) => i >= 0);
  const presets = [
    { name: "Clinically accessible", title: "Tissues commonly sampled for diagnostic RNA-seq: whole blood, cultured fibroblasts, EBV-transformed lymphocytes, skeletal muscle",
      members: idx(["WholeBlood", "Cells_Culturedfibroblasts", "Cells_EBV_transformedlymphocytes", "Muscle_Skeletal"]) },
    { name: "Brain & nerve", title: "All brain regions, spinal cord, tibial nerve, pituitary", members: meta.tissues.map((k, i) => (/^(Brain_|Nerve_|Pituitary)/.test(k) ? i : -1)).filter((i) => i >= 0) },
    { name: "Heart & muscle", title: "Heart (atrial appendage, left ventricle), skeletal muscle", members: idx(["Heart_AtrialAppendage", "Heart_LeftVentricle", "Muscle_Skeletal"]) },
    { name: "All", title: "All GTEx tissues", members: meta.tissues.map((_, i) => i) },
  ];
  TG = { meta, groups, groupOf, short, presets };
  return TG;
}
