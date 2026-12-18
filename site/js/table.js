// Sortable exon table; click a row to select the exon. TSV export of what is shown.
import { oeColor, pextColor, f2, esc, download } from "./util.js";

const COLS = [
  { k: "num", label: "Exon", v: (e) => e.num, fmt: (e) => `<b>${e.num}</b>` },
  { k: "c", label: "c.", v: (e) => e.cs, fmt: (e) => `<span class="mono">${e.cs}–${e.ce}</span>` },
  { k: "aa", label: "Residues", v: (e) => e.rs ?? 0, fmt: (e) => `<span class="mono">${e.rs ?? "?"}–${e.re ?? "?"}</span>` },
  { k: "len", label: "nt", v: (e) => e.len, fmt: (e) => e.len, r: 1 },
  { k: "frame", label: "Skip", v: (e) => (e.pos !== "internal" ? 2 : e.len % 3 ? 1 : 0), fmt: (e) => (e.pos !== "internal" ? `<span class="faint">${e.pos}</span>` : e.len % 3 ? `<span style="color:var(--bad)">frameshift</span>` : `<span style="color:var(--good)">in-frame</span>`), title: "Consequence of skipping the exon" },
  { k: "mis", label: "Missense O/E", v: (e) => e.mis?.oe ?? 9, fmt: (e) => bar(e.mis, e.low), r: 0 },
  { k: "stop", label: "Stop O/E", v: (e) => e.stop?.oe ?? 9, fmt: (e) => bar(e.stop, (e.stop?.e ?? 0) < 5) },
  { k: "exp", label: "Exp mis", v: (e) => e.mis?.e ?? 0, fmt: (e) => (e.mis?.e != null ? e.mis.e.toFixed(0) : "–"), r: 1 },
  { k: "pext", label: "pext", v: (e, S) => tp(e, S) ?? -1, fmt: (e, S) => pextBar(tp(e, S), S.tissue >= 0), r: 1 },
  { k: "iso", label: "Skipped by", v: (e) => e.skipN, fmt: (e) => (e.skipN ? `${e.skipN}/${e.ntx}` : `<span class="faint">0/${e.ntx}</span>`), r: 1, title: "Protein-coding isoforms that skip this exon" },
  { k: "plp", label: "P/LP", v: (e) => e.cv.filter((r) => r.sig === "P").length + e.cvSplice.filter((r) => r.sig === "P").length, fmt: (e) => { const n = e.cv.filter((r) => r.sig === "P").length + e.cvSplice.filter((r) => r.sig === "P").length; return n ? `<b style="color:var(--plp)">${n}</b>` : `<span class="faint">0</span>`; }, r: 1, title: "ClinVar P/LP in the exon or within 20 nt of its splice sites" },
  { k: "flags", label: "Flags", v: (e) => (e.synout ? 2 : 0) + (e.low ? 1 : 0), fmt: (e) => [e.low ? `<span class="chip warn" style="font-size:10.5px">low power</span>` : "", e.synout ? `<span class="chip warn" style="font-size:10.5px">syn ${e.synout}</span>` : "", e.miss ? `<span class="chip warn" style="font-size:10.5px">${e.miss} aa no data</span>` : ""].join(" ") },
];
const tp = (e, S) => (S.tissue >= 0 && e.pt ? (e.pt[S.tissue] == null ? null : e.pt[S.tissue] / 100) : e.pext);

// thin bar 0..1 in the pext hue, number after; < 0.1 in the warning colour only for a chosen tissue (the mean over
// tissues is low for any tissue-specific gene, so flagging it would mislead)
function pextBar(p, warn) {
  if (p == null) return `<span class="faint">–</span>`;
  const W = 36, w = Math.max(1, Math.min(1, p) * W);
  return `<span class="oebar" style="grid-template-columns:${W}px 28px"><svg width="${W}" height="8"><rect x="0" y="2" width="${W}" height="4" rx="2" fill="var(--bg3)"/><rect x="0" y="2" width="${w}" height="4" rx="2" fill="var(--pext-1)" opacity="0.55"/></svg><span class="num" style="${warn && p < 0.1 ? "color:var(--warn)" : ""}">${f2(p)}</span></span>`;
}

function bar(v, weak) {
  if (!v || v.oe == null) return `<span class="faint">–</span>`;
  const W = 64, x = (t) => Math.min(W, (Math.min(t, 1.5) / 1.5) * W);
  return `<span class="oebar"><svg width="${W}" height="12"><rect x="0" y="4" width="${W}" height="4" rx="2" fill="var(--bg3)"/><line x1="${x(1)}" x2="${x(1)}" y1="1" y2="11" stroke="var(--line2)"/><rect x="${x(v.lo)}" y="3" width="${Math.max(2, x(v.up) - x(v.lo))}" height="6" rx="3" fill="${oeColor(v.oe)}" opacity="${weak ? 0.45 : 0.9}"/><circle cx="${x(v.oe)}" cy="6" r="3" fill="var(--fg)" opacity="${weak ? 0.4 : 0.85}"/></svg><span class="num" style="${weak ? "color:var(--faint)" : ""}">${f2(v.oe)}</span></span>`;
}

export function renderTable(root, g, S, { onSelect }) {
  const sort = S.sort || { k: "num", dir: 1 };
  const col = COLS.find((c) => c.k === sort.k) || COLS[0];
  const rows = [...g.exons].sort((a, b) => sort.dir * (col.v(a, S) - col.v(b, S)) || a.i - b.i);
  const prevScroll = root.querySelector(".tbl-wrap")?.scrollTop || 0;
  root.innerHTML = `<div class="panel">
    <div class="panel-h"><h2>Exons</h2><span class="muted">${g.n} coding exons · ${esc(g.transcript)} · click a row for details</span><span class="spacer"></span>
      <button class="btn" data-act="tsv" title="Download this gene's exon table">Download TSV</button></div>
    <div class="tbl-wrap"><table class="ex"><thead><tr>${COLS.map((c) => `<th data-k="${c.k}" class="${c.r ? "r" : ""}" title="${esc(c.title || "Sort")}">${c.label} <span class="arrow">${sort.k === c.k ? (sort.dir > 0 ? "▲" : "▼") : ""}</span></th>`).join("")}</tr></thead>
    <tbody>${rows.map((e) => `<tr data-i="${e.i}" class="${e.i === S.sel ? "sel" : ""} ${e.low ? "dim" : ""}">${COLS.map((c) => `<td class="${c.r ? "r" : ""}">${c.fmt(e, S)}</td>`).join("")}</tr>`).join("")}</tbody></table></div></div>`;
  root.querySelectorAll("th").forEach((th) => th.addEventListener("click", () => {
    const k = th.dataset.k; S.sort = { k, dir: sort.k === k ? -sort.dir : 1 }; renderTable(root, g, S, { onSelect });
  }));
  root.querySelectorAll("tbody tr").forEach((tr) => tr.addEventListener("click", () => onSelect(+tr.dataset.i, { fromTable: true })));
  root.querySelector("[data-act=tsv]").addEventListener("click", () => download(`${g.gene}_exon_constraint.tsv`, tsv(g, S)));
  // keep the table's own scroll position; if the selected row is out of view, scroll the table box only
  // (never the page: scrollIntoView would also move the window)
  const wrap = root.querySelector(".tbl-wrap");
  wrap.scrollTop = prevScroll;
  const sel = root.querySelector("tr.sel");
  if (sel && S.scrollTable) {
    const head = root.querySelector("thead").offsetHeight;
    const top = sel.offsetTop, bottom = top + sel.offsetHeight;
    // already fully visible below the sticky header: leave it; otherwise bring it to the top of the table box
    if (top - head < wrap.scrollTop || bottom > wrap.scrollTop + wrap.clientHeight) wrap.scrollTop = top - head;
  }
  S.scrollTable = false;
}

// top-bar tissue, then the tissues compared on the map
const tsvTissues = (S) => [...new Set([...(S.tissue >= 0 ? [S.tissue] : []), ...S.cmp])];

function tsv(g, S) {
  const hdr = ["gene", "transcript", "refseq", "exon_number", "coding_exon", "c_start", "c_end", "res_first", "res_last", "length_nt", "position", "skip_frame", "skip_hgvs_p", "skip_nmd",
    "obs_mis", "exp_mis", "oe_mis", "oe_mis_lower90", "oe_mis_upper90", "obs_stop", "exp_stop", "oe_stop", "oe_stop_lower90", "oe_stop_upper90", "obs_syn", "exp_syn", "oe_syn",
    "pext_mean", ...tsvTissues(S).map((t) => `pext_${S.meta.tissues[t]}`), "n_pc_isoforms", "n_isoforms_skipping", "clinvar_plp", "low_power", "syn_outlier", "chrom", "cds_start", "cds_end", "strand"];
  const lines = [hdr.join("\t")];
  for (const e of g.exons) {
    const s = e.skip || {};
    lines.push([g.gene, g.tx_version, g.refseq || "", e.num, e.rank + 1, e.cs, e.ce, e.rs, e.re, e.len, e.pos, s.frame || "", s.hgvs_p || "", s.nmd == null ? "" : s.nmd,
      e.mis?.o, e.mis?.e, e.mis?.oe, e.mis?.lo, e.mis?.up, e.stop?.o, e.stop?.e, e.stop?.oe, e.stop?.lo, e.stop?.up, e.syn?.o, e.syn?.e, e.syn?.oe,
      e.pext, ...tsvTissues(S).map((t) => (e.pt?.[t] == null ? null : e.pt[t] / 100)), e.ntx, e.skipN, e.cv.filter((r) => r.sig === "P").length + e.cvSplice.filter((r) => r.sig === "P").length, e.low, e.synout, g.chrom, Math.min(e.gs, e.ge), Math.max(e.gs, e.ge), g.strand]
      .map((v) => (v == null ? "" : v)).join("\t"));
  }
  return lines.join("\n") + "\n";
}
