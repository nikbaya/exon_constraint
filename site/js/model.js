// Data loading and transcript geometry: genomic <-> c. mapping, exon lookup, ClinVar placement.

const cache = new Map();
let INDEX = null, META = null;

async function getJSON(url) {
  const r = await fetch(url);
  if (!r.ok) throw new Error(`${url}: ${r.status}`);
  return r.json();
}
export async function loadMeta() { return META || (META = await getJSON("data/meta.json")); }
export async function loadIndex() {
  if (INDEX) return INDEX;
  const d = await getJSON("data/genes.json");
  const ix = Object.fromEntries(d.cols.map((c, i) => [c, i]));
  const rows = d.rows.map((r) => ({
    gene: r[ix.gene], gene_id: r[ix.gene_id], transcript: r[ix.transcript], refseq: r[ix.refseq], chrom: r[ix.chrom],
    start: r[ix.start], end: r[ix.end], aliases: r[ix.aliases] ? r[ix.aliases].split("|") : [], n_exons: r[ix.n_exons],
    loeuf: r[ix.loeuf], misoeuf: r[ix.misoeuf], name: r[ix.name],
  }));
  const bySym = new Map(), byId = new Map(), byAlias = new Map();
  for (const g of rows) {
    bySym.set(g.gene.toUpperCase(), g); byId.set(g.gene_id, g); byId.set(g.transcript, g);
    if (g.refseq) byId.set(g.refseq.split(".")[0], g);
    for (const a of g.aliases) { const k = a.toUpperCase(); if (!byAlias.has(k)) byAlias.set(k, g); }
  }
  INDEX = { rows, bySym, byId, byAlias };
  return INDEX;
}
export function findGene(token) {
  if (!INDEX || !token) return null;
  const t = token.trim().toUpperCase().replace(/\.\d+$/, "");
  return INDEX.bySym.get(t) || INDEX.byId.get(t) || INDEX.byAlias.get(t) || null;
}
export function genesAt(chrom, pos) {
  chrom = chrom.startsWith("chr") ? chrom : `chr${chrom}`;
  return INDEX.rows.filter((g) => g.chrom === chrom && pos >= g.start - 5000 && pos <= g.end + 5000)
    .sort((a, b) => (pos >= a.start && pos <= a.end ? 0 : 1) - (pos >= b.start && pos <= b.end ? 0 : 1));
}

export async function loadGene(geneId) {
  if (cache.has(geneId)) return cache.get(geneId);
  const p = getJSON(`data/g/${geneId}.json`).then((d) => buildModel(d));
  cache.set(geneId, p);
  return p;
}

// ------------------------------------------------------------------------------------------------------------
function buildModel(d) {
  const E = d.ex, n = E.n.length;
  const grp = (a) => (a ? { o: a[0], e: a[1], oe: a[2], lo: a[3], up: a[4] } : null);
  const exons = [];
  for (let i = 0; i < n; i++) {
    const len = E.ce[i] - E.cs[i] + 1;
    exons.push({
      i, num: E.n[i], rank: i, cs: E.cs[i], ce: E.ce[i], rs: E.rs[i], re: E.re[i], gs: E.gs[i], ge: E.ge[i], len,
      pos: E.pos[i], mis: grp(E.mis[i]), stop: grp(E.stop[i]), syn: grp(E.syn[i]), low: E.low[i], synout: E.synout[i],
      miss: E.miss[i], split: E.split[i], ntx: E.ntx[i], skipN: E.skip_n[i], exactN: E.exact_n[i], altss: E.altss[i],
      pext: E.pext[i], pt: E.pt ? E.pt[i] : null, skip: E.skip[i], cv: [], cvSplice: [],
    });
  }
  const g = { ...d, exons, n: exons.length };
  // mRNA geometry: exon k spans mRNA [mStart[k], mEnd[k]] (1-based)
  g.mStart = []; g.mEnd = [];
  let m = 0;
  for (const [a, b] of d.tx_exons) { g.mStart.push(m + 1); m += b - a + 1; g.mEnd.push(m); }
  g.byNum = new Map(exons.map((e) => [e.num, e]));
  placeClinvar(g);
  return g;
}

// c. value (integer, may be <= 0 or > cds_len) -> HGVS string without "c."
export function cfmt(g, x) { return x >= 1 && x <= g.cds_len ? `${x}` : x < 1 ? `-${1 - x}` : `*${x - g.cds_len}`; }

// Locate a GRCh38 position on the transcript. Returns
// { kind: 'cds'|'utr5'|'utr3'|'intron'|'upstream'|'downstream', c, hgvs, exonNum, exon (coding exon or null),
//   side: 'donor'|'acceptor', dist, intron (1-based intron number) }
export function locate(g, pos) {
  const plus = g.strand === "+", tx = g.tx_exons, K = tx.length;
  for (let k = 0; k < K; k++) {
    const [a, b] = tx[k];
    if (pos >= a && pos <= b) {
      const mpos = g.mStart[k] + (plus ? pos - a : b - pos);
      const c = mpos - g.cds_off;
      const ex = g.exons.find((e) => pos >= e.gs && pos <= e.ge) || null;
      const kind = ex ? "cds" : c < 1 ? "utr5" : "utr3";
      return { kind, c, hgvs: `c.${cfmt(g, c)}`, exonNum: k + 1, exon: ex, codingExonNear: ex || nearestCoding(g, k + 1) };
    }
  }
  // intronic or outside: transcript-order neighbours
  const lo = Math.min(...tx.map((t) => t[0])), hi = Math.max(...tx.map((t) => t[1]));
  if (pos < lo || pos > hi) {
    const up = plus ? pos < lo : pos > hi;
    return { kind: up ? "upstream" : "downstream", hgvs: null, exonNum: null, exon: null };
  }
  for (let k = 0; k < K - 1; k++) {
    const [a1, b1] = tx[k], [a2, b2] = tx[k + 1];
    const inIntron = plus ? pos > b1 && pos < a2 : pos < a1 && pos > b2;
    if (!inIntron) continue;
    const dDonor = plus ? pos - b1 : a1 - pos, dAcc = plus ? a2 - pos : pos - b2;
    const cDonor = g.mEnd[k] - g.cds_off, cAcc = g.mStart[k + 1] - g.cds_off;
    const donor = dDonor <= dAcc;
    const exonNum = donor ? k + 1 : k + 2;
    return {
      kind: "intron", intron: k + 1, side: donor ? "donor" : "acceptor", dist: donor ? dDonor : dAcc,
      hgvs: donor ? `c.${cfmt(g, cDonor)}+${dDonor}` : `c.${cfmt(g, cAcc)}-${dAcc}`,
      c: donor ? cDonor : cAcc, exonNum, exon: g.byNum.get(exonNum) || null,
    };
  }
  return { kind: "unknown", hgvs: null };
}
function nearestCoding(g, num) { return g.byNum.get(num) || null; }

// c. (string like "375+1", "-14", "*20", "1234") -> genomic position (or {error})
export function cToGenomic(g, cstr) {
  const m = /^(\*|-)?(\d+)(?:([+-])(\d+))?$/.exec(cstr);
  if (!m) return { error: `Can't read c.${cstr}` };
  let x = +m[2];
  let mpos = m[1] === "*" ? g.cds_off + g.cds_len + x : m[1] === "-" ? g.cds_off - x + 1 : g.cds_off + x;
  const off = m[3] ? (m[3] === "+" ? +m[4] : -m[4]) : 0;
  const k = g.mStart.findIndex((s, i) => mpos >= s && mpos <= g.mEnd[i]);
  if (k < 0) return { error: `c.${cstr} is outside the transcript` };
  if (off > 0 && mpos !== g.mEnd[k]) return { error: `c.${cstr}: c.${m[1] || ""}${m[2]} is not the last base of an exon`, soft: true, k, mpos, off };
  if (off < 0 && mpos !== g.mStart[k]) return { error: `c.${cstr}: c.${m[1] || ""}${m[2]} is not the first base of an exon`, soft: true, k, mpos, off };
  const [a, b] = g.tx_exons[k], plus = g.strand === "+";
  let pos = plus ? a + (mpos - g.mStart[k]) : b - (mpos - g.mStart[k]);
  pos += plus ? off : -off;
  return { pos };
}
export const comp = (s) => s.split("").map((c) => ({ A: "T", C: "G", G: "C", T: "A" }[c] || c)).join("");

// ClinVar: attach each record to the coding exon it sits in, or whose splice site it sits near (<= 20 nt)
function placeClinvar(g) {
  g.cv = [];
  for (const r of g.clinvar) {
    const [pos, sig, cat, stars, label, vid, ref, alt] = r;
    const L = locate(g, pos);
    const rec = { pos, sig, cat, stars, label, vid, ref, alt, loc: L, x: null, exon: null };
    if (L.kind === "cds") { rec.x = L.c; rec.exon = L.exon; rec.exon && rec.exon.cv.push(rec); }
    else if (L.kind === "intron" && L.exon && L.dist <= 20) {
      rec.exon = L.exon; rec.x = L.side === "donor" ? L.exon.ce + 0.5 : L.exon.cs - 0.5; L.exon.cvSplice.push(rec);
    }
    g.cv.push(rec);
  }
}
