// Query parsing (gene / exon / c. / p. / genomic) and the search box with suggestions.
import { loadIndex, findGene, genesAt, locate, cToGenomic, comp } from "./model.js";
import { esc } from "./util.js";

const AA1 = { Ala: "A", Arg: "R", Asn: "N", Asp: "D", Cys: "C", Gln: "Q", Glu: "E", Gly: "G", His: "H", Ile: "I", Leu: "L", Lys: "K", Met: "M", Phe: "F", Pro: "P", Ser: "S", Thr: "T", Trp: "W", Tyr: "Y", Val: "V", Ter: "*", Sec: "U" };

// -> { gene (index row) | null, v (variant string for the URL) | null, exon (number) | null, error }
export function parseQuery(raw) {
  const q = raw.trim().replace(/\s+/g, " ");
  if (!q) return null;
  let m;
  // genomic: 17-7673700-C-T, chr17:7673700 C>T, chr17:g.7673700C>T, 17 7673700
  if ((m = /^(?:chr)?([0-9]{1,2}|X|Y|M|MT)[\s:_-]+(?:g\.)?([\d,]+)(?:[\s:_-]*([ACGTacgt]+)\s*(?:>|[\s:_-])\s*([ACGTacgt]+))?$/i.exec(q))) {
    const chrom = m[1].toUpperCase(), pos = +m[2].replace(/,/g, "");
    const genes = genesAt(chrom, pos);
    const v = `${chrom}-${pos}${m[3] ? `-${m[3].toUpperCase()}-${m[4].toUpperCase()}` : ""}`;
    if (!genes.length) return { error: `No gene with exon constraint near chr${chrom}:${pos.toLocaleString()}` };
    return { gene: genes[0], v, alts: genes.slice(1), kind: "genomic" };
  }
  // HGVS c.: NM_000546.6:c.375+1G>A, NM_000546.6(TP53):c.375+1G>A, ENST..:c.X, TP53:c.X, TP53 c.X
  if ((m = /^([\w.-]+?)(?:\(([\w-]+)\))?[\s:]+(c\.\S+)$/i.exec(q))) {
    const gene = findGene(m[2] || m[1]) || findGene(m[1]);
    if (!gene) return { error: `Unknown gene or transcript: ${m[1]}` };
    const tx = m[1].toUpperCase();
    const warn = (tx.startsWith("NM_") && gene.refseq && tx.split(".")[0] !== gene.refseq.split(".")[0]) || (tx.startsWith("ENST") && tx.split(".")[0] !== gene.transcript)
      ? `${m[1]} is not the MANE Select transcript (${gene.refseq || gene.transcript}); c. positions are read on MANE` : null;
    return { gene, v: m[3], warn, kind: "c" };
  }
  // protein: TP53 p.Arg248Gln, TP53 p.R248Q, TP53 R248Q
  if ((m = /^([\w-]+)[\s:]+(?:p\.)?\(?([A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY])(\d+)([A-Z][a-z]{2}|[ACDEFGHIKLMNPQRSTVWY*=]|Ter|fs.*|del.*|dup.*)?\)?$/.exec(q)) && findGene(m[1])) {
    return { gene: findGene(m[1]), v: `p.${m[2]}${m[3]}${m[4] || ""}`, kind: "p" };
  }
  // exon: DMD exon 45, DMD ex45, DMD e45
  if ((m = /^([\w-]+)\s*(?:exon|ex|e)\s*(\d+)$/i.exec(q)) && findGene(m[1])) return { gene: findGene(m[1]), exon: +m[2], kind: "exon" };
  const g = findGene(q);
  if (g) return { gene: g, kind: "gene" };
  return null;
}

export function hrefFor(p) {
  if (!p || !p.gene) return null;
  const params = new URLSearchParams();
  if (p.v) params.set("v", p.v);
  if (p.exon) params.set("e", p.exon);
  const s = params.toString();
  return `#/${encodeURIComponent(p.gene.gene)}${s ? "?" + s : ""}`;
}

// Resolve a variant string on a loaded gene model -> { pos, ref, alt, loc, label, warn, aa }
export function resolveVariant(g, v) {
  let m;
  if ((m = /^([0-9]{1,2}|X|Y|M|MT)-(\d+)(?:-([ACGT]+)-([ACGT]+))?$/.exec(v))) {
    const pos = +m[2];
    const loc = locate(g, pos);
    return { pos, ref: m[3], alt: m[4], loc, label: `chr${m[1]}:${pos.toLocaleString()}${m[3] ? ` ${m[3]}>${m[4]}` : ""}` };
  }
  if (v.startsWith("c.")) {
    const body = v.slice(2);
    const mm = /^([*-]?\d+(?:[+-]\d+)?)(?:_[*-]?\d+(?:[+-]\d+)?)?(.*)$/.exec(body);
    if (!mm) return { error: `Can't read ${v}` };
    const r = cToGenomic(g, mm[1]);
    if (r.error) return { error: r.error };
    const loc = locate(g, r.pos);
    let ref, alt;
    const sn = /^([ACGT])>([ACGT])$/i.exec(mm[2]);
    if (sn) { ref = sn[1].toUpperCase(); alt = sn[2].toUpperCase(); if (g.strand === "-") { ref = comp(ref); alt = comp(alt); } }
    return { pos: r.pos, ref, alt, loc, label: `${g.refseq || g.transcript}:${v}` };
  }
  if (v.startsWith("p.")) {
    const mm = /^p\.([A-Z][a-z]{2}|[A-Z])(\d+)(.*)$/.exec(v);
    if (!mm) return { error: `Can't read ${v}` };
    const res = +mm[2];
    if (res < 1 || res > g.prot_len + 1) return { error: `${v}: residue ${res} is outside ${g.gene} (1–${g.prot_len})` };
    const r = cToGenomic(g, String(3 * res - 1));
    const loc = locate(g, r.pos);
    const ref1 = mm[1].length === 3 ? AA1[mm[1]] : mm[1];
    return { pos: r.pos, loc, label: `${g.gene} ${v}`, aa: { res, ref1 }, protein: true };
  }
  return { error: `Can't read ${v}` };
}

// ---------------------------------------------------------------------------------------------------------
export function initSearch(input, box, go) {
  let opts = [], act = -1;
  const render = () => {
    if (!opts.length) { box.hidden = true; return; }
    box.innerHTML = opts.map((o, i) => `<div class="opt" role="option" data-i="${i}" aria-selected="${i === act}"><span class="kind">${o.kind}</span><span><b>${esc(o.title)}</b> <span class="muted">${esc(o.sub || "")}</span></span><span class="muted">${esc(o.right || "")}</span></div>`).join("")
      + `<div class="hint">Gene · <span class="mono">GENE exon 12</span> · <span class="mono">NM_…:c.123+1G&gt;A</span> · <span class="mono">GENE p.R248Q</span> · <span class="mono">17-7673700-C-T</span> &nbsp; ↑↓ ↵</div>`;
    box.hidden = false;
    box.querySelectorAll(".opt").forEach((el) => el.addEventListener("mousedown", (ev) => { ev.preventDefault(); choose(+el.dataset.i); }));
  };
  const choose = (i) => { const o = opts[i]; if (!o) return; box.hidden = true; input.blur(); go(o.href); };
  const update = async () => {
    const ix = await loadIndex();
    const q = input.value.trim();
    opts = []; act = 0;
    if (!q) { render(); return; }
    const p = parseQuery(q);
    if (p && p.error) opts.push({ kind: "!", title: p.error, href: null });
    else if (p && p.kind !== "gene") {
      opts.push({ kind: p.kind === "exon" ? "exon" : "variant", title: p.kind === "exon" ? `${p.gene.gene} exon ${p.exon}` : p.v, sub: `in ${p.gene.gene}${p.warn ? " · " + p.warn : ""}`, href: hrefFor(p) });
      for (const a of p.alts || []) opts.push({ kind: "variant", title: p.v, sub: `in ${a.gene}`, href: hrefFor({ ...p, gene: a }) });
    }
    const Q = q.toUpperCase().split(/[\s:]/)[0];
    if (Q.length >= 1) {
      const hits = [];
      for (const g of ix.rows) {
        let score = -1;
        if (g.gene === Q) score = 100; else if (g.gene.startsWith(Q)) score = 80 - g.gene.length;
        else if (g.aliases.some((a) => a.toUpperCase() === Q)) score = 60;
        else if (g.gene_id === Q || g.transcript === Q || (g.refseq && g.refseq.split(".")[0] === Q.split(".")[0])) score = 90;
        else if (Q.length >= 4 && g.name && g.name.toUpperCase().includes(Q)) score = 10;
        if (score >= 0) hits.push([score, g]);
      }
      hits.sort((a, b) => b[0] - a[0] || a[1].gene.localeCompare(b[1].gene));
      for (const [, g] of hits.slice(0, 8)) if (!(p && p.gene === g && p.kind === "gene" && opts.length)) opts.push({ kind: "gene", title: g.gene, sub: g.name, right: `${g.n_exons} exons${g.loeuf != null ? ` · LOEUF ${g.loeuf.toFixed(2)}` : ""}`, href: hrefFor({ gene: g }) });
    }
    opts = opts.filter((o, i, a) => a.findIndex((x) => x.href === o.href && x.title === o.title) === i);
    render();
  };
  input.addEventListener("input", update);
  input.addEventListener("focus", update);
  input.addEventListener("blur", () => setTimeout(() => (box.hidden = true), 120));
  input.addEventListener("keydown", (ev) => {
    if (ev.key === "ArrowDown") { act = Math.min(opts.length - 1, act + 1); render(); ev.preventDefault(); }
    else if (ev.key === "ArrowUp") { act = Math.max(0, act - 1); render(); ev.preventDefault(); }
    else if (ev.key === "Enter") { if (opts[act] && opts[act].href) choose(act); ev.preventDefault(); }
    else if (ev.key === "Escape") { box.hidden = true; input.blur(); }
  });
}
