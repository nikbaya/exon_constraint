// Exon card: everything a curator needs about one exon, plus the ClinGen PVS1 (splicing) context.
import { colors, oeColor, pextColor, f2, f0, pct, ci, ciText, esc, plural, percentile, copy, showTip, hideTip, tipRow, CV_CAT, CV_GROUPS, cvSymbol } from "./util.js";
import { oeCI } from "./stats.js";

export function renderCard(root, g, S, { onSelect, onCmp }) {
  const e = g.exons[S.sel];
  if (!e) { root.innerHTML = `<div class="panel empty">Click an exon in the track or table.</div>`; return; }
  const C = colors();
  const tn = S.tissue >= 0 ? S.meta.tissue_labels[S.tissue] : "mean over tissues";
  const pT = S.tissue >= 0 && e.pt ? (e.pt[S.tissue] == null ? null : e.pt[S.tissue] / 100) : e.pext;
  // pext used for "biologically relevant": the chosen tissue, or (no tissue chosen) the best-expressing tissue
  let rel = { v: pT, label: tn };
  if (S.tissue < 0 && e.pt) {
    let bi = -1; e.pt.forEach((v, i) => { if (v != null && (bi < 0 || v > e.pt[bi])) bi = i; });
    if (bi >= 0) rel = { v: e.pt[bi] / 100, label: `max, ${S.meta.tissue_labels[bi]}` };
  }
  const misPct = e.mis?.e >= 10 ? percentile(S.meta.pct.mis.q, e.mis.oe) : null;
  const stopPct = e.stop?.e >= 5 ? percentile(S.meta.pct.stop_gained.q, e.stop.oe) : null;
  const rankMis = [...g.exons].filter((x) => x.mis?.oe != null && x.mis.e >= 10).sort((a, b) => a.mis.oe - b.mis.oe).findIndex((x) => x.i === e.i);
  const nPowered = g.exons.filter((x) => x.mis?.oe != null && x.mis.e >= 10).length;
  const plpMis = e.cv.filter((r) => r.sig === "P" && r.cat === "mis");
  const plpAll = [...e.cv, ...e.cvSplice].filter((r) => r.sig === "P");
  const blbAll = [...e.cv, ...e.cvSplice].filter((r) => r.sig === "B");
  const aaLen = e.rs != null ? e.re - e.rs + 1 : Math.round(e.len / 3);

  // ---------------------------------------------------------------------------------------------- chips
  const chips = [];
  if (e.pos === "internal") chips.push(e.len % 3 === 0 ? `<span class="chip good" title="Length is a multiple of 3">In-frame (${e.len} nt)</span>` : `<span class="chip bad" title="Length not a multiple of 3">Frameshift if skipped (${e.len} nt)</span>`);
  else chips.push(`<span class="chip">${{ first: "First coding exon", last: "Last coding exon", only: "Single coding exon" }[e.pos] || e.pos}</span>`);
  chips.push(e.skipN === 0 ? `<span class="chip">Constitutive (${e.ntx}/${e.ntx} isoforms)</span>` : `<span class="chip info">Skipped by ${e.skipN} of ${e.ntx} isoforms</span>`);
  if (rel.v != null) chips.push(rel.v < 0.1 ? `<span class="chip warn" title="pext < 0.1 (${esc(rel.label)})">Low expression (pext ${f2(rel.v)})</span>` : rel.v >= 0.9 ? `<span class="chip good" title="${esc(rel.label)}">Expressed (pext ${f2(rel.v)})</span>` : `<span class="chip" title="${esc(rel.label)}">pext ${f2(rel.v)}${S.tissue < 0 ? " max" : ""}</span>`);
  if (g.nmd_from != null && e.ce >= g.nmd_from) chips.push(`<span class="chip info" title="Premature stops here are not predicted to trigger NMD">${e.cs >= g.nmd_from ? "NMD-escape exon" : "Partly NMD-escape"}</span>`);
  if (e.low) chips.push(`<span class="chip warn">Low power</span>`);
  if (e.synout) chips.push(`<span class="chip warn">Synonymous ${e.synout} outlier</span>`);

  // ---------------------------------------------------------------------------------------------- skip
  let skipHTML = "";
  if (e.pos === "internal" && e.skip) {
    const s = e.skip, frac = aaLen / g.prot_len;
    const nmdTxt = s.frame.startsWith("in-frame") && !s.frame.includes("stop") ? "No premature stop" :
      s.nmd === true ? `<b style="color:var(--bad)">NMD predicted</b> (new stop at c.${s.ptc_c} of the skipped transcript, &gt; 50 nt before the last exon junction)` :
      s.nmd === false ? `<b style="color:var(--good)">NMD escape predicted</b> (new stop in the last exon or last 50 nt of the penultimate exon)` :
      "NMD outcome uncertain (no stop codon before the normal stop)";
    const removed = s.frame.startsWith("in-frame") && !s.frame.includes("stop")
      ? `Removes ${plural(s.aa_removed, "residue")} (${pct(s.aa_removed / g.prot_len, 1)} of the protein)`
      : `Alters or truncates ${plural(s.aa_removed, "residue")} downstream (${pct(s.aa_removed / g.prot_len, 0)} of the protein)`;
    skipHTML = `<div class="card-sec"><h3>If this exon is skipped</h3>
      <div class="big-answer">${s.frame.startsWith("in-frame") ? (s.frame.includes("stop") ? "In-frame, but a stop codon forms at the junction" : "In-frame deletion") : "Frameshift"}
        · <span class="hgvs">${esc(s.hgvs_p)}</span></div>
      <div class="kv"><span class="k">Protein</span><span>${removed}</span><span class="k">NMD</span><span>${nmdTxt}</span>
      ${s.note ? `<span class="k">Note</span><span>${esc(s.note)}</span>` : ""}</div>
      ${pvs1(g, e, s, rel, plpMis, S)}</div>`;
  } else if (e.pos === "first") {
    skipHTML = `<div class="card-sec"><h3>If this exon is skipped</h3><div class="note">First coding exon: skipping it removes the start codon (c.1). The outcome depends on use of a downstream in-frame Met or alternative first exon; not modelled here. For canonical splice variants here, ClinGen treats the start-loss branch of PVS1 separately.</div></div>`;
  } else if (e.pos === "last") {
    skipHTML = `<div class="card-sec"><h3>If this exon is skipped</h3><div class="note">Last coding exon: it carries the stop codon, so skipping is uncommon and its outcome is not modelled. Premature stops in this exon are expected to escape NMD.</div></div>`;
  }

  // ---------------------------------------------------------------------------------------------- forest
  const forest = forestSVG([["Missense", e.mis, C.mis, g.gene_oe.mis?.[0], 10], ["Stop-gained", e.stop, C.stop, g.gene_oe.lof?.[0], 5], ["Synonymous", e.syn, C.syn, 1, 10]], C);

  // ---------------------------------------------------------------------------------------------- ClinVar
  const cnt = (arr, grp) => arr.filter((r) => (CV_CAT[r.cat]?.group || "other") === grp).length;
  const exonCV = [...e.cv, ...e.cvSplice].sort((a, b) => (a.sig === b.sig ? b.stars - a.stars : a.sig === "P" ? -1 : 1));
  const cvRows = exonCV.slice(0, 300).map((r) => `<div class="cv-row"><svg width="12" height="12" viewBox="-6 -6 12 12"><path d="${cvSymbol(CV_CAT[r.cat]?.group || "other", 40)}" fill="${r.sig === "P" ? C.plp : C.blb}"/></svg>
      <a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/${r.vid}/" target="_blank" rel="noopener" title="${esc(r.label)}">${esc(r.label || r.vid)}</a>
      <span class="stars" title="${r.stars} review star(s)">${"★".repeat(r.stars)}${"☆".repeat(4 - r.stars)}</span></div>`).join("");

  // ---------------------------------------------------------------------------------------------- tissues
  let tissueHTML = "";
  if (e.pt) {
    const T = S.meta.tissues.map((t, i) => ({ i, label: S.meta.tissue_labels[i], v: e.pt[i] == null ? null : e.pt[i] / 100 })).filter((x) => x.v != null).sort((a, b) => b.v - a.v);
    const lowest = T.slice(-3).reverse(), n = T.length;
    // rows toggle the tissue on the exon map; tissues already there get an accent marker
    const bars = T.map((t) => `<div class="trow${S.cmp.includes(t.i) ? " on" : ""}" data-t="${t.i}" title="${S.cmp.includes(t.i) ? "Remove from" : "Add to"} the exon map" style="${t.i === S.tissue ? "font-weight:700" : ""}">
        <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap" title="${esc(t.label)}">${esc(t.label)}</span>
        <span style="height:7px;border-radius:2px;background:var(--bg3);position:relative"><span style="position:absolute;inset:0 ${100 - 100 * t.v}% 0 0;border-radius:2px;background:${pextColor(t.v)}"></span></span>
        <span class="num" style="text-align:right">${t.v.toFixed(2)}</span></div>`).join("");
    tissueHTML = `<div class="card-sec"><h3>Expression of this exon (pext)</h3>
      <div class="kv"><span class="k">${esc(tn)}</span><span><b>${f2(pT)}</b></span><span class="k">Mean</span><span>${f2(e.pext)}</span>
      <span class="k">Lowest</span><span>${lowest.map((t) => `${esc(t.label)} ${t.v.toFixed(2)}`).join(" · ")}</span></div>
      <details data-key="tissues" style="margin-top:6px"><summary class="muted" style="cursor:pointer">All ${n} tissues <span class="faint">· click to compare on the map</span></summary><div class="tbars">${bars}</div></details>
      <div class="note" style="margin-top:5px">pext = share of the gene's expression from transcripts containing this exon (GTEx v10). &lt; 0.1 suggests the exon is rarely used in that tissue. It can underestimate exons of very long transcripts whose 3′ end is shared with short isoforms (e.g. DMD).</div></div>`;
  }

  const gl = `${g.chrom}:${Math.min(e.gs, e.ge).toLocaleString()}-${Math.max(e.gs, e.ge).toLocaleString()}`;
  const reg = `${g.chrom.replace("chr", "")}-${e.gs - 25}-${e.ge + 25}`;
  root.innerHTML = `<div class="panel card">
    <div class="card-h">
      <div class="title"><h2>Exon ${e.num}</h2><span class="sub">of ${g.tx_exons.length} · coding exon ${e.rank + 1}/${g.n}</span>
        <div class="card-nav"><button data-nav="-1" ${e.i === 0 ? "disabled" : ""} title="Previous exon (←)">‹</button><button data-nav="1" ${e.i === g.n - 1 ? "disabled" : ""} title="Next exon (→)">›</button></div></div>
      <div class="sub mono" style="margin-top:2px">c.${e.cs}–${e.ce} · p.${e.rs ?? "?"}–${e.re ?? "?"} · ${e.len} nt (${aaLen} aa)</div>
      <div class="sub mono">${gl} (${g.strand})</div>
      <div class="chips" style="margin-top:8px">${chips.join("")}</div>
    </div>
    <div class="card-sec"><h3>Constraint (gnomAD v4.1)</h3>
      ${forest}
      <div class="note" style="margin-top:4px">${misPct != null ? `Missense: more constrained than <b>${pct(1 - misPct)}</b> of exons genome-wide${rankMis >= 0 ? `; #${rankMis + 1} of ${nPowered} powered exons in ${esc(g.gene)}` : ""}.` : "Missense: too few expected variants for a percentile (expected < 10)."}
      ${stopPct != null ? ` Stop-gained: more constrained than ${pct(1 - stopPct)} of exons.` : ""} Dashed line: gene-level O/E.</div>
      <details data-key="counts" style="margin-top:6px"><summary class="muted" style="cursor:pointer">Counts</summary>
        <table class="ex" style="margin-top:4px"><thead><tr><th></th><th class="r">Obs</th><th class="r">Exp</th><th class="r">O/E (90% CI)</th></tr></thead><tbody>
        ${[["Missense", e.mis], ["Stop-gained", e.stop], ["Synonymous", e.syn]].map(([k, v]) => `<tr><td>${k}</td><td class="r">${v?.o ?? "–"}</td><td class="r">${v?.e != null ? v.e.toFixed(1) : "–"}</td><td class="r">${ci(v)}</td></tr>`).join("")}
        </tbody></table>
        <div class="note" style="margin-top:4px">${e.split ? `${e.split} codon(s) span a junction (assigned by middle base). ` : ""}${e.miss ? `<span style="color:var(--warn)">${e.miss} residue(s) have no gnomAD data (filtered regions).</span>` : ""}</div>
      </details>
    </div>
    ${skipHTML}
    <div class="card-sec"><h3>ClinVar in this exon and its splice sites <span class="faint" style="text-transform:none;letter-spacing:0">(${esc(S.meta.clinvar)})</span></h3>
      <div class="cv-counts"><span class="h"></span><span class="h" style="color:var(--plp)">P/LP</span><span class="h" style="color:var(--blb)">B/LB</span>
      ${CV_GROUPS.map(([k, lab]) => `<span>${lab}</span><span class="num">${cnt(plpAll, k)}</span><span class="num">${cnt(blbAll, k)}</span>`).join("")}</div>
      ${exonCV.length ? `<div class="cv-list">${cvRows}</div>` : `<div class="note">No P/LP or B/LB variants here.</div>`}
    </div>
    ${tissueHTML}
    <div class="card-sec"><h3>Isoforms</h3><div class="kv">
      <span class="k">Protein-coding isoforms</span><span>${e.ntx}</span>
      <span class="k">Contain this exon exactly</span><span>${e.exactN}</span>
      <span class="k">Skip it</span><span>${e.skipN}</span>
      <span class="k">Alternative splice site</span><span>${e.altss ? "yes (an isoform uses a different boundary)" : "no"}</span></div></div>
    <div class="card-sec" style="display:flex;gap:6px;flex-wrap:wrap">
      <button class="btn primary" data-act="copy">Copy summary</button>
      <a class="btn" target="_blank" rel="noopener" href="https://gnomad.broadinstitute.org/region/${reg}?dataset=gnomad_r4">gnomAD</a>
      <a class="btn" target="_blank" rel="noopener" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${g.chrom}:${Math.min(e.gs, e.ge) - 50}-${Math.max(e.gs, e.ge) + 50}">UCSC</a>
    </div>
  </div>`;

  // remember which sections are expanded, across exons and genes
  S.open = S.open || {};
  root.querySelectorAll("details[data-key]").forEach((d) => {
    d.open = !!S.open[d.dataset.key];
    d.addEventListener("toggle", () => { S.open[d.dataset.key] = d.open; });
  });
  root.querySelectorAll(".trow[data-t]").forEach((r) => r.addEventListener("click", () => {
    const i = +r.dataset.t; onCmp?.(S.cmp.includes(i) ? S.cmp.filter((x) => x !== i) : [...S.cmp, i]);
  }));
  root.querySelectorAll("[data-nav]").forEach((b) => b.addEventListener("click", () => onSelect(e.i + +b.dataset.nav)));
  root.querySelector("[data-act=copy]").addEventListener("click", () => copy(summaryText(g, e, S, pT, tn, misPct, plpAll), "Summary copied"));
  root.querySelectorAll("[data-tip]").forEach((el) => { el.addEventListener("mousemove", (ev) => showTip(ev, el.dataset.tip)); el.addEventListener("mouseleave", hideTip); });
}

// -------------------------------------------------------------------------------------------------------------
function forestSVG(rows, C) {
  const W = 360, rowH = 24, ML = 82, MR = 100, H = rows.length * rowH + 18, xmax = 1.5;
  const x = (v) => ML + (Math.min(v, xmax) / xmax) * (W - ML - MR);
  let s = `<svg class="forest" viewBox="0 0 ${W} ${H}">`;
  for (const t of [0, 0.5, 1, 1.5]) s += `<line x1="${x(t)}" x2="${x(t)}" y1="4" y2="${H - 14}" stroke="${t === 1 ? C.line2 : C.line}" ${t === 1 ? "" : 'stroke-dasharray="2,3"'}/><text x="${x(t)}" y="${H - 3}" text-anchor="middle" class="muted-t">${t}</text>`;
  rows.forEach(([lab, v, col, gene, minExp], i) => {
    const y = 6 + i * rowH + rowH / 2;
    s += `<text x="0" y="${y + 4}">${lab}</text>`;
    if (gene != null && isFinite(gene)) s += `<line x1="${x(gene)}" x2="${x(gene)}" y1="${y - 9}" y2="${y + 9}" stroke="${col}" stroke-dasharray="3,2" opacity=".8"/>`;
    if (!v || v.oe == null) { s += `<text x="${ML}" y="${y + 4}" class="muted-t">no data</text>`; return; }
    const weak = v.e < minExp;
    s += `<line x1="${x(v.lo)}" x2="${x(v.up)}" y1="${y}" y2="${y}" stroke="${col}" stroke-width="5" stroke-linecap="round" opacity="${weak ? 0.2 : 0.35}"/>`;
    s += `<circle cx="${x(v.oe)}" cy="${y}" r="4.5" fill="${col}" stroke="${C.panel}" stroke-width="1.5" opacity="${weak ? 0.5 : 1}"/>`;
    if (v.up > xmax) s += `<path d="M${x(xmax) + 2},${y - 4}l5,4l-5,4z" fill="${col}"/>`;
    s += `<text x="${W - MR + 6}" y="${y + 4}" font-weight="600">${f2(v.oe)}</text><text x="${W - 2}" y="${y + 4}" text-anchor="end" class="muted-t">${v.o}/${v.e.toFixed(0)}</text>`;
  });
  return s + "</svg>";
}

// ClinGen SVI PVS1 decision tree, splicing branch (Abou Tayoun et al. 2018; Walker et al. 2023), for a variant
// predicted to cause skipping of this exon. Decision aid only.
function pvs1(g, e, s, rel, plpMis, S) {
  const inframe = s.frame === "in-frame";
  const steps = [];
  const pT = rel.v, relevant = pT == null ? null : pT >= 0.1;
  steps.push([relevant === false ? "no" : relevant ? "yes" : "na", `Exon in biologically relevant transcripts: ${relevant == null ? "no pext data" : relevant ? `yes (pext ${f2(pT)}, ${esc(rel.label)})` : `<b>doubtful</b> (pext ${f2(pT)} &lt; 0.1, ${esc(rel.label)})`}${S.tissue < 0 ? ` <span class="muted">· pick the disease tissue in the top bar</span>` : ""}`]);
  let outcome, cls;
  const path = { branch: null, crit: null, big: null, relevant };
  if (!inframe && s.nmd === true) {
    path.branch = "nmd";
    steps.push(["yes", "Reading frame disrupted and NMD predicted"]);
    outcome = relevant === false ? "PVS1 likely not applicable (exon rarely expressed)" : "PVS1 (Very Strong)"; cls = relevant === false ? "warn" : "bad";
  } else {
    // region critical? for in-frame: this exon; for NMD escape: this exon to the end of the protein
    let region, oe;
    if (inframe) { region = "this exon"; oe = e.mis; }
    else {
      const ds = g.exons.filter((x) => x.i >= e.i);
      const o = ds.reduce((a, x) => a + (x.mis?.o || 0), 0), ex = ds.reduce((a, x) => a + (x.mis?.e || 0), 0);
      const [lo, up] = oeCI(o, ex, 0.9); region = `exon ${e.num} to the C-terminus`; oe = { o, e: ex, oe: o / ex, lo, up };
    }
    const constrained = oe && oe.e >= 10 && oe.up < 0.6;
    const clin = plpMis.length >= 2;
    steps.push(["yes", inframe ? "Reading frame preserved (in-frame skipping)" : "Frameshift, but NMD escape predicted"]);
    const crit = constrained || clin;
    path.branch = inframe ? "inframe" : "escape"; path.crit = crit;
    steps.push([crit ? "yes" : "no", `Region critical to function (${region}): missense O/E ${oe ? `${f2(oe.oe)} (90% CI ${f2(oe.lo)}–${f2(oe.up)})` : "n/a"}${constrained ? " &lt; 0.6 upper bound" : ""}; ${plpMis.length} P/LP missense in exon${crit ? "" : " → not established"}`]);
    const frac = (s.aa_removed || 0) / g.prot_len;
    if (!crit) { steps.push([frac > 0.1 ? "yes" : "no", `Removes &gt; 10% of the protein: ${pct(frac, 1)}`]); path.big = frac > 0.1; }
    outcome = crit || frac > 0.1 ? "PVS1_Strong" : "PVS1_Moderate";
    if (relevant === false) outcome += " (consider downgrading: exon rarely expressed)";
    cls = crit || frac > 0.1 ? "bad" : "warn";
  }
  return `<div class="pvs1" style="margin-top:8px">
    <div style="font-weight:650;margin-bottom:3px">PVS1 (splicing)</div>
    ${steps.map(([k, t]) => `<div class="step ${k}"><span class="ic">${k === "yes" ? "✓" : k === "no" ? "✗" : "–"}</span><span>${t}</span></div>`).join("")}
    <div class="outcome">Suggests: <span style="color:var(--${cls})">${outcome}</span></div>
    ${pvs1Tree(path, cls)}
    <div class="fine">ClinGen SVI PVS1 tree (Abou Tayoun 2018; Walker 2023), assuming skipping of exon ${e.num}. A decision aid, not a classification.</div>
  </div>`;
}

// Compact map of the splicing branch of the PVS1 tree: every possible outcome with its conditions; this exon's row
// is highlighted (and the N/A row too when the exon looks absent from relevant transcripts).
function pvs1Tree(p, cls) {
  const active = p.branch === "nmd" ? 0 : p.crit ? 1 : p.big === true ? 2 : p.big === false ? 3 : -1;
  const rows = [
    ["Frameshift → NMD", "Very Strong"],
    ["No NMD (in-frame or escape) · critical region", "Strong"],
    ["No NMD · not critical · > 10% of protein", "Strong"],
    ["No NMD · not critical · ≤ 10% of protein", "Moderate"],
    ["Exon not in biologically relevant transcripts", "N/A"],
  ];
  return `<div class="pvs1-map">${rows.map(([cond, out], i) => {
    const on = i === active || (i === 4 && p.relevant === false);
    const col = i === 4 ? "warn" : cls;
    return `<div class="pm-row${on ? " on" : ""}" style="${on ? `--pm:var(--${col})` : ""}"><span>${cond}</span><span>${out}</span></div>`;
  }).join("")}</div>`;
}

function summaryText(g, e, S, pT, tn, misPct, plpAll) {
  const parts = [];
  parts.push(`${g.gene} exon ${e.num} (${g.tx_version}${g.refseq ? ` / ${g.refseq}` : ""}; c.${e.cs}-${e.ce}, p.${e.rs}-${e.re}, ${e.len} nt)`);
  parts.push(`missense O/E ${ciText(e.mis)} (obs ${e.mis?.o}, exp ${e.mis?.e?.toFixed(1)})${misPct != null ? `, more constrained than ${pct(1 - misPct)} of exons genome-wide` : ""}`);
  parts.push(`stop-gained O/E ${ciText(e.stop)}`);
  if (e.pos === "internal" && e.skip) parts.push(`skipping: ${e.skip.frame}, ${e.skip.hgvs_p}${e.skip.nmd === true ? ", NMD predicted" : e.skip.nmd === false && e.skip.frame !== "in-frame" ? ", NMD escape predicted" : ""}`);
  parts.push(`pext (${tn}) ${f2(pT)}`);
  parts.push(`in ${e.ntx - e.skipN}/${e.ntx} protein-coding isoforms`);
  const pl = plpAll.length; if (pl) parts.push(`${pl} ClinVar P/LP variant(s) in the exon or its splice sites`);
  if (e.low) parts.push("low power (expected missense < 10)");
  if (e.synout) parts.push(`synonymous ${e.synout} outlier (possible data artefact)`);
  return `${parts.join("; ")}. Source: exon-level constraint from gnomAD v4.1, GENCODE v39 (${location.href}).`;
}
