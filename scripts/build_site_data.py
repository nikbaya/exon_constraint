"""Build the static website data (site/data/) from the exon table and annotations.

Writes:
  site/data/meta.json          versions, tissue list, column notes
  site/data/genes.json         search index: one row per gene
  site/data/g/<ENSG>.json      one file per gene: transcript structure, exons (columnar), ClinVar, alt exons
  site/data/exon_constraint.canonical.gnomad_v4.1.tsv.gz   copy of the full exon table (site download link)

Run from the repo root:  PYTHONPATH=. python scripts/build_site_data.py [--genes TP53,SCN2A]
Needs outputs/exon_constraint.canonical.gnomad_v4.1.parquet, outputs/exon_catalog.gencode_v39.parquet and (for
per-tissue pext) outputs/cache/exon_pext_tissues.parquet (see exon_constraint.site.exon_pext_by_tissue).
Nothing here reads SpliceAI2 scores (their terms forbid redistribution).
"""
import argparse
import shutil
import gzip
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

from exon_constraint.config import CLINVAR, DATA_DIR, GTF, OUT_DIR, PEXT, REPO, TRANSCRIPT_METRICS
from exon_constraint.gtf import load_gtf
from exon_constraint.sequence import load_cds_sequences
from exon_constraint.site import (BLB, PLP, STARS, clinvar_category, junctions_c, nmd_escape_from, short_hgvs,
                                  skip_effect)

SITE_DATA = REPO / 'site' / 'data'
HGNC = DATA_DIR / 'annotations' / 'hgnc_complete_set_2026-03-06.tsv.gz'
PEXT_TISSUES = OUT_DIR / 'cache' / 'exon_pext_tissues.parquet'
VISUALISER_INDEX = REPO.parent / 'interface_constraint_visualiser' / 'data' / 'index.json'
FULL_TABLE = 'exon_constraint.canonical.gnomad_v4.1.tsv.gz'
CV_KEEP_BLB = {'mis', 'inframe', 'splice', 'splreg', 'non', 'fs', 'start'}


def r(x, d=3):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return None
    return round(float(x), d)


TISSUE_NAMES = {
    'Brain_Anteriorcingulatecortex_BA24': 'Brain - Anterior cingulate cortex (BA24)',
    'Brain_Caudate_basalganglia': 'Brain - Caudate (basal ganglia)', 'Brain_FrontalCortex_BA9': 'Brain - Frontal cortex (BA9)',
    'Brain_Nucleusaccumbens_basalganglia': 'Brain - Nucleus accumbens (basal ganglia)',
    'Brain_Putamen_basalganglia': 'Brain - Putamen (basal ganglia)', 'Brain_Spinalcord_cervicalc_1': 'Brain - Spinal cord (C1)',
    'Brain_Substantianigra': 'Brain - Substantia nigra', 'Cells_Culturedfibroblasts': 'Cultured fibroblasts',
    'Cells_EBV_transformedlymphocytes': 'EBV-transformed lymphocytes', 'Skin_NotSunExposed_Suprapubic': 'Skin - Not sun exposed',
    'Skin_SunExposed_Lowerleg': 'Skin - Sun exposed', 'SmallIntestine_TerminalIleum': 'Small intestine - Terminal ileum',
    'Esophagus_GastroesophagealJunction': 'Esophagus - GE junction', 'Adipose_Visceral_Omentum': 'Adipose - Visceral',
    'MinorSalivaryGland': 'Minor salivary gland', 'Breast_MammaryTissue': 'Breast', 'WholeBlood': 'Whole blood',
    'Kidney_Cortex': 'Kidney - Cortex', 'AdrenalGland': 'Adrenal gland', 'Muscle_Skeletal': 'Skeletal muscle'}


def clean(o):
    """NaN / numpy scalars -> JSON-safe values, recursively."""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return None if not math.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def tissue_label(t):
    if t in TISSUE_NAMES:
        return TISSUE_NAMES[t]
    parts = t.split('_', 1)
    parts = [re.sub(r'(?<=[a-z])(?=[A-Z])', ' ', x) for x in parts]
    return parts[0] + (' - ' + parts[1][0].lower() + parts[1][1:] if len(parts) > 1 else '')


def mane_plus_clinical():
    out = set()
    with gzip.open(GTF, 'rt') as fh:
        for line in fh:
            if 'MANE_Plus_Clinical' in line and '\ttranscript\t' in line:
                out.add(re.search(r'transcript_id "([^".]+)', line).group(1))
    return out


def load_hgnc():
    h = pd.read_csv(HGNC, sep='\t', low_memory=False,
                    usecols=['symbol', 'name', 'alias_symbol', 'prev_symbol', 'ensembl_gene_id', 'mane_select'])
    h['refseq'] = h['mane_select'].str.extract(r'\|(NM_[\d.]+)')[0]
    h['aliases'] = (h['alias_symbol'].fillna('') + '|' + h['prev_symbol'].fillna('')).str.strip('|')
    return h.dropna(subset=['ensembl_gene_id']).drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id')


def load_clinvar(genes):
    cols = ['Type', 'Name', 'GeneSymbol', 'ClinicalSignificance', 'ReviewStatus', 'Assembly', 'Chromosome', 'Start',
            'Stop', 'VariationID', 'PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF']
    cv = pd.read_csv(CLINVAR, sep='\t', compression='gzip', low_memory=False, usecols=cols)
    cv = cv[(cv['Assembly'] == 'GRCh38') & cv['GeneSymbol'].isin(genes)
            & cv['Type'].isin(['single nucleotide variant', 'Deletion', 'Duplication', 'Insertion', 'Indel'])
            & ((cv['Stop'] - cv['Start']) < 50)]
    cv['sig'] = np.where(cv['ClinicalSignificance'].isin(PLP), 'P',
                         np.where(cv['ClinicalSignificance'].isin(BLB), 'B', None))
    cv = cv[cv['sig'].notna()].copy()
    cv['cat'] = cv['Name'].map(clinvar_category)
    cv = cv[(cv['sig'] == 'P') | cv['cat'].isin(CV_KEEP_BLB)]
    cv['stars'] = cv['ReviewStatus'].map(STARS).fillna(0).astype(int)
    cv['label'] = cv['Name'].map(short_hgvs)
    cv['label'] = cv['label'].where(cv['label'] != '', cv['Name'].str.slice(0, 60))
    cv['chrom'] = 'chr' + cv['Chromosome'].astype(str)
    snv = cv['Type'] == 'single nucleotide variant'
    cv['ref'] = np.where(snv, cv['ReferenceAlleleVCF'], '')
    cv['alt'] = np.where(snv, cv['AlternateAlleleVCF'], '')
    return cv.drop_duplicates('VariationID')


Q = '0123456789abcdef'


def write_overview(ex, rel):
    """site/data/overview.json: per gene, gene-level and most-constrained-exon missense O/E plus a compact exon strip
    (q: one char per coding exon = missense O/E in 16 bins over 0-1.5, '.' = low power / data artefact;
    w: exon lengths in residues, base 36, '.'-separated)."""
    rows = []
    for tx, e in ex.groupby('transcript', sort=False):
        g0 = e.iloc[0]
        m = rel.loc[tx] if tx in rel.index else None
        ok = ~e['low_power'].astype(bool) & (e['syn_outlier'].fillna('') == '') & e['oe_mis'].notna()
        q = ''.join(Q[min(15, int(v / 1.5 * 16))] if k else '.' for v, k in zip(e['oe_mis'].fillna(0), ok))
        w = '.'.join(np.base_repr(max(1, round((b - a + 1) / 3)), 36).lower() for a, b in zip(e['c_start'], e['c_end']))
        best = e[ok].sort_values('oe_ci_upper_mis').head(1)
        rows.append([g0['gene'], r(None if m is None else m.get('mis.oe_ci.upper')),
                     r(None if m is None else m.get('lof_hc.oe_ci.upper')),
                     None if best.empty else int(best['exon_number'].iat[0]),
                     None if best.empty else r(best['oe_mis'].iat[0]), None if best.empty else r(best['oe_ci_upper_mis'].iat[0]),
                     int((e.loc[ok, 'oe_ci_upper_mis'] < 0.6).sum()), q, w, int(e['exon_number'].iat[0])])
    rows.sort(key=lambda x: x[0])
    with open(SITE_DATA / 'overview.json', 'w') as fh:
        json.dump(clean(dict(cols=['gene', 'misoeuf', 'loeuf', 'best_exon', 'best_oe', 'best_up', 'n_constrained', 'q', 'w', 'first_exon'],
                             rows=rows)), fh, separators=(',', ':'), allow_nan=False)
    print(f'Wrote overview for {len(rows):,} genes')


def copy_full_table(n_exons):
    """Copy the released exon table next to the site data so the site can link to it (no SpliceAI2 columns)."""
    dst = SITE_DATA / FULL_TABLE
    shutil.copyfile(OUT_DIR / FULL_TABLE, dst)
    return dict(file=f'data/{FULL_TABLE}', mb=round(dst.stat().st_size / 1e6), n_exons=n_exons)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes', help='comma-separated symbols (quick build of a subset)')
    ap.add_argument('--overview-only', action='store_true', help='only rewrite site/data/overview.json')
    args = ap.parse_args()
    t0 = time.time()
    (SITE_DATA / 'g').mkdir(parents=True, exist_ok=True)

    ex = pd.read_parquet(OUT_DIR / 'exon_constraint.canonical.gnomad_v4.1.parquet')
    # genome-wide percentiles of exon O/E (well-powered exons), for "more constrained than x% of exons"
    qs = np.linspace(0, 1, 101)
    pct = {}
    for g, min_exp in [('mis', 10), ('stop_gained', 5), ('syn', 10)]:
        v = ex.loc[(ex[f'exp_{g}'] >= min_exp) & (ex['syn_outlier'].fillna('') == ''), f'oe_{g}'].dropna()
        pct[g] = dict(min_exp=min_exp, n=int(len(v)), q=[round(float(x), 4) for x in np.quantile(v, qs)])
    vis = {}
    if VISUALISER_INDEX.exists():
        for p_ in json.loads(VISUALISER_INDEX.read_text())['proteins']:
            vis[p_['s']] = p_['u']
    if args.genes:
        ex = ex[ex['gene'].isin(args.genes.split(','))]
    ex = ex.sort_values(['transcript', 'coding_exon_rank']).reset_index(drop=True)
    if args.overview_only:
        write_overview(ex, pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip').set_index('transcript'))
        return
    txs = ex['transcript'].unique()
    print(f'{len(txs):,} transcripts, {len(ex):,} exons')

    gtf = load_gtf()
    tinfo = gtf['transcripts'].set_index('transcript')
    gexons = gtf['exons'][gtf['exons']['transcript'].isin(set(txs))].sort_values(['transcript', 'exon_number'])
    seqs = load_cds_sequences(ex[['transcript', 'chrom', 'cds_start', 'cds_end', 'strand']])
    seqs = seqs.set_index('transcript')['cds_seq'].to_dict()
    mpc = mane_plus_clinical()

    cat = pd.read_parquet(OUT_DIR / 'exon_catalog.gencode_v39.parquet',
                          columns=['gene_id', 'transcript', 'segment_id', 'chrom', 'cds_start', 'cds_end', 'strand',
                                   'in_canonical', 'is_mane_select', 'cds_start_nf', 'cds_end_nf'])
    cat = cat[cat['gene_id'].isin(set(ex['gene_id']))]
    cat['mpc'] = cat['transcript'].isin(mpc)

    rel = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip').set_index('transcript')
    hgnc = load_hgnc()

    pext_t, tissues = None, []
    if PEXT_TISSUES.exists():
        pext_t = pd.read_parquet(PEXT_TISSUES)
        tissues = [c for c in pext_t.columns if c not in ('transcript', 'coding_exon_rank', 'exp_prop_mean')]
        pext_t = pext_t.set_index(['transcript', 'coding_exon_rank'])
    else:
        print(f'WARNING: {PEXT_TISSUES} missing; per-tissue pext omitted')
    pext_mean = pd.read_parquet(OUT_DIR / 'sanity' / 'exon_pext.parquet').set_index(['transcript', 'coding_exon_rank'])

    cv = load_clinvar(set(ex['gene']))
    cv_by_gene = {g: d for g, d in cv.groupby('GeneSymbol')}
    gex_by_tx = {t: d for t, d in gexons.groupby('transcript', sort=False)}
    cat_by_gene = {g: d for g, d in cat[~cat['in_canonical']].groupby('gene_id', sort=False)}
    print(f'ClinVar: {len(cv):,} P/LP + B/LB records kept ({time.time() - t0:.0f}s)')

    index = []
    for tx, e in ex.groupby('transcript', sort=False):
        g0 = e.iloc[0]
        gene, gene_id, strand = g0['gene'], g0['gene_id'], g0['strand']
        te = gex_by_tx[tx]
        tx_exons = [[int(a), int(b)] for a, b in zip(te['start'], te['end'])]   # transcript order
        lens = [b - a + 1 for a, b in tx_exons]
        # 5' UTR length: mRNA nt before the first CDS base
        first_cds = int(e['cds_start'].iat[0]) if strand == '+' else int(e['cds_end'].iat[0])
        off = 0
        for (a, b), L in zip(tx_exons, lens):
            if a <= first_cds <= b:
                off += (first_cds - a) if strand == '+' else (b - first_cds)
                break
            off += L
        jn = junctions_c(lens, off)
        cds = seqs[tx]
        skip = []
        for _, x in e.iterrows():
            if x['position'] != 'internal':
                skip.append(None)
                continue
            try:
                s = skip_effect(cds, int(x['c_start']), int(x['c_end']), jn)
                skip.append({k: s.get(k) for k in ('frame', 'hgvs_p', 'aa_removed', 'nmd', 'ptc_c', 'note')})
            except Exception as err:   # never let one odd transcript stop the build
                print(f'skip_effect failed: {gene} exon {x["exon_number"]}: {err}')
                skip.append(None)

        def grp(gname):
            return [[None if pd.isna(o) else int(o), r(x, 2), r(oe), r(lo), r(up)] for o, x, oe, lo, up in
                    zip(e[f'obs_{gname}'], e[f'exp_{gname}'], e[f'oe_{gname}'], e[f'oe_ci_lower_{gname}'],
                        e[f'oe_ci_upper_{gname}'])]

        keys = list(zip(e['transcript'], e['coding_exon_rank']))
        pm = [r(pext_mean['pext_mean'].get(k), 3) for k in keys]
        pt = None
        if pext_t is not None:
            sub = pext_t.reindex(keys)[tissues].to_numpy()
            pt = [[None if not np.isfinite(v) else int(round(100 * v)) for v in row] for row in sub]

        # coding segments of other protein-coding transcripts not overlapping any canonical coding exon
        c = cat_by_gene.get(gene_id)
        alt = []
        if c is not None and len(c):
            cs, ce = e['cds_start'].to_numpy(), e['cds_end'].to_numpy()
            for sid, d in c.groupby('segment_id'):
                a, b = int(d['cds_start'].iat[0]), int(d['cds_end'].iat[0])
                if ((a <= ce) & (b >= cs)).any():
                    continue
                alt.append([a, b, int(d['transcript'].nunique()), d['transcript'].iat[0], bool(d['mpc'].any())])
        alt.sort()

        m = rel.loc[tx] if tx in rel.index else None
        gmet = {}
        if m is not None:
            for k, col in [('mis', 'mis'), ('lof', 'lof_hc'), ('syn', 'syn')]:
                gmet[k] = [r(m.get(f'{col}.oe')), r(m.get(f'{col}.oe_ci.lower')), r(m.get(f'{col}.oe_ci.upper'))]
            gmet['pLI'] = r(m.get('pLI'))
        h = hgnc.loc[gene_id] if gene_id in hgnc.index else None

        cvd = cv_by_gene.get(gene)
        clinvar = []
        if cvd is not None:
            cvd = cvd[cvd['chrom'] == g0['chrom']]
            lo_, hi_ = min(a for a, _ in tx_exons) - 2000, max(b for _, b in tx_exons) + 2000
            cvd = cvd[(cvd['PositionVCF'] >= lo_) & (cvd['PositionVCF'] <= hi_)].sort_values('PositionVCF')
            clinvar = [[int(p), s, k, int(st), lab, int(v), rf, al] for p, s, k, st, lab, v, rf, al in
                       zip(cvd['PositionVCF'], cvd['sig'], cvd['cat'], cvd['stars'], cvd['label'], cvd['VariationID'],
                           cvd['ref'], cvd['alt'])]

        prot_len = int(e['res_last'].max()) if e['res_last'].notna().any() else int(e['c_end'].max() // 3)
        doc = dict(
            gene=gene, gene_id=gene_id, name=None if h is None else h['name'], transcript=tx,
            tx_version=tinfo.at[tx, 'transcript_version'], refseq=None if h is None else h['refseq'],
            uniprot=g0['uniprot_id'], vis=vis.get(gene), chrom=g0['chrom'], strand=strand, cds_len=int(e['c_end'].max()),
            prot_len=prot_len, mane=bool(g0['is_mane_select']), gene_oe=gmet,
            tx_exons=tx_exons, cds_off=off, junctions=jn, nmd_from=nmd_escape_from(jn),
            ex=dict(
                n=e['exon_number'].astype(int).tolist(), cs=e['c_start'].astype(int).tolist(),
                ce=e['c_end'].astype(int).tolist(),
                rs=[None if pd.isna(v) else int(v) for v in e['res_first']],
                re=[None if pd.isna(v) else int(v) for v in e['res_last']],
                gs=e['cds_start'].astype(int).tolist(), ge=e['cds_end'].astype(int).tolist(),
                pos=e['position'].tolist(), mis=grp('mis'), stop=grp('stop_gained'), syn=grp('syn'),
                low=e['low_power'].astype(bool).tolist(), synout=e['syn_outlier'].fillna('').tolist(),
                miss=e['n_residues_missing'].astype(int).tolist(), split=e['n_split_codons'].astype(int).tolist(),
                ntx=e['n_pc_tx_gene'].astype(int).tolist(), skip_n=e['n_pc_tx_skipping'].astype(int).tolist(),
                exact_n=e['n_pc_tx_exact'].astype(int).tolist(), altss=e['alt_splice_site'].astype(bool).tolist(),
                pext=pm, pt=pt, skip=skip),
            alt=alt, clinvar=clinvar)
        with open(SITE_DATA / 'g' / f'{gene_id}.json', 'w') as fh:
            json.dump(clean(doc), fh, separators=(',', ':'), allow_nan=False)
        gl, gu = min(a for a, _ in tx_exons), max(b for _, b in tx_exons)
        index.append([gene, gene_id, tx, doc['refseq'] or '', g0['chrom'], gl, gu,
                      '' if h is None else h['aliases'], len(e), gmet.get('lof', [None] * 3)[2],
                      gmet.get('mis', [None] * 3)[2], '' if h is None else (h['name'] or '')])

    index.sort(key=lambda x: x[0])
    with open(SITE_DATA / 'genes.json', 'w') as fh:
        json.dump(clean(dict(cols=['gene', 'gene_id', 'transcript', 'refseq', 'chrom', 'start', 'end', 'aliases',
                             'n_exons', 'loeuf', 'misoeuf', 'name'], rows=index)), fh, separators=(',', ':'), allow_nan=False)
    meta = dict(
        built=time.strftime('%Y-%m-%d'), gnomad='v4.1 (coverage-corrected constraint)', gencode='v39',
        clinvar=Path(CLINVAR).name.replace('variant_summary_', '').replace('.txt.gz', ''),
        pext='gnomAD v4.1 pext, GTEx v10', tissues=tissues, tissue_labels=[tissue_label(t) for t in tissues],
        n_genes=len(index), pct=pct, download=copy_full_table(len(ex)))
    (SITE_DATA / 'meta.json').write_text(json.dumps(meta, indent=1))
    if not args.genes:
        write_overview(ex, rel)
    print(f'Wrote {len(index):,} genes to {SITE_DATA} ({time.time() - t0:.0f}s)')


if __name__ == '__main__':
    main()
