"""External check on non-canonical transcripts + public-data estimates for alternative exons.

The public gnomAD v4.1 constraint table (gs://gcp-public-data--gnomad/release/4.1/constraint/, ALL Ensembl + RefSeq
transcripts) gives transcript-level obs / exp for every transcript. For a non-canonical protein-coding transcript T:

  * "subset" transcripts: every CDS segment of T is a canonical CDS segment read in the same frame (same c. position
    mod 3). Then T's missense / synonymous obs and exp must equal the sum of our canonical-exon values over T's
    segments, except for the few codons that straddle junctions T does not share with the canonical transcript
    (their amino acid changes). This is an exact, independent check of the exon values on transcripts the exon table
    was not built from.
  * "one novel exon" transcripts: all segments but one are canonical in-frame. Then
        novel exon obs / exp  ~=  release(T) - sum of shared canonical exons
    gives a public-data estimate for an exon absent from the canonical transcript (same junction-codon caveat; the
    estimate is noisy when the shared part is large relative to the novel exon).

VERSION CAVEAT: the public table is the original v4.1 constraint release (2024-04). The residue table, and so the
exon table, matches the later *coverage-corrected* release (local TRANSCRIPT_METRICS, canonical transcripts only),
which changed site filtering (observed) and expected counts. On canonical transcripts the two versions have identical
observed counts in only ~35% of genes and nearly never identical expected counts. So:
  * checks use only "version-matched" genes: canonical missense AND synonymous observed identical in both versions;
  * observed must then match exactly (junction codons aside);
  * expected is compared after rescaling by the gene's canonical exp ratio (public / coverage-corrected), which
    assumes the coverage correction scales a gene's exons uniformly (approximate).
The clean route to alternative-exon values is the coverage-corrected table for ALL transcripts (not public) or the
per-variant HT (Phase 2).

Run from the repo root:  python scripts/check_alt_transcripts.py [--genes TTN,DMD]
Inputs: data/downloads/gnomad_v4.1_constraint_all_transcripts/gnomad.v4.1.constraint_metrics.tsv
        (curl https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv)
Outputs: outputs/alt_transcripts/{check.log, subset_transcripts.tsv.gz, novel_exon_estimates.tsv.gz}
"""
import argparse

import numpy as np
import pandas as pd

from exon_constraint.config import OUT_DIR, REPO, TRANSCRIPT_METRICS
from exon_constraint.logs import Log
from exon_constraint.stats import add_oe_columns

PUBLIC = REPO / 'data' / 'downloads' / 'gnomad_v4.1_constraint_all_transcripts' / 'gnomad.v4.1.constraint_metrics.tsv'
OUT = OUT_DIR / 'alt_transcripts'
GROUPS = ('mis', 'syn')


def classify(catalog, exons):
    """Per non-canonical protein_coding transcript of genes in the exon table: shared / novel segment counts."""
    canon = exons[['gene_id', 'segment_id', 'c_start'] + [f'{k}_{g}' for g in GROUPS for k in ('obs', 'exp')]
                  + ['transcript']].rename(columns={'c_start': 'canon_c_start', 'transcript': 'canonical'})
    alt = catalog[(catalog['transcript_type'] == 'protein_coding') & ~catalog['is_canonical']
                  & catalog['gene_id'].isin(set(exons['gene_id']))]
    m = alt.merge(canon, on=['gene_id', 'segment_id'], how='left')
    m['shared'] = m['canon_c_start'].notna() & ((m['c_start'] - m['canon_c_start']) % 3 == 0)
    g = m.groupby('transcript')
    per = g.agg(gene=('gene', 'first'), canonical=('canonical', 'first'), n_seg=('segment_id', 'size'),
                n_shared=('shared', 'sum'), cds_start_nf=('cds_start_nf', 'first'), cds_end_nf=('cds_end_nf', 'first'))
    per = per.join(m[m['shared']].groupby('transcript')[[f'{k}_{g}' for g in GROUPS for k in ('obs', 'exp')]].sum())
    per['category'] = np.select([per['n_shared'] == per['n_seg'], per['n_seg'] - per['n_shared'] == 1],
                                ['subset', 'one_novel_exon'], 'other')
    return per.reset_index(), m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes', help='comma-separated genes to print per-transcript detail for')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    log = Log(OUT / 'check.log')
    exons = pd.read_parquet(OUT_DIR / 'exon_constraint.canonical.gnomad_v4.1.parquet')
    catalog = pd.read_parquet(OUT_DIR / 'exon_catalog.gencode_v39.parquet')
    pub = pd.read_csv(PUBLIC, sep='\t', low_memory=False)
    pub = pub[pub['transcript'].str.startswith('ENST')]
    log(f'Public table: {len(pub):,} Ensembl transcripts')

    # version comparison on canonical transcripts
    cc = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip')
    vm = cc.merge(pub, on='transcript', suffixes=('_cc', '_pub'))
    for a, b in (('mis.observed_variants', 'mis.obs'), ('mis.expected_variants', 'mis.exp'),
                 ('syn.observed_variants', 'syn.obs'), ('syn.expected_variants', 'syn.exp')):
        r = (vm[a] / vm[b]).replace([np.inf, -np.inf], np.nan).dropna()
        log(f'Canonical {a}: coverage-corrected / public median {r.median():.4f} (5-95%: {r.quantile(.05):.3f}-'
            f'{r.quantile(.95):.3f}); identical {np.isclose(vm[a], vm[b], rtol=1e-6).mean():.3f}')
    vm['obs_match'] = (vm['mis.observed_variants'] == vm['mis.obs']) & (vm['syn.observed_variants'] == vm['syn.obs'])
    vm['s_exp_mis'] = vm['mis.exp'] / vm['mis.expected_variants']
    vm['s_exp_syn'] = vm['syn.exp'] / vm['syn.expected_variants']
    matched = vm.loc[vm['obs_match'], ['gene_id_cc', 's_exp_mis', 's_exp_syn']].rename(columns={'gene_id_cc': 'gene_id'})
    log(f'Version-matched genes (canonical mis + syn observed identical): {len(matched):,} / {len(vm):,}')

    per, segs = classify(catalog, exons)
    log('Non-canonical protein_coding transcripts by category:\n' + per['category'].value_counts().to_string())
    cols = {f'{k}_{g}': f'{g}.{k}' for g in GROUPS for k in ('obs', 'exp')}
    per = per.merge(pub[['transcript'] + list(cols.values())].rename(columns={v: f'release_{k}' for k, v in cols.items()}),
                    on='transcript', how='inner')
    log(f'... with public release values: {len(per):,}')

    gid = catalog.drop_duplicates('transcript').set_index('transcript')['gene_id']
    per['gene_id'] = per['transcript'].map(gid)
    per = per.merge(matched, on='gene_id', how='left')
    per['version_matched'] = per['s_exp_mis'].notna()
    for g in GROUPS:                       # expected rescaled into the public release's version
        per[f'exp_{g}_rescaled'] = per[f'exp_{g}'] * per[f's_exp_{g}']

    # ---- subset transcripts: prediction vs release, version-matched genes
    sub = per[(per['category'] == 'subset') & per['version_matched']].copy()
    rows = []
    for g in GROUPS:
        for k, pred_col in (('obs', f'obs_{g}'), ('exp', f'exp_{g}_rescaled')):
            pred, rel = sub[pred_col], sub[f'release_{k}_{g}']
            ok = rel.notna() & (rel > 0)
            ratio = pred[ok] / rel[ok]
            rows.append(dict(value=f'{g} {k}', n=int(ok.sum()), exact=np.isclose(pred[ok], rel[ok], rtol=1e-6).mean(),
                             median_ratio=ratio.median(), within_1pct=(np.abs(ratio - 1) < 0.01).mean(),
                             within_5pct=(np.abs(ratio - 1) < 0.05).mean(), p5=ratio.quantile(0.05),
                             p95=ratio.quantile(0.95)))
    log(f'\n"Subset" transcripts in version-matched genes (all segments canonical, same frame): predicted / release '
        f'(obs: sum of canonical exons; exp: same, rescaled by the gene\'s canonical version ratio)\n'
        + pd.DataFrame(rows).to_string(index=False, float_format='%.4f'))
    sub['n_novel_junctions'] = sub['n_seg'] - 1  # upper bound on junctions; exact shared-junction count below
    sub.to_csv(OUT / 'subset_transcripts.tsv.gz', sep='\t', index=False, float_format='%.6g')

    # ---- one-novel-exon transcripts: release - shared
    one = per[(per['category'] == 'one_novel_exon') & per['version_matched']].copy()
    for g in GROUPS:                       # subtract the shared part in the public version's units
        one[f'exp_{g}'] = one[f'exp_{g}_rescaled']
    novel = segs[~segs['shared'] & segs['transcript'].isin(set(one['transcript']))][
        ['transcript', 'gene', 'gene_id', 'segment_id', 'exon_id', 'coding_exon_rank', 'n_coding_exons', 'position',
         'cds_len', 'frame_class', 'in_canonical', 'n_pc_tx_exact']]
    est = novel.merge(one[['transcript', 'canonical'] + [c for c in one.columns if c.startswith(('obs_', 'exp_', 'release_'))]],
                      on='transcript')
    for g in GROUPS:
        for k in ('obs', 'exp'):
            est[f'{k}_{g}'] = est[f'release_{k}_{g}'] - est[f'{k}_{g}']
    est = est.drop(columns=[c for c in est.columns if c.startswith('release_')])
    est['estimate_ok'] = (est[[f'exp_{g}' for g in GROUPS]] > 0).all(axis=1) & \
                         (est[[f'obs_{g}' for g in GROUPS]] >= 0).all(axis=1) & est[[f'exp_{g}' for g in GROUPS]].notna().all(axis=1)
    est = add_oe_columns(est, GROUPS)
    # expected missense per coding base should look like canonical exons' (~0.4); a sanity flag for the subtraction
    est['exp_mis_per_nt'] = est['exp_mis'] / est['cds_len']
    canon_rate = (exons['exp_mis'] / exons['cds_len'].replace(0, np.nan)).median()
    log(f'\n"One novel exon" transcripts (version-matched genes; values in the PUBLIC release\'s version, approximate): {len(one):,}; novel exons estimated: {len(est):,}; usable '
        f'(exp > 0, obs >= 0): {est["estimate_ok"].sum():,}; distinct novel segments: '
        f'{est.loc[est.estimate_ok, "segment_id"].nunique():,}')
    ok = est[est['estimate_ok'] & (est['cds_len'] >= 30)]
    log(f'  expected missense per coding nt: novel exons (>= 30 nt) median {ok["exp_mis_per_nt"].median():.3f} '
        f'(IQR {ok["exp_mis_per_nt"].quantile(0.25):.3f}-{ok["exp_mis_per_nt"].quantile(0.75):.3f}) vs canonical '
        f'exons {canon_rate:.3f}')
    syn = ok[ok['exp_syn'] >= 10]
    log(f'  synonymous O/E of novel exons with exp_syn >= 10 (n = {len(syn):,}): median {syn["oe_syn"].median():.3f}, '
        f'pooled {syn["obs_syn"].sum() / syn["exp_syn"].sum():.3f}')
    mis = ok[ok['exp_mis'] >= 10]
    log(f'  missense O/E of novel exons with exp_mis >= 10 (n = {len(mis):,}): median {mis["oe_mis"].median():.3f} '
        f'(canonical exons: {exons.loc[exons.exp_mis >= 10, "oe_mis"].median():.3f})')
    est.to_csv(OUT / 'novel_exon_estimates.tsv.gz', sep='\t', index=False, float_format='%.6g')

    if args.genes:
        pd.set_option('display.width', 250)
        for gene in args.genes.split(','):
            d = per[per['gene'] == gene]
            log(f'\n{gene}: {len(d)} non-canonical transcripts with release values')
            show = ['transcript', 'category', 'n_seg', 'n_shared'] + [f'{s}{k}_{g}' for g in GROUPS for k in ('obs', 'exp')
                                                                     for s in ('', 'release_')]
            log(d[show].to_string(index=False, float_format='%.1f'))
    log(f'Wrote {OUT}')


if __name__ == '__main__':
    main()
