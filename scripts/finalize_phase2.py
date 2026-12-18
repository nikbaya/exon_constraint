"""Turn the Phase 2 Hail output into the all-transcript exon table, with built-in validation.

Validation (logged):
  1. assignment: coding annotations (missense / synonymous / stop_gained / start_lost) of each transcript are all
     assigned to an exon (n_assigned == n in transcript_totals)
  2. exon sums == per-transcript totals for every group
  3. canonical transcripts: equal to the Phase 1 exon table (independent check of the residue table)
  4. canonical transcripts: lof_classic / mis / syn totals equal the released coverage-corrected metrics

Run from the repo root:  python scripts/finalize_phase2.py --agg <exon_agg.tsv.bgz> --tx <transcript_totals.tsv.bgz>
Outputs: outputs/phase2/{exon_constraint.all_transcripts.gnomad_v4.1.tsv.gz,
                         exon_constraint.unique_exons.gnomad_v4.1.tsv.gz, finalize.log}
"""
import argparse

import numpy as np
import pandas as pd

from exon_constraint.config import OUT_DIR, TRANSCRIPT_METRICS
from exon_constraint.logs import Log
from exon_constraint.phase2 import DERIVED_GROUPS, PHASE2_GROUPS, dedupe_segments, finalize

CODING = ['missense_variant', 'synonymous_variant', 'stop_gained', 'start_lost']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--agg', required=True)
    ap.add_argument('--tx', required=True)
    args = ap.parse_args()
    out = OUT_DIR / 'phase2'
    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / 'finalize.log')
    agg = pd.read_csv(args.agg, sep='\t', compression='gzip')
    tx = pd.read_csv(args.tx, sep='\t', compression='gzip')
    catalog = pd.read_parquet(OUT_DIR / 'exon_catalog.gencode_v39.parquet')
    catalog = catalog[catalog['transcript'].isin(set(agg['transcript']))]

    c = tx[tx['annotation'].isin(CODING)]
    frac = c['n_assigned'].sum() / c['n'].sum()
    log(f'1. coding variant rows assigned to an exon: {frac:.6f} '
        f'({(c["n"] != c["n_assigned"]).sum():,} transcript x annotation cells with unassigned rows)')

    exons = finalize(agg, catalog)
    groups = list(PHASE2_GROUPS) + list(DERIVED_GROUPS)
    to_group = {a: g for g, anns in PHASE2_GROUPS.items() for a in anns}
    t = tx.assign(group=tx['annotation'].map(to_group)).dropna(subset=['group'])
    # exon sums vs transcript totals, restricted to assigned rows' annotations that are exon-local
    for g in ('mis', 'syn', 'stop_gained', 'splice_donor', 'splice_acceptor'):
        tot = t[t['group'] == g].groupby('transcript')['exp'].sum()
        ex = exons.groupby('transcript')[f'exp_{g}'].sum().reindex(tot.index)
        log(f'2. {g}: exon exp sum == transcript total for {np.isclose(ex, tot, rtol=1e-6).mean():.4f} of {len(tot):,} transcripts')

    p1 = OUT_DIR / 'exon_constraint.canonical.gnomad_v4.1.parquet'
    if p1.exists():
        ph1 = pd.read_parquet(p1)
        m = ph1.merge(exons, on=['transcript', 'coding_exon_rank'], suffixes=('_p1', ''))
        for g in ('mis', 'syn', 'stop_gained'):
            for v in ('obs', 'exp'):
                same = np.isclose(m[f'{v}_{g}_p1'], m[f'{v}_{g}'], rtol=1e-3, atol=0.01).mean()
                log(f'3. canonical exons, {v}_{g}: Phase 2 == Phase 1 for {same:.4f} of {len(m):,} exons')
    rel = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip')
    s = exons.groupby('transcript')[[f'{v}_{g}' for g in ('mis', 'syn', 'lof_classic') for v in ('obs', 'exp')]].sum()
    s = s.join(rel.set_index('transcript'), how='inner')
    for g, r in (('mis', 'mis'), ('syn', 'syn'), ('lof_classic', 'lof_classic')):
        ok = s[f'{r}.observed_variants'].notna()
        same = np.isclose(s.loc[ok, f'exp_{g}'], s.loc[ok, f'{r}.expected_variants'], rtol=1e-3).mean()
        log(f'4. canonical {g}: exon exp sum == release for {same:.4f} of {ok.sum():,} transcripts')

    exons.to_csv(out / 'exon_constraint.all_transcripts.gnomad_v4.1.tsv.gz', sep='\t', index=False, float_format='%.6g')
    uniq = dedupe_segments(exons[exons['transcript_type'] == 'protein_coding'])
    log(f'Unique coding exons (gene x CDS segment x frame): {len(uniq):,}; rows where transcripts disagree: '
        f'{uniq["counts_differ"].sum():,}')
    uniq.to_csv(out / 'exon_constraint.unique_exons.gnomad_v4.1.tsv.gz', sep='\t', index=False, float_format='%.6g')


if __name__ == '__main__':
    main()
