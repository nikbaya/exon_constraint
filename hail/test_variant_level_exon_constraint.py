"""End-to-end test of hail/variant_level_exon_constraint.py on a synthetic per-variant table.

Builds a fake table with the expected schema (locus, alleles, transcript, annotation, calibrate_mu.observed_variants,
expected_variants) over toy transcripts on both strands, including an intron shorter than 2 x FLANK so exon windows
overlap, runs the Hail job, and compares every variant's exon and the sums with the pure-Python reference rule
(exon_constraint.phase2.choose_exon).

Run (needs Java + hail; env exon_constraint_hail):  python hail/test_variant_level_exon_constraint.py
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hail as hl  # noqa: E402

from exon_constraint import phase2  # noqa: E402
import variant_level_exon_constraint as job  # noqa: E402

# toy catalog: A (+) exons 1000-1100, 1110-1200 (9-nt intron), 1500-1600; B (+) skips A's middle exon;
# C (-) on the same region, exons 1000-1100 and 1500-1600
EXONS = [('A', '+', [(1000, 1100), (1110, 1200), (1500, 1600)]),
         ('B', '+', [(1000, 1100), (1500, 1600)]),
         ('C', '-', [(1500, 1600), (1000, 1100)])]       # transcript order (5' -> 3')
ANNOTS = ['missense_variant', 'synonymous_variant', 'stop_gained', 'splice_donor_variant',
          'splice_acceptor_variant', 'splice_region_variant', 'intron_variant']


def toy_intervals():
    rows = []
    for t, strand, exons in EXONS:
        for r, (s, e) in enumerate(exons):
            rows.append(dict(transcript=t, gene='G', gene_id='G', transcript_type='protein_coding', is_canonical=t == 'A',
                             is_mane_select=t == 'A', coding_exon_rank=r, exon_id=f'{t}{r}', segment_id=f'{s}-{e}',
                             chrom='chr1', strand=strand, exon_start=s, exon_end=e, cds_start=s, cds_end=e, phase=0,
                             c_start=1))
    return phase2.exon_intervals(pd.DataFrame(rows), None)


def toy_variants(seed=0, n=3000):
    rng = np.random.default_rng(seed)
    pos = rng.integers(990, 1610, size=n)
    tx = rng.choice(['A', 'B', 'C'], size=n)
    ann = rng.choice(ANNOTS, size=n)
    obs = rng.integers(0, 2, size=n)
    exp = rng.random(n)
    df = pd.DataFrame({'pos': pos, 'transcript': tx, 'annotation': ann, 'obs': obs, 'exp': exp,
                       'alt': rng.choice(list('ACGT'), size=n)})
    return df.drop_duplicates(['pos', 'transcript', 'alt']).reset_index(drop=True)


def reference(df, iv):
    out = []
    for r in df.itertuples():
        c = iv[(iv.transcript == r.transcript) & (iv.window_start <= r.pos) & (iv.window_end >= r.pos)]
        if len(c):
            out.append(phase2.choose_exon(r.pos, r.annotation, c.to_dict('records')))
        else:
            out.append(np.nan)
    return pd.Series(out, index=df.index)


def main():
    hl.init(quiet=True, default_reference='GRCh38')
    iv = toy_intervals()
    df = toy_variants()
    df['ref_exon'] = reference(df, iv)
    with tempfile.TemporaryDirectory() as tmp:
        iv_path = os.path.join(tmp, 'iv.tsv')
        iv.to_csv(iv_path, sep='\t', index=False)
        ht = hl.Table.from_pandas(df[['pos', 'transcript', 'annotation', 'obs', 'exp', 'alt']])
        ht = ht.annotate(locus=hl.locus('chr1', hl.int32(ht.pos)), alleles=['N', ht.alt],
                         calibrate_mu=hl.struct(observed_variants=[hl.int64(ht.obs)]), expected_variants=[ht.exp])
        ht = ht.key_by('locus', 'alleles', 'transcript').drop('pos', 'obs', 'exp', 'alt')
        agg, tx = job.run(ht, job.load_intervals(iv_path), job._expr('calibrate_mu.observed_variants[0]'),
                          job._expr('expected_variants[0]'))
        got = agg.to_pandas()
        tx = tx.to_pandas()
        # --genes path: filter_intervals keeps exactly the variants inside some exon window
        kept = hl.filter_intervals(ht, job.gene_intervals(job.load_intervals(iv_path))).count()
        inside = sum(((iv.window_start <= p) & (iv.window_end >= p)).any() for p in df['pos'])
        assert kept == inside, (kept, inside)
    ref = (df.dropna(subset=['ref_exon']).astype({'ref_exon': int})
           .groupby(['transcript', 'ref_exon', 'annotation']).agg(obs=('obs', 'sum'), exp=('exp', 'sum'), n=('obs', 'size'))
           .reset_index().rename(columns={'ref_exon': 'coding_exon_rank'}))
    m = ref.merge(got, on=['transcript', 'coding_exon_rank', 'annotation'], how='outer', suffixes=('_ref', '_hail'),
                  indicator=True)
    assert (m['_merge'] == 'both').all(), m[m['_merge'] != 'both']
    assert (m['n_ref'] == m['n_hail']).all() and np.allclose(m['obs_ref'], m['obs_hail']) and np.allclose(m['exp_ref'], m['exp_hail'])
    assert tx['n'].sum() == len(df) and tx['n_assigned'].sum() == df['ref_exon'].notna().sum()
    print(f'OK: {len(df):,} synthetic variants, {df.ref_exon.notna().sum():,} assigned, {len(m)} exon x annotation '
          f'cells identical between Hail and the reference rule')


if __name__ == '__main__':
    main()
