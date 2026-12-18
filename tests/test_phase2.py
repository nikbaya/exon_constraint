"""Phase 2 pure-Python logic: splice-side exon choice, finalize, dedupe."""
import numpy as np
import pandas as pd

from exon_constraint import phase2

PLUS = [dict(coding_exon_rank=0, exon_start=100, exon_end=150, strand='+'),
        dict(coding_exon_rank=1, exon_start=160, exon_end=200, strand='+')]     # 9-nt intron: windows overlap
MINUS = [dict(coding_exon_rank=0, exon_start=160, exon_end=200, strand='-'),    # transcript order: 0 is 3'-most genomic
         dict(coding_exon_rank=1, exon_start=100, exon_end=150, strand='-')]


def test_splice_side_plus_strand():
    # intron 151..159: donor of exon 0 at 151, acceptor of exon 1 at 159
    assert phase2.choose_exon(151, 'splice_donor_variant', PLUS) == 0
    assert phase2.choose_exon(159, 'splice_acceptor_variant', PLUS) == 1
    assert phase2.choose_exon(155, 'splice_polypyrimidine_tract_variant', PLUS) == 1
    assert phase2.choose_exon(155, 'splice_donor_region_variant', PLUS) == 0
    assert phase2.choose_exon(120, 'missense_variant', PLUS) == 0


def test_splice_side_minus_strand():
    # minus strand: exon 0 (160-200) is upstream in transcript order; its donor is at 159, exon 1's acceptor at 151
    assert phase2.choose_exon(159, 'splice_donor_variant', MINUS) == 0
    assert phase2.choose_exon(151, 'splice_acceptor_variant', MINUS) == 1


def _catalog():
    return pd.DataFrame({'transcript': ['A', 'A', 'B'], 'coding_exon_rank': [0, 1, 0], 'gene_id': 'G',
                         'segment_id': ['s1', 's2', 's1'], 'c_start': [1, 31, 1], 'is_canonical': [True, True, False],
                         'is_mane_select': [True, True, False], 'transcript_type': 'protein_coding'})


def test_finalize_zero_vs_missing():
    agg = pd.DataFrame({'transcript': ['A', 'A', 'B'], 'coding_exon_rank': [0, 0, 0],
                        'annotation': ['missense_variant', 'splice_donor_variant', 'missense_variant'],
                        'obs': [3, 1, 3], 'exp': [5.0, 2.0, 5.0], 'n': [10, 2, 10]})
    ex = phase2.finalize(agg, _catalog()).set_index(['transcript', 'coding_exon_rank'])
    assert ex.loc[('A', 0), 'obs_syn'] == 0                        # exon has data, no synonymous rows -> 0
    assert np.isnan(ex.loc[('A', 1), 'obs_mis'])                    # exon with no rows at all -> NaN
    assert ex.loc[('A', 0), 'obs_lof_classic'] == 1 and ex.loc[('A', 0), 'exp_lof_classic'] == 2.0
    assert ex.loc[('A', 0), 'oe_mis'] == 3 / 5


def test_dedupe_segments():
    agg = pd.DataFrame({'transcript': ['A', 'B'], 'coding_exon_rank': [0, 0], 'annotation': 'missense_variant',
                        'obs': [3, 3], 'exp': [5.0, 5.0], 'n': [10, 10]})
    ex = phase2.finalize(agg, _catalog())
    u = phase2.dedupe_segments(ex[ex['obs_mis'].notna()])
    assert len(u) == 1 and u['transcripts'].item() == 'A,B' and not u['counts_differ'].item()
    agg.loc[1, 'obs'] = 4
    u = phase2.dedupe_segments(phase2.finalize(agg, _catalog()).dropna(subset=['obs_mis']))
    assert len(u) == 2 and u['counts_differ'].all()
