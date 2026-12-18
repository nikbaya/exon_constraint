"""Unit tests on synthetic inputs (no data files needed)."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from exon_constraint import assign, catalog, sequence, stats


# ----------------------------------------------------------------------------- residue -> exon
def test_residue_to_exon_docstring_example():
    # segments of 4 and 5 nt -> codons 000|011|111 -> residues in exons 0, 1, 1
    assert assign.residue_to_exon([4, 5]).tolist() == [0, 1, 1]
    assert assign.split_codons([4, 5]).tolist() == [False, True, False]


def test_residue_to_exon_one_nt_exon_gets_no_residue():
    # 4 | 1 | 4 nt: codon 1 = bases 3,4,5 -> exons 0,1,2 -> middle base in the 1-nt exon
    # (a 1-nt exon CAN hold a middle base); 2 | 1 | 3: codon 0 = 0,0,1 -> exon 0; codon 1 = 2,2,2 -> exon 2
    assert assign.residue_to_exon([4, 1, 4]).tolist() == [0, 1, 2]
    assert assign.residue_to_exon([2, 1, 3]).tolist() == [0, 2]


def test_residue_to_exon_counts_match_length():
    rng = np.random.default_rng(0)
    for _ in range(50):
        lengths = rng.integers(1, 200, size=rng.integers(1, 12))
        lengths[-1] += (-lengths.sum()) % 3
        ex = assign.residue_to_exon(lengths)
        assert len(ex) == lengths.sum() // 3
        assert (np.diff(ex) >= 0).all()


def test_check_transcripts_reasons():
    rc = pd.DataFrame({'transcript': ['ok', 'gap', 'beyond', 'len', 'aa', 'nogtf'],
                       'n_residues': [3, 2, 3, 3, 3, 3], 'min_index': [0, 0, 0, 0, 0, 0],
                       'max_index': [2, 2, 3, 2, 2, 2]})
    cat = pd.DataFrame({'transcript': ['ok', 'gap', 'beyond', 'len', 'aa'], 'cds_len': [9, 9, 9, 10, 9]})
    aa = pd.DataFrame({'transcript': rc['transcript'], 'n_mismatch': [0, 0, 0, 0, 1, 0]})
    s = assign.check_transcripts(rc, cat, aa).set_index('transcript')
    assert s.loc['ok', 'ok'] and s.loc['gap', 'ok']                 # gaps allowed (missing residues)
    assert s.loc['gap', 'n_residues_missing'] == 1
    assert s.loc['beyond', 'reason'] == 'residue_beyond_cds'
    assert s.loc['len', 'reason'] == 'cds_not_multiple_of_3'
    assert s.loc['aa', 'reason'] == 'ref_aa_mismatch'
    assert s.loc['nogtf', 'reason'] == 'not_in_gtf'


def test_build_residue_exon_map_minus_strand_order():
    # transcript order is given by coding_exon_rank, independent of strand
    cat = pd.DataFrame({'transcript': 't', 'coding_exon_rank': [0, 1], 'cds_len': [4, 5]})
    m = assign.build_residue_exon_map(cat, ['t'])
    assert m['coding_exon_rank'].tolist() == [0, 1, 1]
    assert m['split_codon'].tolist() == [False, True, False]


# ----------------------------------------------------------------------------- catalog
def _toy_gtf():
    """Gene G, + strand: tx A = exons 1,2,3; tx B skips exon 2; tx C is a fragment covering exon 3 only;
    tx D uses an alternative 3' end of exon 2."""
    cds = pd.DataFrame([
        ('A', 1, 100, 120), ('A', 2, 200, 230), ('A', 3, 300, 330),
        ('B', 1, 100, 120), ('B', 2, 300, 330),
        ('C', 1, 300, 330),
        ('D', 1, 100, 120), ('D', 2, 200, 233), ('D', 3, 300, 330),
    ], columns=['transcript', 'exon_number', 'start', 'end'])
    cds = cds.assign(chrom='chr1', strand='+', phase=0, exon_id=lambda d: d['transcript'] + d['exon_number'].astype(str))
    exons = cds[['transcript', 'exon_number', 'start', 'end', 'chrom', 'strand', 'exon_id']]
    tx = pd.DataFrame({'transcript': list('ABCD'), 'gene_id': 'G', 'gene': 'G', 'transcript_type': 'protein_coding',
                       'is_canonical': [True, False, False, False], 'is_mane_select': [True, False, False, False],
                       'is_basic': True, 'cds_start_nf': [False, False, True, False], 'cds_end_nf': False})
    return {'cds': cds, 'exons': exons, 'transcripts': tx}


def test_catalog_alternative_status():
    cat = catalog.build_cds_catalog(_toy_gtf())
    a = cat[cat['transcript'] == 'A'].set_index('exon_number')
    # exon 2 (200-230): skipped by B (spans it, no overlap); C is a fragment (does not span) -> not counted
    assert a.loc[2, 'n_pc_tx_skipping'] == 1 and not a.loc[2, 'constitutive']
    assert a.loc[2, 'alt_splice_site']              # D overlaps with different boundaries
    assert a.loc[2, 'n_pc_tx_exact'] == 1 and a.loc[2, 'n_pc_tx_overlap'] == 2
    # exon 3 is in every transcript
    assert a.loc[3, 'constitutive'] and a.loc[3, 'identical_in_all_pc_tx']
    # exon 1: C does not span it, so it is constitutive but not identical in all
    assert a.loc[1, 'constitutive'] and not a.loc[1, 'identical_in_all_pc_tx']
    assert a['in_canonical'].all()
    assert not cat.loc[(cat['transcript'] == 'D') & (cat['exon_number'] == 2), 'in_canonical'].item()
    # c. positions and frame class
    assert a['c_start'].tolist() == [1, 22, 53] and a['c_end'].tolist() == [21, 52, 83]
    assert a.loc[2, 'frame_class'] == 'frameshift' and a.loc[1, 'position'] == 'first'


# ----------------------------------------------------------------------------- sequence
def test_translate_and_revcomp():
    assert sequence.translate('ATGTGGTAA') == 'MW*'
    assert sequence.revcomp('ATGC') == 'GCAT'


def test_possible_snv_totals():
    c = sequence.SNV_CLASS[sequence.SNV_CLASS >= 0]
    assert (c == sequence.SYN).sum() == 134 and (c == sequence.STOP).sum() == 23 and c.size == 61 * 9
    p = sequence.possible_snvs('ATGCGATGG')          # M R W
    assert p['syn'].tolist() == [0, 4, 0]
    assert p['stop'].tolist() == [0, 1, 2]
    assert p['stop_cpg'].tolist() == [0, 1, 0]       # CGA -> TGA is a CpG transition


def test_ref_aa_mismatch_tolerates_non_aug_start_and_sec():
    proteins = {'t': 'LKU*'.replace('U', '*')}          # CTG start (L), Sec read as '*'
    r = sequence.ref_aa_mismatches(np.array(['t', 't', 't']), np.array([0, 1, 2]), np.array(['M', 'K', 'U']), proteins)
    assert r['n_mismatch'].item() == 0 and r['non_aug_start'].item()


# ----------------------------------------------------------------------------- stats
def test_gamma_ci_matches_complex_constraint_formula():
    obs, exp = np.array([0, 5, 50]), np.array([3.0, 10.0, 80.0])
    lo, up = stats.oe_ci_gamma(obs, exp)
    assert np.allclose(up, st.gamma.ppf(0.95, a=obs + 1) / exp)
    assert np.allclose(lo, st.gamma.ppf(0.05, a=obs + 1) / exp)


def test_gnomad_ci_known_values():
    # released gnomAD v4.1 A1BG (ENST00000263100): mis obs 707, exp 688.84 -> CI 0.964-1.092;
    # syn obs 316, exp 314.70 -> 0.915-1.102
    lo, up = stats.oe_ci_gnomad([707, 316], [688.84, 314.70])
    assert np.allclose(lo, [0.964, 0.915], atol=0.0011) and np.allclose(up, [1.092, 1.102], atol=0.0011)


def test_gnomad_ci_edge_cases():
    lo, up = stats.oe_ci_gnomad([0, 3], [0.0, 1.0])
    assert np.isnan(lo[0]) and np.isnan(up[0])
    # posterior renormalised over O/E in [0, 2): upper bound stays below 2 while the untruncated gamma bound is ~7.8
    assert up[1] < 2 and stats.oe_ci_gamma([3], [1.0])[1][0] > 7
    lo, _ = stats.oe_ci_gnomad([0], [50.0])
    assert lo[0] == 0


def test_z_raw_sign():
    z = stats.z_raw([5, 20], [10.0, 10.0])
    assert z[0] > 0 > z[1]
