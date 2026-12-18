"""Residue -> coding exon assignment (ported from complex_constraint scripts/exon_constraint_vs_interface.py).

Residue i (0-based) is encoded by coding nucleotides 3i, 3i+1, 3i+2 in transcript order. A codon split by an intron is
given to the CDS segment holding its MIDDLE nucleotide (the segment with 2 of its 3 bases), so every residue belongs to
exactly one exon. CDS segments of 1-2 nt can hold no middle base and get no residue.

GENCODE CDS records exclude the stop codon, so CDS length / 3 = number of residues (codons) of the protein.
"""
import numpy as np
import pandas as pd


def residue_to_exon(cds_lengths):
    """Index (0-based, transcript order) of the CDS segment holding the middle base of each codon.

    Example: segments of 4 and 5 nt -> nt_exon = 000011111 -> codons 000|011|111 -> residues in exons 0, 1, 1.
    """
    nt_exon = np.repeat(np.arange(len(cds_lengths)), cds_lengths)
    return nt_exon[1::3][:len(nt_exon) // 3]


def split_codons(cds_lengths):
    """Boolean per residue: True when the codon's three bases are not all in one CDS segment."""
    nt_exon = np.repeat(np.arange(len(cds_lengths)), cds_lengths)
    n = len(nt_exon) // 3
    return nt_exon[0:3 * n:3] != nt_exon[2:3 * n:3]


def check_transcripts(residue_counts, cds_catalog, aa_check):
    """Per transcript: whether its residues can be placed on its GENCODE CDS.

    A transcript is usable when its CDS length is a multiple of 3, no residue lies beyond the CDS, and the
    reference amino acid of every residue in the table equals the translated GENCODE CDS (sequence.ref_aa_mismatches).
    Gaps in residue_index are allowed: the table omits some residues (no rows at all for them); with the numbering
    verified by translation they are simply missing data, counted per exon as n_residues_missing.

    :param residue_counts: DataFrame transcript, n_residues, min_index, max_index (from the residue table).
    :param cds_catalog: exon catalog rows (one per CDS segment) with transcript, cds_len.
    :param aa_check: DataFrame transcript, n_mismatch, n_beyond_cds, first_mismatch.
    :return: residue_counts + cds_total, n_codons, n_residues_missing, aa columns, ok, reason ('' when ok).
    """
    cds_total = cds_catalog.groupby('transcript')['cds_len'].sum().rename('cds_total')
    st = residue_counts.merge(cds_total, on='transcript', how='left').merge(aa_check, on='transcript', how='left')
    st['n_codons'] = st['cds_total'] // 3
    st['n_residues_missing'] = st['n_codons'] - st['n_residues']
    st['reason'] = np.select(
        [st['cds_total'].isna(), st['cds_total'] % 3 != 0, st['max_index'] >= st['n_codons'], st['n_mismatch'] > 0],
        ['not_in_gtf', 'cds_not_multiple_of_3', 'residue_beyond_cds', 'ref_aa_mismatch'], '')
    st['ok'] = st['reason'] == ''
    return st


def build_residue_exon_map(cds_catalog, transcripts):
    """One row per residue of each transcript: transcript, residue_index, coding_exon_rank, split_codon.

    `cds_catalog` must be sorted in transcript order (coding_exon_rank) within each transcript.
    """
    tx, ri, rank, split = [], [], [], []
    sub = cds_catalog[cds_catalog['transcript'].isin(set(transcripts))]
    for t, d in sub.groupby('transcript', sort=False):
        lengths = d['cds_len'].to_numpy()
        ranks = d['coding_exon_rank'].to_numpy()
        assert ranks[0] == 0 and (np.diff(ranks) == 1).all(), f'{t}: catalog not in transcript order'
        ex = residue_to_exon(lengths)
        tx.append(np.full(len(ex), t, dtype=object))
        ri.append(np.arange(len(ex)))
        rank.append(ranks[ex])
        split.append(split_codons(lengths))
    return pd.DataFrame({'transcript': np.concatenate(tx), 'residue_index': np.concatenate(ri),
                         'coding_exon_rank': np.concatenate(rank), 'split_codon': np.concatenate(split)})
