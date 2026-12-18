"""Phase 2 helpers (pure Python; the Hail part is hail/variant_level_exon_constraint.py).

Phase 2 sums the gnomAD v4.1 per-variant observed / expected table over the coding exons of EVERY GENCODE v39
transcript with a CDS, so exons absent from the canonical transcript get values too, and splice donor / acceptor
variants get assigned to an exon.

Variant -> exon rule (per transcript; the per-variant table has one row per variant x transcript):
  * window of each coding exon = full GENCODE exon (incl. UTR part) extended by FLANK intronic bases on both sides
  * a variant takes the exon(s) of ITS transcript whose window contains it
  * if two windows match (introns shorter than 2 x FLANK): coding variants -> the exon containing them; acceptor-side
    annotations -> the exon whose transcript-5' end is nearest; donor-side -> transcript-3' end nearest
  So splice_acceptor_variant (intron, upstream of the exon in transcript orientation) belongs to the exon it
  precedes, splice_donor_variant to the exon it follows.
"""
import numpy as np
import pandas as pd

from .stats import add_oe_columns

FLANK = 8   # covers donor +1..+8 (donor, 5th base, donor region) and acceptor -1..-8; polypyrimidine -3..-17 is partial
ACCEPTOR_SIDE = ('splice_acceptor_variant', 'splice_polypyrimidine_tract_variant')
DONOR_SIDE = ('splice_donor_variant', 'splice_donor_5th_base_variant', 'splice_donor_region_variant')

# annotation -> group for the Phase 2 exon table (VEP most severe consequence on the transcript)
PHASE2_GROUPS = {
    'mis': ('missense_variant',),
    'syn': ('synonymous_variant',),
    'stop_gained': ('stop_gained',),
    'start_lost': ('start_lost',),
    'stop_lost': ('stop_lost',),
    'syn_splice_region': ('splice_region_variant',),     # coding-region part only after filtering, see finalize()
    'splice_donor': ('splice_donor_variant',),
    'splice_acceptor': ('splice_acceptor_variant',),
}
# lof_classic = stop_gained + splice_donor + splice_acceptor (matches the released lof_classic)
DERIVED_GROUPS = {'lof_classic': ('stop_gained', 'splice_donor', 'splice_acceptor')}


def exon_intervals(catalog, gtf_exons):
    """One row per coding exon of every transcript with a CDS: catalog keys + full exon coordinates + window.

    :param catalog: build_cds_catalog() output.
    :param gtf_exons: load_gtf()['exons'] (already merged in the catalog as exon_start / exon_end; kept for clarity).
    """
    cols = ['transcript', 'gene', 'gene_id', 'transcript_type', 'is_canonical', 'is_mane_select', 'coding_exon_rank',
            'exon_id', 'segment_id', 'chrom', 'strand', 'exon_start', 'exon_end', 'cds_start', 'cds_end', 'phase',
            'c_start']
    iv = catalog[cols].copy()
    iv['window_start'] = (iv['exon_start'] - FLANK).clip(lower=1)
    iv['window_end'] = iv['exon_end'] + FLANK
    return iv


def choose_exon(pos, annotation, candidates):
    """Reference implementation of the tie-break (mirrored in the Hail script). candidates: list of dicts with
    exon_start, exon_end, strand, coding_exon_rank. Returns the chosen coding_exon_rank."""
    def key(c):
        inside = c['exon_start'] <= pos <= c['exon_end']
        five = c['exon_start'] if c['strand'] == '+' else c['exon_end']
        three = c['exon_end'] if c['strand'] == '+' else c['exon_start']
        if inside:
            return 0
        if annotation in ACCEPTOR_SIDE:
            return abs(pos - five)
        if annotation in DONOR_SIDE:
            return abs(pos - three)
        return min(abs(pos - five), abs(pos - three))
    return min(candidates, key=key)['coding_exon_rank']


def finalize(agg, catalog):
    """Exon table from the Hail aggregate (transcript, coding_exon_rank, annotation, obs, exp, n).

    Returns one row per (transcript, coding exon) for every transcript in `catalog`, with obs_/exp_/n_ per group,
    derived groups and O/E columns. Exons with no variant rows keep NaN (no data), not 0.
    """
    to_group = {a: g for g, anns in PHASE2_GROUPS.items() for a in anns}
    a = agg.assign(group=agg['annotation'].map(to_group)).dropna(subset=['group'])
    w = a.pivot_table(index=['transcript', 'coding_exon_rank'], columns='group', values=['obs', 'exp', 'n'],
                      aggfunc='sum')
    w.columns = [f'{v}_{g}' for v, g in w.columns]
    # an exon present here has >= 1 variant row: a group it lacks is a true 0. Exons absent here stay NaN after the
    # merge below (no data at all, e.g. a region the per-variant table does not cover).
    w = w.reindex(columns=[f'{v}_{g}' for g in PHASE2_GROUPS for v in ('obs', 'exp', 'n')]).fillna(0)
    for d, parts in DERIVED_GROUPS.items():
        for v in ('obs', 'exp', 'n'):
            w[f'{v}_{d}'] = sum(w[f'{v}_{p}'] for p in parts)
    w = w.reset_index()
    out = catalog.merge(w, on=['transcript', 'coding_exon_rank'], how='left')
    return add_oe_columns(out, list(PHASE2_GROUPS) + list(DERIVED_GROUPS))


def dedupe_segments(exons, groups=('mis', 'syn', 'stop_gained', 'lof_classic'), rtol=1e-6):
    """One row per (gene, CDS segment, frame) when every transcript containing it gives the same counts; otherwise
    one row per transcript (flag counts_differ). Frame = c_start mod 3 (same codons => same consequences)."""
    e = exons.assign(frame=(exons['c_start'] - 1) % 3)
    key = ['gene_id', 'segment_id', 'frame']
    cols = [f'{v}_{g}' for g in groups for v in ('obs', 'exp')]
    spread = e.groupby(key)[cols].agg(lambda s: np.nanmax(s) - np.nanmin(s) if s.notna().any() else 0)
    scale = e.groupby(key)[cols].max().abs().clip(lower=1)
    differ = ((spread / scale) > rtol).any(axis=1).rename('counts_differ')
    e = e.join(differ, on=key)
    tx_lists = e.groupby(key)['transcript'].agg(lambda s: ','.join(sorted(s))).rename('transcripts')
    first = e[~e['counts_differ']].sort_values(['is_canonical', 'is_mane_select'], ascending=False).drop_duplicates(key)
    first = first.join(tx_lists, on=key)
    rest = e[e['counts_differ']].assign(transcripts=lambda d: d['transcript'])
    return pd.concat([first, rest], ignore_index=True)
