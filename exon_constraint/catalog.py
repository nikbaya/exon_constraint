"""Coding-exon catalog: one row per CDS segment of every GENCODE transcript that has a CDS.

An "exon" here is the coding part of a GENCODE exon (its CDS record). Exons are identified across transcripts by their
CDS coordinates, `segment_id` = chrom:cds_start-cds_end:strand. Alternative / constitutive status is measured against
the gene's protein_coding transcripts (transcript_type == 'protein_coding'; NMD / non-stop / IG etc. excluded):
  n_pc_tx_gene      protein_coding transcripts of the gene
  n_pc_tx_exact     ... with a CDS segment of exactly these coordinates
  n_pc_tx_overlap   ... whose CDS overlaps this segment by >= 1 base
  n_pc_tx_spanning  ... whose CDS span (first to last coding base) contains the whole segment
  n_pc_tx_skipping  ... spanning it but with no CDS overlapping it, i.e. isoforms that skip this coding exon
  constitutive            no protein_coding isoform skips it (n_pc_tx_skipping == 0). Fragmentary transcripts
                          (cds_start_NF / cds_end_NF) that end before the exon do not count against it.
  identical_in_all_pc_tx  stricter: every protein_coding transcript has exactly this CDS segment
  alt_splice_site         some isoform overlaps it with different boundaries (alt 5'/3' splice site, NAGNAG...)
  in_canonical / in_mane_select   segment present in the gene's Ensembl_canonical / MANE Select transcript
"""
import numpy as np
import pandas as pd

TX_COLS = ['transcript', 'gene_id', 'gene', 'transcript_type', 'is_canonical', 'is_mane_select', 'is_basic',
           'cds_start_nf', 'cds_end_nf']


def build_cds_catalog(gtf):
    """Exon catalog from load_gtf() tables. Sorted by transcript, then coding_exon_rank (transcript order)."""
    cds = gtf['cds'].sort_values(['transcript', 'exon_number'], ignore_index=True)
    # exon_number order must equal genomic order (ascending on +, descending on -)
    step = cds.groupby('transcript')['start'].diff()
    sign = np.where(cds['strand'] == '+', 1, -1)
    assert ((step.isna()) | (step * sign > 0)).all(), 'CDS exon_number order != genomic order'

    cat = cds.rename(columns={'start': 'cds_start', 'end': 'cds_end'})
    cat['cds_len'] = cat['cds_end'] - cat['cds_start'] + 1
    ex = gtf['exons'][['transcript', 'exon_number', 'start', 'end']].rename(
        columns={'start': 'exon_start', 'end': 'exon_end'})
    cat = cat.merge(ex, on=['transcript', 'exon_number'], how='left', validate='one_to_one')
    cat = cat.merge(gtf['transcripts'][TX_COLS], on='transcript', how='left', validate='many_to_one')

    g = cat.groupby('transcript', sort=False)
    cat['coding_exon_rank'] = g.cumcount()
    cat['n_coding_exons'] = g['cds_len'].transform('size')
    cat['c_end'] = g['cds_len'].cumsum()                      # c. position of the last coding base (1-based)
    cat['c_start'] = cat['c_end'] - cat['cds_len'] + 1
    cat['position'] = np.select(
        [cat['n_coding_exons'] == 1, cat['coding_exon_rank'] == 0,
         cat['coding_exon_rank'] == cat['n_coding_exons'] - 1], ['only', 'first', 'last'], 'internal')
    cat['frame_class'] = np.where(cat['position'] != 'internal', None,
                                  np.where(cat['cds_len'] % 3 == 0, 'in-frame', 'frameshift'))
    cat['segment_id'] = (cat['chrom'] + ':' + cat['cds_start'].astype(str) + '-' + cat['cds_end'].astype(str)
                         + ':' + cat['strand'])
    cat = add_alternative_status(cat)
    cols = ['gene', 'gene_id', 'transcript', 'transcript_type', 'is_canonical', 'is_mane_select', 'is_basic',
            'cds_start_nf', 'cds_end_nf', 'exon_id', 'exon_number', 'coding_exon_rank', 'n_coding_exons',
            'position', 'frame_class', 'chrom', 'strand', 'exon_start', 'exon_end', 'cds_start', 'cds_end', 'cds_len',
            'phase', 'c_start', 'c_end', 'segment_id', 'n_pc_tx_gene', 'n_pc_tx_exact', 'n_pc_tx_overlap',
            'n_pc_tx_spanning', 'n_pc_tx_skipping', 'constitutive', 'identical_in_all_pc_tx', 'alt_splice_site',
            'in_canonical', 'in_mane_select']
    return cat[cols]


def add_alternative_status(cat):
    """Add n_pc_tx_* counts and status flags (definitions in the module docstring). Records of one transcript must
    be contiguous in `cat` (it is sorted by transcript)."""
    pc = cat[cat['transcript_type'] == 'protein_coding']
    pc_by_gene = {k: d for k, d in pc.groupby('gene_id', sort=False)}

    seg = cat[['gene_id', 'cds_start', 'cds_end']].drop_duplicates(ignore_index=True)
    counts = {k: np.zeros(len(seg), dtype=int) for k in ('gene', 'exact', 'overlap', 'spanning', 'skipping')}
    for gene_id, idx in seg.groupby('gene_id', sort=False).indices.items():
        p = pc_by_gene.get(gene_id)
        if p is None:
            continue
        tx = p['transcript'].to_numpy()
        starts = np.flatnonzero(np.r_[True, tx[1:] != tx[:-1]])      # first record of each transcript
        assert len(starts) == len(set(tx)), f'{gene_id}: transcript records not contiguous'
        s0 = seg['cds_start'].to_numpy()[idx, None]
        s1 = seg['cds_end'].to_numpy()[idx, None]
        r0, r1 = p['cds_start'].to_numpy()[None, :], p['cds_end'].to_numpy()[None, :]
        exact = np.logical_or.reduceat((r0 == s0) & (r1 == s1), starts, axis=1)     # (segments, transcripts)
        overlap = np.logical_or.reduceat((r0 <= s1) & (r1 >= s0), starts, axis=1)
        span0 = np.minimum.reduceat(r0[0], starts)[None, :]
        span1 = np.maximum.reduceat(r1[0], starts)[None, :]
        spanning = (span0 <= s0) & (span1 >= s1)
        counts['gene'][idx] = len(starts)
        counts['exact'][idx] = exact.sum(1)
        counts['overlap'][idx] = overlap.sum(1)
        counts['spanning'][idx] = spanning.sum(1)
        counts['skipping'][idx] = (spanning & ~overlap).sum(1)
    for k, v in counts.items():
        seg[f'n_pc_tx_{k}'] = v
    cat = cat.merge(seg, on=['gene_id', 'cds_start', 'cds_end'], how='left', validate='many_to_one')
    has_pc = cat['n_pc_tx_gene'] > 0
    cat['constitutive'] = has_pc & (cat['n_pc_tx_skipping'] == 0)
    cat['identical_in_all_pc_tx'] = has_pc & (cat['n_pc_tx_exact'] == cat['n_pc_tx_gene'])
    cat['alt_splice_site'] = cat['n_pc_tx_overlap'] > cat['n_pc_tx_exact']
    key = pd.MultiIndex.from_frame(cat[['gene_id', 'segment_id']])   # same gene only (readthroughs share CDS)
    cat['in_canonical'] = key.isin(key[cat['is_canonical'].to_numpy()])
    cat['in_mane_select'] = key.isin(key[cat['is_mane_select'].to_numpy()])
    return cat
