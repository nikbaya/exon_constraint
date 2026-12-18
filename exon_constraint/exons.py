"""Phase 1: per-exon obs/exp for the transcript each residue-table gene was computed on (gnomAD canonical)."""
import numpy as np
import pandas as pd
import polars as pl

from . import assign, sequence
from .config import CSQ_GROUPS, MIN_EXP_MIS, SYN_HIGH_LOWER, SYN_LOW_UPPER
from .stats import add_oe_columns

GROUPS = list(CSQ_GROUPS)
SUM_COLS = [f'{k}_{g}' for g in GROUPS for k in ('obs', 'exp')]


def aggregate_to_exons(res, catalog, tx_info, log=print):
    """Sum residue-level obs/exp into the coding exons of each residue-table transcript.

    :param res: polars DataFrame from residues.residue_level().
    :param catalog: exon catalog (catalog.build_cds_catalog), all transcripts.
    :param tx_info: polars DataFrame from residues.transcript_info().
    :return: (exon table [pandas, one row per CDS segment of each kept transcript], transcript status table)
    """
    info = tx_info.to_pandas()
    cat = catalog[catalog['transcript'].isin(set(info['transcript']))]
    seqs = sequence.load_cds_sequences(cat)
    proteins = dict(zip(seqs['transcript'], seqs['protein']))
    aa_check = sequence.ref_aa_mismatches(res['transcript'].to_numpy(), res['residue_index'].to_numpy(),
                                          res['ref_aa'].to_numpy(), proteins)
    status = assign.check_transcripts(info[['transcript', 'n_residues', 'min_index', 'max_index']], cat, aa_check)
    gtf_flags = catalog.drop_duplicates('transcript').set_index('transcript')[['is_canonical', 'is_mane_select']]
    status = status.join(gtf_flags, on='transcript')
    log(f'Residue-table transcripts: {len(status):,}; usable: {status["ok"].sum():,}')
    log('Dropped, by reason:\n' + status.loc[~status['ok'], 'reason'].value_counts().to_string())
    log(f'Usable transcripts that are Ensembl_canonical in v39: {status.loc[status["ok"], "is_canonical"].mean():.4f}; '
        f'MANE Select: {status.loc[status["ok"], "is_mane_select"].mean():.4f}')

    ok = status['ok']
    log(f'Usable transcripts with residues missing from the table: {(status.loc[ok, "n_residues_missing"] > 0).sum():,} '
        f'({status.loc[ok, "n_residues_missing"].sum():,} residues of {status.loc[ok, "n_codons"].sum():,})')

    keep = status.loc[ok, 'transcript']
    rmap = pl.from_pandas(assign.build_residue_exon_map(cat, keep))    # every codon of every kept transcript
    present = res.select('transcript', 'residue_index').with_columns(pl.lit(True).alias('present'))
    joined = (rmap.join(present, on=['transcript', 'residue_index'], how='left')
              .with_columns(pl.col('present').fill_null(False)))
    assert joined['present'].sum() == int(status.loc[ok, 'n_residues'].sum())
    joined = joined.join(res.drop('ref_aa', 'n_ref_aa'), on=['transcript', 'residue_index'], how='left')

    per_exon = (joined.group_by('transcript', 'coding_exon_rank')
                .agg(pl.len().alias('n_codons'), pl.col('present').sum().alias('n_residues'),
                     pl.col('split_codon').sum().alias('n_split_codons'),
                     (pl.col('residue_index').min() + 1).alias('res_first'),
                     (pl.col('residue_index').max() + 1).alias('res_last'),
                     *[pl.col(c).sum() for c in SUM_COLS])
                .to_pandas())
    exons = cat[cat['transcript'].isin(set(keep))].merge(
        per_exon, on=['transcript', 'coding_exon_rank'], how='left', validate='one_to_one')
    no_res = exons['n_codons'].isna()           # CDS segments of 1-2 nt hold no codon middle base
    counts = ['n_codons', 'n_residues', 'n_split_codons']
    exons[counts + SUM_COLS] = exons[counts + SUM_COLS].fillna(0)
    exons[counts] = exons[counts].astype(int)
    exons['n_residues_missing'] = exons['n_codons'] - exons['n_residues']
    log(f'Exons: {len(exons):,} in {exons["transcript"].nunique():,} transcripts; '
        f'{no_res.sum():,} hold no codon (CDS segment of 1-2 nt); '
        f'{(exons["n_residues_missing"] > 0).sum():,} with residues missing from the table, '
        f'{(exons["n_residues"] == 0).sum():,} with none present')

    # conservation: every residue and every obs/exp unit lands in exactly one exon
    kept_res = res.filter(pl.col('transcript').is_in(list(keep)))
    assert exons['n_residues'].sum() == kept_res.height
    for c in SUM_COLS:
        assert np.isclose(exons[c].sum(), kept_res[c].sum(), rtol=1e-9), c

    exons = exons.merge(info[['transcript', 'uniprot_id']], on='transcript', how='left')
    exons = add_oe_columns(exons, GROUPS)
    exons['frac_residues_present'] = exons['n_residues'] / exons['n_codons'].replace(0, np.nan)
    exons['low_power'] = exons['exp_mis'] < MIN_EXP_MIS
    exons['syn_outlier'] = np.select([exons['oe_ci_upper_syn'] < SYN_LOW_UPPER, exons['oe_ci_lower_syn'] > SYN_HIGH_LOWER],
                                     ['low', 'high'], '')
    log(f'Synonymous-outlier exons (data-quality flag): low {(exons["syn_outlier"] == "low").sum():,}, '
        f'high {(exons["syn_outlier"] == "high").sum():,}')
    return exons, status
