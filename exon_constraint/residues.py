"""Load the gnomAD v4.1 per-residue obs/exp table and collapse it to one row per residue.

Raw table: one row per (transcript, residue_index, residue_allele = ["ref AA","alt AA"], annotation), with observed and
expected summed over the SNVs giving that amino-acid change and VEP consequence. Rows without a residue_index are
per-gene totals for non-coding / splice consequences and are not used here.
"""
import polars as pl

from .config import CSQ_GROUPS, RESIDUE_TABLE

ANNOTATION_TO_GROUP = {a: g for g, anns in CSQ_GROUPS.items() for a in anns}


def scan(path=RESIDUE_TABLE):
    return pl.scan_parquet(path)


def residue_level(path=RESIDUE_TABLE, transcripts=None):
    """One row per (transcript, residue_index): ref_aa, n_ref_aa (distinct ref AAs seen; must be 1),
    obs_<g> / exp_<g> for each CSQ_GROUPS group (0 when the residue has no such SNV, e.g. no synonymous at Met/Trp).

    Raises if a residue-indexed row has an annotation outside CSQ_GROUPS (so nothing is silently dropped).
    """
    lf = scan(path).filter(pl.col('residue_index').is_not_null())
    if transcripts is not None:
        lf = lf.filter(pl.col('transcript').is_in(list(transcripts)))
    lf = lf.with_columns(
        pl.col('annotation').replace_strict(ANNOTATION_TO_GROUP, default=None, return_dtype=pl.String).alias('grp'),
        pl.col('residue_allele').str.extract(r'^\["([^"]*)"', 1).alias('ref_aa'))
    unmapped = lf.filter(pl.col('grp').is_null()).select(pl.col('annotation').unique()).collect()
    if unmapped.height:
        raise ValueError(f'residue-indexed annotations not in CSQ_GROUPS: {unmapped["annotation"].to_list()}')
    aggs = [pl.col('ref_aa').first(), pl.col('ref_aa').n_unique().alias('n_ref_aa')]
    for g in CSQ_GROUPS:
        sel = pl.col('grp') == g
        aggs += [pl.col('observed').filter(sel).sum().alias(f'obs_{g}'),
                 pl.col('expected').filter(sel).sum().alias(f'exp_{g}')]
    return lf.group_by('transcript', 'residue_index').agg(aggs).sort('transcript', 'residue_index').collect()


def transcript_info(path=RESIDUE_TABLE):
    """One row per transcript in the residue table: gene, gene_id, uniprot_id (residue-indexed rows only),
    n_residues, min_index, max_index."""
    return (scan(path).filter(pl.col('residue_index').is_not_null())
            .group_by('transcript')
            .agg(pl.col('gene').drop_nulls().first(), pl.col('gene_id').first(),
                 pl.col('uniprot_id').drop_nulls().first(),
                 pl.col('uniprot_id').drop_nulls().n_unique().alias('n_uniprot'),
                 pl.col('residue_index').n_unique().alias('n_residues'),
                 pl.col('residue_index').min().alias('min_index'),
                 pl.col('residue_index').max().alias('max_index'))
            .sort('transcript').collect())
