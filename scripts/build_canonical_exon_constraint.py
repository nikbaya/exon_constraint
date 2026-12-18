"""Phase 1: exon-level obs/exp for the gnomAD v4.1 canonical transcript of each gene, from the per-residue table.

Steps: residue table -> one row per residue (obs/exp per consequence group, exon_constraint/config.py CSQ_GROUPS)
-> residues placed on GENCODE v39 CDS segments (middle base of each codon; exon_constraint/assign.py) -> summed per
exon -> O/E, 90% CI (gnomAD grid method + untruncated gamma), raw z.

Run from the repo root:  python scripts/build_canonical_exon_constraint.py [--genes TSC1,GRIN2B]
Outputs (outputs/):
  exon_constraint.canonical.gnomad_v4.1.{tsv.gz,parquet}   one row per coding exon of each usable transcript
  exon_constraint.canonical.transcript_status.tsv           per residue-table transcript: usable or why not
  exon_constraint.canonical.log
"""
import argparse

import polars as pl

from exon_constraint import residues
from exon_constraint.catalog import build_cds_catalog
from exon_constraint.config import OUT_DIR, RESIDUE_TABLE
from exon_constraint.exons import aggregate_to_exons
from exon_constraint.gtf import load_gtf
from exon_constraint.logs import Log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes', help='comma-separated gene symbols (test run; writes *.test.* outputs)')
    args = ap.parse_args()
    suffix = '.test' if args.genes else ''
    log = Log(OUT_DIR / f'exon_constraint.canonical{suffix}.log')
    log(f'Residue table: {RESIDUE_TABLE}')

    catalog = build_cds_catalog(load_gtf())
    tx_info = residues.transcript_info()
    if args.genes:
        tx_info = tx_info.filter(pl.col('gene').is_in(args.genes.split(',')))
    log(f'Transcripts in residue table: {tx_info.height:,}; with >1 UniProt ID: '
        f'{tx_info.filter(pl.col("n_uniprot") > 1).height:,}')
    res = residues.residue_level(transcripts=tx_info['transcript'].to_list())
    bad_ref = res.filter(pl.col('n_ref_aa') != 1).height
    log(f'Residues: {res.height:,}; with != 1 reference amino acid: {bad_ref:,}')
    assert bad_ref == 0

    exons, status = aggregate_to_exons(res, catalog, tx_info, log=log)
    out = OUT_DIR / f'exon_constraint.canonical.gnomad_v4.1{suffix}'
    exons.to_csv(f'{out}.tsv.gz', sep='\t', index=False, float_format='%.6g')
    exons.to_parquet(f'{out}.parquet', index=False)
    status.to_csv(OUT_DIR / f'exon_constraint.canonical.transcript_status{suffix}.tsv', sep='\t', index=False)
    log(f'\nExons with expected missense >= 10: {(~exons["low_power"]).sum():,} / {len(exons):,}')
    log('Exons by position:\n' + exons['position'].value_counts().to_string())
    log(f'Median exon O/E: ' + ', '.join(f'{g} {exons.loc[exons[f"exp_{g}"] >= 10, f"oe_{g}"].median():.3f}'
                                         for g in ('mis', 'syn', 'stop_gained')) + ' (exons with exp >= 10)')
    log(f'Wrote {out}.tsv.gz')


if __name__ == '__main__':
    main()
