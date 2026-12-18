"""Coding-exon catalog of GENCODE v39: one row per CDS segment of every transcript with a CDS, with alternative /
constitutive status (see exon_constraint/catalog.py for column definitions).

Run from the repo root:  python scripts/build_exon_catalog.py
Output: outputs/exon_catalog.gencode_v39.tsv.gz (+ .parquet), outputs/exon_catalog.log
"""
from exon_constraint.catalog import build_cds_catalog
from exon_constraint.config import GTF, OUT_DIR
from exon_constraint.gtf import load_gtf
from exon_constraint.logs import Log


def main():
    log = Log(OUT_DIR / 'exon_catalog.log')
    log(f'GTF: {GTF}')
    gtf = load_gtf()
    cat = build_cds_catalog(gtf)
    pc = cat[cat['transcript_type'] == 'protein_coding']
    log(f'CDS segments: {len(cat):,} in {cat["transcript"].nunique():,} transcripts, {cat["gene_id"].nunique():,} genes')
    log('Transcripts by transcript_type:\n' + cat.drop_duplicates('transcript')['transcript_type'].value_counts().to_string())
    seg = pc.drop_duplicates(['gene_id', 'segment_id'])
    log(f'\nprotein_coding transcripts: {pc["transcript"].nunique():,}; distinct coding exons (gene x CDS coords): {len(seg):,}')
    log(f'  constitutive (no pc isoform skips it): {seg["constitutive"].sum():,} ({seg["constitutive"].mean():.1%}); identical in all pc tx: {seg["identical_in_all_pc_tx"].mean():.1%}; alt splice site: {seg["alt_splice_site"].mean():.1%}; '
        f'in canonical transcript: {seg["in_canonical"].sum():,} ({seg["in_canonical"].mean():.1%}); '
        f'in MANE Select: {seg["in_mane_select"].sum():,}')
    log(f'  skipped by >= 1 pc isoform: {(seg["n_pc_tx_skipping"] > 0).sum():,}; '
        f'segments in genes with 1 pc transcript: {(seg["n_pc_tx_gene"] == 1).sum():,}')
    canon_tx = cat.loc[cat['is_canonical']].drop_duplicates('transcript')
    log(f'Ensembl_canonical transcripts with CDS: {len(canon_tx):,} '
        f'(protein_coding: {(canon_tx["transcript_type"] == "protein_coding").sum():,})')
    cat.to_csv(OUT_DIR / 'exon_catalog.gencode_v39.tsv.gz', sep='\t', index=False)
    cat.to_parquet(OUT_DIR / 'exon_catalog.gencode_v39.parquet', index=False)
    log(f'Wrote {OUT_DIR / "exon_catalog.gencode_v39.tsv.gz"}')


if __name__ == '__main__':
    main()
