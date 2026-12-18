"""Export GENCODE v39 coding-exon windows for the Phase 2 Hail job (hail/variant_level_exon_constraint.py).

Run from the repo root:  python scripts/export_exon_intervals.py
Output: outputs/phase2/exon_intervals.gencode_v39.tsv.gz  (upload next to the Hail job)
"""
from exon_constraint.catalog import build_cds_catalog
from exon_constraint.config import OUT_DIR
from exon_constraint.gtf import load_gtf
from exon_constraint.phase2 import exon_intervals


def main():
    gtf = load_gtf()
    iv = exon_intervals(build_cds_catalog(gtf), gtf['exons'])
    out = OUT_DIR / 'phase2'
    out.mkdir(parents=True, exist_ok=True)
    iv.to_csv(out / 'exon_intervals.gencode_v39.tsv.gz', sep='\t', index=False)
    print(f'{len(iv):,} coding exons in {iv["transcript"].nunique():,} transcripts -> {out}')


if __name__ == '__main__':
    main()
