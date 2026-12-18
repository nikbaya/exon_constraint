"""Paths and constants.

All inputs live under DATA_DIR (env var EXON_CONSTRAINT_DATA_DIR; default: the sibling complex_constraint
repo's data/ folder, which already holds every file below). Outputs go to OUT_DIR (env EXON_CONSTRAINT_OUT_DIR;
default <repo>/outputs). See data/README.md for provenance of each input.
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get('EXON_CONSTRAINT_DATA_DIR', REPO.parent / 'complex_constraint' / 'data'))
OUT_DIR = Path(os.environ.get('EXON_CONSTRAINT_OUT_DIR', REPO / 'outputs'))
CACHE_DIR = OUT_DIR / 'cache'

# gnomAD v4.1 per-residue obs/exp (from the gnomAD constraint team; one transcript per gene = gnomAD canonical; residue_index 0-based)
RESIDUE_TABLE = DATA_DIR / 'constraint' / 'gnomad.v4.1.per_residue.constraint.parquet'
# gnomAD v4.1 released transcript-level constraint (canonical = MANE Select transcripts only)
TRANSCRIPT_METRICS = DATA_DIR / 'constraint' / 'gnomad.v4.1.constraint_metrics.coverage_corrected.reformat.tsv.bgz'
# GENCODE v39 = Ensembl 105 = the VEP 105 annotation gnomAD v4.1 used
GTF = DATA_DIR / 'annotations' / 'gencode.v39.annotation.gtf.gz'
FASTA = DATA_DIR / 'annotations' / 'reference' / 'GRCh38.primary_assembly.fa.gz'   # bgzip; contigs 1..22, X, Y, MT
# sanity-check inputs
PEXT = DATA_DIR / 'annotations' / 'pext_gtex_v10' / 'gnomad.pext.gtex_v10.base_level.tsv.gz'
CLINVAR = DATA_DIR / 'clinvar' / 'variant_summary_2026-11.txt.gz'
RMC_V2 = DATA_DIR / 'constraint' / 'rmc_v2.1.1' / 'gnomAD_v2.1.1_transcripts_with_rmc.tsv'
COMPLEX_CONSTRAINT_EXON_TABLE = (REPO.parent / 'complex_constraint' / 'outputs' / 'exon_constraint_vs_interface'
                                 / 'exon_table.tsv.gz')

# Exon-level consequence groups: name -> VEP annotations of the residue table. The residue table's `annotation` is
# the most severe consequence of each SNV on the transcript, so:
#   * mis / syn / lof_classic match the released gnomAD v4.1 definitions (checked in scripts/qc_residue_table.py):
#     mis = missense_variant only (start_lost is separate), syn = synonymous_variant only.
#   * syn_splice_region: synonymous SNVs in the splice region (first/last 1-3 coding bases of an exon) are labelled
#     splice_region_variant (VEP ranks it above synonymous). Every residue-indexed splice_region row has ref AA ==
#     alt AA. They are NOT in the released `syn`; add syn + syn_splice_region for all synonymous changes.
#   * Splice donor/acceptor (and the rest of lof_classic) have no residue index in the table (one row per gene), so
#     Phase 1 has stop_gained only; Phase 2 (hail/) adds per-exon splice donor/acceptor.
CSQ_GROUPS = {
    'mis': ('missense_variant',),
    'syn': ('synonymous_variant',),
    'stop_gained': ('stop_gained',),
    'start_lost': ('start_lost',),
    'syn_splice_region': ('splice_region_variant',),
}

# exon flagged low_power when expected missense < this (O/E is mostly noise below)
MIN_EXP_MIS = 10
# synonymous-outlier flags (data quality): synonymous variation should not be strongly depleted or inflated, so an
# exon whose synonymous O/E 90% CI (gnomAD method) lies below SYN_LOW_UPPER or above SYN_HIGH_LOWER is flagged.
# Low outliers are mostly exons in segmental duplications / paralogs where calls are filtered out but expected is
# not (median missense O/E of these exons ~0.08: they would otherwise look extremely constrained).
SYN_LOW_UPPER = 0.6
SYN_HIGH_LOWER = 1.5
