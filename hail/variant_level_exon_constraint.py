"""Phase 2 (Hail): sum gnomAD v4.1 per-variant observed / expected over the coding exons of every transcript.

Needs read access to the gnomAD per-variant expected Hail Table (private bucket):
  gs://gnomad/v4.1/constraint_coverage_corrected/apply_models/transcript_consequences/
      gnomad.v4.1.per_variant_expected.coverage_corrected.ht
(the table the per-residue constraint was built from; one row per variant x transcript). Field names below are the
ones gnomad-3d-missense-constraint (ProEmis3D) reads; run with --describe first and override with --obs-expr /
--exp-expr / --transcript-field if the schema differs.

Exon windows come from scripts/export_exon_intervals.py; each variant row is joined to its own transcript's windows (GENCODE v39 coding exons of every transcript with a CDS;
assignment rule in exon_constraint/phase2.py). Variants falling in no window of their own transcript (UTR-only
exons, deep intronic, up/downstream) are not assigned; their per-transcript totals are exported separately so the
assignment can be checked.

Usage (Dataproc; the intervals TSV can be gs:// or a local path shipped with the job):
  hailctl dataproc start exon-constraint --requester-pays-allow-all --num-workers 8
  hailctl dataproc submit exon-constraint hail/variant_level_exon_constraint.py \
      --intervals gs://<bucket>/exon_intervals.gencode_v39.tsv.gz --out gs://<bucket>/exon_constraint_phase2 \
      [--genes TSC1,SCN1A,CACNA1C,GRIN1]       # cheap first run
  # then locally: python scripts/finalize_phase2.py --agg <out>/exon_agg.tsv.bgz --tx <out>/transcript_totals.tsv.bgz
Local test on a synthetic table: python hail/test_variant_level_exon_constraint.py (exon_constraint_hail env)
"""
import argparse

import hail as hl

PER_VARIANT_HT = ('gs://gnomad/v4.1/constraint_coverage_corrected/apply_models/transcript_consequences/'
                  'gnomad.v4.1.per_variant_expected.coverage_corrected.ht')
ACCEPTOR_SIDE = ['splice_acceptor_variant', 'splice_polypyrimidine_tract_variant']
DONOR_SIDE = ['splice_donor_variant', 'splice_donor_5th_base_variant', 'splice_donor_region_variant']
INTERVAL_TYPES = {'coding_exon_rank': hl.tint32, 'exon_start': hl.tint32, 'exon_end': hl.tint32,
                  'window_start': hl.tint32, 'window_end': hl.tint32, 'cds_start': hl.tint32, 'cds_end': hl.tint32}


def load_intervals(path, genes=None):
    """Exon windows from the TSV, optionally restricted to `genes` (unkeyed table, one row per coding exon)."""
    iv = hl.import_table(path, types=INTERVAL_TYPES, force=path.endswith('.gz'))
    if genes:
        iv = iv.filter(hl.literal(set(genes)).contains(iv.gene))
    return iv


def windows_by_transcript(iv):
    """transcript -> array of exon windows. A key join on transcript (the per-variant table is one row per
    variant x transcript) is simpler and cheaper than an interval join over all transcripts' overlapping windows."""
    return (iv.group_by('transcript')
            .aggregate(exons=hl.agg.collect(hl.struct(coding_exon_rank=iv.coding_exon_rank, exon_start=iv.exon_start,
                                                      exon_end=iv.exon_end, window_start=iv.window_start,
                                                      window_end=iv.window_end, strand=iv.strand, chrom=iv.chrom))))


def gene_intervals(iv, reference_genome='GRCh38'):
    """Locus intervals of the windows, for hl.filter_intervals in test runs."""
    return [hl.Interval(hl.Locus(r.chrom, max(1, r.window_start), reference_genome), hl.Locus(r.chrom, r.window_end,
                        reference_genome), includes_end=True) for r in iv.select('chrom', 'window_start', 'window_end').collect()]


def choose_exon(ht, matches):
    """Among exon windows of the variant's own transcript, pick one (rule in exon_constraint/phase2.py)."""
    pos = ht.locus.position
    is_acc = hl.literal(ACCEPTOR_SIDE).contains(ht.annotation)
    is_don = hl.literal(DONOR_SIDE).contains(ht.annotation)

    def key(m):
        five = hl.if_else(m.strand == '+', m.exon_start, m.exon_end)
        three = hl.if_else(m.strand == '+', m.exon_end, m.exon_start)
        d5, d3 = hl.abs(pos - five), hl.abs(pos - three)
        inside = (pos >= m.exon_start) & (pos <= m.exon_end)
        return (hl.case().when(inside, 0).when(is_acc, d5).when(is_don, d3).default(hl.min(d5, d3)),
                m.coding_exon_rank)

    return hl.or_missing(hl.len(matches) > 0, hl.sorted(matches, key=key)[0])


def run(ht, iv, obs_expr, exp_expr, transcript_field='transcript'):
    """Returns (exon aggregate table, per-transcript totals table)."""
    ht = ht.annotate(_tx=ht[transcript_field], _obs=hl.float64(obs_expr(ht)), _exp=hl.float64(exp_expr(ht)))
    win = windows_by_transcript(iv)
    pos = ht.locus.position
    own = hl.or_else(win[ht._tx].exons, hl.empty_array(win.exons.dtype.element_type)).filter(
        lambda m: (m.chrom == ht.locus.contig) & (pos >= m.window_start) & (pos <= m.window_end))
    ht = ht.annotate(_exon=choose_exon(ht, own))
    tx_totals = (ht.group_by(transcript=ht._tx, annotation=ht.annotation)
                 .aggregate(obs=hl.agg.sum(ht._obs), exp=hl.agg.sum(ht._exp), n=hl.agg.count(),
                            n_assigned=hl.agg.count_where(hl.is_defined(ht._exon))))
    a = ht.filter(hl.is_defined(ht._exon))
    agg = (a.group_by(transcript=a._tx, coding_exon_rank=a._exon.coding_exon_rank, annotation=a.annotation)
           .aggregate(obs=hl.agg.sum(a._obs), exp=hl.agg.sum(a._exp), n=hl.agg.count()))
    return agg, tx_totals


def _expr(text):
    """'calibrate_mu.observed_variants[0]' -> function of the table row."""
    def f(row):
        return eval(text, {'hl': hl}, {k: row[k] for k in row.row.dtype.fields})   # trusted CLI input only
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--per-variant-ht', default=PER_VARIANT_HT)
    ap.add_argument('--intervals', required=True, help='TSV from scripts/export_exon_intervals.py')
    ap.add_argument('--out', help='output prefix (gs:// or local dir)')
    ap.add_argument('--genes', help='comma-separated gene symbols: restrict to these (test run)')
    ap.add_argument('--obs-expr', default='calibrate_mu.observed_variants[0]')
    ap.add_argument('--exp-expr', default='expected_variants[0]')
    ap.add_argument('--transcript-field', default='transcript')
    ap.add_argument('--describe', action='store_true', help='print the per-variant table schema and exit')
    args = ap.parse_args()

    hl.init(default_reference='GRCh38')
    ht = hl.read_table(args.per_variant_ht)
    if args.describe:
        ht.describe()
        ht.show(5)
        return
    genes = args.genes.split(',') if args.genes else None
    iv = load_intervals(args.intervals, genes)
    if genes:
        ht = hl.filter_intervals(ht, gene_intervals(iv))
    agg, tx = run(ht, iv, _expr(args.obs_expr), _expr(args.exp_expr), args.transcript_field)
    agg.export(f'{args.out}/exon_agg.tsv.bgz')
    tx.export(f'{args.out}/transcript_totals.tsv.bgz')


if __name__ == '__main__':
    main()
