"""QC of the per-residue table (provenance: gnomAD constraint team; filtering not documented), before trusting exon sums.

1. Structure: rows, annotations (with / without residue_index), nulls, one transcript per gene, one UniProt per
   transcript, duplicate (transcript, residue, allele, annotation) keys, observed integer >= 0, expected > 0.
2. Reconciliation with the released gnomAD v4.1 transcript-level constraint (canonical = MANE transcripts):
   residue-table sums per transcript vs release, for
     syn          synonymous_variant                                      vs syn.{observed,expected}_variants
     mis          missense_variant                                        vs mis.*
     lof_classic  stop_gained + splice_donor_variant + splice_acceptor_variant  vs lof_classic.*
   Exact agreement means the residue table used the same variants, filters and expected-count model as the release.
   The table stores expected to 5 significant figures, so expected is compared with a relative tolerance.
3. Residues missing from the table (a gap in residue_index; from the Phase 1 transcript status): where they are.
4. Our CI code reproduces the released oe_ci.lower / upper from the released obs / exp (gnomAD grid method).

Run from the repo root after build_canonical_exon_constraint.py:  python scripts/qc_residue_table.py
Outputs: outputs/qc/{residue_table_qc.log, reconciliation.tsv.gz, reconciliation.png}
"""
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import polars as pl

from exon_constraint import residues
from exon_constraint.config import OUT_DIR, TRANSCRIPT_METRICS
from exon_constraint.logs import Log
from exon_constraint.stats import oe_ci_gnomad

QC = OUT_DIR / 'qc'
RECONCILE = {
    'syn': ['synonymous_variant'],
    'mis': ['missense_variant'],
    'lof_classic': ['stop_gained', 'splice_donor_variant', 'splice_acceptor_variant'],
}
REL_TOL = 1e-3   # "agrees": |table / release - 1| < 0.1%


def structure(lf, log):
    log('== 1. Structure')
    n = lf.select(pl.len()).collect().item()
    log(f'Rows: {n:,}')
    ann = (lf.group_by('annotation')
           .agg(pl.len().alias('rows'), pl.col('residue_index').is_not_null().sum().alias('rows_with_residue_index'),
                pl.col('observed').sum().alias('observed'), pl.col('expected').sum().alias('expected'))
           .sort('rows', descending=True).collect().to_pandas())
    log(ann.to_string(index=False))
    nulls = lf.select([pl.col(c).null_count() for c in lf.collect_schema().names()]).collect().to_pandas()
    log('Null counts:\n' + nulls.T.rename(columns={0: 'nulls'}).to_string())

    ids = lf.select('gene_id', 'transcript', 'uniprot_id').unique().collect()
    tx_per_gene = ids.group_by('gene_id').agg(pl.col('transcript').n_unique().alias('n'))
    up_per_tx = ids.drop_nulls('uniprot_id').group_by('transcript').agg(pl.col('uniprot_id').n_unique().alias('n'))
    log(f'Genes: {ids["gene_id"].n_unique():,}; transcripts: {ids["transcript"].n_unique():,}; '
        f'genes with > 1 transcript: {tx_per_gene.filter(pl.col("n") > 1).height}; '
        f'transcripts with > 1 UniProt ID: {up_per_tx.filter(pl.col("n") > 1).height}')
    key = ['transcript', 'residue_index', 'residue_allele', 'annotation']
    dups = lf.group_by(key).agg(pl.len().alias('n')).filter(pl.col('n') > 1).select(pl.len()).collect().item()
    log(f'Duplicated {key} keys: {dups:,}')
    v = lf.select((pl.col('observed') < 0).sum().alias('obs_negative'),
                  (pl.col('expected') <= 0).sum().alias('exp_nonpositive'),
                  pl.col('expected').min().alias('exp_min')).collect().to_pandas()
    log(v.to_string(index=False))
    sr = (lf.filter((pl.col('annotation') == 'splice_region_variant') & pl.col('residue_index').is_not_null())
          .with_columns(pl.col('residue_allele').str.extract(r'^\["([^"]*)","([^"]*)"\]', 1).alias('ref'),
                        pl.col('residue_allele').str.extract(r'^\["([^"]*)","([^"]*)"\]', 2).alias('alt'))
          .select(pl.len(), (pl.col('ref') == pl.col('alt')).sum().alias('synonymous')).collect().to_pandas())
    log(f'Residue-indexed splice_region_variant rows (= exon-edge synonymous):\n{sr.to_string(index=False)}')


def reconcile(lf, log):
    log('\n== 2. Reconciliation with the released transcript-level metrics')
    sums = (lf.group_by('transcript', 'annotation')
            .agg(pl.col('observed').sum().alias('obs'), pl.col('expected').sum().alias('exp')).collect())
    rel = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip')
    out = rel[['gene', 'gene_id', 'transcript']].copy()
    for g, anns in RECONCILE.items():
        s = (sums.filter(pl.col('annotation').is_in(anns)).group_by('transcript')
             .agg(pl.col('obs').sum().alias(f'table_obs_{g}'), pl.col('exp').sum().alias(f'table_exp_{g}'))
             .to_pandas())
        out = out.merge(s, on='transcript', how='left')
        out[f'release_obs_{g}'] = rel[f'{g}.observed_variants']
        out[f'release_exp_{g}'] = rel[f'{g}.expected_variants']
    in_table = set(sums['transcript'].unique().to_list())
    log(f'Release transcripts: {len(rel):,}; in residue table: {rel["transcript"].isin(in_table).sum():,}; '
        f'residue-table transcripts not in release: {len(in_table - set(rel["transcript"])):,}')
    out = out[out['transcript'].isin(in_table)].copy()

    rows = []
    for g in RECONCILE:
        for k in ('obs', 'exp'):
            t, r = out[f'table_{k}_{g}'].fillna(0), out[f'release_{k}_{g}']
            # the release leaves obs AND exp missing for a class with no observed variants: not comparable
            missing = r.isna()
            ratio = t / r.replace(0, np.nan)
            agree = np.isclose(t, r, rtol=REL_TOL, atol=0.01 if k == 'exp' else 0) | missing
            out[f'agree_{k}_{g}'] = agree
            rows.append(dict(group=g, value=k, n_compared=int((~missing).sum()), n_release_missing=int(missing.sum()),
                             n_release_missing_table_obs0=int((missing & (out[f'table_obs_{g}'].fillna(0) == 0)).sum()),
                             frac_agree=agree[~missing].mean(), n_disagree=int((~agree).sum()),
                             median_ratio=ratio.median(), p1_ratio=ratio.quantile(0.01), p99_ratio=ratio.quantile(0.99),
                             total_table=t[~missing].sum(), total_release=r.sum()))
    summ = pd.DataFrame(rows)
    log(f'Agreement within {REL_TOL:.1%} per transcript, among transcripts where the release has a value:\n' + summ.to_string(index=False, float_format='%.4g'))
    out['agree_all'] = out.filter(like='agree_').all(axis=1)
    log(f'Transcripts agreeing on all six: {out["agree_all"].sum():,} / {len(out):,} ({out["agree_all"].mean():.2%})')
    return out, summ


def missing_residues(recon, log):
    log('\n== 3. Residues missing from the table')
    path = OUT_DIR / 'exon_constraint.canonical.transcript_status.tsv'
    if not path.exists():
        log(f'  (skipped: run scripts/build_canonical_exon_constraint.py first; {path} missing)')
        return recon
    st = pd.read_csv(path, sep='\t')
    gapped = st[st['n_residues_missing'] > 0]
    log(f'Transcripts with residues missing: {len(gapped):,} / {len(st):,}; residues missing: '
        f'{st["n_residues_missing"].sum():,} of {st["n_codons"].sum():,} ({st["n_residues_missing"].sum() / st["n_codons"].sum():.2%})')
    log('Distribution of residues missing per gapped transcript:\n' + gapped['n_residues_missing'].describe().to_string())
    recon = recon.merge(st[['transcript', 'n_residues_missing']], on='transcript', how='left')
    tab = pd.crosstab(recon['n_residues_missing'].fillna(0) > 0, recon['agree_all'])
    log('Release agreement (columns) by whether the transcript has missing residues (rows):\n' + tab.to_string())
    return recon


def ci_reproduction(log):
    log('\n== 4. CI code vs released oe_ci (gnomAD grid method on released obs / exp)')
    rel = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip')
    for g in ('syn', 'mis', 'lof_classic', 'lof_hc'):
        obs, exp = rel[f'{g}.observed_variants'].to_numpy(float), rel[f'{g}.expected_variants'].to_numpy(float)
        lo, up = oe_ci_gnomad(obs, exp)
        ok = np.isfinite(rel[f'{g}.oe_ci.upper'])
        # released values are rounded to 4 significant figures and released exp is itself rounded, so allow 1 grid step
        d_lo = np.abs(lo[ok] - rel.loc[ok, f'{g}.oe_ci.lower']).to_numpy()
        d_up = np.abs(up[ok] - rel.loc[ok, f'{g}.oe_ci.upper']).to_numpy()
        log(f'  {g}: n = {ok.sum():,}; |lower diff| <= 0.001: {(d_lo <= 0.0011).mean():.4f}; '
            f'|upper diff| <= 0.001: {(d_up <= 0.0011).mean():.4f}; max diffs {d_lo.max():.3f}, {d_up.max():.3f}')


def plot(recon):
    fig, axes = plt.subplots(2, 3, figsize=(7.5, 5), dpi=300)
    for col, g in zip(axes.T, RECONCILE):
        for ax, k in zip(col, ('obs', 'exp')):
            x, y = recon[f'release_{k}_{g}'], recon[f'table_{k}_{g}'].fillna(0)
            bad = ~recon[f'agree_{k}_{g}']
            ax.scatter(x[~bad], y[~bad], s=3, alpha=0.3, color='0.4', edgecolor='none', rasterized=True,
                       label='agree')
            ax.scatter(x[bad], y[bad], s=5, alpha=0.8, color='firebrick', edgecolor='none', label='disagree')
            lim = [0.5, max(x.max(), y.max()) * 1.2]
            ax.plot(lim, lim, 'k--', alpha=0.5, zorder=0, lw=0.8)
            ax.set_xscale('log'), ax.set_yscale('log')
            ax.set_xlabel(f'Release {g} {k}', fontsize=7)
            ax.set_ylabel(f'Residue table {g} {k}', fontsize=7)
            ax.set_title(f'{g} {k}: {bad.sum():,} disagree', fontsize=7)
            ax.tick_params(labelsize=6)
            ax.spines[['top', 'right']].set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=6)
    plt.tight_layout()
    fig.savefig(QC / 'reconciliation.png')
    plt.close(fig)


def main():
    QC.mkdir(parents=True, exist_ok=True)
    log = Log(QC / 'residue_table_qc.log')
    lf = residues.scan()
    structure(lf, log)
    recon, _ = reconcile(lf, log)
    recon = missing_residues(recon, log)
    ci_reproduction(log)
    disagree = recon[~recon['agree_all']]
    log(f'\nDisagreeing transcripts (first 20 of {len(disagree):,}):')
    cols = ['gene', 'transcript'] + [f'{s}_{k}_{g}' for g in RECONCILE for k in ('obs', 'exp') for s in ('table', 'release')]
    log(disagree[cols].head(20).to_string(index=False, float_format='%.4g'))
    recon.to_csv(QC / 'reconciliation.tsv.gz', sep='\t', index=False, float_format='%.6g')
    plot(recon)
    log(f'Wrote {QC}')


if __name__ == '__main__':
    main()
