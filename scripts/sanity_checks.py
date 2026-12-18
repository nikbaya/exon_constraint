"""Sanity checks for the Phase 1 exon constraint table. Each check reports PASS / WARN / FAIL plus numbers.

A. Mechanical (exact)
  A1 conservation      exon sums == residue-table sums per transcript and consequence group
  A2 translation       residue-table reference AA == GENCODE v39 CDS translated from GRCh38 at every residue
  A3 reachable alleles every (ref -> alt AA, consequence) row is reachable by one SNV from the codon, with that class
  A4 start_lost        only in the first coding exon
  A5 CI code           gnomAD-grid CI reproduces released oe_ci (see also qc_residue_table.py)
  A6 cross-repo        identical to complex_constraint's exon_table.tsv.gz for shared exons
B. Calibration
  B7 opportunity       expected tracks the number of possible SNVs (CpG transitions weigh more); transcript possible
                       counts vs release
  B8 synonymous null   exon syn O/E centred on 1; share of exons whose 90% CI excludes 1
  B9 split codons      middle-base vs proportional assignment changes exon expected counts by little
C. Biology (should replicate known results)
  C10 gene constraint  exon mis / stop O/E rise with gene LOEUF decile, syn flat
  C11 NMD escape       stop-gained O/E higher in the NMD-escape region (last exon + last 50 nt of penultimate)
  C12 pext             low-pext exons less constrained than high-pext exons
  C13 alternative      exons skipped by >= 1 protein-coding isoform less constrained than constitutive exons
  C14 ClinVar          missense P/LP per expected missense falls with exon mis O/E (across and within genes)
  C15 RMC v2.1.1       exon mis O/E correlates with overlapping gnomAD v2.1.1 regional missense constraint
D. Data quality
  D16 syn outliers     exons flagged for implausible synonymous O/E (mostly segmental duplications)

Run from the repo root after build_canonical_exon_constraint.py:  python scripts/sanity_checks.py
Outputs: outputs/sanity/{report.md, sanity.log, sanity_biology.png, sanity_calibration.png, exon_pext.parquet}
"""
import re

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import polars as pl
from scipy import stats

from exon_constraint import residues, sequence
from exon_constraint.assign import residue_to_exon
from exon_constraint.config import (CLINVAR, COMPLEX_CONSTRAINT_EXON_TABLE, OUT_DIR, PEXT, RMC_V2,
                                    TRANSCRIPT_METRICS)
from exon_constraint.exons import SUM_COLS
from exon_constraint.gtf import load_gtf
from exon_constraint.logs import Log
from exon_constraint.stats import oe_ci_gamma, oe_ci_gnomad

OUT = OUT_DIR / 'sanity'
COLORS = {'syn': '#257de0', 'mis': '#e66a5c', 'stop_gained': '#9e1b1b'}   # validated (dataviz validate_palette)
LABELS = {'syn': 'Synonymous', 'mis': 'Missense', 'stop_gained': 'Stop-gained'}
CONSTRAINED = (1, 2, 3)   # LOEUF deciles counted as "constrained genes"
RESULTS = []


def record(check, name, status, detail):
    RESULTS.append(dict(check=check, name=name, status=status, detail=detail))
    LOG(f'[{status}] {check} {name}: {detail}')


def pooled(df, g):
    """Pooled O/E (sum obs / sum exp) with 90% gamma CI."""
    o, e = df[f'obs_{g}'].sum(), df[f'exp_{g}'].sum()
    lo, up = oe_ci_gamma([o], [e])
    return dict(oe=o / e if e > 0 else np.nan, lo=lo[0], up=up[0], obs=o, exp=e, n=len(df))


# ============================================================================= loading
def load():
    exons = pd.read_parquet(OUT_DIR / 'exon_constraint.canonical.gnomad_v4.1.parquet')
    status = pd.read_csv(OUT_DIR / 'exon_constraint.canonical.transcript_status.tsv', sep='\t')
    rel = pd.read_csv(TRANSCRIPT_METRICS, sep='\t', compression='gzip')
    loeuf = rel[['transcript', 'lof_hc.oe_ci.upper']].dropna()
    loeuf['loeuf_decile'] = pd.qcut(loeuf['lof_hc.oe_ci.upper'].rank(method='first'), 10, labels=range(1, 11)).astype(int)
    exons = exons.merge(loeuf[['transcript', 'loeuf_decile']], on='transcript', how='left')
    gtf = load_gtf()
    n_exons = gtf['exons'].groupby('transcript')['exon_number'].max().rename('n_exons_tx')
    exons = exons.join(n_exons, on='transcript')
    res = residues.residue_level().to_pandas()
    return exons, status, rel, res


def residue_frame(exons, res):
    """res + coding_exon_rank (middle base), minority exon rank (split codons), c. position of the middle base."""
    parts = []
    for t, d in exons.sort_values(['transcript', 'coding_exon_rank']).groupby('transcript', sort=False):
        lengths = d['cds_len'].to_numpy()
        ranks = d['coding_exon_rank'].to_numpy()
        nt = np.repeat(ranks, lengths)
        n = len(nt) // 3
        first, mid, third = nt[0:3 * n:3], nt[1:3 * n:3], nt[2:3 * n:3]
        assert (mid == ranks[residue_to_exon(lengths)]).all()
        minor = np.where(first != mid, first, third)
        parts.append(pd.DataFrame({'transcript': t, 'residue_index': np.arange(n), 'rank': mid, 'minor': minor,
                                   'split': first != third, 'c_mid': 3 * np.arange(n) + 2}))
    m = pd.concat(parts, ignore_index=True)
    return res.merge(m, on=['transcript', 'residue_index'], how='inner', validate='one_to_one')


# ============================================================================= A. mechanical
def a1_conservation(exons, res):
    keep = set(exons['transcript'])
    r = res[res['transcript'].isin(keep)].groupby('transcript')[SUM_COLS].sum()
    e = exons.groupby('transcript')[SUM_COLS].sum().reindex(r.index)
    bad = ~np.isclose(e.to_numpy(), r.to_numpy(), rtol=1e-9, atol=1e-9)
    record('A1', 'conservation', 'PASS' if not bad.any() else 'FAIL',
           f'{len(r):,} transcripts x {len(SUM_COLS)} sums; {bad.any(axis=1).sum()} transcripts differ')


def a2_translation(status):
    n_bad = int((status['n_mismatch'] > 0).sum())
    record('A2', 'translation', 'PASS' if n_bad == 0 else 'FAIL',
           f'{status["n_checked"].sum():,} residues in {len(status):,} transcripts; transcripts with any ref-AA '
           f'mismatch: {n_bad}; non-AUG starts (table M, not counted): {int(status["non_aug_start"].sum())}')


def a3_reachable(exons, n_tx=2000, seed=0):
    tx = pd.Series(exons['transcript'].unique()).sample(min(n_tx, exons['transcript'].nunique()), random_state=seed)
    raw = (residues.scan().filter(pl.col('residue_index').is_not_null() & pl.col('transcript').is_in(tx.tolist()))
           .collect().to_pandas())
    seqs = sequence.load_cds_sequences(exons[exons['transcript'].isin(set(tx))])
    cds = dict(zip(seqs['transcript'], seqs['cds_seq']))
    reach = sequence.reachable_alt_aa()
    allele = raw['residue_allele'].str.extract(r'^\["([^"]*)","([^"]*)"\]')
    raw['ref'], raw['alt'] = allele[0], allele[1]
    expect = {'missense_variant': 'mis', 'synonymous_variant': 'syn', 'splice_region_variant': 'syn',
              'stop_gained': 'stop'}
    codon = [cds[t][3 * i:3 * i + 3] for t, i in zip(raw['transcript'], raw['residue_index'])]
    got = [reach.get(c, {}).get(a) for c, a in zip(codon, raw['alt'])]
    is_start = raw['annotation'] == 'start_lost'
    ok = np.where(is_start, raw['residue_index'] == 0,
                  [g is not None and g == expect.get(an) for g, an in zip(got, raw['annotation'])])
    # known exceptions: non-AUG start codons (table ref 'M' at residue 0) and selenocysteine (ref 'U' at TGA)
    known = ((raw['residue_index'] == 0) & (raw['ref'] == 'M') & (pd.Series(codon) != 'ATG').to_numpy()) | \
            ((raw['ref'] == 'U') & (pd.Series(codon) == 'TGA').to_numpy())
    n_known = int((~ok & known).sum())
    ok = ok | known
    # completeness: reachable (residue, alt AA) pairs present in the table
    present = set(zip(raw['transcript'], raw['residue_index'], raw['alt']))
    n_reach = n_hit = 0
    for t in tx:
        s = cds[t]
        for i in range(len(s) // 3):
            for a in reach.get(s[3 * i:3 * i + 3], {}):
                n_reach += 1
                n_hit += (t, i, a) in present
    bad = raw.loc[~ok, 'annotation'].value_counts()
    record('A3', 'reachable alleles', 'PASS' if ok.mean() > 0.9999 else 'FAIL',
           f'{len(raw):,} allele rows in {len(tx):,} random transcripts; consistent with codon: {ok.mean():.6f} '
           f'(after {n_known} known exceptions: non-AUG start / selenocysteine codons)'
           f'{" (inconsistent by annotation: " + bad.to_dict().__repr__() + ")" if len(bad) else ""}; '
           f'reachable (residue, alt AA) pairs present in table: {n_hit / n_reach:.4f}')


def a4_start_lost(exons):
    s = exons[exons['exp_start_lost'] > 0]
    bad = s[~s['position'].isin(['first', 'only'])]
    first_len = exons[exons['coding_exon_rank'] == 0].set_index('transcript')['cds_len']
    explained = (first_len.reindex(bad['transcript']).to_numpy() < 2) & (bad['coding_exon_rank'] == 1).to_numpy()
    record('A4', 'start_lost location', 'PASS' if explained.all() else 'WARN',
           f'{len(s):,} exons with expected start_lost; outside first coding exon: {len(bad)}, of which '
           f'{explained.sum()} are exon 2 of a transcript whose first CDS segment is 1 nt (start codon\'s middle '
           f'base is in exon 2: expected)')


def a5_ci(rel):
    obs, exp = rel['mis.observed_variants'].to_numpy(float), rel['mis.expected_variants'].to_numpy(float)
    lo, up = oe_ci_gnomad(obs, exp)
    ok = np.isfinite(rel['mis.oe_ci.upper'])
    frac = (np.abs(up[ok] - rel.loc[ok, 'mis.oe_ci.upper']) <= 0.0011).mean()
    record('A5', 'CI code', 'PASS' if frac > 0.999 else 'FAIL',
           f'released misOEUF reproduced within 0.001 for {frac:.4%} of {ok.sum():,} transcripts')


def a6_cross_repo(exons):
    if not COMPLEX_CONSTRAINT_EXON_TABLE.exists():
        record('A6', 'cross-repo', 'WARN', f'{COMPLEX_CONSTRAINT_EXON_TABLE} not found; skipped')
        return
    cc = pd.read_csv(COMPLEX_CONSTRAINT_EXON_TABLE, sep='\t')
    m = cc.merge(exons, left_on=['transcript', 'exon_rank'], right_on=['transcript', 'coding_exon_rank'],
                 suffixes=('_cc', ''))
    # complex_constraint keys residues by UniProt ID; identical paralogs sharing one ID (e.g. histones) get pooled
    # there but not here (keyed by transcript), so compare those separately
    shared_up = exons.groupby('uniprot_id')['transcript'].nunique()
    m['shared_uniprot'] = m['uniprot_id'].map(shared_up).fillna(1) > 1
    ours = {'mis': m['obs_mis'] + m['obs_start_lost'], 'mis_e': m['exp_mis'] + m['exp_start_lost'],
            'syn': m['obs_syn'], 'syn_e': m['exp_syn'], 'lof': m['obs_stop_gained'], 'lof_e': m['exp_stop_gained']}
    theirs = {'mis': m['obs_mis_cc'], 'mis_e': m['exp_mis_cc'], 'syn': m['obs_syn_cc'], 'syn_e': m['exp_syn_cc'],
              'lof': m['obs_lof'], 'lof_e': m['exp_lof']}
    # complex_constraint leaves obs/exp NaN for 1-2 nt CDS segments (no residue); we store 0
    same = pd.DataFrame({k: np.isclose(ours[k], theirs[k].fillna(0), rtol=1e-6, atol=1e-6) for k in ours})
    u = ~m['shared_uniprot'].to_numpy()
    fr = same[u].mean()
    n_diff_shared = int((~same[~u].all(axis=1)).sum())
    record('A6', 'cross-repo (complex_constraint)', 'PASS' if fr.min() == 1.0 else 'WARN',
           f'{u.sum():,} shared exons ({m.loc[u, "transcript"].nunique():,} proteins) with a UniProt ID unique to one '
           f'transcript: identical fraction ' + ', '.join(f'{k} {v:.4f}' for k, v in fr.items())
           + f' (their mis = missense + start_lost). Exons of proteins whose UniProt ID is shared by several genes '
           f'(identical paralogs, e.g. histones): {(~u).sum()}, of which {n_diff_shared} differ because '
           f'complex_constraint pools the paralogs by UniProt ID')


def b7_opportunity(exons, rframe, rel):
    seqs = sequence.load_cds_sequences(exons)
    cds = dict(zip(seqs['transcript'], seqs['cds_seq']))
    rows = []
    for t, s in cds.items():
        p = sequence.possible_snvs(s)
        rows.append(pd.DataFrame({'transcript': t, 'residue_index': np.arange(len(p['mis'])), **p}))
    poss = pd.concat(rows, ignore_index=True)
    rf = rframe[['transcript', 'residue_index', 'rank']].merge(poss, on=['transcript', 'residue_index'])
    pc = ['syn', 'mis', 'stop', 'syn_cpg', 'mis_cpg', 'stop_cpg']
    ex = rf.groupby(['transcript', 'rank'])[pc].sum().reset_index()
    ex = exons.merge(ex, left_on=['transcript', 'coding_exon_rank'], right_on=['transcript', 'rank'])
    out = {}
    for g, p in (('mis', 'mis'), ('syn', 'syn'), ('stop_gained', 'stop')):
        X = np.c_[ex[p] - ex[f'{p}_cpg'], ex[f'{p}_cpg']]
        coef, *_ = np.linalg.lstsq(X, ex[f'exp_{g}'], rcond=None)
        r = stats.pearsonr(ex[p], ex[f'exp_{g}'])[0]
        r2 = stats.pearsonr(X @ coef, ex[f'exp_{g}'])[0]
        out[g] = (r, r2, coef[1] / coef[0])
    # transcript-level possible counts vs release
    tx = rf.groupby('transcript')[['mis']].sum().join(rel.set_index('transcript')['mis.possible_variants'])
    ratio = (tx['mis'] / tx['mis.possible_variants']).median()
    detail = '; '.join(f'{LABELS[g]}: r(exp, possible) = {r:.3f}, r(exp, nonCpG + CpG fit) = {r2:.3f}, '
                       f'CpG / nonCpG exp per possible = {k:.1f}x' for g, (r, r2, k) in out.items())
    status = 'PASS' if all(r2 > 0.9 and k > 3 for _, r2, k in out.values()) else 'WARN'
    record('B7', 'expected tracks opportunity', status,
           detail + f'; transcript possible missense (from sequence) / release mis.possible_variants: median {ratio:.4f}')
    return ex


def b8_syn_null(exons, min_exp=20):
    d = exons[exons['exp_syn'] >= min_exp]
    p = pooled(d, 'syn')
    excl = ((d['oe_ci_lower_syn'] > 1) | (d['oe_ci_upper_syn'] < 1)).mean()
    sd = d['z_raw_syn'].std()
    status = 'PASS' if (0.97 <= p['oe'] <= 1.03 and abs(d['oe_syn'].median() - 1) < 0.03) else 'WARN'
    record('B8', 'synonymous null', status,
           f'{len(d):,} exons with exp_syn >= {min_exp}: median O/E {d["oe_syn"].median():.3f}, pooled '
           f'{p["oe"]:.3f}; 90% CI excludes 1 in {excl:.1%} (Poisson expectation ~10%); SD of raw z {sd:.2f} '
           f'(1 if Poisson; > 1 = overdispersion between exons)')
    return d


def b9_split_codons(exons, rframe):
    s = rframe[rframe['split']]
    delta = pd.concat([
        s.groupby(['transcript', 'rank'])['exp_mis'].sum().mul(-1 / 3),
        s.groupby(['transcript', 'minor'])['exp_mis'].sum().mul(1 / 3).rename_axis(['transcript', 'rank']),
    ]).groupby(level=[0, 1]).sum().rename('delta')
    e = exons.set_index(['transcript', 'coding_exon_rank'])[['exp_mis']].join(delta.rename_axis(
        ['transcript', 'coding_exon_rank'])).fillna({'delta': 0})
    e = e[e['exp_mis'] >= 10]
    rel = (e['delta'].abs() / e['exp_mis'])
    record('B9', 'split-codon sensitivity', 'PASS' if rel.quantile(0.99) < 0.05 else 'WARN',
           f'proportional (1/3 per base) vs middle-base assignment, exons with exp_mis >= 10: median |change| '
           f'{rel.median():.2%}, 99th pct {rel.quantile(0.99):.2%}, max {rel.max():.2%}')


# ============================================================================= C. biology
def c10_gene_constraint(exons):
    rows = [dict(decile=int(k), group=g, **pooled(d, g)) for k, d in exons.groupby('loeuf_decile') for g in COLORS]
    t = pd.DataFrame(rows)
    rho = {g: stats.spearmanr(t.loc[t.group == g, 'decile'], t.loc[t.group == g, 'oe'])[0] for g in COLORS}
    syn_range = t.loc[t.group == 'syn', 'oe'].agg(['min', 'max'])
    ok = rho['mis'] > 0.9 and rho['stop_gained'] > 0.9 and syn_range['max'] - syn_range['min'] < 0.1
    LOG(t.pivot(index='decile', columns='group', values='oe').round(3).to_string())
    record('C10', 'gene constraint', 'PASS' if ok else 'WARN',
           'Spearman(LOEUF decile, pooled exon O/E): ' + ', '.join(f'{LABELS[g]} {r:.2f}' for g, r in rho.items())
           + f'; syn pooled O/E range {syn_range["min"]:.3f}-{syn_range["max"]:.3f}; mis decile 1 vs 10: '
           f'{t[(t.group == "mis") & (t.decile == 1)].oe.item():.3f} vs {t[(t.group == "mis") & (t.decile == 10)].oe.item():.3f}')
    return t


def c11_nmd(exons, rframe):
    ex = exons[(exons['n_coding_exons'] >= 2)]
    last = ex[ex['position'] == 'last']
    ok_tx = set(last.loc[last['exon_number'] == last['n_exons_tx'], 'transcript'])   # no 3'UTR intron
    pen = ex[ex['coding_exon_rank'] == ex['n_coding_exons'] - 2].set_index('transcript')
    r = rframe[rframe['transcript'].isin(ok_tx)].copy()
    r = r.join(pen['c_end'].rename('pen_c_end'), on='transcript')
    nce = ex.drop_duplicates('transcript').set_index('transcript')['n_coding_exons']
    r['n_coding'] = r['transcript'].map(nce)
    r['escape'] = (r['rank'] == r['n_coding'] - 1) | ((r['rank'] == r['n_coding'] - 2) & (r['c_mid'] > r['pen_c_end'] - 50))
    r = r.join(exons.drop_duplicates('transcript').set_index('transcript')['loeuf_decile'], on='transcript')
    r['loeuf_group'] = pd.cut(r['loeuf_decile'], [0, 3, 6, 10], labels=['LOEUF decile 1-3', '4-6', '7-10'])
    t = pd.DataFrame([dict(loeuf_group=k[0], escape=k[1], **pooled(d, 'stop_gained'))
                      for k, d in r.groupby(['loeuf_group', 'escape'], observed=True)])
    LOG(t[['loeuf_group', 'escape', 'oe', 'lo', 'up', 'obs', 'exp']].round(3).to_string(index=False))
    c = t[t.loeuf_group == 'LOEUF decile 1-3'].set_index('escape')
    ok = c.loc[True, 'lo'] > c.loc[False, 'up']
    record('C11', 'NMD escape', 'PASS' if ok else 'WARN',
           f'{len(ok_tx):,} transcripts (last coding exon = last exon); constrained genes (LOEUF decile 1-3) '
           f'stop-gained O/E: NMD-escape region {c.loc[True, "oe"]:.3f} ({c.loc[True, "lo"]:.3f}-{c.loc[True, "up"]:.3f}) '
           f'vs NMD-triggering {c.loc[False, "oe"]:.3f} ({c.loc[False, "lo"]:.3f}-{c.loc[False, "up"]:.3f}); '
           f'{c.loc[True, "oe"] / c.loc[False, "oe"]:.2f}x: escape-region stops are only modestly less depleted '
           f'(truncating most of a haploinsufficient protein is still damaging)')
    return t


def exon_mean_pext(exons, chunksize=2_000_000):
    """Mean GTEx v10 pext (exp_prop_mean) over the coding bases of each exon. Cached in OUT."""
    path = OUT / 'exon_pext.parquet'
    if path.exists():
        return pd.read_parquet(path)
    ex = exons[['gene_id', 'transcript', 'coding_exon_rank', 'cds_start', 'cds_end']].sort_values('cds_start')
    acc = []
    for chunk in pd.read_csv(PEXT, sep='\t', usecols=['locus', 'gene_id', 'exp_prop_mean'], chunksize=chunksize):
        chunk['pos'] = chunk['locus'].str.split(':').str[1].astype(int)
        chunk = chunk.sort_values('pos')
        m = pd.merge_asof(chunk, ex, left_on='pos', right_on='cds_start', by='gene_id', direction='backward')
        m = m[m['pos'] <= m['cds_end']]
        acc.append(m.groupby(['transcript', 'coding_exon_rank']).agg(
            pext_sum=('exp_prop_mean', 'sum'), pext_n=('exp_prop_mean', 'count'), n_bases=('pos', 'size')))
    p = pd.concat(acc).groupby(level=[0, 1]).sum().reset_index()
    p['pext_mean'] = p['pext_sum'] / p['pext_n'].replace(0, np.nan)
    p.to_parquet(path, index=False)
    return p


PEXT_BINS = [0, 0.1, 0.5, 0.9, 1.0001]
PEXT_LABELS = ['< 0.1', '0.1-0.5', '0.5-0.9', '>= 0.9']


def c12_pext(exons):
    p = exon_mean_pext(exons)
    e = exons.merge(p[['transcript', 'coding_exon_rank', 'pext_mean', 'n_bases']], on=['transcript', 'coding_exon_rank'],
                    how='left')
    cov = e['pext_mean'].notna().mean()
    e['pext_bin'] = pd.cut(e['pext_mean'], PEXT_BINS, labels=PEXT_LABELS, right=False)
    c = e[e['loeuf_decile'].isin(CONSTRAINED)]
    t = pd.DataFrame([dict(pext_bin=k, group=g, **pooled(d, g)) for k, d in c.groupby('pext_bin', observed=True)
                      for g in COLORS])
    lo, hi = PEXT_LABELS[0], PEXT_LABELS[-1]
    oe = t.set_index(['pext_bin', 'group'])['oe']
    ok = oe[(lo, 'mis')] > oe[(hi, 'mis')] and oe[(lo, 'stop_gained')] > oe[(hi, 'stop_gained')]
    record('C12', 'pext', 'PASS' if ok else 'WARN',
           f'exons with pext: {cov:.1%}; constrained genes, pooled O/E pext {lo} vs {hi}: '
           + ', '.join(f'{LABELS[g]} {oe[(lo, g)]:.3f} vs {oe[(hi, g)]:.3f}' for g in COLORS)
           + f'; n exons per bin: {c["pext_bin"].value_counts().reindex(PEXT_LABELS).tolist()}')
    return t, e


def c13_alternative(exons):
    e = exons[(exons['position'] == 'internal') & exons['loeuf_decile'].isin(CONSTRAINED)].copy()
    e['status'] = np.where(e['n_pc_tx_skipping'] > 0, 'skipped by an isoform', 'constitutive')
    t = pd.DataFrame([dict(frame=k[0], status=k[1], group=g, **pooled(d, g))
                      for k, d in e.groupby(['frame_class', 'status']) for g in ('mis', 'stop_gained', 'syn')])
    oe = t.set_index(['frame', 'status', 'group'])['oe']
    LOG(t[['frame', 'status', 'group', 'oe', 'lo', 'up', 'n']].round(3).to_string(index=False))
    ci = t.set_index(['frame', 'status', 'group'])
    sk, co = ci.loc[('in-frame', 'skipped by an isoform', 'mis')], ci.loc[('in-frame', 'constitutive', 'mis')]
    # only in-frame exons are a test: a protein-coding isoform skipping a frameshift exon changes the downstream
    # frame, so it says nothing about whether the canonical exon's residues are dispensable
    ok = sk['lo'] > co['up']
    record('C13', 'alternative vs constitutive', 'PASS' if ok else 'WARN',
           'internal exons of constrained genes, pooled missense O/E skipped vs constitutive (test: in-frame; '
           'frameshift descriptive): '
           + ', '.join(f'{f} {oe[(f, "skipped by an isoform", "mis")]:.3f} vs {oe[(f, "constitutive", "mis")]:.3f}'
                       for f in ('in-frame', 'frameshift'))
           + f'; n skipped = {(e.status != "constitutive").sum():,}, constitutive = {(e.status == "constitutive").sum():,}')
    return t


PLP = {'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'}
BLB = {'Benign', 'Likely benign', 'Benign/Likely benign'}
OE_BINS = [0, 0.4, 0.6, 0.8, 1.0, np.inf]
OE_LABELS = ['< 0.4', '0.4-0.6', '0.6-0.8', '0.8-1.0', '>= 1.0']


def c14_clinvar(exons):
    cv = pd.read_csv(CLINVAR, sep='\t', compression='gzip', low_memory=False,
                     usecols=['Type', 'Name', 'GeneSymbol', 'ClinicalSignificance', 'Assembly', 'Chromosome',
                              'PositionVCF'])
    cv = cv[(cv['Assembly'] == 'GRCh38') & (cv['Type'] == 'single nucleotide variant')]
    aa = cv['Name'].str.extract(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$')
    cv = cv[aa[0].notna() & (aa[2] != 'Ter') & (aa[0] != aa[2])]
    cv['cls'] = np.where(cv['ClinicalSignificance'].isin(PLP), 'plp',
                         np.where(cv['ClinicalSignificance'].isin(BLB), 'blb', None))
    cv = cv[cv['cls'].notna()]
    cv['chrom'] = 'chr' + cv['Chromosome'].astype(str)
    ex = exons[exons['exp_mis'] >= 10][['gene', 'chrom', 'transcript', 'coding_exon_rank', 'cds_start', 'cds_end',
                                        'oe_mis', 'exp_mis']]
    m = cv.merge(ex, left_on=['GeneSymbol', 'chrom'], right_on=['gene', 'chrom'])
    m = m[(m['PositionVCF'] >= m['cds_start']) & (m['PositionVCF'] <= m['cds_end'])]
    cnt = m.pivot_table(index=['transcript', 'coding_exon_rank'], columns='cls', values='PositionVCF',
                        aggfunc='size', fill_value=0)
    ex = ex.join(cnt, on=['transcript', 'coding_exon_rank']).fillna({'plp': 0, 'blb': 0})
    ex = ex[ex['gene'].isin(set(m['gene']))]          # genes with >= 1 classified missense in ClinVar
    ex['oe_bin'] = pd.cut(ex['oe_mis'], OE_BINS, labels=OE_LABELS, right=False)
    t = ex.groupby('oe_bin', observed=True).agg(plp=('plp', 'sum'), blb=('blb', 'sum'), exp=('exp_mis', 'sum'),
                                                n=('oe_mis', 'size')).reset_index()
    t['plp_per_1000_exp'] = 1000 * t['plp'] / t['exp']
    t['blb_per_1000_exp'] = 1000 * t['blb'] / t['exp']
    # within gene: exons below vs above their gene's median exon O/E (genes with >= 1 P/LP and >= 4 exons)
    g = ex.groupby('gene')
    w = ex[(g['plp'].transform('sum') > 0) & (g['oe_mis'].transform('size') >= 4)].copy()
    w['low'] = w['oe_mis'] < w.groupby('gene')['oe_mis'].transform('median')
    s = w.groupby('low')[['plp', 'exp_mis']].sum()
    within = (s.loc[True, 'plp'] / s.loc[True, 'exp_mis']) / (s.loc[False, 'plp'] / s.loc[False, 'exp_mis'])
    rho = stats.spearmanr(range(len(t)), t['plp_per_1000_exp'])[0]
    record('C14', 'ClinVar missense', 'PASS' if rho < -0.9 and within > 1.2 else 'WARN',
           f'{int(t.plp.sum()):,} P/LP and {int(t.blb.sum()):,} B/LB missense in {len(ex):,} exons; P/LP per 1000 '
           f'expected missense by exon O/E bin: ' + ', '.join(f'{b} {v:.1f}' for b, v in zip(t.oe_bin, t.plp_per_1000_exp))
           + f'; B/LB: ' + ', '.join(f'{v:.1f}' for v in t.blb_per_1000_exp)
           + f'; within-gene P/LP rate, below- vs above-median exons: {within:.2f}x ({w.gene.nunique():,} genes)')
    return t


AA3 = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C', 'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H',
       'Ile': 'I', 'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P', 'Ser': 'S', 'Thr': 'T', 'Trp': 'W',
       'Tyr': 'Y', 'Val': 'V', 'Sec': 'U', 'Ter': '*'}


def c15_rmc(exons, rframe):
    rmc = pd.read_csv(RMC_V2, sep='\t')
    for side in ('start', 'stop'):
        x = rmc[f'{side}_aa'].astype(str).str.extract(r'^([A-Z][a-z]{2})(\d+)$')
        rmc[f'{side}_letter'], rmc[f'{side}_pos'] = x[0].map(AA3), pd.to_numeric(x[1])
    rmc = rmc.dropna(subset=['start_pos', 'stop_pos'])
    rmc = rmc[rmc['transcript'].isin(set(exons['transcript']))]
    seqs = sequence.load_cds_sequences(exons)
    prot = dict(zip(seqs['transcript'], seqs['protein']))

    def match(t, letter, pos):
        p = prot.get(t, '')
        return 0 < pos <= len(p) and (p[int(pos) - 1] == letter or (pos == 1 and letter == 'M'))

    rmc['ok'] = [match(t, l1, p1) and match(t, l2, p2) for t, l1, p1, l2, p2 in
                 zip(rmc.transcript, rmc.start_letter, rmc.start_pos, rmc.stop_letter, rmc.stop_pos)]
    good_tx = set(rmc.groupby('transcript')['ok'].all().pipe(lambda s: s[s].index))
    rmc = rmc[rmc['transcript'].isin(good_tx)]
    rmc['lo'] = rmc[['start_pos', 'stop_pos']].min(axis=1).astype(int) - 1
    rmc['hi'] = rmc[['start_pos', 'stop_pos']].max(axis=1).astype(int) - 1
    reg = pd.DataFrame({'transcript': np.repeat(rmc['transcript'].to_numpy(), rmc['hi'] - rmc['lo'] + 1),
                        'residue_index': np.concatenate([np.arange(a, b + 1) for a, b in zip(rmc['lo'], rmc['hi'])]),
                        'rmc_oe': np.repeat(rmc['oe'].to_numpy(), rmc['hi'] - rmc['lo'] + 1)})
    reg = reg.drop_duplicates(['transcript', 'residue_index'])
    r = rframe[['transcript', 'residue_index', 'rank', 'exp_mis']].merge(reg, on=['transcript', 'residue_index'])
    r['w'] = r['rmc_oe'] * r['exp_mis']
    s = r.groupby(['transcript', 'rank'])[['w', 'exp_mis']].sum()
    s['rmc_oe'] = s['w'] / s['exp_mis']
    e = exons.set_index(['transcript', 'coding_exon_rank']).join(s[['rmc_oe']].rename_axis(
        ['transcript', 'coding_exon_rank']), how='inner')
    e = e[e['exp_mis'] >= 10]
    rho = stats.spearmanr(e['oe_mis'], e['rmc_oe'])[0]
    within = [stats.spearmanr(d['oe_mis'], d['rmc_oe'])[0] for _, d in e.groupby('gene')
              if len(d) >= 4 and d['rmc_oe'].nunique() > 1]
    record('C15', 'RMC v2.1.1', 'PASS' if rho > 0.3 and np.nanmedian(within) > 0 else 'WARN',
           f'{len(good_tx):,} RMC transcripts with residue numbering verified (of {rmc_tx_total(RMC_V2):,} in file); '
           f'{len(e):,} exons: Spearman(exon mis O/E, RMC region O/E) = {rho:.3f}; within-gene median r_s = '
           f'{np.nanmedian(within):.3f} over {len(within):,} genes (v2 is a subset of v4 samples, so not independent)')


def rmc_tx_total(path):
    return pd.read_csv(path, sep='\t', usecols=['transcript'])['transcript'].nunique()


# ============================================================================= figures
def style(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=6)
    ax.grid(False)


def dots(ax, t, x, groups, xlabels=None, offset=0.12):
    xs = {v: i for i, v in enumerate(xlabels if xlabels is not None else sorted(t[x].unique()))}
    for j, g in enumerate(groups):
        d = t[t.group == g]
        xx = np.array([xs[v] for v in d[x]]) + (j - (len(groups) - 1) / 2) * offset
        ax.errorbar(xx, d['oe'], yerr=[d['oe'] - d['lo'], d['up'] - d['oe']], fmt='o', ms=3, lw=1, capsize=0,
                    color=COLORS[g], label=LABELS[g])
    ax.set_xticks(range(len(xs)), list(xs), fontsize=6)
    ax.axhline(1, color='0.5', lw=0.8, ls=':', zorder=0)


def plot_biology(t10, t11, t12, t13, t14):
    fig, axes = plt.subplots(2, 3, figsize=(7.5, 5), dpi=300)
    a = axes[0, 0]
    dots(a, t10, 'decile', list(COLORS), offset=0.2)
    a.set_xlabel('Gene LOEUF decile (1 = most constrained)', fontsize=7)
    a.set_ylabel('Pooled exon O/E (90% CI)', fontsize=7)
    a.set_title('a  Exon O/E tracks gene constraint', fontsize=7, loc='left')
    a.legend(frameon=False, fontsize=6)

    a = axes[0, 1]
    groups = ['LOEUF decile 1-3', '4-6', '7-10']
    for j, (esc, col, lab) in enumerate(((False, COLORS['stop_gained'], 'NMD-triggering'),
                                         (True, '#e66a5c', 'NMD-escape region'))):
        d = t11[t11.escape == esc].set_index('loeuf_group').reindex(groups)
        xx = np.arange(len(groups)) + (j - 0.5) * 0.2
        a.errorbar(xx, d['oe'], yerr=[d['oe'] - d['lo'], d['up'] - d['oe']], fmt='o', ms=3, lw=1, color=col, label=lab)
    a.set_xticks(range(len(groups)), groups, fontsize=6)
    a.axhline(1, color='0.5', lw=0.8, ls=':', zorder=0)
    a.set_ylabel('Stop-gained O/E (90% CI)', fontsize=7)
    a.set_title('b  NMD escape', fontsize=7, loc='left')
    a.legend(frameon=False, fontsize=6)

    a = axes[0, 2]
    dots(a, t12, 'pext_bin', list(COLORS), xlabels=PEXT_LABELS, offset=0.2)
    a.set_xlabel('Exon mean pext (GTEx v10)', fontsize=7)
    a.set_ylabel('Pooled exon O/E (90% CI)', fontsize=7)
    a.set_title('c  Expression: LOEUF decile 1-3 genes', fontsize=7, loc='left')

    a = axes[1, 0]
    t = t13.copy()
    t['x'] = t['frame'] + '\n' + t['status'].str.replace('skipped by an isoform', 'skipped')
    order = ['in-frame\nconstitutive', 'in-frame\nskipped', 'frameshift\nconstitutive', 'frameshift\nskipped']
    dots(a, t, 'x', ['mis', 'stop_gained', 'syn'], xlabels=order, offset=0.2)
    a.set_ylabel('Pooled exon O/E (90% CI)', fontsize=7)
    a.set_title('d  Internal exons, LOEUF decile 1-3 genes', fontsize=7, loc='left')

    a = axes[1, 1]
    x = np.arange(len(t14))
    a.plot(x, t14['plp_per_1000_exp'], '-o', ms=3, lw=1, color=COLORS['stop_gained'], label='P/LP missense')
    a.plot(x, t14['blb_per_1000_exp'], '-o', ms=3, lw=1, color=COLORS['syn'], label='B/LB missense')
    a.set_xticks(x, t14['oe_bin'].astype(str), fontsize=6)
    a.set_xlabel('Exon missense O/E', fontsize=7)
    a.set_ylabel('ClinVar variants per 1,000\nexpected missense', fontsize=7)
    a.set_title('e  ClinVar (Nov 2026)', fontsize=7, loc='left')
    a.legend(frameon=False, fontsize=6)
    axes[1, 2].axis('off')
    for ax in axes.ravel()[:5]:
        style(ax)
    plt.tight_layout()
    fig.savefig(OUT / 'sanity_biology.png')
    plt.close(fig)


def plot_calibration(ex_poss, syn_exons):
    fig, axes = plt.subplots(1, 3, figsize=(7.5, 2.5), dpi=300)
    for a, (g, p) in zip(axes[:2], (('mis', 'mis'), ('syn', 'syn'))):
        a.scatter(ex_poss[p], ex_poss[f'exp_{g}'], s=2, alpha=0.2, color=COLORS[g], edgecolor='none', rasterized=True)
        a.set_xlabel(f'Possible {LABELS[g].lower()} SNVs in exon', fontsize=7)
        a.set_ylabel(f'Expected {LABELS[g].lower()}', fontsize=7)
        a.set_xscale('log'), a.set_yscale('log')
        style(a)
    axes[0].set_title('a  Expected vs opportunity', fontsize=7, loc='left')
    a = axes[2]
    a.hist(syn_exons['oe_syn'].clip(upper=2.5), bins=60, color=COLORS['syn'])
    a.axvline(1, color='0.3', lw=0.8, ls=':')
    a.set_xlabel('Exon synonymous O/E (exp >= 20)', fontsize=7)
    a.set_ylabel('Exons', fontsize=7)
    a.set_title('b  Synonymous null', fontsize=7, loc='left')
    style(a)
    plt.tight_layout()
    fig.savefig(OUT / 'sanity_calibration.png')
    plt.close(fig)


def d16_syn_outliers(exons):
    f = exons['syn_outlier'].fillna('')
    low, high = exons[f == 'low'], exons[f == 'high']
    record('D16', 'synonymous-outlier flag', 'PASS' if low['oe_mis'].median() < 0.3 else 'WARN',
           f'flagged low (syn O/E CI upper < 0.6): {len(low):,} exons in {low.gene.nunique():,} genes, median '
           f'missense O/E {low.oe_mis.median():.2f} (co-depletion of all classes = missing calls, not selection); '
           f'flagged high (syn CI lower > 1.5): {len(high):,} exons, median missense O/E {high.oe_mis.median():.2f}. '
           f'Top low-flag genes: {", ".join(low.gene.value_counts().head(8).index)}')


def write_report():
    t = pd.DataFrame(RESULTS)
    lines = ['# Exon constraint sanity checks', '',
             'Generated by `scripts/sanity_checks.py` on the Phase 1 table '
             '(`outputs/exon_constraint.canonical.gnomad_v4.1.parquet`).', '',
             f'Summary: {(t.status == "PASS").sum()} PASS, {(t.status == "WARN").sum()} WARN, '
             f'{(t.status == "FAIL").sum()} FAIL.', '',
             '| Check | Name | Status | Detail |', '|---|---|---|---|']
    lines += [f'| {r.check} | {r.name} | {r.status} | {r.detail} |' for r in t.itertuples()]
    lines += ['', 'Figures: `sanity_biology.png` (C10-C14), `sanity_calibration.png` (B7, B8).', '']
    (OUT / 'report.md').write_text('\n'.join(lines))


def main():
    global LOG
    OUT.mkdir(parents=True, exist_ok=True)
    LOG = Log(OUT / 'sanity.log')
    exons, status, rel, res = load()
    rframe = residue_frame(exons, res)
    a1_conservation(exons, res)
    a2_translation(status)
    a3_reachable(exons)
    a4_start_lost(exons)
    a5_ci(rel)
    a6_cross_repo(exons)
    ex_poss = b7_opportunity(exons, rframe, rel)
    syn_exons = b8_syn_null(exons)
    b9_split_codons(exons, rframe)
    t10 = c10_gene_constraint(exons)
    t11 = c11_nmd(exons, rframe)
    t12, _ = c12_pext(exons)
    t13 = c13_alternative(exons)
    t14 = c14_clinvar(exons)
    c15_rmc(exons, rframe)
    d16_syn_outliers(exons)
    plot_biology(t10, t11, t12, t13, t14)
    plot_calibration(ex_poss, syn_exons)
    write_report()
    LOG(f'Wrote {OUT / "report.md"}')


LOG = print

if __name__ == '__main__':
    main()
