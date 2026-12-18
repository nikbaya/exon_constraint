"""Pure helpers for the website data build (scripts/build_site_data.py): exon-skipping consequences, NMD, pext per
tissue, ClinVar classification. Nothing here feeds the exon constraint table itself.
"""
import re

import numpy as np
import pandas as pd

from .sequence import translate

AA3 = {'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys', 'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His',
       'I': 'Ile', 'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro', 'S': 'Ser', 'T': 'Thr', 'W': 'Trp',
       'Y': 'Tyr', 'V': 'Val', 'U': 'Sec', '*': 'Ter', 'X': 'Xaa'}
NMD_RULE_NT = 50   # PTC more than 50 nt upstream of the last exon-exon junction -> NMD predicted


# ---------------------------------------------------------------------------------------------------------------
# transcript geometry

def junctions_c(tx_exon_lengths, cds_offset):
    """c. position of the last nucleotide before each exon-exon junction of the mature mRNA.

    :param tx_exon_lengths: lengths of ALL exons of the transcript (UTR-only exons included), 5'->3'.
    :param cds_offset: number of mRNA nucleotides before c.1 (5' UTR length).
    Positions in the 3' UTR continue past the CDS (c. numbering without '*'); 5' UTR junctions are <= 0.
    """
    ends = np.cumsum(tx_exon_lengths)[:-1]
    return [int(e - cds_offset) for e in ends]


def nmd_escape_from(junctions, nmd_nt=NMD_RULE_NT):
    """First c. position whose PTC escapes NMD (last junction - 50 + 1); None for single-exon transcripts."""
    if not junctions:
        return None
    return junctions[-1] - nmd_nt + 1


def three_letter(protein, pos):
    aa = protein[pos - 1] if 0 < pos <= len(protein) else '*'
    return f'{AA3.get(aa, "Xaa")}{pos}'


def skip_effect(cds, c_start, c_end, junctions, nmd_nt=NMD_RULE_NT):
    """Consequence of skipping one internal coding exon (c_start..c_end, 1-based) from a CDS (stop codon included).

    Returns dict: frame ('in-frame' / 'frameshift'), hgvs_p, aa_removed (in-frame: residues deleted), ptc_c (new stop,
    c. of its first base in the skipped mRNA), nmd (True / False / None when no stop before the CDS end), note.
    """
    L = c_end - c_start + 1
    new = cds[:c_start - 1] + cds[c_end:]
    p_old = translate(cds).split('*')[0]
    p_full = translate(new)
    stop = p_full.find('*')
    out = dict(frame='in-frame' if L % 3 == 0 else 'frameshift', exon_nt=L)
    if stop < 0:
        q = p_full
        out.update(ptc_c=None, nmd=None)
    else:
        q = p_full[:stop]
        ptc = 3 * stop + 1
        # junctions of the skipped mRNA: the two flanking the exon merge into one at c_start - 1; later ones shift
        jn = sorted({j for j in junctions if j < c_start - 1} | {c_start - 1}
                    | {j - L for j in junctions if j > c_end})
        jn = [j for j in jn if j > 0 or j == c_start - 1]
        last = jn[-1] if jn else None
        out.update(ptc_c=ptc, nmd=None if last is None else bool(ptc < last - nmd_nt + 1))
    a = 0
    while a < min(len(p_old), len(q)) and p_old[a] == q[a]:
        a += 1
    if out['frame'] == 'in-frame':
        if stop >= 0 and len(q) < len(p_old) - L // 3 - 1:
            # a stop codon created at the junction: truncation rather than an in-frame deletion
            out.update(frame='in-frame (stop at junction)', hgvs_p=f'p.({three_letter(p_old, a + 1)}*)',
                       aa_removed=len(p_old) - a)
            return out
        b = 0
        while b < min(len(p_old), len(q)) - a and p_old[-1 - b] == q[-1 - b]:
            b += 1
        dele, ins = p_old[a:len(p_old) - b], q[a:len(q) - b]
        rng = three_letter(p_old, a + 1) if len(dele) == 1 else \
            f'{three_letter(p_old, a + 1)}_{three_letter(p_old, a + len(dele))}'
        out['hgvs_p'] = f'p.({rng}del)' if not ins else f'p.({rng}delins{"".join(AA3[x] for x in ins)})'
        out['aa_removed'] = len(dele)
        out['nmd'] = False   # no premature stop
        return out
    if stop >= 0 and stop == a:
        out['hgvs_p'] = f'p.({three_letter(p_old, a + 1)}*)'
    elif stop >= 0:
        out['hgvs_p'] = f'p.({three_letter(p_old, a + 1)}{AA3.get(q[a], "Xaa")}fs*{stop - a + 1})'
    else:
        out['hgvs_p'] = f'p.({three_letter(p_old, a + 1)}{AA3.get(q[a], "Xaa") if a < len(q) else "Xaa"}fs*?)'
        out['note'] = 'no stop codon before the end of the CDS (new stop in the 3\' UTR)'
    out['aa_removed'] = len(p_old) - a
    return out


# ---------------------------------------------------------------------------------------------------------------
# pext per tissue

def exon_pext_by_tissue(pext_path, exons, chunksize=1_000_000):
    """Mean pext over the coding bases of each exon, per GTEx tissue (+ exp_prop_mean). NaN bases are skipped.

    :param exons: DataFrame with gene_id, transcript, coding_exon_rank, cds_start, cds_end.
    Returns (DataFrame transcript, coding_exon_rank, <tissue columns>, list of tissue columns).
    """
    header = pd.read_csv(pext_path, sep='\t', nrows=0).columns.tolist()
    tissues = [c for c in header if c not in ('locus', 'gene_id', 'gene_symbol')]
    ex = exons[['gene_id', 'transcript', 'coding_exon_rank', 'cds_start', 'cds_end']].sort_values('cds_start')
    sums, counts = [], []
    dtypes = {t: 'float32' for t in tissues}
    for chunk in pd.read_csv(pext_path, sep='\t', chunksize=chunksize, dtype=dtypes,
                             usecols=['locus', 'gene_id'] + tissues):
        chunk['pos'] = chunk['locus'].str.split(':').str[1].astype(np.int64)
        chunk = chunk.drop(columns='locus').sort_values('pos')
        m = pd.merge_asof(chunk, ex, left_on='pos', right_on='cds_start', by='gene_id', direction='backward')
        m = m[m['pos'] <= m['cds_end']]
        g = m.groupby(['transcript', 'coding_exon_rank'])[tissues]
        sums.append(g.sum(min_count=1))
        counts.append(g.count())
    s = pd.concat(sums).groupby(level=[0, 1]).sum(min_count=1)
    n = pd.concat(counts).groupby(level=[0, 1]).sum()
    mean = (s / n.replace(0, np.nan)).astype('float32').reset_index()
    return mean, tissues


# ---------------------------------------------------------------------------------------------------------------
# ClinVar

PLP = {'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic', 'Pathogenic/Likely pathogenic/Pathogenic, low penetrance',
       'Likely pathogenic, low penetrance', 'Pathogenic, low penetrance', 'Pathogenic/Pathogenic, low penetrance'}
BLB = {'Benign', 'Likely benign', 'Benign/Likely benign'}
STARS = {'practice guideline': 4, 'reviewed by expert panel': 3,
         'criteria provided, multiple submitters, no conflicts': 2, 'criteria provided, single submitter': 1,
         'criteria provided, conflicting classifications': 1}
_C = re.compile(r':(c\.[^ ]+)')
_P = re.compile(r'\((p\.[^)]+)\)\s*$')
_INTRONIC = re.compile(r'^c\.[*-]?\d+([+-])(\d+)')


def clinvar_category(name):
    """Variant class from the ClinVar HGVS name: mis, syn, non(sense), fs, splice (+/-1-2), splreg (intronic 3-20),
    inframe, start, deep (intronic > 20), utr, other."""
    c = _C.search(name)
    c = c.group(1) if c else ''
    p = _P.search(name)
    p = p.group(1) if p else ''
    m = _INTRONIC.match(c)
    if m and not p.startswith('p.') or (m and p in ('p.?', '')):
        off = int(m.group(2))
        return 'splice' if off <= 2 else 'splreg' if off <= 20 else 'deep'
    if p:
        if p == 'p.?' or p.startswith('p.?'):
            return 'other'
        if p.endswith('=') or p == 'p.(=)':
            return 'syn'
        if 'fs' in p:
            return 'fs'
        if p.startswith('p.Met1') and ('?' in p or not re.search(r'p\.Met1[A-Z][a-z]{2}$', p)):
            return 'start'
        if p.endswith('Ter') or p.endswith('*'):
            return 'non'
        if re.search(r'(del|ins|dup)', p):
            return 'inframe'
        if re.fullmatch(r'p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}', p):
            return 'mis'
    if c.startswith('c.-') or c.startswith('c.*'):
        return 'utr'
    return 'other'


def short_hgvs(name):
    c = _C.search(name)
    p = _P.search(name)
    return ' '.join(x for x in [c.group(1) if c else '', p.group(1) if p else ''] if x)
