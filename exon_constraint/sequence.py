"""CDS sequences and translations of GENCODE transcripts from the GRCh38 FASTA.

The FASTA is bgzip-compressed (readable as multi-member gzip), contigs named 1..22, X, Y, MT. It is streamed once, one
chromosome in memory at a time (no pysam / random access needed). Results are cached in CACHE_DIR.
"""
import gzip

import numpy as np
import pandas as pd

from . import cache
from .config import FASTA, GTF

BASES = 'TCAG'
AMINO = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON_TABLE = {a + b + c: AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate(cds):
    """Translate a CDS (length multiple of 3 not required; trailing bases ignored). Unknown codons -> 'X'."""
    cds = cds.upper()
    return ''.join(CODON_TABLE.get(cds[i:i + 3], 'X') for i in range(0, len(cds) - len(cds) % 3, 3))


def fasta_contig(chrom):
    """GENCODE chromosome name -> FASTA contig name."""
    c = chrom[3:] if chrom.startswith('chr') else chrom
    return 'MT' if c == 'M' else c


def iter_fasta(path=FASTA):
    """Yield (contig, sequence) for each FASTA record, one at a time."""
    name, chunks = None, []
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.rstrip('\n'))
    if name is not None:
        yield name, ''.join(chunks)


def build_cds_sequences(catalog, path=FASTA):
    """One row per transcript in `catalog`: transcript, cds_seq (5'->3' on the transcript strand), protein.

    `catalog` rows must be in transcript order within each transcript (as build_cds_catalog returns them).
    """
    cat = catalog.assign(contig=catalog['chrom'].map(fasta_contig))
    by_contig = {c: d for c, d in cat.groupby('contig', sort=False)}
    rows = []
    for contig, seq in iter_fasta(path):
        d = by_contig.pop(contig, None)
        if d is None:
            continue
        for t, g in d.groupby('transcript', sort=False):
            parts = [seq[s - 1:e] for s, e in zip(g['cds_start'], g['cds_end'])]
            cds = ''.join(parts) if g['strand'].iat[0] == '+' else ''.join(revcomp(p) for p in parts)
            rows.append((t, cds.upper()))
    if by_contig:
        raise ValueError(f'contigs not found in FASTA: {sorted(by_contig)}')
    out = pd.DataFrame(rows, columns=['transcript', 'cds_seq'])
    out['protein'] = out['cds_seq'].map(translate)
    return out


def load_cds_sequences(catalog, use_cache=True):
    path = cache.cache_path('cds_sequences.gencode_v39')
    if use_cache and cache.is_fresh(path, [FASTA, GTF]):
        seqs = cache.read(path)
        if set(catalog['transcript']) <= set(seqs['transcript']):
            return seqs
    seqs = build_cds_sequences(catalog)
    if use_cache:
        cache.write(seqs, path, sources=[FASTA, GTF])
    return seqs


def ref_aa_mismatches(res_transcript, res_index, res_ref_aa, proteins):
    """Count residues whose reference AA differs from the translated CDS, per transcript.

    :param proteins: dict transcript -> protein string (from load_cds_sequences).
    :return: DataFrame transcript, n_checked, n_mismatch, n_beyond_cds, first_mismatch (residue_index or -1),
        non_aug_start (residue 0 is 'M' in the table but the start codon is not ATG, e.g. MYC/VEGFA CTG starts; the
        initiator is Met regardless, so this is not counted as a mismatch).
    Selenocysteine: GENCODE translates Sec as TGA ('*' here); a table 'U' or '*' at such a codon is not counted.
    """
    df = pd.DataFrame({'transcript': res_transcript, 'residue_index': res_index, 'ref_aa': res_ref_aa})
    out = []
    for t, g in df.groupby('transcript', sort=False):
        prot = proteins.get(t)
        if prot is None:
            out.append((t, len(g), 0, len(g), -1, False))
            continue
        idx = g['residue_index'].to_numpy()
        beyond = idx >= len(prot)
        p = np.frombuffer(prot.encode(), dtype='S1')
        trans = np.full(len(idx), b'?', dtype='S1')
        trans[~beyond] = p[idx[~beyond]]
        ref = g['ref_aa'].to_numpy().astype('S1')
        sec = (trans == b'*') & np.isin(ref, [b'U', b'*'])
        alt_start = (idx == 0) & (ref == b'M') & (trans != b'M')
        mism = ~beyond & (trans != ref) & ~sec & ~alt_start
        first = int(idx[mism][0]) if mism.any() else -1
        out.append((t, len(g), int(mism.sum()), int(beyond.sum()), first, bool(alt_start.any())))
    return pd.DataFrame(out, columns=['transcript', 'n_checked', 'n_mismatch', 'n_beyond_cds', 'first_mismatch',
                                      'non_aug_start'])


# ----------------------------------------------------------------------------- possible SNVs per codon
_BASE_IDX = {b: i for i, b in enumerate('ACGT')}
CODONS = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT']           # index = 16 a + 4 b + c
SYN, MIS, STOP, NONE = 0, 1, 2, -1


def _snv_class_table():
    """class3[codon, pos, alt_base] = SYN / MIS / STOP (NONE when alt == ref, or ref codon is a stop)."""
    t = np.full((64, 3, 4), NONE, dtype=np.int8)
    for ci, codon in enumerate(CODONS):
        ref_aa = CODON_TABLE[codon]
        if ref_aa == '*':
            continue
        for pos in range(3):
            for bi, b in enumerate('ACGT'):
                if b == codon[pos]:
                    continue
                aa = CODON_TABLE[codon[:pos] + b + codon[pos + 1:]]
                t[ci, pos, bi] = SYN if aa == ref_aa else STOP if aa == '*' else MIS
    return t


SNV_CLASS = _snv_class_table()


def reachable_alt_aa():
    """dict codon -> {alt amino acid: 'syn' | 'mis' | 'stop'} reachable by one SNV."""
    out = {}
    for ci, codon in enumerate(CODONS):
        d = {}
        for pos in range(3):
            for bi, b in enumerate('ACGT'):
                c = SNV_CLASS[ci, pos, bi]
                if c != NONE:
                    d[CODON_TABLE[codon[:pos] + b + codon[pos + 1:]]] = ('syn', 'mis', 'stop')[c]
        out[codon] = d
    return out


def possible_snvs(cds_seq):
    """Per residue (codon) of a CDS: possible SNV counts by class, all and CpG transitions only.

    Returns dict of int arrays (length = number of codons): syn, mis, stop, syn_cpg, mis_cpg, stop_cpg.
    CpG transitions: C>T at a C followed by G, G>A at a G preceded by C, using the CDS sequence as context (bases
    across exon junctions are joined, intronic flanks are not available: an approximation at exon edges only).
    Codons containing non-ACGT bases count nothing.
    """
    s = np.frombuffer(cds_seq.encode(), dtype='S1')
    n = len(s) // 3
    s = s[:3 * n]
    code = np.full(len(s), -1, dtype=np.int16)
    for b, i in _BASE_IDX.items():
        code[s == b.encode()] = i
    c3 = code.reshape(n, 3)
    valid = (c3 >= 0).all(axis=1)
    codon_idx = np.where(valid, 16 * c3[:, 0] + 4 * c3[:, 1] + c3[:, 2], 0)
    cls = SNV_CLASS[codon_idx]                                  # (n, 3, 4)
    cls[~valid] = NONE
    out = {name: (cls == k).sum(axis=(1, 2)) for name, k in (('syn', SYN), ('mis', MIS), ('stop', STOP))}
    # CpG transitions
    nxt = np.r_[code[1:], -1]
    prv = np.r_[-1, code[:-1]]
    cpg_c = (code == _BASE_IDX['C']) & (nxt == _BASE_IDX['G'])     # C>T
    cpg_g = (code == _BASE_IDX['G']) & (prv == _BASE_IDX['C'])     # G>A
    alt = np.where(cpg_c, _BASE_IDX['T'], np.where(cpg_g, _BASE_IDX['A'], -1)).reshape(n, 3)
    pos = np.broadcast_to(np.arange(3), (n, 3))
    cls_cpg = np.where(alt >= 0, SNV_CLASS[codon_idx[:, None], pos, np.maximum(alt, 0)], NONE)
    cls_cpg[~valid] = NONE
    for name, k in (('syn', SYN), ('mis', MIS), ('stop', STOP)):
        out[f'{name}_cpg'] = (cls_cpg == k).sum(axis=1)
    return out
