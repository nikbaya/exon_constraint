"""Parse GENCODE GTF records (transcripts, exons, CDS, selenocysteines) into DataFrames.

IDs are returned unversioned (ENST00000641515.2 -> ENST00000641515), matching the gnomAD tables. The chrY copies of
pseudo-autosomal transcripts (`*_PAR_Y`) are dropped; the chrX copy is kept. Coordinates are 1-based inclusive.
"""
import gzip

import pandas as pd

from . import cache
from .config import GTF

TRANSCRIPT_TAGS = {'Ensembl_canonical': 'is_canonical', 'MANE_Select': 'is_mane_select', 'basic': 'is_basic',
                   'cds_start_NF': 'cds_start_nf', 'cds_end_NF': 'cds_end_nf'}


def parse_attributes(text):
    """GTF attribute column -> (dict of key -> value, list of tags)."""
    attrs, tags = {}, []
    for item in text.strip().rstrip(';').split(';'):
        item = item.strip()
        if not item:
            continue
        key, _, value = item.partition(' ')
        value = value.strip('"')
        if key == 'tag':
            tags.append(value)
        else:
            attrs[key] = value
    return attrs, tags


def unversion(ensembl_id):
    return ensembl_id.split('.')[0]


def read_gtf(path=GTF):
    """Return dict of DataFrames: transcripts, exons, cds, selenocysteine (all GENCODE transcripts, not only coding)."""
    transcripts, exons, cds, sec = [], [], [], []
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            chrom, _, feature, start, end, _, strand, phase, attr_text = line.rstrip('\n').split('\t')
            if feature not in ('transcript', 'exon', 'CDS', 'Selenocysteine'):
                continue
            attrs, tags = parse_attributes(attr_text)
            if attrs['transcript_id'].endswith('_PAR_Y'):
                continue
            row = dict(transcript=unversion(attrs['transcript_id']), chrom=chrom, start=int(start), end=int(end),
                       strand=strand)
            if feature == 'transcript':
                row.update(transcript_version=attrs['transcript_id'], gene_id=unversion(attrs['gene_id']),
                           gene=attrs['gene_name'], gene_type=attrs['gene_type'],
                           transcript_type=attrs['transcript_type'], transcript_name=attrs.get('transcript_name'),
                           protein_id=unversion(attrs['protein_id']) if 'protein_id' in attrs else None)
                row.update({col: tag in tags for tag, col in TRANSCRIPT_TAGS.items()})
                transcripts.append(row)
            elif feature == 'Selenocysteine':
                sec.append(row)
            else:
                row.update(exon_number=int(attrs['exon_number']), exon_id=unversion(attrs['exon_id']))
                if feature == 'CDS':
                    row['phase'] = int(phase)
                    cds.append(row)
                else:
                    exons.append(row)
    return {'transcripts': pd.DataFrame(transcripts), 'exons': pd.DataFrame(exons), 'cds': pd.DataFrame(cds),
            'selenocysteine': pd.DataFrame(sec, columns=['transcript', 'chrom', 'start', 'end', 'strand'])}


def load_gtf(path=GTF, use_cache=True):
    """read_gtf with an on-disk parquet cache (invalidated when the GTF changes)."""
    names = ['transcripts', 'exons', 'cds', 'selenocysteine']
    paths = {n: cache.cache_path(f'gencode.{path.name}.{n}') for n in names}
    if use_cache and all(cache.is_fresh(p, [path]) for p in paths.values()):
        return {n: cache.read(p) for n, p in paths.items()}
    tables = read_gtf(path)
    if use_cache:
        for n, p in paths.items():
            cache.write(tables[n], p, sources=[path])
    return tables
