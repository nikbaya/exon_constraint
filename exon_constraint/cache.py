"""Tiny on-disk parquet cache (CACHE_DIR) with a JSON sidecar recording the source files' size and mtime.

A cached table is reused only while every source file is unchanged. Safe to delete CACHE_DIR at any time.
"""
import json
from pathlib import Path

import pandas as pd

from .config import CACHE_DIR

CACHE_FORMAT_VERSION = 1


def cache_path(name):
    return CACHE_DIR / f'{name}.parquet'


def _fingerprint(sources):
    return {'version': CACHE_FORMAT_VERSION,
            'sources': {str(s): [Path(s).stat().st_size, Path(s).stat().st_mtime] for s in sources}}


def _sidecar(path):
    return Path(str(path) + '.json')


def is_fresh(path, sources):
    path, side = Path(path), _sidecar(path)
    if not (path.exists() and side.exists()):
        return False
    try:
        return json.loads(side.read_text()) == _fingerprint(sources)
    except (OSError, ValueError):
        return False


def write(df, path, sources):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(path, index=False)
    _sidecar(path).write_text(json.dumps(_fingerprint(sources)))


def read(path):
    return pd.read_parquet(path)
