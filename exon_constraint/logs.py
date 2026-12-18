"""Log to stdout and a file at once."""
from pathlib import Path


class Log:
    def __init__(self, path, mode='w'):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        self._fh = open(path, mode)

    def __call__(self, *args):
        print(*args)
        print(*args, file=self._fh)
        self._fh.flush()

    def close(self):
        self._fh.close()
