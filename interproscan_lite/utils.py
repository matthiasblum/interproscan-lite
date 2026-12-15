import gzip
from pathlib import Path
from typing import TextIO


def open_text(path: Path, errors: str = "strict") -> TextIO:
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", errors=errors)
