import gzip
from pathlib import Path
from typing import TextIO


def decode(raw: bytes) -> str:
    try:
        return raw.decode("utf-8").strip()
    except UnicodeDecodeError:
        return raw.decode("iso-8859-1").strip()


def open_binary(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rb")

    return open(path, "rb")


def open_text(path: Path, errors: str = "strict") -> TextIO:
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", errors=errors)
