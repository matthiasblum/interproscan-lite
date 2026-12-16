import gzip
import hashlib
import logging
import re
import zlib
from collections.abc import Iterable, Generator
from contextlib import contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile

from .errors import FastaError
from .model import Protein
from .utils import open_text

logger = logging.getLogger(__name__)


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYUOXBZJ"
NUCLEIC_ACIDS = "ACGTUN"
MAX_LENGTH = 100_000


def read_fasta(path: Path) -> list[Protein]:
    proteins: dict[str, Protein] = {}
    md5s = {}  # sequence ID -> MD5
    ignored = []  # records without a sequence
    nucleotides = []  # IDs of records with
    header = seq_id = seq_descr = ""
    chunks = []

    def flush() -> None:
        if not header:
            return

        # A stop codon at the end is not a residue
        sequence = "".join(chunks).rstrip("*")
        if "*" in sequence:
            raise FastaError(
                f"Sequence '{seq_id}' has a stop codon (*) at position {sequence.index('*') + 1}"
            )
        elif len(sequence) > MAX_LENGTH:
            raise FastaError(
                f"Sequence '{seq_id}' is too long ({len(sequence)} residues, maximum: {MAX_LENGTH})"
            )
        elif not sequence:
            ignored.append(seq_id)
            return

        md5 = hashlib.md5(sequence.encode()).hexdigest().upper()
        protein = proteins.get(md5)
        if protein is None:
            protein = proteins[md5] = Protein(md5, sequence)
            if re.fullmatch(f"[{NUCLEIC_ACIDS}]{{50,}}", sequence):
                # unlikely to be a whole protein
                nucleotides.append(seq_id)

        if md5s.setdefault(seq_id, md5) != md5:
            raise FastaError(f"Record ID '{seq_id}' is used for multiple sequences")

        protein.xrefs.add((seq_id, seq_descr))

    for lineno, line in enumerate(_lines(path), start=1):
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            parts = header.split(maxsplit=1)
            seq_id = parts[0] if parts else ""
            seq_descr = parts[1] if len(parts) > 1 else ""
            chunks = []
            continue

        seq = re.sub(r"\s+", "", line).upper()
        if not seq:
            continue
        elif not header:
            # before the first header, or in a record without a header
            continue
        elif not re.fullmatch(f"[{AMINO_ACIDS}*]+", seq):
            bad = sorted(set(seq) - set(AMINO_ACIDS + "*"))
            raise FastaError(
                f"Invalid character(s) found in the input FASTA file "
                f"(line {lineno}, sequence '{seq_id}'): "
                f"{' '.join(repr(c) for c in bad)}"
            )

        chunks.append(seq)

    flush()

    if not proteins:
        raise FastaError(f"{path}: no sequences")

    if ignored:
        logger.warning(
            "%d records(s) without a sequence, e.g. '%s'", len(ignored), ignored[0]
        )

    if nucleotides:
        logger.warning(
            "%d sequence(s) look like nucleotides, e.g. '%s': only proteins are supported",
            len(nucleotides),
            nucleotides[0],
        )

    return list(proteins.values())


def _lines(path: Path) -> Generator[str]:
    try:
        with open_text(path) as fh:
            yield from fh
    except (EOFError, UnicodeDecodeError, gzip.BadGzipFile, zlib.error) as exc:
        # damaged, or not a text file
        raise FastaError(f"cannot read {path}: {exc}") from exc


@contextmanager
def write_fasta(sequences: Iterable[tuple[str, str]]) -> Generator[Path]:
    """Temporary FASTA file of (name, sequence) pairs."""
    with NamedTemporaryFile("wt", suffix=".faa", encoding="utf-8") as fh:
        for name, sequence in sequences:
            fh.write(f">{name}\n{sequence}\n")
        fh.flush()
        yield Path(fh.name)
