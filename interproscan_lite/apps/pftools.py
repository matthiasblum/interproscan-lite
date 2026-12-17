import logging
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ..model import Location, Match, Protein, Signature
from ..utils import find_program, run_command
from ..sequences import write_fasta

logger = logging.getLogger(__name__)


def pfsearch(
    profiles: list[Path],
    proteins: list[Protein],
    library: str,
    cpus: int,
    level: int = 0,
) -> dict[str, list[Match]]:
    program = find_program("pfsearchV3")

    def search(profile: Path) -> str:
        # One thread per profile is faster than one profile at a time with all threads
        proc = run_command(
            program, "-f", "-o", "7", "-L", str(level), "-t", "1", profile, fasta
        )
        return proc.stdout

    with (
        write_fasta((p.md5, p.sequence) for p in proteins) as fasta,
        ThreadPoolExecutor(cpus) as pool,
    ):
        outputs = pool.map(search, profiles)
        lines = (line for output in outputs for line in output.splitlines())
        return _parse_pfsearch(lines, library)


def _parse_pfsearch(lines: Iterable[str], library: str) -> dict[str, list[Match]]:
    """Matches per sequence, with one location per line.

    Fields are: profile (``accession|name``), profile start and end, sequence,
    sequence start and end, raw score, normalised score, strand and alignment.
    """
    results: dict[str, dict[str, Match]] = {}
    for line in lines:
        profile, _, _, seq_id, start, end, _, score, _, alignment = line.split()
        accession = profile.split("|")[0]
        matches = results.setdefault(seq_id, {})
        if accession not in matches:
            matches[accession] = Match(accession, Signature(accession, library))

        matches[accession].locations.append(
            Location.continuous(
                int(start), int(end), score=float(score), alignment=alignment
            )
        )

    return {seq_id: list(matches.values()) for seq_id, matches in results.items()}
