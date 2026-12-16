import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path

from fingerprintscan import Database, Hit

from ..model import Location, Match, Signature
from ..utils import open_text
from .base import Application


# Sequences are scanned in several processes, each with its own database:
# threads would not help, because Database.scan() holds the GIL
_database: Database | None = None

# Hardcoded in fingerPRINTScan (PathFinder.cc): its tables 2 and 3,
# the latter with the positions of the motifs,
# only show the ten best fingerprints. The Python package returns all of them.
MAX_HITS = 10


class PRINTS(Application):
    name = "PRINTS"
    directory = "prints"
    data_files = {"pval": "prints.pval", "hierarchy": "FingerPRINTShierarchy.db"}

    def run(self, proteins, sequences, cpus):
        hierarchy = parse_hierarchy(self.files["hierarchy"])
        results = {}
        chunksize = 64
        with ProcessPoolExecutor(
            max_workers=min(cpus, math.ceil(len(proteins) / chunksize)),
            mp_context=get_context("spawn"),
            initializer=_load_database,
            initargs=(self.files["pval"],),
        ) as pool:
            scans = pool.map(_scan, (p.sequence for p in proteins), chunksize=chunksize)
            for protein, hits in zip(proteins, scans):
                if matches := postprocess(hits, hierarchy, self.name):
                    results[protein.md5] = matches

        return results


@dataclass(slots=True)
class HierarchyEntry:
    evalue_cutoff: float
    min_motifs: int
    is_domain: bool = False
    relatives: tuple[str, ...] = ()  # fingerprint names


def _load_database(path: Path) -> None:
    global _database
    _database = Database(path)


def parse_hierarchy(path: Path) -> dict[str, HierarchyEntry]:
    """Fingerprint name -> entry.

    Lines are `name|accession|E-value cutoff|minimum number of motifs|relatives`,
    where relatives are comma-separated names, or `*` for domains.
    """
    entries = {}
    with open_text(path) as fh:
        for line in fh:
            fields = [f.strip() for f in line.split("|")]
            if line.startswith("#") or len(fields) < 4:
                continue

            relatives = fields[4] if len(fields) > 4 else ""
            entry = HierarchyEntry(
                float(fields[2]), int(fields[3]), is_domain=relatives == "*"
            )
            if relatives and not entry.is_domain:
                entry.relatives = tuple(relatives.split(","))

            entries[fields[0]] = entry

    return entries


def _scan(sequence: str) -> list[Hit]:
    hits = _database.scan(
        sequence,
        evalue=0.0001,
        distance=10,
        num_sequences=257043,
        num_residues=84355444,
    )
    return hits[:MAX_HITS]


def postprocess(
    hits: list[Hit], hierarchy: dict[str, HierarchyEntry], library: str
) -> list[Match]:
    matches = []
    for hit in _select([h for h in hits if h.significant], hierarchy):
        match = Match(
            hit.accession,
            Signature(hit.accession, library),
            evalue=hit.evalue,
            graphscan=hit.graphscan,
        )

        for motif in hit.motifs:
            # Motifs can overhang both ends of the sequence ('#' in the matched sequence)
            overhang = len(motif.sequence) - len(motif.sequence.rstrip("#"))
            match.locations.append(
                Location.continuous(
                    max(1, motif.position),
                    motif.position + motif.length - 1 - overhang,
                    pvalue=motif.pvalue,
                    score=motif.id_score,
                    motif_number=motif.number,
                )
            )
        match.locations.sort(key=lambda loc: (loc.motif_number, loc.start, loc.end))
        matches.append(match)

    return matches


def _select(hits: list[Hit], hierarchy: dict[str, HierarchyEntry]) -> list[Hit]:
    selected = []
    allowed = set(hierarchy)
    for hit in sorted(hits, key=lambda h: (h.evalue, h.accession)):
        entry = hierarchy.get(hit.name)
        if hit.evalue > entry.evalue_cutoff or len(hit.motifs) < entry.min_motifs:
            continue
        elif not entry.is_domain:
            if hit.name not in allowed:
                continue
            elif len(entry.relatives) < len(allowed):
                allowed = set(entry.relatives)

        selected.append(hit)

    return selected
