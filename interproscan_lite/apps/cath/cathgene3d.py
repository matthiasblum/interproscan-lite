import pickle
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path

from ...datadir import DataError
from ...model import Fragment, Location, Match, Signature
from ...utils import open_text
from ..base import Application, MatchesBySequence
from ..hmmer3 import Domain, Hit, hmmsearch
from .resolve_hits import ResolvedHit, Settings, hit_from_alignment, resolve


# Gaps between pieces of a domain of up to this length are filled
MAX_GAP_TO_FILL = 20
# Pieces of discontinuous-domain hits shorter than this are dropped
MIN_DOMAIN_LENGTH = 10


class CATHGene3D(Application):
    name = "CATH-Gene3D"
    directory = "cath"
    data_files = {
        "hmm": "gene3d/gene3d_main.hmm",
        "families": "gene3d/model_to_family_map.tsv",
        "regions": "gene3d/discontinuous_regs.pkl.py3",
    }

    def run(self, proteins, sequences, cpus):
        families = _load_family_map(self.files["families"])
        regions = DiscontinuousRegions(self.files["regions"])

        hits = hmmsearch(
            self.hmm_path(), sequences, cpus=cpus, alignments=True, Z=65245, E=0.001
        )
        settings = Settings(worst_permissible_bitscore=25.0, min_dc_hmm_coverage=0.8)
        return _postprocess(hits, families, regions, settings)


class DiscontinuousRegions:
    def __init__(self, path: Path):
        with path.open("rb") as fh:
            # model -> position (0-based) -> [domain, ...]
            self.models = pickle.load(fh, encoding="utf-8")

    def domain_at(self, model: str, position: int) -> str | None:
        """Domain at a model position (1-based), or None."""
        values = self.models[model].get(position - 1)
        return values[0] if values else None


@dataclass(slots=True)
class Assignment:
    domain_id: str
    superfamily: str
    hit: ResolvedHit
    regions: list[tuple[int, int]]  # residue ranges (inclusive)


def _load_family_map(path: Path) -> dict[str, str]:
    """CATH domain ID -> superfamily (e.g. 1xq4A00 -> 2.60.40.1470)."""
    families = {}
    with open_text(path) as fh:
        for line in fh:
            domain, superfamily, _ = line.split("\t")
            families[domain] = superfamily

    return families


def _postprocess(
    hits: dict[str, list[Hit]],
    families: dict[str, str],
    regions: DiscontinuousRegions,
    settings: Settings,
) -> MatchesBySequence:
    library = CATHGene3D.name
    results: MatchesBySequence = {}
    for seq_id, seq_hits in hits.items():
        full_hits = []
        for hit in seq_hits:
            for dom in hit.domains:
                full_hit = _full_hit(hit, dom, settings)
                if full_hit is not None:
                    full_hits.append(full_hit)

        if not full_hits:
            continue

        resolved = resolve(full_hits, settings)

        assignments = _assign_superfamilies(resolved, families, regions)
        if assignments:
            results[seq_id] = _to_matches(assignments, library)

    return results


def _full_hit(hit: Hit, dom: Domain, settings: Settings):
    return hit_from_alignment(
        hit.model_name,
        hit.hmm_length,
        dom.score,
        dom.hmm_from,
        dom.hmm_to,
        dom.ali_from,
        dom.env_from,
        dom.env_to,
        dom.hmm_alignment,
        dom.target_alignment,
        settings,
        data=(hit, dom),
    )


def _consecutive_runs(positions: list[int]) -> list[list[int]]:
    runs = []
    for _, group in groupby(enumerate(positions), lambda x: x[1] - x[0]):
        group = list(group)
        runs.append([group[0][1], group[-1][1]])
    return runs


def _split_discontinuous(
    resolved: ResolvedHit, regions: DiscontinuousRegions
) -> list[tuple[str, list[list[int]]]]:
    """Split the hit of a discontinuous-domain model into its domains."""
    model = resolved.hit.label
    resolved_positions = set()
    for start, stop in resolved.resolved:
        resolved_positions.update(range(start, stop + 1))

    domain_positions = {}
    domain_of_residue = {}
    for region in resolved.hit.aligned_regions:
        for offset in range(region.length):
            residue = region.seq_start + offset
            if residue not in resolved_positions:
                continue

            domain = regions.domain_at(model, region.hmm_start + offset)
            domain_of_residue[residue] = domain
            if domain:
                domain_positions.setdefault(domain, []).append(residue)

    results = []
    for domain, positions in domain_positions.items():
        merged = []
        for i, run in enumerate(_consecutive_runs(positions)):
            if i == 0:
                merged.append(run)
                continue

            prev = merged[-1]
            if run[0] - prev[1] <= MAX_GAP_TO_FILL:
                # fill the gap unless residues in between belong to another domain
                conflict = False
                for r in range(prev[0] + 1, run[1]):
                    d = domain_of_residue.get(r)
                    if d is not None and d != domain:
                        conflict = True
                        break

                if conflict:
                    merged.append(run)
                else:
                    merged[-1] = [prev[0], run[1]]
            else:
                merged.append(run)

        length = sum(stop - start + 1 for start, stop in merged)
        if length >= MIN_DOMAIN_LENGTH:
            results.append((domain, merged))

    return results


def _assign_superfamilies(
    resolved: list[ResolvedHit], families: dict[str, str], regions: DiscontinuousRegions
) -> list[Assignment]:
    assignments = []
    for hit in resolved:
        model = hit.hit.label
        if not model.startswith("dc_"):
            domain = model.split("-")[0]
            assignments.append(
                Assignment(domain, families.get(domain, "-"), hit, hit.resolved)
            )
            continue

        for domain, domain_regions in _split_discontinuous(hit, regions):
            assignments.append(
                Assignment(
                    domain,
                    families.get(domain, "-"),
                    hit,
                    [tuple(r) for r in domain_regions],
                )
            )

    return assignments


def _to_matches(assignments: list[Assignment], library: str) -> list[Match]:
    matches: dict[str, Match] = {}
    for a in assignments:
        raw_hit, dom = a.hit.hit.data
        regions = sorted(a.regions)
        if len(regions) > 1:
            fragments = []
            for i, (start, end) in enumerate(regions):
                if i == 0:
                    status = "C_TERMINAL_DISC"
                elif i + 1 < len(regions):
                    status = "NC_TERMINAL_DISC"
                else:
                    status = "N_TERMINAL_DISC"

                fragments.append(Fragment(start, end, status))
        else:
            fragments = [Fragment(regions[0][0], regions[0][1], "CONTINUOUS")]

        location = Location(
            min(start for start, _ in regions),
            max(end for _, end in regions),
            hmm_start=dom.hmm_from,
            hmm_end=dom.hmm_to,
            hmm_length=raw_hit.hmm_length,
            hmm_bounds=dom.hmm_bounds,
            envelope_start=dom.env_from,
            envelope_end=dom.env_to,
            evalue=dom.i_evalue,
            score=a.hit.hit.score,
            fragments=fragments,
        )
        match = matches.get(a.domain_id)
        if match is None:
            signature = Signature(f"G3DSA:{a.superfamily}", library)
            matches[a.domain_id] = Match(
                a.domain_id, signature, raw_hit.evalue, raw_hit.score, [location]
            )
        else:
            match.locations.append(location)

    return list(matches.values())
