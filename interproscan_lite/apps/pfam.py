from pathlib import Path

from ..model import Fragment, Location, Match, Signature
from ..utils import decode, open_binary
from .hmmer3 import Hit, hmmsearch
from .base import Application, MatchesBySequence, strip_version


MIN_LENGTH = 8


class Pfam(Application):
    name = "Pfam"
    directory = "pfam"
    data_files = {"hmm": "pfam_a.hmm", "dat": "pfam_a.dat"}

    def run(self, proteins, sequences, cpus):
        nested = _parse_dat(self.files["dat"])
        hits = hmmsearch(
            self.hmm_path(), sequences, cpus=cpus, Z=61295632, bit_cutoffs="gathering"
        )
        return _postprocess(hits, nested)


def _parse_dat(path: Path) -> dict[str, list[str]]:
    """Return the accessions of the families that can be nested in each family."""
    name2acc = {}
    nested_names = {}
    name = accession = None

    with open_binary(path) as fh:
        for raw in fh:
            line = decode(raw)
            if line.startswith("#=GF ID"):
                name = line.split()[2]
            elif line.startswith("#=GF AC"):
                accession = line.split()[2].split(".")[0]
                name2acc[name] = accession
            elif line.startswith("#=GF NE"):
                nested_names.setdefault(accession, []).append(line.split()[2])

    nested = {}
    for acc, names in nested_names.items():
        nested[acc] = list({name2acc[n] for n in names if n in name2acc})

    return nested


def _postprocess(
    hits: dict[str, list[Hit]], nested: dict[str, list[str]]
) -> MatchesBySequence:
    results: MatchesBySequence = {}

    for seq_id, seq_hits in hits.items():
        # Flatten: each location becomes an independent match
        candidates = []
        for hit in seq_hits:
            acc = strip_version(hit.model_accession)
            signature = Signature(acc, Pfam.name)
            for dom in hit.domains:
                if dom.ali_to - dom.ali_from + 1 >= MIN_LENGTH:
                    location = Location.continuous(
                        dom.ali_from,
                        dom.ali_to,
                        hmm_start=dom.hmm_from,
                        hmm_end=dom.hmm_to,
                        hmm_length=hit.hmm_length,
                        hmm_bounds=dom.hmm_bounds,
                        envelope_start=dom.env_from,
                        envelope_end=dom.env_to,
                        evalue=dom.i_evalue,
                        score=dom.score,
                    )
                    candidates.append(
                        Match(acc, signature, hit.evalue, hit.score, [location])
                    )

        accepted = []
        for match in sorted(candidates, key=_sort_key):
            loc = match.locations[0]
            candidate_nested = nested.get(match.model_accession, [])
            for other in accepted:
                other_loc = other.locations[0]
                if _overlapping(loc, other_loc):
                    other_nested = nested.get(other.model_accession, ())
                    can_be_nested = (
                        other.model_accession in candidate_nested
                        or match.model_accession in other_nested
                    )
                    if not can_be_nested or not _enclosed(loc, other_loc):
                        break
            else:
                accepted.append(match)

        results[seq_id] = _build_fragments(accepted, nested)

    return results


def _sort_key(match: Match):
    loc = match.locations[0]
    return (loc.evalue, -loc.score, -(loc.end - loc.start), loc.start, loc.end)


def _overlapping(a: Location, b: Location) -> bool:
    return max(a.start, b.start) <= min(a.end, b.end)


def _enclosed(a: Location, b: Location) -> bool:
    return (a.start <= b.start and a.end >= b.end) or (
        b.start <= a.start and b.end >= a.end
    )


def _build_fragments(matches: list[Match], nested: dict[str, list[str]]) -> list[Match]:
    aggregated: dict[str, Match] = {}
    for match in matches:
        location = match.locations[0]
        nested_models = nested.get(match.model_accession)
        if nested_models:
            others = []
            for o in matches:
                if o.model_accession in nested_models and _enclosed(
                    o.locations[0], location
                ):
                    others.append((o.locations[0].start, o.locations[0].end))

            fragments = []
            start = location.start
            for other_start, other_end in sorted(others):
                if other_start > start and other_end < location.end:
                    status = "NC_TERMINAL_DISC" if fragments else "C_TERMINAL_DISC"
                    fragments.append(Fragment(start, other_start - 1, status))
                    start = other_end + 1

            if fragments:
                fragments.append(Fragment(start, location.end, "N_TERMINAL_DISC"))
            else:
                fragments.append(Fragment(location.start, location.end, "CONTINUOUS"))

            location.fragments = fragments

        if match.model_accession in aggregated:
            aggregated[match.model_accession].locations.append(location)
        else:
            aggregated[match.model_accession] = match

    return list(aggregated.values())
