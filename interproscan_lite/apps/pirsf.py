import re
from pathlib import Path

from ..model import Location, Match, Signature, hmm_bounds
from ..utils import open_text
from .base import Application, MatchesBySequence
from .hmmer3 import Hit, hmmsearch


LENGTH_RATIO_THRESHOLD = 0.67
OVERLAP_THRESHOLD = 0.8
LENGTH_DEVIATION_THRESHOLD = 3.5
MINIMUM_LENGTH_DEVIATION = 50


class PIRSF(Application):
    name = "PIRSF"
    directory = "pirsf"
    data_files = {"hmm": "sf_hmm_all", "dat": "pirsf.dat"}

    def run(self, proteins, sequences, cpus):
        models, subfamilies = _parse_dat(self.files["dat"])
        lengths = {p.md5: len(p.sequence) for p in proteins}
        hits = hmmsearch(self.hmm_path(), sequences, cpus=cpus, E=0.01)
        return _postprocess(hits, models, subfamilies, lengths)


def _parse_dat(path: Path) -> tuple[dict[str, list[float]], dict[str, str]]:
    """Return model statistics (meanL, stdL, minS, meanS, stdS) and child->parent."""
    values = re.compile(r"\d+\.?\d*\s+\d+\.?\d*\s+\d+\.?\d*\s+\d+\.?\d*\s+\d+\.?\d*")
    children = re.compile(r"^>PIRSF\d+\schild:\s(.+)$")
    models = {}
    subfamilies = {}
    accession = None
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                accession = re.split(r"\s+", line)[0].replace(">", "")
                if m := children.match(line):
                    for child in m.group(1).strip().split():
                        subfamilies[child] = accession
            elif values.fullmatch(line):
                models[accession] = [float(v) for v in line.split()]

    return models, subfamilies


def _postprocess(
    hits: dict[str, list[Hit]],
    models: dict[str, list[float]],
    subfamilies: dict[str, str],
    lengths: dict[str, int],
) -> MatchesBySequence:
    results = {}

    for seq_id, seq_hits in hits.items():
        seq_length = lengths[seq_id]
        families = []
        children = []
        for hit in seq_hits:
            match = _merge(hit, PIRSF.name)
            if match is not None:
                if match.model_accession in subfamilies:
                    children.append(match)
                else:
                    families.append(match)

        def family_ok(m: Match) -> bool:
            mean_l, std_l, min_s, _mean_s, _std_s = models[m.model_accession]
            loc = m.locations[0]
            ovl = (loc.end - loc.start + 1) / seq_length
            ld = abs(seq_length - mean_l)
            return (
                _ratio(loc) > LENGTH_RATIO_THRESHOLD
                and ovl >= OVERLAP_THRESHOLD
                and m.score >= min_s
                and (
                    ld < LENGTH_DEVIATION_THRESHOLD * std_l
                    or ld < MINIMUM_LENGTH_DEVIATION
                )
            )

        family = _best([m for m in families if family_ok(m)])

        def child_ok(m: Match) -> bool:
            parent = subfamilies[m.model_accession]
            if family is not None and family.model_accession != parent:
                return False
            elif not any(f.model_accession == parent for f in families):
                return False

            min_s = models[m.model_accession][2]
            return _ratio(m.locations[0]) > LENGTH_RATIO_THRESHOLD and m.score >= min_s

        child = _best([m for m in children if child_ok(m)])

        if child is not None and family is None:
            # Promote the parent family, even if it did not pass the cut-offs
            parent = subfamilies[child.model_accession]
            for f in families:
                if f.model_accession == parent:
                    family = f
                    break

        if family is not None:
            if child is not None:
                results[seq_id] = [family, child]
            else:
                results[seq_id] = [family]

    return results


def _ratio(loc: Location) -> float:
    return (loc.hmm_end - loc.hmm_start + 1) / (loc.end - loc.start + 1)


def _best(matches: list[Match]) -> Match | None:
    """Highest score; the first one wins ties."""
    best = None
    for m in matches:
        if best is None or best.score < m.score:
            best = m
    return best


def _merge(hit: Hit, library: str) -> Match | None:
    """Merge included domains into one location."""
    seq_start = hmm_start = float("inf")
    seq_end = hmm_end = float("-inf")
    env_start = env_end = 0
    score = 0.0
    found = False
    for dom in hit.domains:
        if not dom.included:
            continue
        found = True
        score += dom.score
        if dom.ali_from < seq_start and dom.hmm_from < hmm_start:
            seq_start, hmm_start, env_start = dom.ali_from, dom.hmm_from, dom.env_from
        if dom.ali_to > seq_end and dom.hmm_to > hmm_end:
            seq_end, hmm_end, env_end = dom.ali_to, dom.hmm_to, dom.env_to
    if not found:
        return None
    score = round(score, 1)  # as the scores of domains: the sum is not exact

    acc = hit.model_accession
    location = Location.continuous(
        seq_start,
        seq_end,
        hmm_start=hmm_start,
        hmm_end=hmm_end,
        hmm_length=hit.hmm_length,
        hmm_bounds=hmm_bounds(hmm_start, hmm_end, hit.hmm_length),
        envelope_start=env_start,
        envelope_end=env_end,
        evalue=hit.evalue,
        score=score,
    )
    return Match(acc, Signature(acc, library), hit.evalue, score, [location])
