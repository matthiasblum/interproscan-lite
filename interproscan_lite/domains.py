from .model import Location, Match, Signature


# Functional domains only
DATABASES = {"CDD", "NCBIFAM", "Pfam", "PROSITE profiles", "SMART"}
TYPES = {"Domain", "Repeat"}
# Fraction of the shorter domain
MAX_OVERLAP = 0.3


def select_domains(matches: list[Match]):
    candidates = []
    for m in matches:
        if _is_domain(m):
            for loc in m.locations:
                candidates.append((m.signature, loc, _residues(loc)))

    selected = []
    for _, loc, residues in sorted(candidates, key=_key_candidate):
        for s in selected:
            shortest = min(len(residues), len(s))
            overlap = len(residues & s)
            if overlap / shortest >= MAX_OVERLAP:
                break
        else:
            loc.representative = True
            selected.append(residues)


def _is_domain(match: Match) -> bool:
    sig = match.signature
    return sig.library in DATABASES and (sig.entry or sig).type in TYPES


def _residues(loc: Location) -> set[int]:
    return {i for f in loc.fragments for i in range(f.start, f.end + 1)}


def _key_candidate(
    item: tuple[Signature, Location, set[int]],
) -> tuple[int, int, int, str]:
    sig, loc, residues = item
    return (0 if sig.entry else 1, -len(residues), loc.start, sig.accession)
