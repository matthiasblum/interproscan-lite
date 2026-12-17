from dataclasses import dataclass, replace
from pathlib import Path

from ..errors import DataError
from ..model import Fragment, Location, Match, Signature, Site, SiteLocation
from ..utils import open_text
from .hmmer3 import Domain, Hit, hmmsearch
from .base import Application, MatchesBySequence, hit_to_match


_FAMILY_PREFIX = "SFLDF"  # most specific level of the hierarchy

# Whitespace and control characters trimmed from site descriptions
_TRIM = "".join(chr(c) for c in range(33))


class SFLD(Application):
    name = "SFLD"
    directory = "sfld"
    data_files = {
        "hmm": "sfld.hmm",
        "sites": "sfld_sites.annot",
        "hierarchy": "sfld_hierarchy.tsv",
    }

    def run(self, proteins, sequences, cpus):
        families = _parse_sites(self.files["sites"])
        hierarchy = _parse_hierarchy(self.files["hierarchy"])
        hits = hmmsearch(
            self.hmm_path(),
            sequences,
            cpus=cpus,
            alignments=True,
            Z=378,
            bit_cutoffs="gathering",
        )
        return _postprocess(hits, families, hierarchy)


@dataclass(slots=True)
class SiteFamily:
    positions: list[int]  # model positions (1-based) of the sites, ascending
    descriptions: list[str]  # one per site
    features: list[str]  # residue patterns (one residue per site)


def _parse_sites(path: Path) -> dict[str, SiteFamily]:
    families: dict[str, SiteFamily] = {}
    with open_text(path) as fh:
        if fh.readline() != "## MSA feature annotation file\n":
            raise DataError(f"{path}: not a residue annotation file")
        elif fh.readline() != "# Format version: 1.1\n":
            raise DataError(f"{path}: expecting format version 1.1")
        lines = iter(fh)
        for line in lines:
            if not line.startswith("ACC"):
                continue
            accession, n_sites, n_features = line[4:].split()[:3]
            family = SiteFamily([], [], [])
            for _ in range(int(n_sites)):
                site = next(lines).rstrip("\n")
                if not site.startswith("SITE"):
                    raise DataError(f"{path}: expecting SITE line, got: {site}")
                position, _, description = site[4:].lstrip().partition(" ")
                family.positions.append(int(position))
                family.descriptions.append(description.lstrip())
            for _ in range(int(n_features)):
                feature = next(lines).rstrip("\n")
                if not feature.startswith("FEATURE") or len(feature) != 8 + int(
                    n_sites
                ):
                    raise DataError(f"{path}: invalid FEATURE line: {feature}")
                family.features.append(feature[8:])
            families[accession] = family

    return families


def _parse_hierarchy(path: Path) -> dict[str, list[str]]:
    """Map each model to its ancestors (root first)"""
    ancestors = {}
    with open_text(path) as fh:
        for line in fh:
            nodes = line.rstrip("\n").split("\t")
            for i, node in enumerate(nodes[1:], start=1):
                known = ancestors.setdefault(node, [])
                for a in nodes[:i]:
                    if a not in known:
                        known.append(a)

    return ancestors


def _postprocess(
    hits: dict[str, list[Hit]],
    families: dict[str, SiteFamily],
    hierarchy: dict[str, list[str]],
) -> MatchesBySequence:
    results = {}
    for seq_id, seq_hits in hits.items():
        matches = []
        for hit in sorted(seq_hits, key=lambda h: h.model_accession.encode()):
            match = _filter_domains(hit, families.get(hit.model_accession), SFLD.name)
            if match is not None:
                matches.append(match)

        if matches:
            results[seq_id] = _apply_hierarchy(matches, hierarchy)

    return results


def _filter_domains(hit: Hit, family: SiteFamily | None, library: str) -> Match | None:
    """Match with the domains passing the residue-level check, with their sites."""
    domains, sites = _check_sites(hit, family)
    if not domains:
        return None

    kept_hit = replace(hit, domains=domains)
    match = hit_to_match(kept_hit, library)
    kept = match.locations
    for residues, description in sites:
        site = _to_site(residues, description)
        if site is None:
            continue

        for location in kept:
            if location.start <= site.start and site.end <= location.end:
                location.sites.append(site)
                break

    return match


def _check_sites(
    hit: Hit, family: SiteFamily | None
) -> tuple[list[Domain], list[tuple[str, str]]]:
    """Residue-level check of the domains of a hit.
    Returns the domains passing the check and the site annotations,
    listed feature by feature, then domain by domain.
    Domains of models without features, and domains not included,
    are not checked.
    """
    if family is None or not family.features:
        kept = list(hit.domains)
        sites = []
    else:
        kept = []
        per_domain = []
        for dom in hit.domains:
            if not (hit.included and dom.included):
                # kept.append(dom)
                continue

            matched = _site_lines(family, dom)
            per_domain.append(matched)
            if any(lines is not None for lines in matched):
                kept.append(dom)

        sites = []
        for f in range(len(family.features)):
            for matched in per_domain:
                if matched[f] is not None:
                    sites.extend(matched[f])

    kept.sort(key=lambda d: (d.ali_from, d.ali_to))
    return kept, sites


def _site_lines(family: SiteFamily, dom: Domain) -> list[list[tuple[str, str]] | None]:
    """Site annotations of a domain, for each feature of the family.
    A feature fully matched by the domain gives a list of (residues,
    description) tuples, e.g. `("C64,C68,C71", "Binds [4Fe-4S]-AdoMet
    cluster")`, grouping consecutive sites sharing a description.
    Other features give None
    """
    aligned = _aligned_residues(dom)
    found = [aligned.get(pos) for pos in family.positions]
    matched = []
    for feature in family.features:
        fully_matched = True
        for f, expected in zip(found, feature):
            if f is not None or f[0] != expected:
                fully_matched = False
                break

        if not fully_matched:
            matched.append(None)
            continue

        lines = []
        parts = []
        description = None
        for (residue, seq_pos), desc in zip(found, family.descriptions):
            if description is None or desc != description:
                if parts:
                    lines.append((",".join(parts), description))
                    parts = []

                description = desc

            parts.append(f"{residue}{seq_pos}")

        lines.append((",".join(parts), description))
        matched.append(lines)

    return matched


def _aligned_residues(dom: Domain) -> dict[int, tuple[str, int]]:
    """Model position -> (residue, sequence position) for aligned match states"""
    residues = {}
    model_pos = dom.hmm_from
    seq_pos = dom.ali_from
    for m, t in zip(dom.hmm_alignment, dom.target_alignment, strict=True):
        if m != ".":
            # model position (match or deletion)
            if t.isalpha():
                residues[model_pos] = (t, seq_pos)

            model_pos += 1

        if t.isalpha():
            seq_pos += 1

    return residues


def _to_site(residues: str, description: str) -> Site | None:
    description = description.rstrip(_TRIM)
    if not description:
        return None
    locations = []

    for item in residues.split(","):
        position = int(item[1:])
        locations.append(SiteLocation(item[0], position, position))

    return Site(description, locations)


def _apply_hierarchy(
    matches: list[Match], hierarchy: dict[str, list[str]]
) -> list[Match]:
    # One match per location
    flat = []
    for match in matches:
        for location in match.locations:
            flat.append(
                Match(
                    match.model_accession,
                    Signature(match.model_accession, match.signature.library),
                    match.evalue,
                    match.score,
                    [_clone(location)],
                )
            )

    # Discard matches overlapping matches of more specific models
    if len(flat) > 1:
        ignored = []
        kept = []
        for match in flat:
            if match.model_accession.startswith(_FAMILY_PREFIX):
                kept.append(match)
                continue

            loc = match.locations[0]
            ignore = False
            for other in flat:
                if other.model_accession == match.model_accession or any(
                    other is m for m in ignored
                ):
                    continue

                other_loc = other.locations[0]
                if loc.start > other_loc.end or other_loc.start > loc.end:
                    continue
                elif match.model_accession in hierarchy.get(other.model_accession, []):
                    ignore = True
                    break

            if ignore:
                ignored.append(match)
            else:
                kept.append(match)

        flat = kept

    # Propagate matches to ancestors
    promoted = list(flat)
    for match in flat:
        for parent in hierarchy.get(match.model_accession, []):
            promoted.append(
                Match(
                    parent,
                    Signature(parent, match.signature.library),
                    match.evalue,
                    match.score,
                    [_clone(match.locations[0], keep_sites=False)],
                )
            )

    # Merge locations of the same model
    merged = {}
    for match in promoted:
        if match.model_accession in merged:
            merged[match.model_accession].locations.append(match.locations[0])
        else:
            merged[match.model_accession] = match

    # Remove locations contained in another location of the same model
    for match in merged.values():
        locations: list[Location] = []
        for loc in sorted(match.locations, key=lambda l: (l.start, -l.end)):
            for o in locations:
                if o.start <= loc.start and o.end >= loc.end:
                    break
            else:
                locations.append(loc)

        match.locations = locations

    return list(merged.values())


def _clone(location: Location, keep_sites: bool = True) -> Location:
    return replace(
        location,
        fragments=[Fragment(f.start, f.end, f.dc_status) for f in location.fragments],
        sites=list(location.sites) if keep_sites else [],
    )
