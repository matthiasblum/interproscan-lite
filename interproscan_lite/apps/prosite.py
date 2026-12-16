"""PROSITE patterns and profiles

Patterns: search with regular expressions, except those that match too many
sequences (`SKIP-FLAG`). Matches are then evaluated with "mini-profiles",
using pfsearchV3: if a mini-profile confirms a match, all the matches of the
pattern in the sequence are kept.

Profiles: pfsearchV3 of each profile,
except those listed in skip_flagged_profiles.txt.

The search and evaluation of patterns are a Python port of parts of ps_scan.pl
v1.90, released under the GNU General Public License, version 2 or later.
See Gattiker et al. (2002),
"ScanProsite: a reference implementation of a PROSITE scanning tool", Applied
Bioinformatics 1(2):107-108.

Copyright (C) 2001-2020 SIB Swiss Institute of Bioinformatics (original Perl
implementation)

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option)
any later version.  This program is distributed in the hope that it will be
useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
Public License for more details.
"""

import re
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from ..model import Location, Match, Signature
from ..utils import find_program
from .base import Application, MatchesBySequence
from .pftools import pfsearch


"""
Element of a pattern, e.g. "x", "C", "[LIVM]", "{P}", "x(2,4)", 
"<M" (N-terminus), "F>" (C-terminus) or "[G>]" (G or C-terminus).

Written from the syntax in the PROSITE user manual 
(https://prosite.expasy.org/prosuser.html).
"""
_ELEMENT = re.compile(
    r"(<?)([xX]|[AC-WY]|\[[AC-WY]+>?\]|\{[AC-WY]+\})(?:\((\d+(?:,\d+)?)\))?(>?)"
)


class PROSITEPatterns(Application):
    name = "PROSITE patterns"
    directory = "prosite"
    data_files = {"patterns": "prosite_patterns.dat", "evaluator": "evaluator.dat"}

    def check(self) -> None:
        find_program("pfsearchV3")

    def run(self, proteins, sequences, cpus):
        mini_profiles = {}
        for accession, entry in _read_entries(self.files["evaluator"]):
            accession = accession.replace("MP", "PS")
            mini_profiles[accession] = entry

        hits = {}
        for accession, entry in _read_entries(self.files["patterns"]):
            if "/SKIP-FLAG=TRUE" in entry or accession not in mini_profiles:
                continue

            pattern = re.findall(r"^PA   (.*\S)", entry, re.MULTILINE)
            regex = _compile_pattern("".join(pattern))
            found = {}
            for p in proteins:
                if matches := _search_pattern(regex, p.sequence):
                    found[p.md5] = matches

            if found:
                hits[accession] = found

        def evaluate(accession: str) -> dict[str, list[tuple[int, int]]]:
            profile = Path(tmp) / f"{accession}.prf"
            profile.write_text(mini_profiles[accession], encoding="utf-8")

            with_pattern = [p for p in proteins if p.md5 in hits[accession]]
            results = pfsearch([profile], with_pattern, self.name, cpus=1, level=-1)

            evaluated = {}
            for md5, matches in results.items():
                obj = evaluated[md5] = []
                for m in matches:
                    for loc in m.locations:
                        obj.append((loc.start, loc.end))

            return evaluated

        with TemporaryDirectory() as tmp, ThreadPoolExecutor(cpus) as pool:
            confirmed = dict(zip(hits, pool.map(evaluate, hits), strict=True))

        return postprocess(hits, confirmed, self.name)


class PROSITEProfiles(Application):
    name = "PROSITE profiles"
    directory = "prosite"
    data_files = {"profiles": "prosite_profiles", "skip": "skip_flagged_profiles.txt"}

    def check(self) -> None:
        find_program("pfsearchV3")

    def run(self, proteins, sequences, cpus):
        skip = set(self.files["skip"].read_text().split())
        profiles = []
        for p in sorted(self.files["profiles"].glob("*.prf")):
            if p.stem not in skip:
                profiles.append(p)

        return pfsearch(profiles, proteins, self.name, cpus)


def _read_entries(path: Path) -> Iterator[tuple[str, str]]:
    """Accession and text of each entry of a PROSITE file"""
    text = path.read_text(encoding="utf-8")
    for entry in re.findall(r".*?^//\n", text, re.DOTALL | re.MULTILINE):
        if accession := re.search(r"^AC\s+(\w+);", entry, re.MULTILINE):
            yield accession[1], entry


def _compile_pattern(pattern: str) -> re.Pattern[str]:
    """Convert a PROSITE pattern to a regular expression"""
    regex = ""
    for element in pattern.removesuffix(".").split("-"):
        parsed = _ELEMENT.fullmatch(element)
        n_terminus, residues, repeat, c_terminus = parsed.groups()
        repeat = f"{{{repeat}}}" if repeat else ""
        if residues in "xX":
            item = f"(.{repeat})"
        elif residues.startswith("{"):
            item = f"[^{residues[1:-1]}]{repeat}"
        else:
            accepted = residues.strip("[>]")
            if set(accepted) & set("ND"):
                accepted += "B"  # in sequences: N or D
            if set(accepted) & set("QE"):
                accepted += "Z"  # in sequences: Q or E
            item = f"[{accepted}]{repeat}"
            if ">" in residues:
                item = f"(?:{item}|$)"

        regex += ("^" if n_terminus else "") + item + ("$" if c_terminus else "")

    return re.compile(regex)


def _search_pattern(
    regex: re.Pattern[str], sequence: str
) -> list[tuple[int, int, str]]:
    """Start, end and alignment of matches, which can overlap
    not be included in the previous one.

    In alignments, residues that match an x are in lower case.
    """
    matches = []
    position = last_end = 0
    while match := regex.search(sequence, position):
        start, end = match.span()
        if end > last_end:
            alignment = sequence
            for i in range(1, regex.groups + 1):
                first, last = match.span(i)
                alignment = (
                    alignment[:first] + alignment[first:last].lower() + alignment[last:]
                )
            matches.append((start + 1, end, alignment[start:end]))
            last_end = end
        position = start + 1

    return matches


def postprocess(
    hits: dict[str, dict[str, list[tuple[int, int, str]]]],
    confirmed: dict[str, dict[str, list[tuple[int, int]]]],
    library: str,
) -> MatchesBySequence:
    """Keep the matches of a pattern in a sequence if its mini-profile confirms at least one of them.
    ``hits`` and ``confirmed`` are matches of patterns and regions matched by
    their mini-profiles, per pattern and sequence.
    """
    results: MatchesBySequence = {}
    for accession, sequences in hits.items():
        for seq_id, matches in sequences.items():
            regions = confirmed[accession].get(seq_id, [])
            if _overlapping(matches, regions):
                locations = []
                for start, end, alignment in matches:
                    l = Location.continuous(
                        start, end, level="STRONG", alignment=alignment
                    )
                    locations.append(l)

                match = Match(
                    accession, Signature(accession, library), locations=locations
                )
                results.setdefault(seq_id, []).append(match)

    return results


def _overlapping(
    matches: list[tuple[int, int, int]], regions: list[tuple[int, int]]
) -> bool:
    for start, end, _ in matches:
        for (
            first,
            last,
        ) in regions:
            if first <= start and end <= last:
                return True
    return False
