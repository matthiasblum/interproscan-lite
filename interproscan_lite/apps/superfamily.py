import re
from dataclasses import dataclass
from pathlib import Path

from ..model import Fragment, Location, Match, Signature
from ..utils import open_text
from .base import Application
from .hmmer3 import ScanDomain, hmmscan_like


_MODEL_RE = re.compile(r"^(\d+)\t(\d+)\t\S+\t(\S+)\t")
_CLA_RE = re.compile(r"^(\S+)\t(\S+\t\S*).*sf=(\d+),fa=(\d+),.*px=(\d+)")
_DENSITY = 6
_INSERT_DENSITY = 25
_PERCENT_SAME = 0.35
_CORE_SIZE = 15
_DEFAULT_CUTOFF = 0.0001


class SUPERFAMILY(Application):
    name = "SUPERFAMILY"
    directory = "superfamily"
    data_files = {
        "hmm": "hmmlib_1.75",
        "model_tab": "model.tab",
        "cla": "dir.cla.scop.txt_1.75",
    }

    def run(self, proteins, sequences, cpus):
        tables = _load_tables(self.files["model_tab"], self.files["cla"])
        model2sf = _load_model_to_superfamily(self.files["model_tab"])
        model2length = {}
        scan = hmmscan_like(
            self.hmm_path(),
            sequences,
            Z=15438,
            E=10.0,
            cpus=cpus,
            model_lengths=model2length,
        )

        results = {}
        for protein in proteins:
            domains = scan.get(protein.md5)
            if not domains:
                continue

            assignments = _process_sequence(domains, len(protein.sequence), tables)
            if assignments:
                results[protein.md5] = _build_matches(
                    assignments, model2sf, model2length
                )

        return results


@dataclass(slots=True)
class Tables:
    sf: dict[str, int]  # model -> superfamily sunid (from dir.cla.scop)
    fm: dict[str, int]  # model -> family sunid (from dir.cla.scop)
    sf_size: dict[int, int]  # superfamily -> number of models (from model.tab)
    n_sfs: int
    totmods: int


def _load_tables(model_tab: Path, cla: Path) -> Tables:
    mod = {}  # seed sid -> model
    sf_size = {}
    totmods = 0
    with open_text(model_tab) as fh:
        for line in fh:
            if m := _MODEL_RE.match(line):
                totmods += 1
                mod[m.group(3)] = m.group(1)
                key = int(m.group(2))
                sf_size[key] = sf_size.get(key, 0) + 1

    sf = {}
    fm = {}
    with open_text(cla, errors="replace") as fh:
        for line in fh:
            if m := _CLA_RE.match(line):
                model = mod.get(m.group(1))
                if model is not None:
                    fm[model] = int(m.group(4))
                    sf[model] = int(m.group(3))

    return Tables(sf, fm, sf_size, len(sf_size), totmods)                


def _load_model_to_superfamily(model_tab: Path) -> dict[str, str]:
    model2sf = {}
    with open_text(model_tab) as fh:
        for line in fh:
            fields = line.strip().split("\t")
            if fields and fields[0]:
                model2sf[fields[0]] = f"SSF{fields[1]}"

    return model2sf


def _process_sequence(
    domains: list[ScanDomain],
    length: int,
    tables: Tables,
    cutoff: float = _DEFAULT_CUTOFF,
) -> list[tuple[str, str, str]]:
    """Assign domains to a sequence.
    `domains` must be in hmmscan output order.
    Returns tuples of (model, regions, E-value string), in assignment order.
    """
    models = [d.model_name for d in domains]
    scores = [d.i_evalue for d in domains]
    region_from = [d.ali_from for d in domains]
    region_to = [d.ali_to for d in domains]
    align = [d.target_alignment for d in domains]

    # OrderArray: numeric sort, ties in original order
    order = sorted(range(len(domains)), key=lambda i: scores[i])

    sf = tables.sf
    fm = tables.fm
    trues = []
    donefam = set()
    donefalse = set()
    tempcutoff = cutoff / (tables.n_sfs / tables.totmods)
    assign_from = []
    assign_to = []
    assign_score = []
    assign_mod = []
    assign_seq = []
    leftover = length

    for i in order:
        conflict = False
        if not assign_mod and scores[i] <= tempcutoff:
            assign_from.append(region_from[i])
            assign_to.append(region_to[i])
            assign_score.append(scores[i])
            assign_mod.append(models[i])
            assign_seq.append(align[i])
            trues.append(1)
            leftover -= _upper_count(align[i].replace("-", ""))
            continue

        alloverlap = 0
        bigoverlap = 0
        topk = 0  # Perl: '' (numifies to 0); always set when a conflict occurs
        seq2 = align[i]
        match2 = seq2.replace("-", "")
        count = _upper_count(match2)
        for k in range(len(assign_mod)):
            if assign_to[k] < region_from[i] or assign_from[k] > region_to[i]:
                continue

            match1 = assign_seq[k].replace("-", "")
            overlap = 0
            last = len(match1) - 1
            startpos = max(0, region_from[i] - assign_from[k])
            endpos = min(last, last - (assign_to[k] - region_to[i]))
            offset = assign_from[k] - region_from[i]
            for pos in range(startpos, endpos + 1):
                idx1 = _index(match1, pos)
                idx2 = _index(match2, pos + offset)
                if idx1.upper() == idx1 and idx2.upper() == idx2:
                    alloverlap += 1
                    overlap += 1

            if overlap > bigoverlap:
                topk = k
                bigoverlap = overlap

        if alloverlap > count * _PERCENT_SAME:
            conflict = True
            if sf.get(models[i], 0) == sf.get(assign_mod[topk], 0):
                if topk not in donefalse:
                    trues[topk] += 1
                if not (
                    fm.get(assign_mod[topk], 0) == fm.get(models[i], 0)
                    or topk in donefam
                ):
                    donefam.add(topk)
            else:
                donefalse.add(topk)

        if not conflict and scores[i] <= tempcutoff:
            assign_from.append(region_from[i])
            assign_to.append(region_to[i])
            assign_score.append(scores[i])
            assign_mod.append(models[i])
            assign_seq.append(seq2)
            trues.append(1)
            leftover = leftover - _upper_count(seq2.replace("-", "")) + alloverlap

        if leftover < _CORE_SIZE and len(assign_mod) == len(donefam) == len(donefalse):
            break

    output = []
    for j, model in enumerate(assign_mod):
        size = tables.sf_size.get(sf.get(model), 0)
        evalue = (
            assign_score[j]
            * size
            * (tables.n_sfs / (tables.totmods - trues[j] + 1))
            / trues[j]
        )
        if evalue <= cutoff:
            bounds = _regions(assign_from[j], assign_seq[j])
            output.append((model, _format_regions(bounds), evalue))

    return output


def _upper_count(s: str) -> int:
    # Perl: ($s =~ tr/[A-Z]//)
    return sum(1 for c in s if "A" <= c <= "Z")


def _index(seq: str, i: int) -> str:
    # Perl arrays: negative indices count from the end, out of range is undef ('')
    if -len(seq) <= i < len(seq):
        return seq[i]
    return ""


def _regions(
    start: int, alignment: str, density: int = _DENSITY, density2: int = _INSERT_DENSITY
) -> list[int]:
    """Domain boundaries, splitting the domain at long insertions (`Regions`)"""
    res = alignment.replace("-", "").replace(".", "")
    count = 0
    begin = end = 0
    altbegin = altend = -1
    status_in = False
    output = []
    lowest = low = 0
    count2 = -density

    for r, c in enumerate(res):
        if "A" <= c <= "Z":
            low += 1
            if count2 <= -density:
                count2 = 0
                begin = r
            if count2 != 0:
                count2 += 1
            end = r
            altend = r
            if not altbegin > -1:
                altbegin = r
            if count != density:
                count += 1
        else:
            if count2 != -density:
                count2 -= 1
            low -= 1
            if count != 0:
                count -= 1

        if lowest > low:
            lowest = low

        if count == density and not status_in:
            if len(output) > 1 and lowest > (density - density2 - 1):
                output.pop()
            else:
                output.append(begin + start)
            status_in = True
            low = density
            lowest = density
        elif count == 0 and status_in:
            output.append(end + start)
            status_in = False
            low = 0
            lowest = 0

    if status_in:
        output.append(end + start)

    if not output:
        output = [altbegin + start, altend + start]

    return output


def _format_regions(bounds: list[int]) -> str:
    parts = []
    for i, value in enumerate(bounds):
        parts.append(str(value))
        if i < len(bounds) - 1:
            parts.append("-" if i % 2 == 0 else ",")
    return "".join(parts)


def _build_matches(
    assignments: list[tuple[str, str, str]],
    model2sf: dict[str, str],
    model2length: dict[str, int],
) -> list[Match]:
    """Convert domain assignments to matches (one match per model)"""
    matches = {}
    for model, regions_str, evalue_str in assignments:
        bounds = []
        for region in regions_str.split(","):
            start, end = region.split("-")
            bounds.append((int(start), int(end)))

        bounds.sort()
        start = bounds[0][0]
        end = max(e for _, e in bounds)
        if len(bounds) > 1:
            fragments = []
            for idx, (frag_start, frag_end) in enumerate(bounds):
                if idx == 0:
                    status = "C_TERMINAL_DISC"
                elif idx == len(bounds) - 1:
                    status = "N_TERMINAL_DISC"
                else:
                    status = "NC_TERMINAL_DISC"
                fragments.append(Fragment(frag_start, frag_end, status))
        else:
            fragments = [Fragment(bounds[0][0], bounds[0][1], "CONTINUOUS")]

        location = Location(
            start,
            end,
            hmm_length=model2length.get(model),
            evalue=float(evalue_str),
            fragments=fragments,
        )
        match = matches.get(model)
        if match is None:
            match = matches[model] = Match(
                model, Signature(model2sf[model], SUPERFAMILY.name)
            )

        match.locations.append(location)

    return list(matches.values())
