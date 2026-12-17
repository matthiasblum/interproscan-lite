import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ..errors import DataError
from ..model import Location, Match, Signature
from ..sequences import write_fasta
from ..utils import find_program, run_command
from .base import Application, MatchesBySequence
from .hmmer3 import Hit, hmmsearch


_TYR_KINASE = "SM00219"
_TYR_KINASE_MOTIF = re.compile(r"HRD[LIV][AR]\w\wN", re.ASCII)
_SER_THR_KINASE = "SM00220"
_SER_THR_KINASE_MOTIF = re.compile(r"D[LIVM]K\w\wN", re.ASCII)


class SMART(Application):
    name = "SMART"
    directory = "smart"
    data_files = {"hmm": "hmmer3/smart.HMMs", "hmm2": "hmmer2"}

    def check(self):
        find_program("hmmpfam2")

    def run(self, proteins, sequences, cpus):
        library = self.name
        residues = {p.md5: p.sequence for p in proteins}
        hmm_lengths = {}

        prefilter = hmmsearch(
            self.hmm_path(),
            sequences,
            cpus=cpus,
            E=100.0,
            domE=100.0,
            incE=100.0,
            incdomE=100.0,
        )
        jobs = []
        for accession, seq_ids in _prefilter_targets(prefilter).items():
            hmm = self.files["hmm2"] / f"{accession}.hmm"
            if not hmm.is_file():
                continue

            acc, length = _parse_hmm(hmm)
            hmm_lengths[acc] = length
            jobs.append((hmm, [(i, residues[i]) for i in seq_ids]))

        with ThreadPoolExecutor(cpus) as pool:
            program = find_program("hmmpfam2")
            outputs = list(pool.map(lambda job: _run_hmmpfam(program, *job), jobs))

        by_seq = {}
        for text in outputs:
            for seq_id, matches in _parse_hmmpfam(text, hmm_lengths, library).items():
                by_seq.setdefault(seq_id, {}).update(matches)

        results = {}
        for seq_id, matches in by_seq.items():
            kept = _kinase_filter(matches, residues[seq_id])
            if kept:
                results[seq_id] = kept

        return results


def _prefilter_targets(hits: dict[str, list[Hit]]) -> dict[str, list[str]]:
    """Model accession -> IDs of the sequences it hit"""
    targets = {}
    for seq_id, seq_hits in hits.items():
        for hit in seq_hits:
            targets.setdefault(hit.model_accession, []).append(seq_id)

    return targets


def _parse_hmm(path: Path) -> tuple[str, int]:
    """Accession and length of a HMMER2 model file"""
    accession = length = None
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ACC "):
                accession = line.split()[1]
            elif line.startswith("LENG "):
                length = int(line.split()[1])
            elif line.startswith("//"):
                break

    if accession is None or length is None:
        raise DataError(f"{path}: missing ACC or LENG")

    return accession, length


def _run_hmmpfam(program: str, hmm: Path, sequences: list[tuple[str, str]]) -> str:
    with write_fasta(sequences) as fasta:
        return run_command(
            program,
            "--acc",
            "-A", "0",
            "-E", "0.01",
            "-Z", "350000",
            "--cpu", "1",
            hmm, fasta,
        ).stdout  # fmt: skip


def _parse_hmmpfam(
    text: str, hmm_lengths: dict[str, int], library: str
) -> dict[str, dict[str, Match]]:
    """Parse hmmpfam output: query sequence -> model accession -> match.
    Matches come from the per-sequence score table (score, E-value), with one
    location per line of the "Parsed for domains" table.
    Models without domains are left out.
    """
    hits = {}
    lines = iter(text.splitlines())
    for line in lines:
        if not line.startswith("Query sequence:"):
            continue

        query = line.split(":", 1)[1].strip()

        while not line.startswith("Scores for sequence family"):
            line = next(lines)

        matches = {}
        n_domains = {}
        for line in lines:
            line = line.strip()
            if not line or line.startswith(("Model", "--------")):
                continue
            elif "[no hits above thresholds]" in line or line.startswith(
                "Parsed for domains"
            ):
                break

            fields = line.split()
            accession = fields[0]
            score, evalue, n = float(fields[-3]), float(fields[-2]), int(fields[-1])
            matches[accession] = Match(
                accession, Signature(accession, library), evalue, score
            )
            n_domains[accession] = n

        if matches:
            for line in lines:
                line = line.strip()
                if not line or line.startswith(("Model", "--------")):
                    continue
                elif line == "//" or "[no hits above thresholds]" in line:
                    break

                fields = line.split()
                if len(fields) != 10:
                    raise ValueError(f"unexpected hmmpfam domain line: {line}")

                accession = fields[0]
                matches[accession].locations.append(
                    Location.continuous(
                        int(fields[2]),
                        int(fields[3]),
                        hmm_start=int(fields[5]),
                        hmm_end=int(fields[6]),
                        hmm_length=hmm_lengths[accession],
                        hmm_bounds=fields[7],
                        evalue=float(fields[9]),
                        score=float(fields[8]),
                    )
                )
            for accession, match in matches.items():
                if match.locations and len(match.locations) != n_domains[accession]:
                    raise ValueError(
                        f"{query}/{accession}: inconsistent number of domains"
                    )

        for accession, match in matches.items():
            if match.locations:
                hits.setdefault(query, {})[accession] = match

    return hits


def _kinase_filter(matches: dict[str, Match], sequence: str) -> list[Match]:
    """Apply the kinase rule to the matches of a sequence (model -> match)"""
    if _TYR_KINASE in matches and _SER_THR_KINASE in matches:
        keep = {
            _TYR_KINASE: _TYR_KINASE_MOTIF.search(sequence) is not None,
            _SER_THR_KINASE: _SER_THR_KINASE_MOTIF.search(sequence) is not None,
        }
        return [m for acc, m in matches.items() if keep.get(acc, True)]

    return list(matches.values())
