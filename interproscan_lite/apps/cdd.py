import subprocess
from collections.abc import Iterable, Iterator
from pathlib import Path
from tempfile import TemporaryFile


from .base import Application, MatchesBySequence
from ..errors import ExternalToolError
from ..model import Location, Match, Protein, Signature, Site, SiteLocation
from ..utils import find_program
from ..sequences import write_fasta


class CDD(Application):
    name = "CDD"
    directory = "cdd"
    data_files = {"db": "db/Cdd_NCBI.pal", "data": "data"}

    def check(self) -> None:
        find_program("rpsblast")
        find_program("rpsbproc")

    def run(self, proteins, sequences, cpus):
        database = self.files["db"].with_suffix("")  # Cdd_NCBI.pal -> Cdd_NCBI
        with write_fasta((p.md5, p.sequence) for p in proteins) as fasta:
            lines = run_tools(fasta, database, self.files["data"], cpus)
            return parse_rpsbproc(lines, self.name)


def run_tools(fasta: Path, database: Path, data: Path, threads: int) -> Iterator[str]:
    """Output lines of rpsblast | rpsbproc"""
    rpsblast = [
        find_program("rpsblast"),
        "-query", str(fasta),
        "-db", str(database),
        "-evalue", "0.01",
        "-seg", "no",
        "-outfmt", "11",
        "-num_threads", str(threads),
    ]  # fmt: skip
    rpsbproc = [
        find_program("rpsbproc"),
        "--quiet",
        "--data-path", str(data),
        "--data-mode", "std",
    ]  # fmt: skip

    with (
        TemporaryFile("wt+") as search_log,
        TemporaryFile("wt+") as process_log,
    ):
        with (
            subprocess.Popen(
                rpsblast, stdout=subprocess.PIPE, stderr=search_log
            ) as search,
            subprocess.Popen(
                rpsbproc,
                stdin=search.stdout,
                stdout=subprocess.PIPE,
                stderr=process_log,
                encoding="utf-8",
            ) as process,
        ):
            search.stdout.close()  # so that rpsblast stops if rpsbproc does
            yield from process.stdout

        errors = []
        for name, proc, log in (
            ("rpsblast", search, search_log),
            ("rpsbproc", process, process_log),
        ):
            if proc.returncode != 0:
                log.seek(0)
                errors.append(
                    f"{name} failed (exit code {proc.returncode}): {log.read().strip()}"
                )

        if errors:
            raise ExternalToolError("\n".join(errors))


def parse_rpsbproc(lines: Iterable[str], library: str) -> MatchesBySequence:
    """Matches per sequence, from rpsbproc's output."""
    results: MatchesBySequence = {}
    sections: dict[str, list[list[str]]] = {}
    seq_id = section = None
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        match fields[0]:
            case "QUERY":
                # QUERY, Query_<n>, sequence type, length, FASTA header
                seq_id = fields[4]
                sections = {"DOMAINS": [], "SITES": [], "MOTIFS": []}
            case "DOMAINS" | "SITES" | "MOTIFS":
                section = fields[0]
            case "ENDDOMAINS" | "ENDSITES" | "ENDMOTIFS":
                section = None
            case "ENDQUERY":
                if matches := _to_matches(
                    sections["DOMAINS"], sections["SITES"], library
                ):
                    results[seq_id] = matches
            case _ if section is not None:
                sections[section].append(fields)
    return results


def _to_matches(
    domains: list[list[str]], sites: list[list[str]], library: str
) -> list[Match]:
    """Matches from the domain and site lines of a sequence."""
    matches = {}  # by PSSM-ID
    for _, _, hit_type, pssm_id, start, end, evalue, bitscore, accession, *_ in domains:
        if hit_type == "Specific":
            match = matches.get(pssm_id)

            if match is None:
                match = matches[pssm_id] = Match(
                    accession, Signature(accession, library)
                )
                match.locations.append(
                    Location.continuous(
                        int(start),
                        int(end),
                        evalue=float(evalue),
                        score=float(bitscore),
                    )
                )

    # (PSSM-ID, site title) -> residues, e.g. "D54"
    residues = {}
    for _, _, annot_type, title, positions, _, _, pssm_id in sites:
        if annot_type == "Specific" and pssm_id in matches:
            obj = residues.setdefault((pssm_id, title), set())
            obj.update(set(positions.split(",")))

    for (pssm_id, title), pssm_residues in residues.items():
        locations = []
        for r in pssm_residues:
            residue = r[0]
            position = int(r[1:])
            locations.append(SiteLocation(residue, position, position))

        site = Site(title, locations)
        for location in matches[pssm_id].locations:
            if location.start <= site.start and site.end <= location.end:
                location.sites.append(site)
                break

    return list(matches.values())
