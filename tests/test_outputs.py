"""Write the output files for test.faa, from the expected results of test_matches.py"""

import json

import pytest
from .helpers import EXPECTED, by_field, check, load_matches

from interproscan_lite.model import Protein
from interproscan_lite.output import FORMATS
from interproscan_lite.sequences import read_fasta


VERSIONS = ("1.0", "111.0")  # InterProScan-lite (not the actual one), InterPro


@pytest.fixture(scope="module")
def proteins(test_fasta) -> list[Protein]:
    matches = load_matches("xrefs.json")
    domains = json.loads((EXPECTED / "domains.json").read_text())
    proteins = list(read_fasta(test_fasta))
    for protein in proteins:
        protein.matches = matches.get(protein.md5, [])
        representative = {
            (d["accession"], d["start"], d["end"]) for d in domains.get(protein.md5, [])
        }
        for match in protein.matches:
            for loc in match.locations:
                key = (match.signature.accession, loc.start, loc.end)
                loc.representative = key in representative

    return proteins


def _write(name: str, proteins: list[Protein], directory) -> str:
    extension, write = FORMATS[name]
    path = directory / f"output.{extension}"
    write(path, proteins, *VERSIONS)
    return path.read_text()


@pytest.mark.parametrize(
    "name, file", [("JSON", "output.json"), ("GFF3", "output.gff3")]
)
def test_format(name, file, proteins, tmp_path, request):
    text = _write(name, proteins, tmp_path)
    check(file, text, request.config.getoption("update_expected"))


def test_jsonl(proteins, tmp_path):
    """One document per protein, with the same content as the JSON output."""
    document = json.loads(_write("JSON", proteins, tmp_path))
    expected = document.pop("results")
    observed = []
    for line in _write("JSONL", proteins, tmp_path).splitlines():
        line_document = json.loads(line)
        [protein] = line_document.pop("results")
        assert line_document == document  # versions
        observed.append(protein)

    assert by_field(observed) == by_field(expected)


def test_gff3(proteins, tmp_path):
    """Same matches as the JSON output, for each ID of a sequence"""
    expected = {
        (
            xref["id"],
            match["source"],
            match["signature"]["accession"],
            loc["start"],
            loc["end"],
        )
        for protein in json.loads(_write("JSON", proteins, tmp_path))["results"]
        for xref in protein["xref"]
        for match in protein["matches"]
        for loc in match["locations"]
    }

    observed = set()
    features, _ = _write("GFF3", proteins, tmp_path).split("##FASTA\n")
    for line in features.splitlines():
        if line.startswith("#"):
            continue

        seq_id, source, _, start, end, *_, column9 = line.split("\t")
        attributes = dict(item.split("=", 1) for item in column9.split(";"))
        accession = attributes.get("Alias", attributes["Name"])  # no Alias: no name
        observed.add((seq_id, source, accession, int(start), int(end)))

    assert observed == expected
