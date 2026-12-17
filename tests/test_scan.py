"""Run a full scan of test.faa: all the steps tested separately by the other modules"""

import json

from .helpers import EXPECTED, approx, by_field

from interproscan_lite.cli import main


def test_scan(test_fasta, datadir, tmp_path):
    """Same matches, InterPro entries, GO terms and representative domains as expected"""
    args = ["-i", test_fasta, "-d", datadir, "-o", tmp_path / "output", "-f", "json"]
    assert main(["scan", "-q", *map(str, args)]) == 0

    observed = json.loads((tmp_path / "output.json").read_text())
    text = (EXPECTED / "output.json").read_text()
    expected = json.loads(text, parse_float=approx)
    assert by_field(observed["results"]) == by_field(expected["results"])
