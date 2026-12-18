"""Scan test.faa with a full data directory, and compare with `data/expected/full.json.gz`
Skipped without --full-datadir.
"""

import gzip
import json

import pytest

from .helpers import EXPECTED, approx, by_field

from interproscan_lite.cli import main


def test_full_scan(request, test_fasta, tmp_path):
    datadir = request.config.getoption("full_datadir")
    if datadir is None:
        pytest.skip("needs a full data directory (--full-datadir)")

    path = EXPECTED / "full.json.gz"
    update = request.config.getoption("update_expected")
    args = ["-i", test_fasta, "-d", datadir, "-o", tmp_path / "full", "-f", "json"]
    if not update:
        assert path.exists(), "no full.json.gz: use --update-expected"
        # the InterPro release of the expected results, not the latest one
        args += ["--interpro", json.loads(_read(path))["interpro-version"]]

    assert main(["scan", *map(str, args)]) == 0
    text = (tmp_path / "full.json").read_text()
    if update:
        # mtime=0: the same results give the same file
        path.write_bytes(gzip.compress(text.encode(), mtime=0))

    observed = json.loads(text)
    expected = json.loads(_read(path), parse_float=approx)
    assert by_field(observed["results"]) == by_field(expected["results"])


def _read(path) -> str:
    return gzip.decompress(path.read_bytes()).decode()
