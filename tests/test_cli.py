import re

import pytest

from interproscan_lite import __version__
from interproscan_lite.apps import resolve_applications
from interproscan_lite.apps.ncbifam import NCBIfam
from interproscan_lite.cli import main
from interproscan_lite.versions import PACKAGES, PROGRAMS


@pytest.fixture
def scan(test_fasta, datadir):
    """Scan with applications not requiring external programs (fingerprintscan, treegrafter)"""

    def run(*args):
        args = ["scan", "-d", datadir, "-q", *args]
        if "-i" not in args:
            args += ["-i", test_fasta]
        if "--applications" not in args:
            args += ["--applications", "prints,panther"]
        return main([str(arg) for arg in args])

    return run


def _files(directory) -> set[str]:
    return {path.name for path in directory.iterdir()}


def test_output_directory(scan, test_fasta, tmp_path):
    """Files are named after the input file"""
    output = tmp_path / "results"
    output.mkdir()
    assert scan("-i", test_fasta, "-o", output) == 0
    assert _files(output) == {"test.gff3", "test.json", "test.jsonl"}


def test_output_new_directory(scan, test_fasta, tmp_path):
    """A path ending with / is a directory, created if needed"""
    output = tmp_path / "new" / "results"
    assert scan("-i", test_fasta, "-o", f"{output}/", "--formats", "json") == 0
    assert _files(output) == {"test.json"}


def test_output_file_as_directory(scan, tmp_path, capsys):
    path = tmp_path / "results"
    path.touch()
    assert scan("-o", f"{path}/", "--formats", "json") != 0
    assert "cannot be created" in capsys.readouterr().err


def test_output_prefix(scan, test_fasta, tmp_path):
    """The parent directories of a prefix are created."""
    output = tmp_path / "new" / "results"
    assert scan("-i", test_fasta, "-o", output / "run1", "--formats", "json, GFF3") == 0
    assert _files(output) == {"run1.gff3", "run1.json"}


def test_output_prefix_with_dot(scan, test_fasta, tmp_path):
    output = tmp_path / "results"
    assert scan("-i", test_fasta, "-o", output / "run1.2", "--formats", "json") == 0
    assert _files(output) == {"run1.2.json"}


def test_output_before_input(scan, test_fasta, tmp_path):
    assert scan("-o", tmp_path / "run1", "-i", test_fasta, "--formats", "json") == 0


@pytest.mark.parametrize(
    "args, message",
    [
        (["--formats", "json,xlsx"], "xlsx"),
        (["--formats", ","], "no format"),
        (["--applications", "ncbifam,foo"], "unknown application 'foo'"),
    ],
)
def test_invalid_options(scan, capsys, args, message):
    assert scan(*args) == 2
    assert message in capsys.readouterr().err


def test_missing_data(scan, tmp_path, capsys):
    """The error tells how to get the data."""
    assert scan("-d", tmp_path / "nothing") == 1
    assert "interproscan-lite download" in capsys.readouterr().err


def test_resolve_applications():
    assert NCBIfam in resolve_applications(None)
    assert resolve_applications("ncbifam, NCBIFAM,") == [NCBIfam]
    with pytest.raises(ValueError, match="no applications"):
        resolve_applications(" , ")


def _versions(capsys, *args) -> dict[str, str]:
    assert main(["version", *args]) == 0
    lines = capsys.readouterr().out.splitlines()
    return dict(line.split(maxsplit=1) for line in lines)


def test_version(capsys):
    assert _versions(capsys) == {"interproscan-lite": __version__}


def test_version_full(capsys):
    versions = _versions(capsys, "--full")
    assert versions.pop("interproscan-lite") == __version__
    assert set(versions) == {*PACKAGES, *PROGRAMS}
    for name, version in versions.items():
        assert re.fullmatch(r"\d+(\.\d+)+", version), name


def test_version_full_without_programs(capsys, monkeypatch):
    """Missing programs are reported, without an error"""
    monkeypatch.setenv("PATH", "")
    versions = _versions(capsys, "--full")
    assert {name for name, v in versions.items() if v == "not found"} == set(PROGRAMS)
