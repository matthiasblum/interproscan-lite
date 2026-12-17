import gzip

import pytest

from interproscan_lite.errors import FastaError
from interproscan_lite.model import Protein
from interproscan_lite.sequences import AMINO_ACIDS, MAX_LENGTH, read_fasta
from interproscan_lite.apps.hmmer3 import digitize


@pytest.fixture
def read(tmp_path):
    def _read(content: str | bytes, name: str = "input.faa"):
        path = tmp_path / name
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
        return read_fasta(path)

    return _read


def _records(proteins: list[Protein]) -> list[tuple[str, list[tuple[str, str]]]]:
    return [(p.sequence, p.sorted_xrefs()) for p in proteins]


def test_format(read):
    """Byte order mark, Windows line endings, lower case, spaces, blank lines..."""
    content = "﻿>a  first protein \r\nMKV lag\r\n\r\nTT\r\n>b\r\nMMMM"
    assert _records(read(content)) == [
        ("MKVLAGTT", [("a", "first protein")]),
        ("MMMM", [("b", "")]),
    ]


def test_gzip(read):
    content = b">a first\nMKV\n"
    compressed = read(gzip.compress(content), "input.faa.gz")
    assert _records(compressed) == _records(read(content))


def test_identical_sequences(read):
    """Sequences are searched once, but all their IDs are kept"""
    proteins = read(">b two\nMKV\n>c\nMMM\n>a one\nmk\nv\n>b two\nMKV\n")
    assert _records(proteins) == [
        ("MKV", [("a", "one"), ("b", "two")]),
        ("MMM", [("c", "")]),
    ]


def test_id_of_several_sequences(read):
    with pytest.raises(FastaError, match="'a' is used for multiple sequences"):
        read(">a\nMKV\n>b\nMMM\n>a\nMKL\n")


def test_invalid_character(read):
    with pytest.raises(FastaError, match=r"line 5, sequence 'b'\): '1'"):
        read(">a\nMKV\n>b\nMKV\nMK1V*\n")


def test_stop_codons(read):
    """Removed at the end of a sequence, but not supported elsewhere"""
    proteins = read(">a\nMKV\n>b\nMKV*\n>c\nMKV\n*\n")
    assert _records(proteins) == [("MKV", [("a", ""), ("b", ""), ("c", "")])]

    with pytest.raises(FastaError, match=r"'b' has a stop codon \(\*\) at position 4"):
        read(">a\nMKV*\n>b\nMKV*\nMKV*\n")


def test_valid_characters(read):
    """HMMER supports all the characters that are accepted"""
    proteins = read(f">a\n{AMINO_ACIDS}\n")
    (sequence,) = digitize(proteins)
    assert len(sequence) == len(AMINO_ACIDS)


def test_maximum_length(read):
    assert len(read(">a\n" + "M" * MAX_LENGTH)[0].sequence) == MAX_LENGTH
    with pytest.raises(FastaError, match="'a' is too long"):
        read(">a\n" + "M" * MAX_LENGTH + "\nM\n")


@pytest.mark.parametrize("content", ["", "\n", ">a\n>b\n", ">a\n*\n", "MKV\n"])
def test_no_sequences(read, content):
    with pytest.raises(FastaError, match="no sequences"):
        read(content)


@pytest.mark.parametrize(
    "name, content",
    [
        ("truncated.gz", gzip.compress(b">a\nMKV\n" * 100)[:-10]),
        ("text.gz", b">a\nMKV\n"),
        ("binary.faa", b">a\nMKV\xff\xfe\n"),
    ],
)
def test_damaged_files(read, name, content):
    with pytest.raises(FastaError, match="cannot read"):
        read(content, name)


def test_warnings(read, caplog):
    """Records without a sequence are ignored, but not those that look like nucleotides"""
    proteins = read(">empty\n>protein\nMKV\n>dna\n" + "ACGT" * 20)
    assert [p.sorted_xrefs()[0][0] for p in proteins] == ["protein", "dna"]
    assert [record.args[:2] for record in caplog.records] == [(1, "empty"), (1, "dna")]


def test_empty_header(read):
    """A record without an ID is ignored."""
    assert _records(read(">\nMKV\n>a\nMMM\n")) == [("MMM", [("a", "")])]
