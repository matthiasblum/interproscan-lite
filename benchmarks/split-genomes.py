import argparse
import gzip
import re
import sys
from collections.abc import Iterator
from itertools import groupby
from pathlib import Path
from typing import BinaryIO

from tqdm import tqdm
from tqdm.utils import CallbackIOWrapper


# Headers: ><genome>_<contig>_<number>, e.g. >GCA_000005825.2_CP001878.2_1
GENOME = re.compile(rb"(GC[AF]_\d+\.\d+)_")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fasta", type=Path, help="sequences of all genomes (gzipped)")
    parser.add_argument(
        "outdir", type=Path, nargs="?", help="output directory (not used by --list)"
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--list",
        action="store_true",
        help="print the accessions of all genomes, without writing files",
    )
    group.add_argument(
        "--from-file",
        type=Path,
        metavar="FILE",
        help="only write the genomes whose accessions are in this file",
    )
    args = parser.parse_args()
    if not args.list and args.outdir is None:
        parser.error("outdir is required without --list")

    selection = None
    if args.from_file:
        selection = set(args.from_file.read_text().split())
        if not selection:
            sys.exit(f"{args.from_file}: no accessions")

    done = set()
    size = args.fasta.stat().st_size
    with (
        args.fasta.open("rb") as file,
        # compressed bytes, on the standard error
        tqdm(total=size, unit="B", unit_scale=True) as progress,
    ):
        sequences = read_records(CallbackIOWrapper(progress.update, file, "read"))
        genomes = groupby(sequences, key=get_genome)
        for i, (genome, records) in enumerate(genomes, 1):
            progress.set_postfix_str(f"{i:,} genomes", refresh=False)
            if genome in done:
                sys.exit(f"{genome}: sequences not together in {args.fasta}")

            if args.list:
                done.add(genome)
                progress.write(genome)  # on the standard output
                continue

            if selection is not None and genome not in selection:
                continue

            # GCA_000005825.2 -> 000/GCA_000005825.2.faa
            path = args.outdir / genome[4:7] / f"{genome}.faa"
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("wb") as fh:
                for record in records:
                    fh.write(b">%b\n" % record.rstrip(b"*\n"))

            done.add(genome)
            if done == selection:
                break  # no need to read the rest of the file

    if selection is not None and (missing := sorted(selection - done)):
        sys.exit(f"{len(missing)} genomes not found: {', '.join(missing[:10])}")


def read_records(file: BinaryIO, size: int = 1 << 24) -> Iterator[bytes]:
    with gzip.open(file, "rb") as fh:
        if fh.read(1) != b">":
            sys.exit("not a FASTA file")

        rest = b""
        while chunk := fh.read(size):
            *records, rest = (rest + chunk).split(b"\n>")
            yield from records

        yield rest.rstrip(b"\n")


def get_genome(record: bytes) -> str:
    if match := GENOME.match(record):
        return match[1].decode()

    header = record.split(b"\n", 1)[0].decode(errors="replace")
    sys.exit(f"no genome accession in header: {header}")


if __name__ == "__main__":
    main()
