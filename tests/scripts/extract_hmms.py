import argparse
import sys
from pathlib import Path

from pyhmmer.plan7 import HMMFile


def main():
    parser = argparse.ArgumentParser(
        description="Extract models from an HMM file"
    )
    parser.add_argument("hmm", type=Path, help="HMM file")
    parser.add_argument("models", nargs="+", help="names or accessions")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()

    missing = set(args.models)
    selected = []
    with HMMFile(args.hmm) as fh:
        for hmm in fh:
            accession = hmm.accession or ""
            keys = {hmm.name, accession, accession.split(".")[0]}
            if not keys.isdisjoint(args.models):
                missing -= keys
                selected.append(hmm)

    if missing:
        sys.exit(f"not found in {args.hmm}: {', '.join(sorted(missing))}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("wb") as fh:
        for hmm in selected:
            hmm.write(fh)


if __name__ == "__main__":
    main()
