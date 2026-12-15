from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from pyhmmer.plan7 import HMM, HMMFile, TopHits

from ..model import hmm_bounds
from ..sequences import Protein


def digitize(proteins: list[Protein]) -> DigitalSequenceBlock:
    amino = Alphabet.amino()
    seqs = []
    for p in proteins:
        ts = TextSequence(name=p.md5, sequence=p.sequence).digitize(amino)
        seqs.append(ts)

    return DigitalSequenceBlock(amino, seqs)


@dataclass(slots=True)
class Hit:
    model_accession: str
    model_name: str
    hmm_length: int
    seq_id: str
    evalue: float
    score: float
    included: bool
    domains: list[Domain] = field(default_factory=list)


@dataclass(slots=True)
class Domain:
    ali_from: int
    ali_to: int
    hmm_from: int
    hmm_to: int
    env_from: int
    env_to: int
    hmm_bounds: str
    i_evalue: float
    score: float
    included: bool
    target_alignment: str | None = None
    hmm_alignment: str | None = None


def hmmsearch(
    hmm_path: Path,
    sequences: DigitalSequenceBlock,
    *,
    cpus: int = 0,
    alignments: bool = False,
    **options,
) -> dict[str, list[Hit]]:
    """Equivalent of ``hmmsearch [options] hmm_path sequences.fasta``.

    Returns a mapping of sequence name to its hits, in the order of the HMM
    file.  Only reported hits with at least one reported domain are kept.
    """
    results: dict[str, list[Hit]] = {}

    for top_hits in _search(hmm_path, sequences, cpus, options):
        query = top_hits.query
        acc = _accession(query)
        name = query.name
        length = query.M

        for hit in top_hits:
            if not hit.reported:
                continue

            domains = []
            for dom in hit.domains:
                if not dom.reported:
                    continue

                ali = dom.alignment
                domains.append(
                    Domain(
                        ali_from=ali.target_from,
                        ali_to=ali.target_to,
                        hmm_from=ali.hmm_from,
                        hmm_to=ali.hmm_to,
                        env_from=dom.env_from,
                        env_to=dom.env_to,
                        hmm_bounds=hmm_bounds(ali.hmm_from, ali.hmm_to, length),
                        i_evalue=dom.i_evalue,
                        score=dom.score,
                        included=dom.included,
                        target_alignment=ali.target_sequence if alignments else None,
                        hmm_alignment=ali.hmm_sequence if alignments else None,
                    )
                )

            if not domains:
                # "[No individual domains that satisfy reporting thresholds]"
                continue

            results.setdefault(hit.name, []).append(
                Hit(
                    model_accession=acc,
                    model_name=name,
                    hmm_length=length,
                    seq_id=hit.name,
                    evalue=hit.evalue,
                    score=hit.score,
                    included=hit.included,
                    domains=domains,
                )
            )

    return results


def _search(
    hmm_path: Path, sequences: DigitalSequenceBlock, cpus: int, options: dict
) -> Iterator[TopHits]:
    with HMMFile(hmm_path) as hmm:
        yield from pyhmmer.hmmer.hmmsearch(hmm, sequences, cpus=cpus, **options)


def _accession(hmm: HMM) -> str:
    return hmm.accession or hmm.name
