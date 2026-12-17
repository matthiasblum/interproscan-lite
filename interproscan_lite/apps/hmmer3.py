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


@dataclass(slots=True)
class ScanDomain:
    """A domain as reported by `hmmscan`"""

    model_name: str
    i_evalue: float
    ali_from: int
    ali_to: int
    hmm_from: int
    target_alignment: str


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


def hmmscan_like(
    hmm_path: Path,
    sequences: DigitalSequenceBlock,
    *,
    Z: float = 1,
    E: float = 10.0,
    domE: float = 10.0,
    cpus: int = 0,
    model_lengths: dict[str, int] | None = None,
) -> dict[str, list[ScanDomain]]:
    """Reproduce ``hmmscan -E <E> -Z <Z>`` domain tables using hmmsearch.

    Scores of a (model, sequence) comparison do not depend on the search
    direction, only the statistics do.

    hmmscan computes:
    * sequence E-values and domain independent E-values (i-Evalue) with
      the given Z (set here explicitly),
    * domain conditional E-values (c-Evalue), used for the domain
      reporting threshold, with domZ = number of models reported for the
      sequence, which we recompute per sequence,

    and lists models by increasing lnP (ties broken by model name), each
    with its domains in HMMER's order.
    """
    # seq name -> list of (lnP, model name, hit domains as (pvalue, ...))
    by_seq = {}
    options = {"Z": Z, "E": E, "domE": float("inf")}
    for top_hits in _search(hmm_path, sequences, cpus, options):
        query = top_hits.query
        name = query.name
        if model_lengths is not None:
            model_lengths[name] = query.M

        params = query.evalue_parameters
        tau = params.f_tau
        lam = params.f_lambda

        for hit in top_hits:
            if not hit.reported:
                continue

            domains = []
            for dom in hit.domains:
                ali = dom.alignment
                domains.append(
                    (
                        dom.pvalue,
                        ali.target_from,
                        ali.target_to,
                        ali.hmm_from,
                        ali.target_sequence,
                    )
                )
            lnp = _log_surv(hit.score, tau, lam)
            by_seq.setdefault(hit.name, []).append((lnp, name.encode(), name, domains))

    results = {}
    for seq_id, hits in by_seq.items():
        dom_z = float(len(hits))
        hits.sort(key=lambda h: (h[0], h[1]))
        scan_domains = results[seq_id] = []
        for _lnp, _key, name, domains in hits:
            for pvalue, ali_from, ali_to, hmm_from, aln in domains:
                if pvalue * dom_z <= domE:  # c-Evalue (p7_pli_DomainReportable)
                    i_evalue = pvalue * Z
                    scan_domains.append(
                        ScanDomain(name, i_evalue, ali_from, ali_to, hmm_from, aln)
                    )

    return results


def _log_surv(score: float, tau: float, lam: float) -> float:
    # esl_exp_logsurv(), as used by HMMER to compute lnP from a bit score
    if score < tau:
        return 0.0

    return -lam * (score - tau)
