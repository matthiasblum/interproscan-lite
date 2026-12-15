from ..tools.hmmer3 import Hit, hmmsearch
from .base import Application, MatchesBySequence, strip_version, hit_to_match


class NCBIfam(Application):
    name = "NCBIFAM"
    directory = "ncbifam"
    data_files = {"hmm": "ncbifam.hmm"}

    def run(self, proteins, sequences, cpus):
        hits = hmmsearch(
            self.hmm_path(), sequences, cpus=cpus, Z=61295632, bit_cutoffs="trusted"
        )
        return postprocess(hits)


def postprocess(hits: dict[str, list[Hit]]) -> MatchesBySequence:
    matches: MatchesBySequence = {}
    for seq_id, seq_hits in hits.items():
        seq_matches = matches[seq_id] = []
        for hit in seq_hits:
            accession = strip_version(hit.model_accession)
            match = hit_to_match(hit, NCBIfam.name, accession)
            seq_matches.append(match)

    return matches
