import logging

from treegrafter import Result, TreeGrafter

from ..model import Location, Match, Signature, TreeNode, hmm_bounds
from .base import Application

# No warning when a sequence cannot be grafted: its match is reported without a subfamily
logging.getLogger("treegrafter").setLevel(logging.ERROR)

# File from PANTHER, used instead of InterPro's JSON files 
# if it is in PAINT_Annotations. Set to None to disable
PAINT_FILE = "PAINT_TreeGrafter_Annotations_{}.txt.gz"


class PANTHER(Application):
    name = "PANTHER"
    directory = "panther"
    data_files = {
        "hmm": "famhmm/binHmm",
        "msf": "Tree_MSF",
        "paint": "PAINT_Annotations",
    }

    def run(self, proteins, sequences, cpus):
        paint = self.files["paint"]
        release = None
        if PAINT_FILE is not None:
            paths = sorted(paint.glob(PAINT_FILE.format("????-??-??")))
            if paths:
                paint = paths[-1]
                release = paint.name.removesuffix(".txt.gz")[-10:]

        grafter = TreeGrafter(
            self.files["hmm"],
            self.files["msf"],
            paint,
            threads=cpus,
            Z=65_000_000,
            E=0.001,
        )
        results = grafter.run((p.md5, p.sequence) for p in proteins)
        return {r.query_id: [_to_match(r, self.name, release)] for r in results}


def _to_match(result: Result, library: str, paint_release: str | None) -> Match:
    return Match(
        result.family,
        Signature(result.family, library),
        evalue=result.evalue,
        score=result.score,
        locations=[
            Location.continuous(
                result.ali_start,
                result.ali_end,
                hmm_start=result.hmm_start,
                hmm_end=result.hmm_end,
                hmm_length=result.hmm_length,
                hmm_bounds=hmm_bounds(
                    result.hmm_start, result.hmm_end, result.hmm_length
                ),
                envelope_start=result.env_start,
                envelope_end=result.env_end,
                evalue=result.domain_evalue,
                score=result.domain_score,
            )
        ],
        tree_node=TreeNode(
            id=result.node_id,
            subfamily=result.subfamily,
            graft_point=result.graft_point,
            protein_class=result.protein_class,
            go_terms=result.go_terms,
            paint_release=paint_release,
        ),
    )
