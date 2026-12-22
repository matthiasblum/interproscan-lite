import logging
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version

import idrpred

from ..model import Location, Match, Protein, Signature
from .base import Application


logger = logging.getLogger(__name__)

# The only signature: one match per protein, with all its regions and features
ACCESSION = "idrpred"
VERSION = version("idrpred")


class IDRPred(Application):
    name = "IDRPred"
    directory = "idrpred"
    data_files = {}  # no data files needed

    def run(self, proteins, sequences, cpus):
        results = {}
        failed = 0
        # Threads: the predictors release the GIL
        with ThreadPoolExecutor(max_workers=cpus) as pool:
            for protein, prediction in zip(proteins, pool.map(_predict, proteins)):
                if prediction is None:
                    failed += 1
                elif prediction.regions:
                    results[protein.md5] = [_to_match(prediction.regions, self.name)]

        if failed:
            # idrpred writes the predictors that failed on the standard error
            logger.warning("%s: no prediction for %d sequences", self.name, failed)

        return results


def _predict(protein: Protein) -> idrpred.Prediction | None:
    return idrpred.predict(protein.md5, protein.sequence)


def _to_match(regions: list[tuple[int, int, str]], library: str) -> Match:
    signature = Signature(
        ACCESSION,
        library,
        VERSION,
        name="disorder_prediction",
        description="Consensus disorder prediction",
        type="Region",
    )
    match = Match(ACCESSION, signature)
    for start, end, feature in regions:
        match.locations.append(
            Location.continuous(
                start, end, sequence_feature=None if feature == "-" else feature
            )
        )

    return match
