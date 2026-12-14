from .base import Application


class NCBIfam(Application):
    name = "NCBIFAM"
    directory = "ncbifam"
    data_files = {"hmm": "ncbifam.hmm"}

    def run(self, proteins, sequences, cpus):
        raise NotImplementedError()
