from ..utils import find_program
from .base import Application
from .pftools import pfsearch


class HAMAP(Application):
    name = "HAMAP"
    directory = "hamap"
    data_files = {"profiles": "profiles"}

    def check(self) -> None:
        find_program("pfsearchV3")

    def run(self, proteins, sequences, cpus):
        return pfsearch(
            sorted(self.files["profiles"].glob("*.prf")), proteins, self.name, cpus
        )
