"""Shared helpers for member database applications."""

from abc import ABC, abstractmethod
from pathlib import Path
from typing import ClassVar

from pyhmmer.easel import DigitalSequenceBlock

from ..model import Match, Protein


# sequence ID (MD5) -> matches
MatchesBySequence = dict[str, list[Match]]


class Application(ABC):
    """A member database analysis: search + post-processing."""

    name: ClassVar[str]
    aliases: ClassVar[tuple[str, ...]] = ()
    directory: ClassVar[str]
    data_files: ClassVar[dict[str, str]]

    def __init__(self, files: dict[str, Path]):
        self.files = files

    @classmethod
    def prepare(cls, app_dir: Path) -> None:
        """Convert downloaded files, if searches need them in another format."""

    def hmm_path(self) -> Path:
        """HMM database"""
        hmm = self.files["hmm"]
        h3m = hmm.with_name(hmm.name + ".h3m")
        return h3m if h3m.is_file() else hmm

    def check(self) -> None:
        """Check external requirements (raise an exception if not met)."""

    @abstractmethod
    def run(
        self,
        proteins: list[Protein],
        sequences: DigitalSequenceBlock,
        cpus: int,
    ) -> MatchesBySequence:
        """Search proteins and return post-processed matches per MD5.

        ``sequences`` holds the digitised sequences of ``proteins``, named by
        MD5.
        ``cpus`` is the number of threads or processes to use (1 or more).
        """
