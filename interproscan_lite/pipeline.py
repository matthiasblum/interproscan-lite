import logging
import os
import time
from pathlib import Path

from . import __version__
from .apps import Application
from .datadir import DataDir
from .domains import select_domains
from .output import FORMATS
from .sequences import read_fasta
from .tools.hmmer3 import digitize
from .xrefs import XRefs


logger = logging.getLogger(__name__)


def search(
    fasta: Path,
    datadir: Path,
    applications: list[type[Application]],
    formats: list[str],
    prefix: Path,
    interpro: str | None = None,
    cpus: int = 0,
    quiet: bool = False,
) -> list[Path]:
    data = DataDir.open(datadir, interpro)
    logger.info("using InterPro %s", data.interpro_version)

    # Resolve all data files before doing any work
    apps = [app(data.app_files(app)) for app in applications]
    for app in apps:
        app.check()

    proteins = read_fasta(fasta)
    sequences = digitize(proteins)
    logger.info("%d unique sequences", len(sequences))

    if cpus <= 0:
        cpus = _available_cpus()

    matches = {p.md5: [] for p in proteins}
    for app in apps:
        t0 = time.perf_counter()
        results = app.run(proteins, sequences, cpus)

        n = 0
        for md5, app_matches in results.items():
            matches[md5].extend(app_matches)
            n += len(app_matches)

        logger.info("%s: %d matches (%.1fs)", app.name, n, time.perf_counter() - t0)

    t0 = time.perf_counter()
    xrefs = XRefs(data.interpro_dir, data.databases)
    for protein_matches in matches.values():
        for match in protein_matches:
            xrefs.apply(match)

        select_domains(protein_matches)

    logger.info(
        "cross-references and representative domains (%.1fs)", time.perf_counter() - t0
    )

    for p in proteins:
        p.matches = matches[p.md5]

    written = []
    for fmt in formats:
        ext, writer = FORMATS[fmt]
        path = prefix.with_name(f"{prefix.name}.{ext}")
        writer(path, proteins, __version__, data.interpro_version)
        written.append(path)
        logger.info("wrote %s", path)

    return written


def _available_cpus() -> int:
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))

    return os.cpu_count() or 1
