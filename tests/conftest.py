import shutil
import tempfile
from collections.abc import Iterator
from pathlib import Path

import pytest

from interproscan_lite.utils import open_binary


DATA = Path(__file__).parent / "data"


def pytest_addoption(parser):
    parser.addoption(
        "--update-expected",
        action="store_true",
        help="write the expected results to data/expected",
    )
    parser.addoption(
        "--full-datadir",
        type=Path,
        help="full data directory, for test_full_scan.py (skipped without it)",
    )


@pytest.fixture(scope="session")
def test_fasta() -> Path:
    return DATA / "test.faa"


@pytest.fixture(scope="session")
def datadir() -> Iterator[Path]:
    """Copy of the small data directory (see README.md), with decompressed files.

    The .gz files are kept, because some applications read them directly.
    """
    with tempfile.TemporaryDirectory(prefix="interproscan-lite-") as tmp:
        root = shutil.copytree(DATA / "datadir", Path(tmp, "datadir"))
        for path in list(root.rglob("*.gz")):
            with open_binary(path) as src, path.with_suffix("").open("wb") as dst:
                shutil.copyfileobj(src, dst)

        yield root
