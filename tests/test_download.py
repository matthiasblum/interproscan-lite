"""Download the latest InterPro release, and SFLD (smallest database with HMMs)"""

import shutil
from dataclasses import asdict

import pytest
from .helpers import by_field

from interproscan_lite import download as module
from interproscan_lite.apps.hmmer3 import digitize
from interproscan_lite.apps.sfld import SFLD
from interproscan_lite.datadir import DataDir
from interproscan_lite.download import download
from interproscan_lite.errors import DataError
from interproscan_lite.sequences import read_fasta


pytestmark = pytest.mark.network


@pytest.fixture(scope="module")
def root(tmp_path_factory):
    path = tmp_path_factory.mktemp("download") / "data"
    download(path, quiet=True, applications=[SFLD])
    return path


def test_files(root):
    """Everything needed by a scan, and no temporary files"""
    data = DataDir.open(root)  # checks the InterPro files
    assert data.missing_files(SFLD) == []
    assert {path.name for path in root.iterdir()} == {"interpro", "sfld"}


def test_pressed_hmms(root, test_fasta, tmp_path):
    """Same matches with the pressed HMMs as with the text file"""
    pressed = SFLD(DataDir.open(root).app_files(SFLD))
    assert pressed.hmm_path().suffix == ".h3m"

    hmm = tmp_path / "sfld.hmm"
    shutil.copy(pressed.files["hmm"], hmm)
    text = SFLD({**pressed.files, "hmm": hmm})
    assert text.hmm_path() == hmm

    proteins = read_fasta(test_fasta)
    sequences = digitize(proteins)
    observed = []
    for app in (pressed, text):
        matches = app.run(proteins, sequences, cpus=1)
        assert any(matches.values())
        observed.append(
            by_field({md5: [asdict(m) for m in ms] for md5, ms in matches.items()})
        )

    assert observed[0] == observed[1]


def test_download_again(root, monkeypatch):
    """Nothing is downloaded if the data directory is complete"""

    def fail(*args):
        pytest.fail("downloaded again")

    monkeypatch.setattr(module, "_install", fail)
    download(root, quiet=True, applications=[SFLD])


def test_server(monkeypatch):
    """Globus by default, or the server chosen with IPRSCNLT_DOWNLOAD_SERVER"""
    monkeypatch.delenv("IPRSCNLT_DOWNLOAD_SERVER", raising=False)
    assert module._url("versions.json").startswith(module.SERVERS["globus"])
    for mode, server in module.SERVERS.items():
        monkeypatch.setenv("IPRSCNLT_DOWNLOAD_SERVER", mode)
        assert module._url("versions.json").startswith(f"{server}/")


def test_unknown_server(root, monkeypatch):
    monkeypatch.setenv("IPRSCNLT_DOWNLOAD_SERVER", "ftp")
    with pytest.raises(DataError, match="IPRSCNLT_DOWNLOAD_SERVER"):
        download(root, quiet=True, applications=[SFLD])
