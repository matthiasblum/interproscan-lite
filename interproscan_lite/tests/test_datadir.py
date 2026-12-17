import json

import pytest

from interproscan_lite.apps.ncbifam import NCBIfam
from interproscan_lite.datadir import INTERPRO_FILES, DataDir, normalize
from interproscan_lite.errors import DataError


def _add_release(root, version, databases):
    directory = root / "interpro" / version
    directory.mkdir(parents=True)
    for name in INTERPRO_FILES:
        (directory / name).write_text("{}")

    (directory / "databases.json").write_text(json.dumps(databases))
    return directory


@pytest.fixture
def root(tmp_path):
    _add_release(tmp_path, "99.0", {"NCBIFAM": "10.0"})
    _add_release(tmp_path, "111.0", {"NCBIFAM": "20.0"})
    (tmp_path / "interpro" / "112.0").mkdir()  # without any file
    return tmp_path


def test_release(root):
    """The latest release is the default, and sets the version of the member databases"""
    for interpro in (None, "latest"):
        data = DataDir.open(root, interpro)
        assert data.interpro_version == "111.0"
        assert data.app_dir(NCBIfam) == root / "ncbifam" / "20.0"

    assert DataDir.open(root, "99.0").app_dir(NCBIfam) == root / "ncbifam" / "10.0"


def test_missing_interpro_files(root, tmp_path):
    with pytest.raises(DataError, match="does not exist"):
        DataDir.open(tmp_path / "nothing")

    (root / "interpro" / "111.0" / "entries.json").unlink()
    with pytest.raises(DataError, match=r"111\.0: entries\.json \("):
        DataDir.open(root)


def test_application_files(root):
    data = DataDir.open(root)
    path = root / "ncbifam" / "20.0" / "ncbifam.hmm"
    with pytest.raises(DataError, match=str(path)):
        data.app_files(NCBIfam)

    path.parent.mkdir(parents=True)
    path.touch()
    assert data.app_files(NCBIfam) == {"hmm": path}


def test_unknown_member_database(root):
    _add_release(root, "113.0", {"Pfam": "39.0"})
    with pytest.raises(DataError, match="NCBIFAM is not part of InterPro 113.0"):
        DataDir.open(root).app_files(NCBIfam)


def test_normalize():
    """Spaces also come from lists of applications, e.g. `cdd, pfam`"""
    names = (" PROSITE profiles", "prosite-profiles", "PROSITE_Profiles")
    assert {normalize(name) for name in names} == {"prositeprofiles"}
