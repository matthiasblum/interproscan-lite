"""Run the applications on test.faa, and compare the matches with `data/expected`"""

import json
from dataclasses import asdict
from pathlib import Path

import pytest

from interproscan_lite.apps import APPLICATIONS
from interproscan_lite.apps.base import MatchesBySequence
from interproscan_lite.apps.hmmer3 import digitize
from interproscan_lite.datadir import DataDir
from interproscan_lite.sequences import read_fasta


EXPECTED = Path(__file__).parent / "data" / "expected"


def _without_empty(items: list[tuple]) -> dict:
    """Omit empty fields: adding one to the model does not change all the files."""
    return {key: value for key, value in items if value not in (None, [], ())}


def _to_json(matches: MatchesBySequence) -> str:
    return json.dumps(
        {
            md5: [asdict(match, dict_factory=_without_empty) for match in matches[md5]]
            for md5 in sorted(matches)
            if matches[md5]
        }
    )


def _round(number: str) -> float:
    return float(f"{float(number):.4g}")


def _approx(number: str):
    """The last digits can change with the platform."""
    return pytest.approx(float(number), rel=1e-3, abs=0)


@pytest.mark.parametrize("name", APPLICATIONS)
def test_run(name, request, test_fasta, datadir):
    app = APPLICATIONS[name]
    path = EXPECTED / f"{name}.json"
    data = DataDir.open(datadir)
    if data.missing_files(app) and not path.exists():
        pytest.skip("no test data")

    application = app(data.app_files(app))
    application.check()
    proteins = read_fasta(test_fasta)
    observed = _to_json(application.run(proteins, digitize(proteins), cpus=1))

    if request.config.getoption("update_expected"):
        path.parent.mkdir(exist_ok=True)
        rounded = json.loads(observed, parse_float=_round)
        path.write_text(json.dumps(rounded, indent=1) + "\n")

    assert path.exists(), "no expected matches: use --update-expected"
    assert json.loads(observed) == json.loads(path.read_text(), parse_float=_approx)
