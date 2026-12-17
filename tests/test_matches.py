"""Steps that follow the applications. Each one uses the expected results of the previous one:

1. add the names, types, InterPro entries and GO terms of the matches of all applications
2. select the representative domains
"""

import json
from dataclasses import asdict

from .helpers import check, load_matches, without_empty

from interproscan_lite.apps import APPLICATIONS
from interproscan_lite.datadir import DataDir
from interproscan_lite.domains import select_domains
from interproscan_lite.xrefs import XRefs


def test_xrefs(request, datadir):
    proteins = {}
    for name in APPLICATIONS:
        for md5, matches in load_matches(f"{name}.json").items():
            proteins.setdefault(md5, []).extend(matches)

    data = DataDir.open(datadir)
    xrefs = XRefs(data.interpro_dir, data.databases)
    observed = {}
    for md5, matches in sorted(proteins.items()):
        for match in matches:
            xrefs.apply(match)

        observed[md5] = [asdict(m, dict_factory=without_empty) for m in matches]

    text = json.dumps(observed, indent=1) + "\n"
    check("xrefs.json", text, request.config.getoption("update_expected"))


def test_representative_domains(request):
    observed = {}
    for md5, matches in load_matches("xrefs.json").items():
        select_domains(matches)
        selected = [
            {"accession": m.signature.accession, "start": loc.start, "end": loc.end}
            for m in matches
            for loc in m.locations
            if loc.representative
        ]
        if selected:
            observed[md5] = sorted(selected, key=lambda d: (d["start"], d["end"]))

    text = json.dumps(observed, indent=1) + "\n"
    check("domains.json", text, request.config.getoption("update_expected"))
