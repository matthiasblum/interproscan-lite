"""Read and compare the files of `data/expected`"""

import json
from pathlib import Path

import pytest

from interproscan_lite.model import (
    Entry,
    Fragment,
    GoXRef,
    Location,
    Match,
    Signature,
    Site,
    SiteLocation,
    TreeNode,
)


EXPECTED = Path(__file__).parent / "data" / "expected"


def without_empty(items: list[tuple]) -> dict:
    """Omit empty fields: adding one to the model does not change all the files"""
    return {key: value for key, value in items if value not in (None, [], ())}


def approx(number: str):
    """To parse the numbers of expected files, whose last digits can change"""
    return pytest.approx(float(number), rel=1e-3, abs=0)


def check(name: str, text: str, update: bool):
    """Compare a text with an expected file, or write this file if `update`"""
    path = EXPECTED / name
    if update:
        path.write_text(text)

    assert path.exists(), f"no {name}: use --update-expected"
    assert text.splitlines() == path.read_text().splitlines()


def load_matches(name: str) -> dict[str, list[Match]]:
    """Matches per protein (MD5)"""
    content = json.loads((EXPECTED / name).read_text())
    return {md5: [_to_match(m) for m in matches] for md5, matches in content.items()}


def _to_match(obj: dict) -> Match:
    signature = dict(obj["signature"])
    if "entry" in signature:
        signature["entry"] = _with_go_xrefs(
            Entry, signature["entry"], name=None, description=None, type=None
        )

    tree_node = obj.get("tree_node")
    if tree_node:
        tree_node = _with_go_xrefs(TreeNode, tree_node, id=None)

    return Match(
        **{
            **obj,
            "signature": Signature(**signature),
            "locations": [_to_location(loc) for loc in obj["locations"]],
            "tree_node": tree_node,
        }
    )


def _with_go_xrefs(cls: type, obj: dict, **defaults) -> Entry | TreeNode:
    go_xrefs = [GoXRef(**xref) for xref in obj.get("go_xrefs", [])]
    return cls(**{**defaults, **obj, "go_xrefs": go_xrefs})


def _to_location(obj: dict) -> Location:
    sites = [
        Site(site["description"], [SiteLocation(**loc) for loc in site["locations"]])
        for site in obj.get("sites", [])
    ]
    fragments = [Fragment(**fragment) for fragment in obj["fragments"]]
    return Location(**{**obj, "fragments": fragments, "sites": sites})
