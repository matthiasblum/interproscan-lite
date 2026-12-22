"""Read and compare the files of `data/expected`"""

import json
from collections.abc import Iterator
from pathlib import Path
from typing import Any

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
    """Compare a JSON or GFF3 text with an expected file, or write this file if `update`"""
    path = EXPECTED / name
    if update:
        path.write_text(text)

    assert path.exists(), f"no {name}: use --update-expected"
    expected = path.read_text()
    if path.suffix == ".json":
        expected = json.loads(expected, parse_float=approx)
        assert by_field(json.loads(text)) == by_field(expected)
    else:
        assert _sort_gff3(text) == _sort_gff3(expected)


def by_field(document: dict | list) -> dict[str, Any]:
    """Path of each field (protein, match, location...) -> value, to ignore their order"""
    fields = list(_get_fields(document, ""))
    result = dict(fields)
    assert len(result) == len(fields), "several matches or locations have the same path"
    return result


def _get_fields(obj: Any, path: str) -> Iterator[tuple[str, Any]]:
    if isinstance(obj, dict):
        for name, value in obj.items():
            yield from _get_fields(value, f"{path}/{name}")
    elif isinstance(obj, list) and obj and _get_label(obj[0]):
        for item in obj:
            yield from _get_fields(item, f"{path}/{_get_label(item)}")
    else:
        yield path, _sort(obj)


def _get_label(item: Any) -> str | None:
    """Identify a protein, a match or a location, but not the items of the other lists"""
    if not isinstance(item, dict):
        return None
    elif "fragments" in item or "location-fragments" in item:
        feature = item.get("sequence_feature") or item.get("sequence-feature")
        return f"{item['start']}-{item['end']}" + (f" {feature}" if feature else "")

    return item.get("md5") or item.get("model_accession") or item.get("model-ac")


def _sort(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {key: _sort(obj[key]) for key in sorted(obj)}
    elif isinstance(obj, list):
        return sorted(map(_sort, obj), key=str)

    return obj


def _sort_gff3(text: str) -> list[str]:
    """Sorted features (and their attributes), then sorted sequences"""
    features, sequences = text.split("##FASTA\n")
    lines = []
    for line in features.splitlines():
        columns, tab, attributes = line.rpartition("\t")
        lines.append(columns + tab + ";".join(sorted(attributes.split(";"))))

    return sorted(lines) + sorted(sequences.split(">"))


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
