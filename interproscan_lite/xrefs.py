import json
from pathlib import Path

from .model import Entry, GoXRef, Match


GO_CATEGORIES = {
    "P": "BIOLOGICAL_PROCESS",
    "C": "CELLULAR_COMPONENT",
    "F": "MOLECULAR_FUNCTION",
}


def _load(path: Path) -> dict:
    with path.open(encoding="utf-8") as fh:
        return json.load(fh)


class XRefs:
    def __init__(self, interpro_dir: Path, databases: dict[str, str]):
        self.databases = databases
        self.entries = _load(interpro_dir / "entries.json")
        self.entry2terms = _load(interpro_dir / "goterms.ipr.json")
        self.go_terms = _load(interpro_dir / "goterms.json").get("terms", {})
        self._entries = {}

    def apply(self, match: Match):
        sig = match.signature
        info = self.entries.get(sig.accession)
        if info is None:
            # Not a signature/model of InterPro
            return

        if not sig.version:
            sig.version = self.databases[info["database"]]

        sig.name = info["name"]
        sig.description = info["description"]
        sig.type = info["type"]

        interpro_acc = info["integrated"]
        if interpro_acc:
            sig.entry = self._entry(interpro_acc)

        node = match.tree_node
        if node:
            # PAINT annotations can be more recent than InterPro: skip unknown terms
            node.go_xrefs = [
                self._go_xref(go_id)
                for go_id in node.go_terms
                if go_id in self.go_terms
            ]

    def _go_xref(self, go_id: str) -> GoXRef:
        name, category = self.go_terms[go_id]
        return GoXRef(name, GO_CATEGORIES[category], go_id)

    def _entry(self, accession: str) -> Entry:
        entry = self._entries.get(accession)
        if entry:
            return entry

        info = self.entries[accession]
        entry = Entry(accession, info["name"], info["description"], info["type"])
        for go_id in self.entry2terms.get(accession, []):
            entry.go_xrefs.append(self._go_xref(go_id))

        self._entries[accession] = entry
        return entry
