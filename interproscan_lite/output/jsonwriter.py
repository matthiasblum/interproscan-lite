import json
from itertools import groupby
from pathlib import Path

from ..model import HMM_BOUNDS, Fragment, GoXRef, Match, Signature
from ..sequences import Protein


def _write_cdd(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "evalue": loc.evalue,
                "score": loc.score,
                "location-fragments": _fragments(loc.fragments),
                "sites": [
                    {
                        "description": site.description,
                        "numLocations": len(site.locations),
                        "siteLocations": [
                            {"residue": s.residue, "start": s.start, "end": s.end}
                            for s in site.locations
                        ],
                    }
                    for site in loc.sites
                ],
            }
            for loc in match.locations
        ],
    }


def _write_default(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "evalue": match.evalue,
        "score": match.score,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "hmmStart": loc.hmm_start,
                "hmmEnd": loc.hmm_end,
                "hmmLength": loc.hmm_length,
                "hmmBounds": HMM_BOUNDS[loc.hmm_bounds],
                "evalue": loc.evalue,
                "score": loc.score,
                "envelopeStart": loc.envelope_start,
                "envelopeEnd": loc.envelope_end,
                "location-fragments": _fragments(loc.fragments),
            }
            for loc in match.locations
        ],
    }


def _write_idrpred(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "location-fragments": _fragments(loc.fragments),
                "sequence-feature": loc.sequence_feature,
            }
            for loc in match.locations
        ],
    }


def _write_panther(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.tree_node.subfamily or match.model_accession,
        "name": match.signature.description,
        "evalue": match.evalue,
        "score": match.score,
        "proteinClass": match.tree_node.protein_class,
        "graftPoint": match.tree_node.graft_point,
        "ancestralNode": match.tree_node.id,
        "paintRelease": match.tree_node.paint_release,
        "goXRefs": _go_xrefs(match.tree_node.go_xrefs),
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "evalue": loc.evalue,
                "score": loc.score,
                "hmmStart": loc.hmm_start,
                "hmmEnd": loc.hmm_end,
                "hmmLength": loc.hmm_length,
                "hmmBounds": HMM_BOUNDS.get(loc.hmm_bounds),
                "envelopeStart": loc.envelope_start,
                "envelopeEnd": loc.envelope_end,
                "location-fragments": _fragments(loc.fragments),
            }
            for loc in match.locations
        ],
    }


def _write_pftools(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                # Patterns have a level, profiles a score
                **({"level": loc.level} if loc.level else {"score": loc.score}),
                "cigarAlignment": _cigar(loc.alignment),
                "alignment": loc.alignment,
                "location-fragments": _fragments(loc.fragments),
            }
            for loc in match.locations
        ],
    }


def _write_prints(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "evalue": match.evalue,
        "graphscan": match.graphscan,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "pvalue": loc.pvalue,
                "score": loc.score,
                "motifNumber": loc.motif_number,
                "location-fragments": _fragments(loc.fragments),
            }
            for loc in match.locations
        ],
    }


def _cigar(alignment: str) -> str:
    operations = []
    for c in alignment:
        if c == "-":
            # Deletion
            operations.append("D")
        elif c.islower():
            # Insertion
            operations.append("I")
        else:
            operations.append("M")

    cigar = []
    for op, group in groupby(operations):
        l = len(list(group))
        cigar.append(f"{l}{op}")

    return "".join(cigar)


def _write_sfld(match: Match) -> dict:
    data = _write_default(match)
    for location, loc in zip(data["locations"], match.locations):
        location["sites"] = [
            {
                "description": site.description,
                "numLocations": len(site.locations),
                "siteLocations": [
                    {"start": s.start, "end": s.end, "residue": s.residue}
                    for s in site.locations
                ],
            }
            for site in loc.sites
        ]
    return data


def _write_smart(match: Match) -> dict:
    data = _write_default(match)
    for location in data["locations"]:
        del location["envelopeStart"]
        del location["envelopeEnd"]
    return data


def _write_superfamily(match: Match) -> dict:
    return {
        "signature": _signature(match.signature),
        "model-ac": match.model_accession,
        "source": match.source,
        "locations": [
            {
                "start": loc.start,
                "end": loc.end,
                "representative": loc.representative,
                "hmmLength": loc.hmm_length,
                "evalue": loc.evalue,
                "location-fragments": _fragments(loc.fragments),
            }
            for loc in match.locations
        ],
    }


_WRITERS = {
    "cath-gene3d": _write_default,
    "cdd": _write_cdd,
    "hamap": _write_pftools,
    "idrpred": _write_idrpred,
    "ncbifam": _write_default,
    "panther": _write_panther,
    "pfam": _write_default,
    "pirsf": _write_default,
    "prints": _write_prints,
    "prosite patterns": _write_pftools,
    "prosite profiles": _write_pftools,
    "sfld": _write_sfld,
    "smart": _write_smart,
    "superfamily": _write_superfamily,
}


def _fragments(fragments: list[Fragment]) -> list[dict]:
    return [
        {"start": f.start, "end": f.end, "dc-status": f.dc_status} for f in fragments
    ]


def _signature(sig: Signature) -> dict:
    if sig.entry:
        entry = {
            "accession": sig.entry.accession,
            "name": sig.entry.name,
            "description": sig.entry.description,
            "type": sig.entry.type,
            "goXRefs": _go_xrefs(sig.entry.go_xrefs),
            "pathwayXRefs": [],  # not supported
        }
    else:
        entry = None

    return {
        "accession": sig.accession,
        "name": sig.name,
        "description": sig.description,
        "type": sig.type,
        "signatureLibraryRelease": {"library": sig.library, "version": sig.version},
        "entry": entry,
    }


def _go_xrefs(go_xrefs: list[GoXRef]) -> list[dict]:
    return [
        {
            "id": g.id,
            "name": g.name,
            "category": g.category,
            "databaseName": "GO",
        }
        for g in go_xrefs
    ]


def write_json(
    path: Path, proteins: list[Protein], software_version: str, interpro_version: str
):
    with open(path, "wt", encoding="utf-8") as fh:
        fh.write("{\n")
        fh.write(f'  "interproscan-lite-version": {json.dumps(software_version)},\n')
        fh.write(f'  "interpro-version": {json.dumps(interpro_version)},\n')
        fh.write('  "results": [')

        # Proteins are written one at a time
        separator = "\n"
        for protein in proteins:
            text = json.dumps(_protein_to_dict(protein), indent=2)
            fh.write(separator + "    " + text.replace("\n", "\n    "))
            separator = ",\n"

        fh.write("\n  ]\n}\n")


def write_jsonl(
    path: Path, proteins: list[Protein], software_version: str, interpro_version: str
):
    with open(path, "w", encoding="utf-8") as fh:
        for protein in proteins:
            obj = {
                "interproscan-lite-version": software_version,
                "interpro-version": interpro_version,
                "results": [_protein_to_dict(protein)],
            }
            fh.write(json.dumps(obj, separators=(",", ":")))
            fh.write("\n")


def _protein_to_dict(protein: Protein) -> dict:
    return {
        "xref": [
            {"name": f"{seq_id} {description}".strip(), "id": seq_id}
            for seq_id, description in protein.sorted_xrefs()
        ],
        "sequence": protein.sequence,
        "md5": protein.md5,
        "matches": [_match_to_dict(m) for m in protein.matches],
    }


def _match_to_dict(match: Match) -> dict:
    library = match.signature.library.lower()
    writer = _WRITERS[library]
    return writer(match)
