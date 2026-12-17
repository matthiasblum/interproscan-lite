from pathlib import Path

from ..model import Location, Match, Protein


_DOMAIN_LIBRARIES = {
    "CATH-Gene3D",
    "CDD",
    "PROSITE profiles",
    "SMART",
    "SUPERFAMILY",
}
_MOTIF_LIBRARIES = {"PRINTS", "PROSITE patterns"}


def write_gff3(
    path: Path, proteins: list[Protein], software_version: str, interpro_version: str
):
    fasta = ["##FASTA"]
    with open(path, "wt", encoding="utf-8") as fh:
        fh.write("##gff-version 3.1.26\n")
        fh.write(f"##interpro-version {interpro_version}\n")
        fh.write(f"##interproscan-lite-version {software_version}\n")

        for protein in proteins:
            sequence = protein.sequence.strip()
            for seq_id, _ in protein.sorted_xrefs():
                # Once per sequence ID
                fh.write(f"##sequence-region {seq_id} 1 {len(sequence)}\n")
                for match in protein.matches:
                    for loc in match.locations:
                        fh.write(_line(seq_id, match, loc))
                        fh.write("\n")

                fasta.append(f">{seq_id}")
                for i in range(0, len(sequence), 60):
                    fasta.append(sequence[i : i + 60])

        for line in fasta:
            fh.write(line)
            fh.write("\n")


def _line(seq_id: str, match: Match, loc: Location) -> str:
    sig = match.signature
    if sig.name:
        name, alias = sig.name, sig.accession
    else:
        name, alias = sig.accession, None

    # Unique GO terms by ID
    if sig.entry:
        go_xrefs = sig.entry.go_xrefs
    else:
        go_xrefs = []

    go_ids = sorted({g.id for g in go_xrefs})

    attributes = [f"Name={name}"]
    if alias:
        attributes.append(f"Alias={alias}")
    if sig.entry is not None and sig.entry.accession:
        attributes.append(f"Dbxref=InterPro:{sig.entry.accession}")
    if go_ids:
        attributes.append("Ontology_term=" + ",".join(go_ids))
    if sig.type:
        attributes.append(f"type={sig.type}")
    attributes.append(f"representative={str(loc.representative).lower()}")

    score = _score(match, loc)
    return "\t".join(
        (
            seq_id,
            match.source,
            _feature_type(match),
            str(loc.start),
            str(loc.end),
            "." if score is None else str(score),
            ".",
            ".",
            ";".join(attributes),
        )
    )


def _score(match: Match, loc: Location):
    if match.signature.library in ("HAMAP", "PROSITE profiles"):
        return loc.score
    return loc.evalue


def _feature_type(match: Match) -> str:
    library = match.signature.library
    if library in _DOMAIN_LIBRARIES:
        return "polypeptide_domain"
    elif library in ("NCBIFAM", "Pfam"):
        if match.signature.type.upper() in ("DOMAIN", "REPEAT"):
            return "polypeptide_domain"
        else:
            return "polypeptide_region"
    elif library in _MOTIF_LIBRARIES:
        return "polypeptide_motif"

    return "polypeptide_region"
