from dataclasses import dataclass, field


HMM_BOUNDS = {
    "[]": "COMPLETE",
    "[.": "N_TERMINAL_COMPLETE",
    ".]": "C_TERMINAL_COMPLETE",
    "..": "INCOMPLETE",
}


def hmm_bounds(hmm_start: int, hmm_end: int, hmm_length: int) -> str:
    """Bounds in HMMER notation, e.g. ``[.`` for an alignment starting at node 1."""
    return ("[" if hmm_start == 1 else ".") + ("]" if hmm_end == hmm_length else ".")


@dataclass(slots=True)
class Fragment:
    start: int
    end: int
    dc_status: str = "CONTINUOUS"


@dataclass(slots=True)
class SiteLocation:
    residue: str
    start: int
    end: int


@dataclass(slots=True)
class Site:
    """Residue-level annotation (e.g. active site residues) of a location."""

    description: str
    locations: list[SiteLocation]

    @property
    def start(self) -> int:
        return min(loc.start for loc in self.locations)

    @property
    def end(self) -> int:
        return max(loc.end for loc in self.locations)


@dataclass(slots=True)
class Location:
    start: int
    end: int
    hmm_start: int | None = None
    hmm_end: int | None = None
    hmm_length: int | None = None
    hmm_bounds: str | None = None  # HMMER notation, e.g. "[."
    envelope_start: int | None = None
    envelope_end: int | None = None
    evalue: float | None = None
    score: float | None = None
    level: str | None = None  # PROSITE patterns
    alignment: str | None = None  # HAMAP, PROSITE
    pvalue: float | None = None  # PRINTS
    motif_number: int | None = None  # PRINTS
    sequence_feature: str | None = None
    fragments: list[Fragment] = field(default_factory=list)
    sites: list[Site] = field(default_factory=list)
    representative: bool = False

    @classmethod
    def continuous(cls, start: int, end: int, **kwargs) -> "Location":
        """Location made of a single CONTINUOUS fragment."""
        return cls(start, end, fragments=[Fragment(start, end)], **kwargs)


@dataclass(slots=True)
class GoXRef:
    name: str | None
    category: str | None
    id: str


@dataclass(slots=True)
class Entry:
    accession: str
    name: str | None
    description: str | None
    type: str | None
    go_xrefs: list[GoXRef] = field(default_factory=list)


@dataclass(slots=True)
class Signature:
    accession: str
    library: str
    version: str | None = None
    name: str | None = None
    description: str | None = None
    type: str | None = None
    entry: Entry | None = None


@dataclass(slots=True)
class TreeNode:
    """Node of a PANTHER family tree a sequence was grafted to, and its annotations."""

    id: str | None  # None if the sequence could not be grafted
    subfamily: str | None = None
    graft_point: str | None = None
    protein_class: str | None = None
    go_terms: tuple[str, ...] = ()  # GO IDs
    go_xrefs: list[GoXRef] = field(default_factory=list)
    paint_release: str | None = None  # date of the annotations, if not from InterPro


@dataclass(slots=True)
class Match:
    model_accession: str
    signature: Signature
    evalue: float | None = None
    score: float | None = None
    locations: list[Location] = field(default_factory=list)
    tree_node: TreeNode | None = None  # PANTHER
    graphscan: str | None = None  # PRINTS

    @property
    def source(self) -> str:
        return self.signature.library


@dataclass(slots=True)
class Protein:
    md5: str
    sequence: str  # upper case
    xrefs: set[tuple[str, str]] = field(default_factory=set)  # (id, description)
    matches: list[Match] = field(default_factory=list)

    def sorted_xrefs(self) -> list[tuple[str, str]]:
        """Cross-references sorted by ID, then by description."""
        return sorted(self.xrefs, key=lambda x: (x[0].encode(), x[1].encode()))
