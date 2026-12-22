from ..datadir import normalize
from .base import Application
from .cath import CATHGene3D
from .cdd import CDD
from .hamap import HAMAP
from .idrpred import IDRPred
from .ncbifam import NCBIfam
from .panther import PANTHER
from .pfam import Pfam
from .pirsf import PIRSF
from .prints import PRINTS
from .prosite import PROSITEPatterns, PROSITEProfiles
from .sfld import SFLD
from .smart import SMART
from .superfamily import SUPERFAMILY


APPLICATIONS: dict[str, type[Application]] = {
    normalize(app.name): app 
    for app in (CATHGene3D, CDD, HAMAP, IDRPred, NCBIfam, PANTHER,
                Pfam, PIRSF, PRINTS, PROSITEPatterns, PROSITEProfiles,
                SFLD, SMART, SUPERFAMILY)
}  # fmt: skip


def resolve_applications(value: str | None) -> list[type[Application]]:
    if not value:
        return list(APPLICATIONS.values())

    lookup = dict(APPLICATIONS)
    for app in APPLICATIONS.values():
        for alias in app.aliases:
            lookup[normalize(alias)] = app

    selected = set()
    for name in value.split(","):
        key = normalize(name)
        if not key:
            continue

        if key not in lookup:
            raise ValueError(f"unknown application '{name.strip()}'")

        selected.add(lookup[key])

    if not selected:
        raise ValueError("no applications selected")

    return [app for app in APPLICATIONS.values() if app in selected]
