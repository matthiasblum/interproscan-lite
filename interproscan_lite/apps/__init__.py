from ..datadir import normalize
from .cath import CATHGene3D
from .base import Application
from .ncbifam import NCBIfam
from .pfam import Pfam


APPLICATIONS: dict[str, type[Application]] = {
    normalize(app.name): app for app in (CATHGene3D, NCBIfam, Pfam)
}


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
