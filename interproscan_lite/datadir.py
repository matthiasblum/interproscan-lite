import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .apps import Application

from .errors import DataError


# Files of an InterPro release, in <datadir>/interpro/<version>
INTERPRO_FILES = ("databases.json", "entries.json", "goterms.json", "goterms.ipr.json")


def normalize(name: str) -> str:
    """Normalise a database name."""
    return re.sub(r"[-_\s]", "", name).lower()


def version_key(version: str) -> tuple[int, int]:
    major, minor = version.split(".")
    return int(major), int(minor)


@dataclass(slots=True)
class DataDir:
    root: Path
    interpro_version: str
    databases: dict[str, str]  # name -> version

    @classmethod
    def open(cls, root: str | Path, interpro: str | None = None) -> "DataDir":
        root = Path(root)
        base = root / "interpro"
        if not base.is_dir():
            raise DataError(
                f"no InterPro data found: {base} does not exist (run 'interproscan-lite download')"
            ) from None

        if interpro in (None, "", "latest"):
            versions = [
                p.name for p in base.iterdir() if (p / "databases.json").is_file()
            ]
            if not versions:
                raise DataError(f"no InterPro release found in {base}") from None

            interpro = max(versions, key=version_key)

        release_dir = base / interpro
        missing = [
            name for name in INTERPRO_FILES if not (release_dir / name).is_file()
        ]
        if missing:
            raise DataError(
                f"missing InterPro {interpro} files in {release_dir}: {', '.join(missing)} "
                "(run 'interproscan-lite download')"
            ) from None

        with (release_dir / "databases.json").open(encoding="utf-8") as fh:
            databases = json.load(fh)

        return cls(root, interpro, databases)

    @property
    def interpro_dir(self) -> Path:
        return self.root / "interpro" / self.interpro_version

    def member_version(self, app: "type[Application]") -> str:
        normalised = {normalize(k): v for k, v in self.databases.items()}
        try:
            return normalised[normalize(app.name)]
        except KeyError:
            raise DataError(
                f"{app.name} is not part of InterPro {self.interpro_version}"
            ) from None

    def app_dir(self, app: "type[Application]") -> Path:
        return self.root / app.directory / self.member_version(app)

    def missing_files(self, app: "type[Application]") -> list[Path]:
        if not app.data_files:
            return []

        directory = self.app_dir(app)
        return [
            directory / name
            for name in app.data_files.values()
            if not (directory / name).exists()
        ]

    def app_files(self, app: "type[Application]") -> dict[str, Path]:
        if not app.data_files:
            return {}

        missing = self.missing_files(app)
        if missing:
            raise DataError(
                f"missing {app.name} data files: {', '.join(map(str, missing))} (run 'interproscan-lite download')"
            ) from None

        directory = self.app_dir(app)
        return {key: directory / name for key, name in app.data_files.items()}
