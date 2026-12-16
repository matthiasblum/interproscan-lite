import gzip
import shutil
import subprocess
from pathlib import Path
from typing import TextIO


from .errors import ExternalToolError


def decode(raw: bytes) -> str:
    try:
        return raw.decode("utf-8").strip()
    except UnicodeDecodeError:
        return raw.decode("iso-8859-1").strip()


def open_binary(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rb")

    return open(path, "rb")


def open_text(path: Path, errors: str = "strict") -> TextIO:
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", errors=errors)


def find_program(*names: str) -> str:
    for name in names:
        if path := shutil.which(name):
            return path

    raise ExternalToolError(f"{' or '.join(names)} not found on the PATH")


def run_command(
    *command: str | Path, env: dict[str, str] | None = None
) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(command, capture_output=True, text=True, env=env, check=False)
    if proc.returncode != 0:
        cmd = " ".join(map(str, command))
        raise ExternalToolError(
            f"'{cmd}' failed (exit code {proc.returncode}): {proc.stderr.strip()}"
        )

    return proc
