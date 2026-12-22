import re
from importlib.metadata import version

from . import __version__
from .utils import find_program, run_command


PACKAGES = ("fingerprintscan", "idrpred", "pyhmmer", "treegrafter")

# Program -> option to print its version, text before the version
PROGRAMS = {
    "hmmpfam2": ("-h", "HMMER "),
    "pfsearchV3": ("-h", "Version "),
    "rpsblast": ("-version", "rpsblast: "),
    "rpsbproc": ("-version", "rpsbproc: "),
}


def get_versions(full: bool = False) -> dict[str, str]:
    """Version of InterProScan-lite and, if `full`, of the Python packages and programs used by applications"""
    own = {"interproscan-lite": __version__}
    if not full:
        return own

    versions = {name: version(name) for name in PACKAGES}
    for name, (option, prefix) in PROGRAMS.items():
        versions[name] = _program_version(name, option, prefix)

    return own | dict(sorted(versions.items()))


def _program_version(name: str, option: str, prefix: str) -> str:
    try:
        program = find_program(name)
    except RuntimeError:
        return "not found"

    try:
        output = run_command(program, option).stdout
    except (OSError, RuntimeError):
        return "unknown"

    found = re.search(re.escape(prefix) + r"(\d+(?:\.\d+)+)", output)
    return found[1] if found else "unknown"
