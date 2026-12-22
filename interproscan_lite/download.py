import argparse
import hashlib
import json
import logging
import os
import re
import shutil
import ssl
import tarfile
import tempfile
import threading
import time
from collections.abc import Callable, Iterator
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException, HTTPMessage
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen

from pyhmmer.hmmer import hmmpress
from pyhmmer.plan7 import HMM, HMMFile
from tqdm import tqdm
from tqdm.contrib.logging import logging_redirect_tqdm
from tqdm.utils import CallbackIOWrapper
from treegrafter import paint

from .apps import APPLICATIONS, Application, panther
from .datadir import DataDir, version_key, INTERPRO_FILES
from .errors import DataError


logger = logging.getLogger(__name__)
# Servers with the same files, in DIRECTORY. The first one is used by default:
# set the environment variable IPRSCNLT_DOWNLOAD_SERVER to use another one
# (python -m interproscan_lite.download compares their speeds)
SERVERS = {
    "globus": "https://g-a8b222.dd271.03c0.data.globus.org",
    "https": "https://ftp.ebi.ac.uk",
    "http": "http://ftp.ebi.ac.uk",
}
DIRECTORY = "pub/software/unix/iprscan/6/6.0"
# Always from PANTHER's own server, whatever IPRSCNLT_DOWNLOAD_SERVER is.
# Not downloaded if the environment variable IPRSCNLT_DOWNLOAD_PAINT is 0:
# the PAINT annotations of the PANTHER archive are used instead
PAINT_URL = "https://data.pantherdb.org/ftp/downloads/paint"
ATTEMPTS = 10
CONNECTIONS = 8
PART_SIZE = 4_000_000


def download(
    root: Path,
    interpro: str = "latest",
    quiet: bool = False,
    press: bool = True,
    applications: list[type[Application]] | None = None,
):
    """Download InterPro and the data of applications (default: all)"""
    if applications is None:
        applications = list(APPLICATIONS.values())

    # Nothing to download for applications without data files
    applications = [app for app in applications if app.data_files]

    versions = _get_interpro_versions()
    if interpro == "latest":
        interpro = versions[-1]
    elif interpro not in versions:
        raise DataError(
            f"InterPro {interpro} is not available (choose from: {', '.join(versions)})"
        )

    if not all(
        (root / "interpro" / interpro / name).is_file() for name in INTERPRO_FILES
    ):
        _install(root, [("interpro", interpro)], quiet, press=False)

    data = DataDir.open(root, interpro)
    for app in applications:
        app.prepare(data.app_dir(app))
    missing = [
        (app.directory, data.member_version(app))
        for app in applications
        if data.missing_files(app)
    ]
    if missing:
        # some applications share an archive
        _install(root, list(dict.fromkeys(missing)), quiet, press)

    for app in applications:
        files = data.app_files(app)  # check that nothing is missing
        if press and "hmm" in files:
            _press(files["hmm"])  # also the HMM files of earlier downloads

    if panther.PANTHER in applications:
        if os.environ.get("IPRSCNLT_DOWNLOAD_PAINT") == "0":
            logger.info("PAINT: not downloaded (IPRSCNLT_DOWNLOAD_PAINT=0)")
        else:
            _download_paint(data.app_dir(panther.PANTHER))

    logger.info("InterPro %s: ready", interpro)


def _url(path: str) -> str:
    """URL of a file on the server chosen with IPRSCNLT_DOWNLOAD_SERVER"""
    mode = os.environ.get("IPRSCNLT_DOWNLOAD_SERVER") or next(iter(SERVERS))
    if mode not in SERVERS:
        raise DataError(
            f"IPRSCNLT_DOWNLOAD_SERVER: '{mode}' is not one of {', '.join(SERVERS)}"
        )

    return f"{SERVERS[mode]}/{DIRECTORY}/{path}"


def _get_interpro_versions() -> list[str]:
    _, data = _request(_url("versions.json"))
    _versions = json.loads(data)["interpro"]
    return sorted([str(v) for v in _versions], key=version_key)


def _request(url: str, **options) -> tuple[HTTPMessage, bytes]:
    for attempt in range(ATTEMPTS):
        time.sleep(attempt)
        try:
            with urlopen(Request(url, **options), timeout=60) as response:
                # Without this check, a server that ignores Range would send the whole file for each part
                if "Range" in options.get("headers", {}) and response.status != 206:
                    raise DataError(
                        f"{url}: the server does not support partial downloads (HTTP {response.status})"
                    )
                return response.headers, response.read()
        except (
            URLError,
            HTTPException,
            ConnectionError,
            TimeoutError,
            ssl.SSLError,
        ) as exc:
            error = exc
            code = getattr(exc, "code", None)
            if code is not None and 400 <= code < 500 and code not in (408, 429):
                # retrying would not help
                break

    raise DataError(f"could not download {url}: {error}")


def _install(
    root: Path,
    databases: list[tuple[str, str]],
    quiet: bool,
    press: bool,
):
    root.mkdir(parents=True, exist_ok=True)
    paths = [f"{name}/{name}-{version}.tar.gz" for name, version in databases]
    sizes = []
    for path in paths:
        headers, _ = _request(_url(path), method="HEAD")
        sizes.append(int(headers["Content-Length"]))

    logger.info(
        "Downloading %d archive(s) (%s)",
        len(paths),
        tqdm.format_sizeof(sum(sizes), "B"),
    )
    options = {
        "total": sum(sizes),
        "unit": "B",
        "unit_scale": True,
        "leave": False,
        "disable": quiet,
    }
    stopped = threading.Event()
    with (
        tempfile.TemporaryDirectory(prefix=".download-", dir=root) as tmp,
        logging_redirect_tqdm(),
        tqdm(desc="Downloading", position=0, **options) as downloaded,
        tqdm(desc="Extracting ", position=1, **options) as extracted,
        ThreadPoolExecutor(max_workers=1) as extractor,
    ):

        def extract(name: str, version: str, archive: Path):
            def update(size: int):
                if stopped.is_set():
                    raise InterruptedError
                extracted.update(size)

            extracted.set_postfix_str(f"{name} {version}")
            _extract(archive, name, version, root, update)
            for app in APPLICATIONS.values():
                if app.directory == name:
                    app.prepare(root / name / version)
                    if press and "hmm" in app.data_files:
                        extracted.set_postfix_str(f"{name} {version}, pressing HMMs")
                        _press(root / name / version / app.data_files["hmm"], update)

            logger.info("%s %s: done", name, version)

        try:
            futures = []
            for (name, version), path, size in zip(
                databases, paths, sizes, strict=True
            ):
                downloaded.set_postfix_str(f"{name} {version}")
                archive = Path(tmp, f"{name}.tar.gz")
                _download(_url(path), size, archive, downloaded)
                futures.append(extractor.submit(extract, name, version, archive))
            for future in futures:
                future.result()
        except KeyboardInterrupt:
            stopped.set()  # do not wait for the end of the extraction
            raise


def _extract(
    archive: Path, name: str, version: str, root: Path, update: Callable[[int], object]
):
    """
    Extract an archive to ``<root>/<name>/<version>``, then delete it.
    Files are moved to their final directory at the end, so that it is never incomplete.
    """
    with (
        archive.open("rb") as fh,
        tarfile.open(fileobj=CallbackIOWrapper(update, fh, "read"), mode="r:gz") as tar,
    ):
        tar.extractall(archive.parent, members=_used_members(tar, name), filter="data")

    archive.unlink()
    source = archive.parent / name / version
    target = root / name / version

    if target.exists():
        shutil.copytree(source, target, copy_function=os.replace, dirs_exist_ok=True)
    else:
        target.parent.mkdir(exist_ok=True)
        source.rename(target)


def _used_members(tar: tarfile.TarFile, name: str) -> Iterator[tarfile.TarInfo]:
    """Skip the subdirectories that no application uses."""
    used = []
    for app in APPLICATIONS.values():
        if app.directory == name:
            for path in app.data_files.values():
                used.append(Path(path).parts[0])

    for member in tar:
        path = Path(member.name).parts[2:]  # without <name>/<version>
        if path and (path[0] in used or (len(path) == 1 and member.isfile())):
            yield member


def _download(url: str, size: int, output: Path, progress: tqdm):
    """Download a file in parts, with several connections, and check it."""
    _, data = _request(f"{url}.md5")
    md5 = data.split()[0].decode()
    output.touch()

    def fetch_part(start: int) -> int:
        end = min(start + PART_SIZE, size) - 1  # never go past the end of the file
        _, data = _request(url, headers={"Range": f"bytes={start}-{end}"})

        with output.open("r+b") as fh:
            fh.seek(start)
            return fh.write(data)

    with ThreadPoolExecutor(max_workers=CONNECTIONS) as pool:
        for written in pool.map(fetch_part, range(0, size, PART_SIZE)):
            progress.update(written)

    with output.open("rb") as fh:
        if hashlib.file_digest(fh, "md5").hexdigest() != md5:
            raise DataError(f"{url}: wrong MD5 checksum, try again")


def _download_paint(directory: Path):
    """Download the most recent PAINT release for a version of PANTHER, unless it was downloaded earlier"""
    base_url = f"{PAINT_URL}/{directory.name}"
    name = "PAINT_TreeGrafter_Annotations_TOTAL.txt.gz"
    paint_dir = directory / panther.PANTHER.data_files["paint"]

    data = _request(f"{base_url}/")[1].decode()
    releases = set(re.findall(r'href="(\d{4}-\d\d-\d\d)/"', data))
    for release in sorted(releases, reverse=True):
        output = paint_dir / panther.PAINT_FILE.format(release)
        if output.exists():
            return

        url = f"{base_url}/{release}/"
        data = _request(url)[1].decode()
        if f'href="{name}"' in data:
            break
    else:
        logger.warning("no PAINT release with annotations in %s", base_url)
        return

    logger.info("downloading PAINT release %s", release)
    url = f"{base_url}/{release}/{name}"
    _, data = _request(url)
    tmp = paint_dir / f".{name}"
    tmp.write_bytes(data)
    # There is no checksum: check that it can be read
    paint.read(tmp)
    tmp.rename(output)


def _press(hmm: Path, update: Callable[[int], object] = lambda size: None):
    """Press an HMM file."""
    # TODO: evaluate writing only the binary HMMs (.h3m), the only file that we read.
    # It would need another name: HMMER cannot open X if X.h3m exists without the others
    suffixes = (".h3f", ".h3i", ".h3p", ".h3m")
    if all(Path(f"{hmm}{suffix}").exists() for suffix in suffixes):
        return

    logger.info("Pressing %s", hmm)
    Path(f"{hmm}.h3m").unlink(missing_ok=True)
    tmp = Path(f"{hmm}.tmp")

    def models() -> Iterator[HMM]:
        with HMMFile(hmm) as fh:
            for model in fh:
                update(0)  # stops if the download is interrupted
                yield model

    try:
        hmmpress(models(), tmp)
        for suffix in suffixes:
            Path(f"{tmp}{suffix}").rename(f"{hmm}{suffix}")
    finally:
        for suffix in suffixes:
            Path(f"{tmp}{suffix}").unlink(missing_ok=True)


def speedtest(interpro: str = "111.0", seconds: float = 10.0):
    """Print the download speed of each server: python -m interproscan_lite.download
    Reads the archive of an InterPro release (or "latest") without saving it,
    for at most `seconds` per server, with one connection.
    """
    if interpro == "latest":
        interpro = _get_interpro_versions()[-1]

    path = f"interpro/interpro-{interpro}.tar.gz"
    for mode, server in SERVERS.items():
        print(f"{mode:8}{server:45}", end="", flush=True)
        size = 0
        start = time.perf_counter()
        try:
            with urlopen(f"{server}/{DIRECTORY}/{path}", timeout=30) as response:
                connected = time.perf_counter() - start
                while chunk := response.read(65536):
                    size += len(chunk)
                    if time.perf_counter() - start >= seconds:
                        break
        except (OSError, HTTPException) as exc:  # OSError: also URLError, timeouts
            print(f"failed: {exc}")
            continue

        elapsed = time.perf_counter() - start
        print(
            f"{size / elapsed / 1e6:6.1f} MB/s ({size / 1e6:.1f} MB in {elapsed:.1f} s, "
            f"connected after {connected:.1f} s)"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compare the speed of the servers")
    parser.add_argument(
        "--interpro",
        default="111.0",
        help="InterPro release, or latest [default: %(default)s]",
    )
    speedtest(parser.parse_args().interpro)
