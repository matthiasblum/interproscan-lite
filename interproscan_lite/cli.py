import logging
import os
from pathlib import Path

import click

from .apps import APPLICATIONS, Application, resolve_applications
from .download import download
from .errors import DataError, FastaError
from .output import FORMATS
from .pipeline import scan
from .versions import get_versions


def _applications(ctx, param, value: str | None):
    try:
        return resolve_applications(value)
    except ValueError as exc:
        raise click.BadParameter(str(exc)) from None


def _formats(ctx, param, value: str) -> list[str]:
    formats = set()
    for fmt in value.split(","):
        if fmt.strip():
            formats.add(fmt.strip().upper())

    unknown = [fmt.lower() for fmt in formats if fmt not in FORMATS]
    if unknown or not formats:
        raise click.BadParameter(f"{', '.join(unknown) or 'no format'}")

    return formats


def _output(ctx, param, text: str) -> Path:
    basename = Path(ctx.params["input"].name.removesuffix(".gz")).stem
    value = Path(text)  # without the trailing slash
    if text.endswith(("/", os.sep)) or value.is_dir():
        try:
            value.mkdir(parents=True, exist_ok=True)
        except OSError:  # no permission, or a file
            raise click.BadParameter(f"'{value}' cannot be created")

        if not os.access(value, os.W_OK):
            raise click.BadParameter(f"'{value}' is not writable")

        return value / basename
    elif value.is_file():
        parent = value.parent
        if not os.access(parent, os.W_OK):
            raise click.BadParameter(f"'{parent}' is not writable")

        return parent / basename
    else:
        try:
            value.parent.mkdir(parents=True, exist_ok=True)
        except PermissionError:
            raise click.BadParameter(f"'{value.parent}' cannot be created")

        return value


def _log(level: int):
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
def cli():
    """InterProScan-lite: find families, domains and sites in protein sequences"""


@cli.command("download")
@click.option(
    "-d",
    "--datadir",
    required=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="Data directory (created if needed).",
)
@click.option(
    "--interpro", default="latest", help="InterPro release.  [default: most recent one]"
)
@click.option(
    "-q",
    "--quiet",
    is_flag=True,
    help="Set quiet mode.",
)
@click.option(
    "--press/--no-press",
    default=True,
    show_default=True,
    help="Press HMM files (as hmmpress does), for faster searches. The text files are kept.",
)
def download_command(datadir: Path, interpro: str, quiet: bool, press: bool):
    """Download the data of InterPro and its member databases"""
    _log(logging.WARNING if quiet else logging.INFO)
    download(datadir, interpro, quiet, press)


@cli.command("scan")
@click.option(
    "-i",
    "--input",
    required=True,
    is_eager=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Protein sequences (FASTA, can be gzipped).",
)
@click.option(
    "-d",
    "--datadir",
    required=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="Data directory.",
)
@click.option(
    "-a",
    "--applications",
    callback=_applications,
    help=f"Comma-separated applications: {', '.join(APPLICATIONS)}. [default: all]",
)
@click.option(
    "-f",
    "--formats",
    callback=_formats,
    default=",".join(FORMATS).lower(),
    show_default=True,
    help="Comma-separated output formats.",
)
@click.option(
    "--interpro",
    default="latest",
    help="InterPro release.  [default: most recent one in the data directory]",
)
@click.option(
    "-c",
    "--cpus",
    default=0,
    type=click.IntRange(min=0),
    help="Number of threads.  [default: all available CPUs]",
)
@click.option(
    "-o",
    "--output",
    callback=_output,
    default=".",
    show_default=True,
    # str: Path would remove the trailing slash
    type=click.Path(file_okay=True, dir_okay=True, path_type=str),
    help="Output directory (if it exists or ends with /), or prefix.",
)
@click.option("-q", "--quiet", is_flag=True, help="Set quiet mode.")
def scan_command(
    input: Path,
    datadir: Path,
    applications: list[type[Application]],
    formats: list[str],
    output: Path,
    interpro: str,
    cpus: int,
    quiet: bool,
):
    """Scan protein sequences against InterPro member databases"""
    _log(logging.WARNING if quiet else logging.INFO)
    scan(input, datadir, applications, formats, output, interpro, cpus, quiet)


@cli.command("version")
@click.option(
    "--full",
    is_flag=True,
    help="Also print the versions of the packages used by applications.",
)
def version_command(full: bool):
    """Print the version of InterProScan-lite"""
    versions = get_versions(full)
    width = max(map(len, versions))
    for name, version in versions.items():
        click.echo(f"{name:<{width}}  {version}")


def main(args: list[str] | None = None) -> int:
    try:
        return cli.main(args, prog_name="interproscan-lite", standalone_mode=False) or 0
    except click.Abort:  # Ctrl-C
        click.echo("Interrupted", err=True)
        return 130
    except click.ClickException as exc:
        exc.show()
        return exc.exit_code
    except (DataError, FastaError) as exc:
        click.echo(f"Error: {exc}", err=True)
        return 1
