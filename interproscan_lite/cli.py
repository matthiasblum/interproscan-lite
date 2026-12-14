from pathlib import Path

import click

from . import __version__
from .download import download


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__)
def cli():
    """InterProScan-lite"""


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
    "--press/--no-press", default=True, show_default=True,
    help="Press HMM files (as hmmpress does), for faster searches. The text files are kept.",
)  # fmt: skip
def download_command(datadir: Path, interpro: str, quiet: bool, press: bool):
    download(datadir, interpro, quiet, press)


def main(args: list[str] | None = None) -> int:
    try:
        return cli.main(args, prog_name="interproscan-lite", standalone_mode=False) or 0
    except click.Abort:  # Ctrl-C
        click.echo("Interrupted", err=True)
        return 130
    except click.ClickException as exc:
        exc.show()
        return exc.exit_code
    except Exception as exc:
        click.echo(f"Error: {exc}", err=True)
        return 1
