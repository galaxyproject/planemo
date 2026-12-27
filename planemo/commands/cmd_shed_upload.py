"""Module describing the planemo ``shed_upload`` command."""

import sys

import click

from planemo import (
    options,
    shed,
)
from planemo.cli import command_function

tar_path = click.Path(
    exists=True,
    file_okay=True,
    dir_okay=False,
    resolve_path=True,
)


@click.command("shed_upload")
@options.shed_publish_options(require_target=False)
@options.fail_fast_option()
@options.shed_upload_options()
@click.option(
    "--tar_only",
    is_flag=True,
    help="Produce tar file for upload without contacting a tool shed (no shed target required).",
)
@click.option(
    "--tar",
    help="Specify a pre-existing tar file instead of automatically building one as part of this command.",
    type=tar_path,
    default=None,
)
@command_function
def cli(ctx, paths, **kwds):
    """Low-level command to upload tarballs.

    Generally, ``shed_update`` should be used instead since it also updates
    both tool shed contents (via tar ball generation and upload) as well as
    metadata (to handle metadata changes in ``.shed.yml`` files).

    When using ``--tar_only``, a Tool Shed target is optional. Owners are
    resolved from local options or configuration rather than querying the shed.

    \b
        % planemo shed_upload --tar_only  ~/
        % tar -tzf shed_upload.tar.gz
        test-data/blastdb.loc
        ...
        tools/ncbi_blast_plus/tool_dependencies.xml
        % tar -tzf shed_upload.tar.gz | wc -l
        117

    """

    # Validate after Click resolves --tar_only and the target from CLI/config.
    if not kwds["tar_only"]:
        options.validate_shed_target_callback(click.get_current_context(), None, kwds["shed_target"])

    def upload(realized_repository):
        return shed.upload_repository(ctx, realized_repository, **kwds)

    exit_code = shed.for_each_repository(ctx, upload, paths, **kwds)
    sys.exit(exit_code)
