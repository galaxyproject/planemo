"""Module describing the planemo ``training_fill_data_library`` command."""

import click

from planemo import options
from planemo.cli import command_function
from planemo.training import Training


@click.command("training_fill_data_library")
@options.optional_tools_arg(multiple=True, allow_uris=True)
@options.training_fill_data_library_options()
@command_function
def cli(ctx, uris, **kwds):
    """Fill a tutorial's data library from Zenodo.

    If ``--zenodo_link`` is omitted, use the link in ``tutorial.md``.
    """
    kwds["no_dependency_resolution"] = True
    training = Training(kwds)
    training.fill_data_library(ctx)
