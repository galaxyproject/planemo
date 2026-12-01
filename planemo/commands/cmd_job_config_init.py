"""Module describing the planemo ``project_init`` command."""

import os
import sys

import click
from gxjobconfinit.generate import DevelopmentContext

from planemo import options
from planemo.cli import command_function
from planemo.galaxy.config import get_all_tool_path_from_kwds
from planemo.galaxy.job_conf import (
    tpv_config_files_requested,
    tpv_path_for,
    TPV_SUCCESS_MESSAGE,
    write_job_config,
)
from planemo.io import (
    info,
    launch_if_open_flagged,
    warn,
)
from planemo.runnable import for_paths
from planemo.tools import uris_to_paths

SUCCESS_MESSAGE = "Wrote configuration template to %s, please open with editor to customize if needed."


@click.command("job_config_init")
@options.optional_tools_arg(multiple=True, allow_uris=True)
@options.open_file_option()
@options.job_config_init_options()
@command_function
def cli(ctx, uris, **kwds):
    """Initialize an small Galaxy job config file for hosted workflow runs."""
    config_path = "job_conf.yml"
    paths_to_write = [config_path]
    if tpv_config_files_requested(kwds):
        paths_to_write.append(tpv_path_for(config_path))
    for path_to_write in paths_to_write:
        if os.path.exists(path_to_write):
            warn(f"File '{path_to_write}' already exists, exiting.")
            sys.exit(1)

    paths = uris_to_paths(ctx, uris)
    runnables = for_paths(paths)
    tool_paths = get_all_tool_path_from_kwds(runnables, **kwds)
    dev_context = DevelopmentContext(
        kwds.get("test_data", None),
        tool_paths,
    )
    written = write_job_config(config_path, kwds, dev_context)
    info(SUCCESS_MESSAGE % config_path)
    for tpv_config_path in written[1:]:
        info(TPV_SUCCESS_MESSAGE % tpv_config_path)
    launch_if_open_flagged(config_path, **kwds)
