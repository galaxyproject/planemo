"""Logic related to linting shed repositories."""

import os
import xml.etree.ElementTree as ET
from pathlib import PurePosixPath
from typing import TYPE_CHECKING

import yaml
from bioblend import ConnectionError
from galaxy.tool_util.lint import lint_tool_source_with
from galaxy.tool_util.linters.help import rst_invalid
from galaxy.tool_util.parser.interface import ToolSource
from galaxy.util import unicodify

from planemo.io import info
from planemo.lint import (
    handle_lint_complete,
    lint_urls,
    lint_xsd,
    LintFailed,
    setup_lint,
)
from planemo.shed import (
    CURRENT_CATEGORIES,
    REPO_TYPE_SUITE,
    REPO_TYPE_TOOL_DEP,
    REPO_TYPE_UNRESTRICTED,
    validate_repo_name,
    validate_repo_owner,
)
from planemo.shed2tap import base
from planemo.shed.interface import tool_shed_instance
from planemo.tool_lint import (
    build_tool_lint_args,
    handle_tool_load_error,
)
from planemo.tools import (
    parse_tool_version,
    yield_tool_sources,
)
from planemo.xml import XSDS_PATH

if TYPE_CHECKING:
    from planemo.cli import PlanemoCliContext
    from planemo.shed import RealizedRepository

TOOL_DEPENDENCIES_XSD = os.path.join(XSDS_PATH, "tool_dependencies.xsd")
REPO_DEPENDENCIES_XSD = os.path.join(XSDS_PATH, "repository_dependencies.xsd")


VALID_REPOSITORY_TYPES = [
    REPO_TYPE_UNRESTRICTED,
    REPO_TYPE_TOOL_DEP,
    REPO_TYPE_SUITE,
]

SHED_METADATA = [
    "description",
    "long_description",
    "remote_repository_url",
    "homepage_url",
    "categories",
]

# Top-level .shed.yml keys Planemo reads. ``maintainers`` is not read by
# Planemo but is a common convention in tools-iuc and galaxytools.
SHED_YAML_KEYS = {
    "name",
    "owner",
    "type",
    "include",
    "exclude",
    "ignore",
    "repositories",
    "auto_tool_repositories",
    "suite",
    "maintainers",
    *SHED_METADATA,
}

REPOSITORY_LINTER_NAMES = [
    "expansion",
    "expected_files",
    "tool_dependencies_xsd",
    "tool_dependencies_sha256sum",
    "tool_dependencies_actions",
    "repository_dependencies",
    "shed_yaml",
    "readme",
    "urls",
    "version_bumped",
    "shed_remote_repository_url",
    "shed_metadata",
    "tool_data_tables",
]


def lint_repository(ctx: "PlanemoCliContext", realized_repository: "RealizedRepository", **kwds):
    """Lint a realized shed repository.

    See :mod:`planemo.shed` for details on constructing a realized
    repository data structure.
    """
    path = realized_repository.real_path
    info("Linting repository %s" % path)
    lint_args = build_tool_lint_args(ctx, extra_linter_names=REPOSITORY_LINTER_NAMES, **kwds)
    lint_args, lint_ctx = setup_lint(ctx, lint_args=lint_args, **kwds)
    try:
        failed = _lint_repository(ctx, realized_repository, lint_ctx, lint_args, **kwds)
    except LintFailed:
        failed = True
    return handle_lint_complete(lint_ctx, lint_args, failed=failed)


def _lint_repository(ctx, realized_repository, lint_ctx, lint_args, **kwds):
    failed = False
    lint_ctx.lint(
        "lint_expansion",
        lint_expansion,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_expected_files",
        lint_expected_files,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_tool_dependencies_xsd",
        lint_tool_dependencies_xsd,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_tool_dependencies_sha256sum",
        lint_tool_dependencies_sha256sum,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_tool_dependencies_actions",
        lint_tool_dependencies_actions,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_repository_dependencies",
        lint_repository_dependencies,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_shed_yaml",
        lint_shed_yaml,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_readme",
        lint_readme,
        realized_repository,
    )
    lint_ctx.lint(
        "lint_tool_data_tables",
        lint_tool_data_tables,
        realized_repository,
    )
    if kwds["urls"]:
        lint_ctx.lint(
            "lint_urls",
            lint_tool_dependencies_urls,
            realized_repository,
        )
    if kwds["tools"]:
        tools_failed = lint_repository_tools(ctx, realized_repository, lint_ctx, lint_args)
        failed = failed or tools_failed
        if failed and kwds.get("fail_fast", False):
            raise LintFailed()

    lint_ctx.lint("lint_version_bumped", lint_shed_version, realized_repository)
    lint_ctx.lint("lint_shed_remote_repository_url", lint_shed_remote_repository_url, realized_repository)

    if kwds["ensure_metadata"]:
        lint_ctx.lint(
            "lint_shed_metadata",
            lint_shed_metadata,
            realized_repository,
        )
    return failed


def lint_repository_tools(ctx: "PlanemoCliContext", realized_repository: "RealizedRepository", lint_ctx, lint_args):
    path = realized_repository.path
    for tool_path, tool_source in yield_tool_sources(ctx, path, recursive=True):
        original_path = tool_path.replace(path, realized_repository.real_path)
        info("+Linting tool %s" % original_path)
        if handle_tool_load_error(tool_path, tool_source):
            return True
        lint_tool_source_with(lint_ctx, tool_source, extra_modules=lint_args["extra_modules"])


def lint_shed_version(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.path

    tsi = tool_shed_instance("https://toolshed.g2.bx.psu.edu/")

    for tool_path, tool_source in yield_tool_sources(ctx=None, path=path, recursive=True):
        if handle_tool_load_error(tool_path, tool_source):
            continue

        if not isinstance(tool_source, ToolSource):
            continue

        repo_owner = realized_repository.owner
        repo_name = realized_repository.name
        tool_id = tool_source.parse_id()
        tool_version = tool_source.parse_version()

        # check if there is already such a repo (otherwise get_ordered_installable_revisions will log an error for new repos)
        if len(tsi.repositories.get_repositories(repo_name, repo_owner)) == 0:
            continue

        try:
            installable_revisions = tsi.repositories.get_ordered_installable_revisions(repo_name, repo_owner)
        except ConnectionError:
            continue

        if len(installable_revisions) == 0:
            continue

        latest_installable_revision = installable_revisions[-1]
        repo_info, repo_metadata, _ = tsi.repositories.get_repository_revision_install_info(
            repo_name, repo_owner, latest_installable_revision
        )

        # no such tool in the TS -> fine to push any version
        if len(repo_metadata["valid_tools"]) == 0:
            continue

        # case 1 tool per repo
        if len(repo_metadata["valid_tools"]) == 1:
            assert repo_metadata["valid_tools"][0]["version"]
            ts_tool_version = repo_metadata["valid_tools"][0]["version"]
        # case n tools per repo
        else:
            tool = [_ for _ in repo_metadata["valid_tools"] if _["id"] == tool_id]
            assert len(tool) == 1
            assert tool[0]["version"]
            ts_tool_version = tool[0]["version"]

        if parse_tool_version(tool_version) <= parse_tool_version(ts_tool_version):
            lint_ctx.error(
                f"{tool_id}: version {tool_version} is less or equal than version of the latest installable revision {ts_tool_version}",
                "ShedVersion",
            )


def lint_shed_remote_repository_url(realized_repository: "RealizedRepository", lint_ctx):
    """
    Check if the remote_repository_url has a common suffix with the path to the repo.
    Rationale remote_repository_url is supposed to have
    the form https://gitserver/organisation/tree/main/path where the path in the suffix
    should be the same as the path to the repository
    """

    remote_repository_url = realized_repository.config.get("remote_repository_url", "").rstrip(" /")
    if not remote_repository_url:
        return

    # rstrip trailing space and slashes just in case they are given in only one of path/url
    path = PurePosixPath(realized_repository.real_path)
    path_parts = path.parts

    min_segments = min(2, len(path_parts))

    for i in range(len(path_parts) - min_segments + 1):
        suffix = "/".join(path_parts[i:])
        if remote_repository_url.endswith(suffix):
            # Found a match with at least min_segments
            return

    # If no match found, issue warning
    lint_ctx.warn(f"remote_repository_url may be incorrect: expected it to end with a significant part of '{path}'")


def lint_expansion(realized_repository: "RealizedRepository", lint_ctx):
    missing = realized_repository.missing
    if missing:
        msg = "Failed to expand inclusions %s" % missing
        lint_ctx.warn(msg)
    else:
        lint_ctx.info("Included files all found.")


def lint_shed_metadata(realized_repository: "RealizedRepository", lint_ctx):
    found_all = True
    for key in SHED_METADATA:
        if key not in realized_repository.config:
            found_all = False
            lint_ctx.warn("Missing shed metadata field [%s] for repository" % key)
        elif realized_repository.config[key] is None:
            found_all = False
            lint_ctx.warn("shed metadata field [%s] was given, but is empty" % key)
    if found_all:
        lint_ctx.info("Found all shed metadata fields required for automated repository creation and/or updates.")


def lint_readme(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    readme_rst = os.path.join(path, "README.rst")
    readme = os.path.join(path, "README")
    readme_txt = os.path.join(path, "README.txt")

    readme_found = ""
    for readme in [readme_rst, readme, readme_txt]:
        if os.path.exists(readme):
            readme_found = readme

    if not readme_found:
        # TODO: filter on TYPE and make this a warning if
        # unrestricted repository - need to update iuc standards
        # first though.
        readme_md = os.path.join(path, "README.md")
        if os.path.exists(readme_md):
            lint_ctx.info("Found README in Markdown format, which is not rendered by the Tool Shed, skipping")
        else:
            lint_ctx.info("No README found, skipping.")
        return

    if readme_found.endswith(".rst"):
        with open(readme_found) as fh:
            readme_text = fh.read()
        invalid_rst = rst_invalid(readme_text)
        if invalid_rst:
            template = "Invalid restructured text found in README [%s]."
            msg = template % invalid_rst
            lint_ctx.warn(msg)
            return
        lint_ctx.info("README found containing valid reStructuredText.")
    else:
        lint_ctx.info("README found containing plain text.")


def lint_tool_dependencies_urls(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    tool_dependencies = os.path.join(path, "tool_dependencies.xml")
    if not os.path.exists(tool_dependencies):
        lint_ctx.info("No tool_dependencies.xml, skipping.")
        return

    root = ET.parse(tool_dependencies).getroot()
    lint_urls(root, lint_ctx)


def lint_tool_dependencies_sha256sum(realized_repository: "RealizedRepository", lint_ctx):
    tool_dependencies = os.path.join(realized_repository.real_path, "tool_dependencies.xml")
    if not os.path.exists(tool_dependencies):
        lint_ctx.info("No tool_dependencies.xml, skipping.")
        return

    root = ET.parse(tool_dependencies).getroot()

    count = 0
    for action in root.findall(".//action"):
        assert action.tag == "action"
        if action.attrib.get("type", "") not in ["download_by_url", "download_file"]:
            continue
        url = (action.text or "").strip()
        checksum = action.attrib.get("sha256sum", "")
        if not checksum:
            lint_ctx.warn("Missing checksum for %s" % url)
        elif len(checksum) != 64 or not set("0123456789abcdef").issuperset(checksum.lower()):
            lint_ctx.error(f"Invalid checksum {checksum!r} for {url}")
        else:
            # TODO - See planned --verify option to check it matches
            # lint_ctx.info("SHA256 checkum listed for %s" % url)
            count += 1
    if count:
        lint_ctx.info("Found %i download action(s) with SHA256 checksums" % count)


def lint_tool_dependencies_xsd(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    tool_dependencies = os.path.join(path, "tool_dependencies.xml")
    if not os.path.exists(tool_dependencies):
        lint_ctx.info("No tool_dependencies.xml, skipping.")
        return
    lint_xsd(lint_ctx, TOOL_DEPENDENCIES_XSD, tool_dependencies)


def lint_tool_dependencies_actions(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    tool_dependencies = os.path.join(path, "tool_dependencies.xml")
    if not os.path.exists(tool_dependencies):
        lint_ctx.info("No tool_dependencies.xml, skipping.")
        return
    try:
        base.Dependencies(tool_dependencies)
        lint_ctx.info("Parsed tool dependencies.")
    except Exception as e:
        import sys
        import traceback

        exc_type, exc_value, exc_traceback = sys.exc_info()
        traceback.print_tb(exc_traceback, limit=1, file=sys.stdout)
        traceback.print_exc()
        template = "Problem parsing tool_dependenies.xml [%s]"
        msg = template % unicodify(e)
        lint_ctx.warn(msg)
        return


def lint_tool_data_tables(realized_repository: "RealizedRepository", lint_ctx):
    """Check that .loc files used by the repository's data tables are well formed.

    Galaxy splits each line of a .loc file at the table's separator (TAB by
    default). A line with fewer fields than the table's columns is skipped
    by Galaxy with only a log warning, and a line with more fields (often a
    double TAB used for alignment) loads with empty or shifted values. Both
    are reported as errors. Empty fields after all columns (a trailing TAB)
    are ignored by Galaxy and only give a warning.
    """
    if not realized_repository.first_in_directory:
        # All repositories built from one .shed.yml share these files, so
        # check them only once.
        return
    path = realized_repository.real_path
    repository_files = _data_table_files_by_name(path)
    # Like the Tool Shed (and planemo test, for the .test file in test-data/),
    # use table configs from anywhere in the repository.
    table_configs = repository_files.get(TOOL_DATA_TABLE_CONF_SAMPLE, []) + repository_files.get(
        TOOL_DATA_TABLE_CONF_TEST, []
    )
    if not table_configs:
        lint_ctx.info(f"No {TOOL_DATA_TABLE_CONF_SAMPLE} or .test file found, skipping.")
        return
    checked = set()
    for table_config in table_configs:
        config_name = os.path.relpath(table_config, path)
        try:
            root = ET.parse(table_config).getroot()
        except ET.ParseError as e:
            lint_ctx.error(f"Failed to parse {config_name} [{unicodify(e)}]")
            continue
        for table in root.iter("table"):
            if table.get("type", "tabular") != "tabular":
                continue
            name = table.get("name")
            num_columns = _data_table_num_columns(table)
            if num_columns is None:
                lint_ctx.warn(f"Data table '{name}' in {config_name} does not define any columns.")
                continue
            separator = table.get("separator", "\t")
            comment_char = table.get("comment_char", "#")
            for file_el in table.iter("file"):
                file_path = file_el.get("path")
                if not file_path:
                    continue
                loc_paths = _loc_file_candidates(path, table_config, file_path, repository_files)
                if not loc_paths:
                    lint_ctx.info(f"No .loc file for {file_path} (data table '{name}' in {config_name}) found.")
                for loc_path in loc_paths:
                    key = (loc_path, name)
                    if key in checked:
                        continue
                    checked.add(key)
                    _lint_loc_file(loc_path, path, name, num_columns, separator, comment_char, lint_ctx)


def _data_table_num_columns(table):
    # Counted like Galaxy's TabularToolDataTable.parse_column_spec, where an
    # empty name in <columns> still takes up a column.
    columns = table.find("columns")
    if columns is not None and columns.text and columns.text.strip():
        return len(columns.text.split(","))
    indexes = [int(c.get("index")) for c in table.findall("column") if (c.get("index") or "").isdigit()]
    if indexes:
        return max(indexes) + 1
    return None


TOOL_DATA_TABLE_CONF_SAMPLE = "tool_data_table_conf.xml.sample"
TOOL_DATA_TABLE_CONF_TEST = "tool_data_table_conf.xml.test"


def _data_table_files_by_name(repo_path):
    """Map each ``*.sample`` and ``tool_data_table_conf.xml.test`` file name in the repository to its paths.

    Galaxy installs ``.loc.sample`` files and ``tool_data_table_conf.xml.sample``
    from anywhere in a repository and matches them by file name, not only
    from ``tool-data/`` or the repository root.
    """
    found: dict[str, list[str]] = {}
    for root, dirs, files in os.walk(repo_path):
        dirs[:] = sorted(d for d in dirs if not d.startswith("."))
        for file_name in sorted(files):
            if file_name.endswith(".sample") or file_name == TOOL_DATA_TABLE_CONF_TEST:
                found.setdefault(file_name, []).append(os.path.join(root, file_name))
    return found


def _loc_file_candidates(repo_path, table_config, file_path, repository_files):
    """Return the .loc files in the repository that a data table <file path> refers to."""
    if "${__HERE__}" in file_path:
        # Galaxy expands ${__HERE__} to the directory of the table config.
        candidates = [file_path.replace("${__HERE__}", os.path.dirname(table_config))]
    else:
        # Paths like tool-data/foo.loc are relative to Galaxy's tool data
        # directory; the repository ships foo.loc.sample, usually in tool-data/.
        loc_name = os.path.basename(file_path)
        candidates = [os.path.join(repo_path, "tool-data", loc_name)] + repository_files.get(loc_name + ".sample", [])
    return [os.path.normpath(c) for c in candidates if os.path.isfile(c)]


def _lint_loc_file(loc_path, repo_path, table_name, num_columns, separator, comment_char, lint_ctx):
    rel_path = os.path.relpath(loc_path, repo_path)
    separator_name = "TAB" if separator == "\t" else repr(separator)
    valid = True
    with open(loc_path, errors="replace") as fh:
        for line_number, line in enumerate(fh, start=1):
            if line.lstrip().startswith(comment_char):
                continue
            line = line.rstrip("\n\r")
            if not line:
                continue
            fields = line.split(separator)
            if len(fields) == num_columns:
                continue
            valid = False
            message = (
                f"{rel_path} line {line_number} has {len(fields)} {separator_name}-separated field(s), "
                f"data table '{table_name}' has {num_columns} column(s)"
            )
            if len(fields) < num_columns:
                hint = ""
                wrong_separator = _guess_wrong_separator(line, separator, num_columns)
                if wrong_separator:
                    hint = f" (are fields separated by {wrong_separator} instead of {separator_name}s?)"
                lint_ctx.error(f"{message}; Galaxy will skip this line{hint}.")
            elif all(fields[:num_columns]) and not any(fields[num_columns:]):
                lint_ctx.warn(f"{message}; the extra fields at the end are empty (trailing {separator_name}?).")
            else:
                lint_ctx.error(
                    f"{message}; extra fields (e.g. repeated {separator_name}s) give empty or shifted values."
                )
    if valid:
        lint_ctx.info(f"{rel_path} matches the {num_columns} column(s) of data table '{table_name}'.")


WRONG_SEPARATORS = [
    ("\t", "TABs"),
    (",", "commas"),
    (";", "semicolons"),
    ("|", "pipes"),
    (None, "spaces"),  # any run of whitespace
]


def _guess_wrong_separator(line, separator, num_columns):
    """Name a separator that would split ``line`` into enough fields, if any.

    A line that already uses the table's separator is just missing a field,
    so no other separator is suggested for it.
    """
    if separator in line:
        return None
    for candidate, name in WRONG_SEPARATORS:
        if candidate != separator and len(line.split(candidate)) >= num_columns:
            return name
    return None


def lint_expected_files(realized_repository: "RealizedRepository", lint_ctx):
    if realized_repository.is_package:
        if not os.path.exists(realized_repository.tool_dependencies_path):
            lint_ctx.warn("Package repository does not contain a tool_dependencies.xml file.")

    if realized_repository.is_suite:
        if not os.path.exists(realized_repository.repo_dependencies_path):
            lint_ctx.warn("Suite repository does not contain a repository_dependencies.xml file.")


def lint_repository_dependencies(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    repo_dependencies = os.path.join(path, "repository_dependencies.xml")
    if not os.path.exists(repo_dependencies):
        lint_ctx.info("No repository_dependencies.xml, skipping.")
        return
    lint_xsd(lint_ctx, REPO_DEPENDENCIES_XSD, repo_dependencies)


def lint_shed_yaml(realized_repository: "RealizedRepository", lint_ctx):
    path = realized_repository.real_path
    shed_yaml = os.path.join(path, ".shed.yml")
    if not os.path.exists(shed_yaml):
        lint_ctx.info("No .shed.yml file found, skipping.")
        return
    try:
        with open(shed_yaml) as fh:
            raw_config = yaml.safe_load(fh)
    except Exception as e:
        lint_ctx.error("Failed to parse .shed.yml file [%s]" % unicodify(e))
        return
    lint_ctx.info(".shed.yml found and appears to be valid YAML.")
    if isinstance(raw_config, dict) and realized_repository.first_in_directory:
        _lint_raw_shed_yaml(lint_ctx, raw_config)
    _lint_shed_contents(lint_ctx, realized_repository)


def _lint_raw_shed_yaml(lint_ctx, raw_config):
    # Checked before expansion: realized_repository.config already has a name
    # filled in from the directory, so a missing one can only be seen here.
    # Same truthiness as _expand_raw_config: ``repositories:`` left empty or
    # ``auto_tool_repositories: false`` still means one repository named
    # after the directory.
    single_repository = not any(raw_config.get(key) for key in ("repositories", "auto_tool_repositories", "suite"))
    if single_repository and not raw_config.get("name"):
        lint_ctx.warn(
            ".shed.yml has no 'name'. Planemo uses the directory name, but other tools reading .shed.yml may not."
        )
    unknown_keys = sorted(str(key) for key in raw_config if key not in SHED_YAML_KEYS)
    if unknown_keys:
        lint_ctx.warn("Planemo ignores unknown keys in .shed.yml: %s." % ", ".join(unknown_keys))


def _lint_shed_contents(lint_ctx, realized_repository: "RealizedRepository"):
    config = realized_repository.config

    def _lint_if_present(key, func, *args, fatal=False):
        """Report ``func``'s complaint about ``config[key]``, if there is one.

        ``fatal`` marks metadata the tool shed itself refuses to accept. Those
        must be errors so that CI running ``--fail_level error`` -- the usual
        way to tolerate style warnings -- still catches them. Conventions stay
        warnings.
        """
        value = config.get(key, None)
        if value is not None:
            msg = func(value, *args)
            if msg:
                (lint_ctx.error if fatal else lint_ctx.warn)(msg)

    _lint_if_present("owner", validate_repo_owner, fatal=True)
    _lint_if_present("name", validate_repo_name, fatal=True)
    _lint_if_present("type", _validate_repo_type, fatal=True)
    _lint_if_present("type", _validate_repo_type_conventions, config["name"])
    _lint_if_present("categories", _validate_categories, fatal=True)
    _lint_if_present("categories", _validate_category_conventions, realized_repository)


def _validate_repo_type(repo_type):
    """Repository types the tool shed does not know about."""
    if repo_type not in VALID_REPOSITORY_TYPES:
        return "Invalid repository type specified [%s]" % repo_type


def _validate_repo_type_conventions(repo_type, name):
    is_dep = repo_type == REPO_TYPE_TOOL_DEP
    is_suite = repo_type == REPO_TYPE_SUITE
    if is_dep and not name.startswith("package_"):
        return "Tool dependency definition repositories should have names starting with package_"
    if is_suite and not name.startswith("suite_"):
        return "Repository suite definition repositories should have names starting with suite_"
    if name.startswith("package_") or name.startswith("suite_"):
        if repo_type == REPO_TYPE_UNRESTRICTED:
            return "Repository name indicated specialized repository type but repository is listed as unrestricted."


def _validate_categories(categories):
    """Categories the tool shed cannot resolve -- ``find_category_ids`` raises on these."""
    unknown_categories = [c for c in categories if c not in CURRENT_CATEGORIES]
    if unknown_categories:
        return "Categories [%s] unknown." % unknown_categories


def _validate_category_conventions(categories, realized_repository: "RealizedRepository"):
    if len(categories) == 0:
        return "Repository should specify one or more categories."
    if realized_repository.is_package and "Tool Dependency Packages" not in categories:
        return "Packages should be placed and should only be placed in the category 'Tool Dependency Packages'."


__all__ = ("lint_repository",)
