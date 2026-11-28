"""Autoupdate older conda dependencies in the requirements section."""

from __future__ import annotations

import collections
import itertools
import re
import xml.etree.ElementTree as ET
from collections import Counter
from typing import (
    Any,
    DefaultDict,
    TYPE_CHECKING,
)
from xml.etree.ElementTree import (
    Element,
    ElementTree,
)
from xml.parsers import expat
from xml.sax.saxutils import escape

import requests
import yaml
from bioblend.toolshed import ToolShedInstance
from galaxy.tool_util.deps import conda_util
from galaxy.tool_util.version import parse_version
from packaging.version import Version

import planemo.conda
from planemo.galaxy.workflows import (
    export_workflow_dict,
    get_tool_ids_for_workflow,
    get_toolshed_url_for_tool_id,
    iter_workflow_steps,
)
from planemo.io import (
    error,
    info,
)
from planemo.tools import parse_tool_version
from planemo.workflow_lint import find_repos_from_tool_id

if TYPE_CHECKING:
    from planemo.cli import PlanemoCliContext
    from planemo.galaxy.config import LocalGalaxyConfig
    from planemo.runnable import Runnable


def bump_version(version_str: str) -> str:
    version = Version(version_str)

    # Extract base version and pre-release parts
    base_version = list(version.release)
    pre = version.pre
    post = version.post
    dev = version.dev

    if pre:
        # Increment the pre-release number (e.g., beta1 -> beta2)
        new_pre = (pre[0], pre[1] + 1)
        return f"{'.'.join(map(str, base_version))}{new_pre[0]}{new_pre[1]}"
    elif post:
        return f"{version.base_version}.post{post + 1}"
    elif dev:
        return f"{version.base_version}.dev{dev + 1}"
    else:
        # Find the most minor specified version part and increment it
        base_version[-1] += 1
        return ".".join(map(str, base_version))


def find_macros(xml_tree: "ElementTree[Element[str]]") -> list[Any]:
    """
    Get macros from the XML tree
    """
    macros = []
    for macro_import in xml_tree.iter("import"):
        macros.append(macro_import.text)
    return macros


def get_requirements(
    xml_tree: "ElementTree[Element[str]]",
) -> tuple[dict[str, list[Element[str]]], str | None]:
    """Group all requirement elements by package name."""
    requirements: DefaultDict[str, list[Element[str]]] = collections.defaultdict(list)
    main_req = None
    for requirement in xml_tree.iter("requirement"):
        if requirement.get("version") == "@TOOL_VERSION@":
            main_req = requirement.text
        else:
            assert requirement.text
            requirements[requirement.text].append(requirement)
    return dict(requirements), main_req


def get_tokens(xml_tree: "ElementTree[Element[str]]") -> dict[str, Element[str]]:
    return {token.attrib["name"]: token for token in xml_tree.iter("token")}


def check_conda(package_name: str, ctx: "PlanemoCliContext", **kwds) -> str:
    """
    Get the most up-to-date conda version for a package.
    """
    conda_context = planemo.conda.build_conda_context(ctx, **kwds)
    if not conda_context.is_conda_installed():
        # check directly via Anaconda API
        r = requests.get("https://api.anaconda.org/search", params={"name": package_name})
        search_results = itertools.chain.from_iterable(
            n["versions"] for n in r.json() if n["name"] == package_name and n["owner"] in kwds["conda_ensure_channels"]
        )
        return sorted(search_results, key=parse_version, reverse=True)[0]

    target = conda_util.CondaTarget(package_name)
    best_search_results = conda_util.best_search_result(target, conda_context=conda_context)
    if best_search_results[0] is None:
        raise Exception(f"No conda package found for {package_name}")
    return best_search_results[0]["version"]


def update_xml(
    tool_path: str,
    xml_tree: "ElementTree[Element[str]]",
    updates: dict[Element[str], str],
    wrapper_version_token: int | str | None,
    is_macro: bool = False,
) -> None:
    """Edit version values in place without reserializing the surrounding XML."""
    if wrapper_version_token == 0 and not is_macro:
        updates[xml_tree.getroot()] = "@TOOL_VERSION@+galaxy0"
    if not updates:
        return

    with open(tool_path, "rb") as source_file:
        source = source_file.read()

    # Expat reports byte offsets, and emits start events in ElementTree iteration order.
    parser = expat.ParserCreate()
    elements = iter(xml_tree.iter())
    edits: list[tuple[int, int, bytes]] = []
    token_value: tuple[int, bytes] | None = None
    attribute = re.compile(rb"""\s+([^\s=/>]+)\s*=\s*(["'])(.*?)\2""", re.DOTALL)

    def start(name, _attrs):
        nonlocal token_value
        element = next(elements)
        if element not in updates:
            return
        value = escape(updates[element], {'"': "&quot;", "'": "&apos;"}).encode("utf-8")
        opening = b"<" + name.encode("utf-8")
        pos = parser.CurrentByteIndex
        if element.tag != name or not source.startswith(opening, pos):
            raise ValueError(f"Cannot locate the {name} tag to update in {tool_path}")
        pos += len(opening)
        while match := attribute.match(source, pos):
            if name != "token" and match[1] == b"version":
                edits.append((*match.span(3), value))
                return
            pos = match.end()
        if name == "token":
            end = source.index(b">", pos)
            if source[end - 1 : end] == b"/":
                edits.append((end - 1, end + 1, b">" + value + b"</token>"))
            else:
                token_value = (end + 1, value)

    def end(name):
        nonlocal token_value
        if name == "token" and token_value is not None:
            start_pos, value = token_value
            edits.append((start_pos, parser.CurrentByteIndex, value))
            token_value = None

    parser.StartElementHandler = start
    parser.EndElementHandler = end
    parser.Parse(source, True)
    if edits:
        with open(tool_path, "wb") as handle:
            pos = 0
            for begin, end_pos, value in edits:
                handle.write(source[pos:begin])
                handle.write(value)
                pos = end_pos
            handle.write(source[pos:])


def create_requirement_dict(
    xml_files: dict[str, "ElementTree[Element[str]]"], skip_reqs: list[str]
) -> tuple[dict[str, dict[str, list[Element[str]]]], tuple[str, str] | None]:
    """
    Create dict with requirements and find main requirement
    """
    requirements = {}
    main_req = None
    for k, v in xml_files.items():
        file_reqs, file_main_req = get_requirements(v)
        requirements[k] = {k: v for k, v in file_reqs.items() if k not in skip_reqs}
        if file_main_req:
            if main_req:
                error("Multiple requirements use the token @TOOL_VERSION@!")
            main_req = (file_main_req, k)
    if not main_req:
        error("No requirement uses the token @TOOL_VERSION@!")
    return requirements, main_req


def create_token_dict(
    ctx: "PlanemoCliContext", xml_files: dict[str, "ElementTree[Element[str]]"], main_req: tuple[str, str], **kwds
) -> tuple[dict[str, dict[str, Element[str]]], DefaultDict[str, dict[Element[str], str]], str | None, str | None]:
    """
    Create dict with relevant tokens and check conda requirements for main
    """
    tokens: dict[str, dict[str, Element[str]]] = {}
    current_main_req, updated_main_req = None, None
    xml_to_update: DefaultDict[str, dict[Element[str], str]] = collections.defaultdict(dict)
    for k, v in xml_files.items():
        tokens[k] = get_tokens(v)
        # check if it is @TOOL_VERSION@ and if so do check_conda
        if "@TOOL_VERSION@" in tokens[k]:
            token = tokens[k]["@TOOL_VERSION@"]
            current_main_req = token.text
            updated_main_req = check_conda(main_req[0], ctx, **kwds)
            if current_main_req:
                xml_to_update[k][token] = updated_main_req

    return tokens, xml_to_update, current_main_req, updated_main_req


def perform_required_update(
    ctx: "PlanemoCliContext",
    xml_files: dict[str, "ElementTree[Element[str]]"],
    tool_path: str,
    requirements: dict[str, dict[str, list[Element[str]]]],
    tokens: dict[str, dict[str, Element[str]]],
    xml_to_update: DefaultDict[str, dict[Element[str], str]],
    wrapper_version_token: int | str | None,
    **kwds,
) -> set[str]:
    """
    Carry out the update, if requirements are out-of-date
    """
    # check all requirements
    for filename, file_requirements in requirements.items():
        for name, occurrences in file_requirements.items():
            version = check_conda(name, ctx, **kwds)
            for requirement in occurrences:
                if requirement.get("version") != version:
                    xml_to_update[filename][requirement] = version

    # check all tokens, if wrapper_version_token exists
    if wrapper_version_token:
        for filename, file_tokens in tokens.items():
            if isinstance(wrapper_version_token, str) and wrapper_version_token in file_tokens:
                xml_to_update[filename][file_tokens[wrapper_version_token]] = "0"

    # finally, update each file separately
    for k, et in xml_files.items():
        update_xml(k, et, xml_to_update[k], wrapper_version_token, is_macro=(k != tool_path))
    info(f"Tool {tool_path} successfully updated.")
    return set(xml_files)


def autoupdate_tool(ctx: "PlanemoCliContext", tool_path: str, modified_files: set[Any], **kwds) -> set[str] | None:
    """
    Autoupdate an XML file
    """
    modified_files = modified_files or set()
    # create a dict of all files that need editing - wrapper plus macros
    xml_files = {tool_path: ET.parse(tool_path)}

    # get name of token which defines the wrapper version; if just an integer, None
    version_str = xml_files[tool_path].getroot().attrib.get("version")
    if version_str:
        versions = version_str.split("+galaxy")
        if versions[0] != "@TOOL_VERSION@":
            error("Tool version does not contain @TOOL_VERSION@ as required by autoupdate.")
            return None
        elif len(versions) == 1:
            wrapper_version_token = None
        else:
            if versions[1][0] == versions[1][-1] == "@":
                wrapper_version_token = versions[1]
            else:
                wrapper_version_token = "0"  # assume an int, reset to 0
    else:
        wrapper_version_token = None

    # add macros to xml_files
    macro_paths = xml_files[tool_path]
    if macro_paths:
        for macro in find_macros(macro_paths):
            macro_path = "/".join(tool_path.split("/")[:-1] + [macro])
            xml_files[macro_path] = ET.parse(macro_path)

    requirements, main_req = create_requirement_dict(xml_files, kwds.get("skip_requirements", "").split(","))
    if main_req is None:
        return None
    tokens, xml_to_update, current_main_req, updated_main_req = create_token_dict(ctx, xml_files, main_req, **kwds)

    if current_main_req == updated_main_req and not (modified_files & set(xml_files)):
        info(f"No updates required or made to {tool_path}.")
        return None  # end here if no update needed

    if kwds.get("dry_run"):
        error(
            f"Update required to {tool_path}! Tool main requirement has version {current_main_req}, newest conda version is {updated_main_req}"
        )
        return None

    else:
        info(f"Updating {tool_path.split('/')[-1]} from version {current_main_req} to {updated_main_req}")
        return perform_required_update(
            ctx, xml_files, tool_path, requirements, tokens, xml_to_update, wrapper_version_token, **kwds
        )


def _update_wf(config: "LocalGalaxyConfig", workflow_id: str, instance: bool = False) -> None:
    """
    Recursively update a workflow, including subworkflows
    """
    wf = config.user_gi.make_get_request(
        f"{config.user_gi.url}/workflows/{workflow_id}", params={"instance": instance}
    ).json()
    source_metadata = wf.get("source_metadata") or {}
    if instance and ("url" in source_metadata or "trs_url" in source_metadata):
        # linked subworkflow (URL / TRS reference), a pinned version that is updated where it is published
        return
    for step in wf.get("steps", {}).values():
        if step["type"] == "subworkflow":
            # update subworkflows before the main workflow
            _update_wf(config, step["workflow_id"], instance=True)
    config.user_gi.workflows.refactor_workflow(wf["id"], actions=[{"action_type": "upgrade_all_steps"}])


def get_newest_tool_id(tool_ids: list[str]) -> str:
    return sorted(
        tool_ids,
        key=lambda n: parse_tool_version(n.split("/")[-1]),
    )[-1]


def base_tool_id(tool_id: str) -> str:
    return tool_id.rsplit("/", 1)[0]


def latest_installable_revision(repos: dict[str, Any]) -> dict[str, Any] | None:
    revisions = [
        repo
        for repo in repos.values()
        if isinstance(repo, dict) and repo.get("downloadable", True) and not repo.get("malicious")
    ]
    if not revisions:
        return None
    return max(revisions, key=lambda repo: int(repo["numeric_revision"]))


def find_updated_tool_id(tool_id: str, repos: dict[str, Any]) -> str | None:
    """Return the newer tool id the autoupdate would upgrade tool_id to, if any."""
    # The autoupdate installs the most recent installable revision and Galaxy then upgrades each
    # step to the newest version it has, so only the tool in that revision is a candidate. An
    # older revision can carry a version that sorts higher (2.2.8.3 > 2.2.8+galaxy1).
    latest_revision = latest_installable_revision(repos)
    if latest_revision is None:
        return None
    base_id = base_tool_id(tool_id)
    matching_tool_ids = [tool_id]
    for tool in latest_revision.get("tools") or []:
        if tool["guid"].startswith(base_id + "/"):
            matching_tool_ids.append(tool["guid"])
            # there can only be one matching tool id in a repo
            break
    updated_tool_id = get_newest_tool_id(matching_tool_ids)
    return updated_tool_id if updated_tool_id != tool_id else None


def outdated_tools(  # noqa: C901
    ctx: "PlanemoCliContext", wf_dict: dict[str, Any], tools_to_skip: list[str]
) -> dict[str, dict[str, str]]:
    """
    tools_to_skip should be a list of base tool ids.
    """

    def check_tool_step(tool_id: str) -> dict[str, dict[str, str]]:
        """
        Return a dict with current and newest tool version, in case they don't match.
        """
        tool_shed_url = get_toolshed_url_for_tool_id(tool_id)
        if not tool_shed_url:
            return {}
        ts = ToolShedInstance(tool_shed_url)
        warning_msg, repos = find_repos_from_tool_id(tool_id, ts)
        if warning_msg != "":
            ctx.log(warning_msg)
        if len(repos) == 0:
            return repos
        updated_tool_id = find_updated_tool_id(tool_id, repos)
        if updated_tool_id:
            return {base_tool_id(tool_id): {"current": tool_id, "updated": updated_tool_id}}
        else:
            return {}

    def outdated_tools_rec(wf_dict: dict[str, Any]) -> None:
        tool_ids = get_tool_ids_for_workflow(wf_dict)
        for tool_id in tool_ids:
            base_id = base_tool_id(tool_id)
            if base_id not in checked_tools:
                outdated_tool_dict.update(check_tool_step(tool_id))
                checked_tools.append(base_id)

    outdated_tool_dict: dict[str, dict[str, str]] = {}
    # Initialize the list of tools already checked with a copy of tools_to_skip
    checked_tools = tools_to_skip.copy()
    outdated_tools_rec(wf_dict)
    return outdated_tool_dict


def get_tools_to_update(
    ctx: "PlanemoCliContext", workflow: "Runnable", tools_to_skip: list[str]
) -> dict[str, dict[str, str]]:
    # before we run the autoupdate, we check the tools against the toolshed to see if there
    # are any new versions. This saves spinning up Galaxy and installing the tools if there
    # is nothing to do, and also allows us to collect a list of the tools which need updating
    with open(workflow.path) as f:
        wf_dict = yaml.load(f, Loader=yaml.SafeLoader)

    return outdated_tools(ctx, wf_dict, tools_to_skip)


def autoupdate_wf(ctx: "PlanemoCliContext", config: "LocalGalaxyConfig", wf: "Runnable") -> dict[str, Any]:
    workflow_id = config.workflow_id_for_runnable(wf)
    _update_wf(config, workflow_id)
    return export_workflow_dict(config.user_gi, workflow_id)


def updated_tools(original_wf: dict[str, Any], updated_wf: dict[str, Any]) -> dict[str, dict[str, str]]:
    """Return the tool updates the refactoring actually made, keyed by base tool id."""

    def tool_ids_by_base_id(wf_dict: dict[str, Any]) -> DefaultDict[str, Counter[str]]:
        # counted per step, so an upgrade to a version another step already uses is seen
        tool_ids: DefaultDict[str, Counter[str]] = collections.defaultdict(collections.Counter)
        for step in iter_workflow_steps(wf_dict):
            tool_id = step.get("tool_id")
            if tool_id and step.get("type", "tool") == "tool":
                tool_ids[base_tool_id(tool_id)][tool_id] += 1
        return tool_ids

    before = tool_ids_by_base_id(original_wf)
    after = tool_ids_by_base_id(updated_wf)
    updates = {}
    for base_id, tool_ids in after.items():
        if base_id not in before:
            continue
        grown = list(tool_ids - before[base_id])
        if grown:
            shrunk = list(before[base_id] - tool_ids)
            updates[base_id] = {
                "current": get_newest_tool_id(shrunk or list(before[base_id])),
                "updated": get_newest_tool_id(grown),
            }
    return updates


def fix_workflow(original_wf: dict[str, Any], updated_wf: dict[str, Any]) -> dict[str, Any]:
    # the Galaxy refactor action can't do everything right now... some manual fixes here
    # * bump release number if present
    # check release; bump if it exists
    if original_wf.get("release"):
        updated_wf["release"] = bump_version(original_wf["release"])
    return updated_wf
