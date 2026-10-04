import inspect
import os
import re
from collections.abc import (
    Iterable,
    Iterator,
)
from contextlib import contextmanager
from datetime import date
from typing import (
    Any,
    TYPE_CHECKING,
)

import yaml
from bioblend import toolshed
from bioblend.toolshed import ToolShedInstance
from galaxy.tool_util.lint import (
    LintContext,
    LintMessage,
)
from galaxy.tool_util.loader_directory import EXCLUDE_WALK_DIRS
from galaxy.tool_util.parser.yaml import __to_test_assert_list
from galaxy.tool_util.verify import asserts
from galaxy.util import requests
from gxformat2.lint import (
    _try_build_nf2,
    lint_best_practices_format2,
    lint_best_practices_ga,
    lint_format2,
    lint_ga_path,
    lint_pydantic_validation,
)
from gxformat2.linting import LintContext as GxFormat2LintContext
from gxformat2.options import TRS_URL_REGEX
from gxformat2.yaml import ordered_load

from planemo.exit_codes import (
    EXIT_CODE_GENERIC_FAILURE,
    EXIT_CODE_OK,
)
from planemo.galaxy.workflows import (
    input_labels,
    is_subworkflow_reference,
    iter_workflow_steps,
    linked_subworkflow_url,
    MAIN_TOOLSHED_URL,
    output_labels,
    required_input_labels,
)
from planemo.lint import build_lint_args
from planemo.runnable import (
    candidate_test_paths,
    cases,
    for_path,
    TestCase,
)
from planemo.shed import DOCKSTORE_REGISTRY_CONF

if TYPE_CHECKING:
    from planemo.cli import PlanemoCliContext

POTENTIAL_WORKFLOW_FILES = re.compile(r"^.*(\.yml|\.yaml|\.ga)$")
WORKFLOW_FILE_SUFFIXES = (".gxwf.yml", ".gxwf.yaml", ".ga")
CHANGELOG_VERSION_HEADING = re.compile(r"^## \[([^]]+)\]")
DATED_CHANGELOG_VERSION_HEADING = re.compile(r"## \[[^]]+\] - (\d{4}-\d{2}-\d{2})")
DOCKSTORE_REGISTRY_CONF_VERSION = "1.2"
LINKED_SUBWORKFLOW_KEYS = ("content_source", "content_id", "trs_server", "trs_tool_id", "trs_version_id", "run")
UNPINNED_TRS_VERSIONS = {"main", "master", "develop", "dev", "latest"}


class WorkflowLintMessage(LintMessage):
    """Render a gxformat2 diagnostic with its workflow JSON Pointer."""

    def __init__(self, level, message, linter=None, json_pointer=""):
        super().__init__(level, message, linter)
        self.json_pointer = json_pointer

    def __str__(self):
        message = super().__str__()
        if self.json_pointer:
            message += f" [{self.json_pointer}]"
        return message


class WorkflowLintContext(LintContext):
    # Setup training topic for linting - probably should pass this through
    # from click arguments.
    training_topic = None

    def __init__(self, *args: Any, iwc_grade: bool = False, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self.iwc_grade = iwc_grade

    @contextmanager
    def gxformat2_context(self) -> Iterator[GxFormat2LintContext]:
        """Collect gxformat2's nested diagnostics in Planemo's reporting context."""
        # gxformat2 owns child contexts, shared message lists and pointer escaping.
        # Galaxy's context owns skip/report/fail levels and resets its message list
        # between lint phases, so the two contexts must not share mutable state.
        context = GxFormat2LintContext(training_topic=self.training_topic)
        try:
            yield context
        finally:
            for level, messages in (("error", context.error_messages), ("warning", context.warn_messages)):
                for message in messages:
                    self.message_list.append(
                        WorkflowLintMessage(level, str(message), message.linter, message.json_pointer)
                    )


def build_wf_lint_args(ctx: "PlanemoCliContext", **kwds) -> dict[str, Any]:
    lint_args = build_lint_args(ctx, **kwds)
    lint_args["iwc_grade"] = kwds.get("iwc", False)
    return lint_args


def generate_dockstore_yaml(directory: str, publish: bool = True) -> str:
    workflows = []
    all_workflow_paths = list(find_workflow_descriptions(directory))
    for workflow_path in all_workflow_paths:
        test_parameter_path = f"{workflow_path.rsplit('.', 1)[0]}-tests.yml"
        workflow_entry: dict[str, Any] = {
            # TODO: support CWL
            "name": "main" if len(all_workflow_paths) == 1 else _workflow_name(workflow_path),
            "subclass": "Galaxy",
            "publish": publish,
            "primaryDescriptorPath": f"/{os.path.relpath(workflow_path, directory)}",
        }
        if os.path.exists(test_parameter_path):
            workflow_entry["testParameterFiles"] = [f"/{os.path.relpath(test_parameter_path, directory)}"]

        with open(workflow_path) as f:
            workflow_dict = ordered_load(f)

        # add author
        if len(workflow_dict.get("creator", [])) > 0:
            creators = workflow_dict["creator"]
            authors = []
            for creator in creators:
                author = {}
                # Put name first
                if "name" in creator:
                    author["name"] = creator["name"]
                for field, value in creator.items():
                    if field in ["class", "name"]:
                        continue
                    if field == "identifier":
                        # Check if it is an orcid:
                        # Read https://support.orcid.org/hc/en-us/articles/360006897674-Structure-of-the-ORCID-Identifier
                        orcid = re.findall(r"(?:\d{4}-){3}\d{3}[0-9X]", value)
                        if len(orcid) > 0:
                            # Check the orcid is valid
                            if (
                                requests.get(
                                    f"https://orcid.org/{orcid[0]}",
                                    headers={"Accept": "application/xml"},
                                    allow_redirects=True,
                                ).status_code
                                == 200
                            ):
                                author["orcid"] = orcid[0]
                            else:
                                # If it is not put as identifier
                                author["identifier"] = value
                        else:
                            author["identifier"] = value
                    else:
                        author[field] = value
                authors.append(author)
            workflow_entry["authors"] = authors

        workflows.append(workflow_entry)
    # Force version to the top of file but serializing rest of config separately
    contents = "version: %s\n" % DOCKSTORE_REGISTRY_CONF_VERSION
    contents += yaml.dump({"workflows": workflows}, sort_keys=False)
    return contents


def _workflow_name(workflow_path: str) -> str:
    basename = os.path.basename(workflow_path)
    for suffix in WORKFLOW_FILE_SUFFIXES:
        if basename.endswith(suffix):
            return basename[: -len(suffix)]
    return basename


def lint_workflow_artifacts_on_paths(ctx: "PlanemoCliContext", paths: Iterable[str], lint_args: dict[str, Any]) -> int:
    report_level = lint_args["level"]
    lint_context = WorkflowLintContext(
        report_level,
        skip_types=lint_args["skip_types"],
        iwc_grade=lint_args["iwc_grade"],
    )
    for path in paths:
        _lint_workflow_artifacts_on_path(lint_context, path)

    if lint_context.failed(lint_args["fail_level"]):
        return EXIT_CODE_GENERIC_FAILURE
    else:
        return EXIT_CODE_OK


def _lint_workflow_artifacts_on_path(lint_context: WorkflowLintContext, path: str) -> None:
    if lint_context.iwc_grade:
        if not os.path.isdir(path):
            path = os.path.dirname(path)
        lint_context.lint("lint_required_files", _lint_required_files_workflow_dir, path)
        lint_context.lint("lint_changelog", _lint_changelog_version, path)

    for potential_workflow_artifact_path in find_potential_workflow_files(path):
        if os.path.basename(potential_workflow_artifact_path) == DOCKSTORE_REGISTRY_CONF:
            lint_context.lint("lint_dockstore", _lint_dockstore_config, potential_workflow_artifact_path)
            if lint_context.iwc_grade:
                lint_context.lint(
                    "lint_dockstore_best_practices",
                    _lint_dockstore_config_best_practices,
                    potential_workflow_artifact_path,
                )

        elif looks_like_a_workflow(potential_workflow_artifact_path):
            lint_context.lint("lint_structure", _lint_structure, potential_workflow_artifact_path)
            lint_context.lint("lint_schema_validation", _lint_schema_validation, potential_workflow_artifact_path)
            if lint_context.iwc_grade:
                lint_context.lint("lint_release", _lint_release, potential_workflow_artifact_path)
            lint_context.lint("lint_best_practices", _lint_best_practices, potential_workflow_artifact_path)
            lint_context.lint("lint_tests", _lint_tsts, potential_workflow_artifact_path)
            lint_context.lint("lint_tool_ids", _lint_tool_ids, potential_workflow_artifact_path)
            lint_context.lint("lint_tool_versions", _lint_tool_versions, potential_workflow_artifact_path)
            lint_context.lint("lint_linked_subworkflows", _lint_linked_subworkflows, potential_workflow_artifact_path)
        else:
            # Allow linting ro crates and such also
            pass


# misspell for pytest
def _lint_tsts(path: str, lint_context: WorkflowLintContext) -> None:
    runnables = for_path(path)
    if not isinstance(runnables, list):
        runnables = [runnables]
    for runnable in runnables:
        test_cases = cases(runnable)
        if len(test_cases) == 0:
            message = _missing_test_cases_message(runnable.path)
            if lint_context.iwc_grade:
                lint_context.error(message)
            else:
                lint_context.warn(message)
            return
        all_tests_valid = True
        for test_case in test_cases:
            if isinstance(test_case, TestCase):
                if not _lint_case(path, test_case, lint_context):
                    all_tests_valid = False
            else:
                lint_context.warn(f"Test case of type {type(test_case)} not currently supported.")
                all_tests_valid = False

        if all_tests_valid:
            lint_context.valid(f"Tests appear structurally correct for {runnable.path}")


def _missing_test_cases_message(workflow_path: str) -> str:
    candidates = candidate_test_paths(workflow_path)
    existing = next((candidate for candidate in candidates if os.path.exists(candidate)), None)
    if existing:
        return f"Workflow missing test cases. Test file {os.path.basename(existing)} defines no tests."
    return (
        "Workflow missing test cases. No test file found, expected "
        f"{os.path.basename(candidates[0])} next to the workflow."
    )


def _lint_structure(path: str, lint_context: WorkflowLintContext) -> None:
    workflow_dict = _load_workflow_dict(path)
    with lint_context.gxformat2_context() as context:
        if workflow_dict.get("class") == "GalaxyWorkflow":
            # lint_format2_path would re-read the file and fetch linked subworkflows
            nf2 = _try_build_nf2(context, workflow_dict)
            if nf2 is not None:
                lint_format2(context, nf2, raw_dict=workflow_dict)
        else:
            lint_ga_path(context, path)


def _lint_schema_validation(path: str, lint_context: WorkflowLintContext) -> None:
    workflow_dict = _load_workflow_dict(path)
    is_format2 = workflow_dict.get("class") == "GalaxyWorkflow"
    with lint_context.gxformat2_context() as context:
        lint_pydantic_validation(context, workflow_dict, format2=is_format2)


def _lint_best_practices(path: str, lint_context: WorkflowLintContext) -> None:
    workflow_dict = _load_workflow_dict(path)
    with lint_context.gxformat2_context() as context:
        if workflow_dict.get("class") == "GalaxyWorkflow":
            lint_best_practices_format2(context, workflow_dict)
        else:
            lint_best_practices_ga(context, workflow_dict)


def _load_workflow_dict(path: str) -> dict[str, Any]:
    """Load a workflow for gxformat2's linters, dropping linked subworkflow references.

    Linked subworkflows are published (and linted) on their own. Dropping the
    references keeps gxformat2 from fetching them during expansion and from
    flagging Galaxy's ``content_source``/``trs_*`` step keys in its strict schema.
    """
    with open(path) as f:
        workflow_dict = ordered_load(f)
    for step in iter_workflow_steps(workflow_dict):
        if linked_subworkflow_url(step) or ("run" not in step and is_subworkflow_reference(step)):
            for key in LINKED_SUBWORKFLOW_KEYS:
                step.pop(key, None)
    return workflow_dict


def _lint_case(path: str, test_case: TestCase, lint_context: WorkflowLintContext) -> bool:
    test_valid = True

    i_labels = input_labels(workflow_path=path)
    job_keys = test_case.input_ids
    for key in job_keys:
        if key not in i_labels:
            # consider an error instead?
            lint_context.warn(
                f"Unknown workflow input in test job definition [{key}], workflow inputs are [{i_labels}]"
            )
            test_valid = False

    # check non-optional parameters are set
    for required_label in required_input_labels(path):
        if required_label not in job_keys:
            template = "Non-optional input has no value specified in workflow test job [%s], job specifies inputs [%s]"
            lint_context.error(template % (required_label, job_keys))
            test_valid = False

    for input_id, input_def in test_case._job.items():
        if not _tst_input_valid(test_case, input_id, input_def, lint_context):
            test_valid = False

    test_output_ids = test_case.tested_output_ids
    o_labels = output_labels(path)
    found_valid_expectation = False
    for test_output_id in test_output_ids:
        if test_output_id not in o_labels:
            template = "Test found for unknown workflow output [%s], workflow outputs [%s]"
            lint_context.error(template % (test_output_id, o_labels))
            test_valid = False
        else:
            found_valid_expectation = True
        # TODO: validate structure of test expectations

        output_expectations = test_case.output_expectations[test_output_id]
        test_valid = is_valid_output_expectations(lint_context=lint_context, output_expectations=output_expectations)

    if not found_valid_expectation:
        lint_context.warn("Found no valid test expectations for workflow test")
        test_valid = False

    return test_valid


def is_valid_output_expectations(lint_context, output_expectations):
    all_assertion_definitions = []
    if isinstance(output_expectations, (int, str, float, bool)):
        # CWL style parameter output
        return True
    elif "element_tests" in output_expectations:
        # This is a collection
        for element_id in output_expectations["element_tests"]:
            all_assertion_definitions.append(output_expectations["element_tests"][element_id].get("asserts"))
    else:
        all_assertion_definitions.append(output_expectations.get("asserts"))
    for assertion_definitions in all_assertion_definitions:
        if not _check_test_assertions(lint_context, assertion_definitions):
            return False
    return True


def _check_test_assertions(
    lint_context: WorkflowLintContext, assertion_definitions: dict[str, dict[str, Any]] | None
) -> bool:
    # we are already in Python, not XML, so it is simpler to lint assertions by checking against the
    # Python functions directly, rather than checking against galaxy.xsd as for tool linting
    assertions_valid = True
    if assertion_definitions:
        # Can be either a dictionary with different assert
        # Or a list with max of asserts and potentially identical
        # We transform to list:
        assertion_definitions_list = __to_test_assert_list(assertion_definitions)
        for assertion_description in assertion_definitions_list:
            function = asserts.assertion_functions.get(f"assert_{assertion_description['tag']}")
            if function is None:
                lint_context.error(f"Invalid assertion: assert_{assertion_description['tag']} does not exists")
                assertions_valid = False
                continue
            signature = inspect.signature(function)
            function_args = inspect.getfullargspec(function).args
            assertion_params = assertion_description["attributes"].copy()
            if "verify_assertions_function" in function_args:
                assertion_params["verify_assertions_function"] = asserts.verify_assertion
            if "children" in function_args:
                if "asserts" in assertion_params:
                    assertion_params["children"] = assertion_params["asserts"]
                    del assertion_params["asserts"]
                if "children" not in assertion_params:
                    assertion_params["children"] = []
                _check_test_assertions(lint_context, assertion_params["children"])
            del assertion_params["that"]
            try:
                # try mapping the function with the attributes supplied and check for TypeError
                signature.bind("", **assertion_params)
            except AssertionError:
                pass
            except TypeError as e:
                lint_context.error(f"Invalid assertion in tests: assert_{assertion_description['tag']} {str(e)}")
                assertions_valid = False
    return assertions_valid


def _tst_input_valid(
    test_case: TestCase,
    input_id: str,
    input_def: dict[str, Any],
    lint_context: WorkflowLintContext,
) -> bool:
    if isinstance(input_def, dict):  # else assume it is a parameter
        clazz = input_def.get("class")
        if clazz == "File":
            input_path = input_def.get("path")
            if input_path:
                if not os.path.isabs(input_path):
                    input_path = os.path.join(test_case.tests_directory, input_path)
                if not os.path.exists(input_path):
                    message = "Test referenced File path [%s] not found" % input_path
                    lint_context.warn(message)
                    return False
        elif clazz == "Collection":
            for elem in input_def.get("elements", []):
                elem_valid = _tst_input_valid(test_case, input_id, elem, lint_context)
                if not elem_valid:
                    return False
    return True


def _lint_dockstore_config(path: str, lint_context: WorkflowLintContext) -> None:
    dockstore_yaml = None
    try:
        with open(path) as f:
            dockstore_yaml = yaml.safe_load(f)
    except Exception:
        lint_context.error("Invalid YAML found in %s" % DOCKSTORE_REGISTRY_CONF)
        return

    if not isinstance(dockstore_yaml, dict):
        lint_context.error("Invalid YAML contents found in %s" % DOCKSTORE_REGISTRY_CONF)
        return

    if "version" not in dockstore_yaml:
        lint_context.error("Invalid YAML contents found in %s, no version defined" % DOCKSTORE_REGISTRY_CONF)
    if str(dockstore_yaml.get("version")) != DOCKSTORE_REGISTRY_CONF_VERSION:
        lint_context.error("Invalid YAML version found in %s." % DOCKSTORE_REGISTRY_CONF)

    if "workflows" not in dockstore_yaml:
        lint_context.error("Invalid YAML contents found in %s, no workflows defined" % DOCKSTORE_REGISTRY_CONF)
        return

    workflow_entries = dockstore_yaml.get("workflows")
    if not isinstance(workflow_entries, list):
        lint_context.error("Invalid YAML contents found in %s, workflows not a list" % DOCKSTORE_REGISTRY_CONF)
        return

    if len(workflow_entries) == 0:
        lint_context.error("No workflow specified in the .dockstore.yml.")

    workflow_names_in_dockstore = []
    for workflow_entry in workflow_entries:
        _lint_dockstore_workflow_entry(lint_context, os.path.dirname(path), workflow_entry)
        workflow_name = workflow_entry.get("name", "")
        if workflow_name in workflow_names_in_dockstore:
            lint_context.error(f"{DOCKSTORE_REGISTRY_CONF} has multiple workflow entries with the same name")
        workflow_names_in_dockstore.append(workflow_name)


def _lint_dockstore_workflow_entry(
    lint_context: WorkflowLintContext, directory: str, workflow_entry: dict[str, Any]
) -> None:
    if not isinstance(workflow_entry, dict):
        lint_context.error("Invalid YAML contents found in %s, workflow entry not a dict" % DOCKSTORE_REGISTRY_CONF)
        return

    found_errors = False
    for required_key in ["primaryDescriptorPath", "subclass"]:
        if required_key not in workflow_entry:
            lint_context.error(f"{DOCKSTORE_REGISTRY_CONF} workflow entry missing required key {required_key}")
            found_errors = True

    if found_errors:
        # Don't do the rest of the validation for a broken file.
        return

    if workflow_entry.get("subclass") != "Galaxy":
        lint_context.error(f"{DOCKSTORE_REGISTRY_CONF} workflow entry subclass must be 'Galaxy'.")

    descriptor_path = workflow_entry["primaryDescriptorPath"]
    test_files = workflow_entry.get("testParameterFiles", [])

    for referenced_file in [descriptor_path] + test_files:
        referenced_path = os.path.join(directory, referenced_file[1:])
        if not os.path.exists(referenced_path):
            lint_context.error(f"{DOCKSTORE_REGISTRY_CONF} workflow entry references absent file {referenced_file}")

    # Check there is no space in name:
    workflow_name = workflow_entry.get("name", "")
    # Check the name has no space
    if " " in workflow_name:
        lint_context.error(
            "Dockstore does not accept workflow names with space.",
            f"Change '{workflow_name}' in {DOCKSTORE_REGISTRY_CONF}.",
        )

    # Check there is not mailto
    for author in workflow_entry.get("authors", []):
        if author.get("email", "").startswith("mailto:"):
            lint_context.error("email field of the .dockstore.yml must not contain 'mailto:'")


def looks_like_a_workflow(path: str) -> bool:
    """Return boolean indicating if this path looks like a workflow."""
    if POTENTIAL_WORKFLOW_FILES.match(os.path.basename(path)):
        with open(path) as f:
            workflow_dict = ordered_load(f)
        if not isinstance(workflow_dict, dict):
            # Not exactly right - could have a #main def - do better and sync with Galaxy.
            return False
        return bool(workflow_dict.get("class") == "GalaxyWorkflow" or workflow_dict.get("a_galaxy_workflow"))
    return False


def find_workflow_descriptions(directory: str) -> Iterator[str]:
    for potential_workflow_artifact_path in find_potential_workflow_files(directory):
        if looks_like_a_workflow(potential_workflow_artifact_path):
            yield potential_workflow_artifact_path


def find_potential_workflow_files(directory: str) -> list[str]:
    """Return a list of potential workflow files in a directory."""
    if not os.path.exists(directory):
        raise ValueError(f"Directory not found {directory}")

    matches = []
    if os.path.isdir(directory):
        for root, dirnames, filenames in os.walk(directory):
            # exclude some directories (like .hg) from traversing
            dirnames[:] = [dir for dir in dirnames if dir not in EXCLUDE_WALK_DIRS]
            for filename in filenames:
                if POTENTIAL_WORKFLOW_FILES.match(filename):
                    matches.append(os.path.join(root, filename))
    else:
        matches.append(directory)
    return matches


def find_repos_from_tool_id(tool_id: str, ts: ToolShedInstance) -> tuple[str, dict[str, Any]]:
    """
    Return a string which indicates what failed and dict with all revisions for a given tool id
    """
    if "/repos" not in tool_id:
        return ("", {})  # assume a built in tool
    *_, owner, name, _tool_id, _version = tool_id.split("/")

    try:
        repo = ts.repositories.get_repositories(name, owner)[0]
        repos = ts.repositories._get(url=f"{ts.repositories._make_url()}/{repo['id']}/metadata")
    except Exception as e:
        return (f"The ToolShed returned an error when searching for the most recent version of {tool_id}: {e}", {})
    if len(repos) == 0:
        return (f"The tool {tool_id} is not in the toolshed (may have been tagged as invalid).", {})
    else:
        return ("", repos)


def assert_valid_tool_id_in_tool_shed(
    tool_id: str, ts: ToolShedInstance, changeset_revision: str | None = None
) -> str | None:
    if "/repos" not in tool_id:
        return None
    warning_msg, repos = find_repos_from_tool_id(tool_id, ts)
    if warning_msg:
        return warning_msg

    tool_found = any(
        tool_id == tool.get("guid")
        for repo in repos.values()
        if isinstance(repo, dict)
        for tool in repo.get("tools", [])
    )
    if not tool_found:
        return f"The tool {tool_id} is not in the toolshed (may have been tagged as invalid)."

    if changeset_revision is not None:
        # The tool version exists in the toolshed; make sure the pinned revision provides it.
        return _assert_tool_id_in_changeset(tool_id, changeset_revision, repos, ts)

    return None


def _find_revision(repos: dict[str, Any], changeset_revision: str | None) -> dict[str, Any] | None:
    for repo in repos.values():
        if isinstance(repo, dict) and repo.get("changeset_revision") == changeset_revision:
            return repo
    return None


def _resolve_installed_changeset(tool_id: str, changeset_revision: str, ts: ToolShedInstance) -> str | None:
    """Return the changeset revision the Tool Shed installs for a pinned ``changeset_revision``.

    When a repository gets a new commit that leaves its tool versions unchanged,
    the Tool Shed moves the existing metadata record forward to that commit, and
    the older hash is no longer listed as installable. Galaxy still installs
    such a pin: it asks the Tool Shed for ``get_repository_revision_install_info``,
    which maps the hash to the next installable revision. Ask the same question
    here so the lint agrees with what Galaxy installs.

    Returns ``None`` for a hash the Tool Shed can't resolve: it answers those with
    empty revision metadata, so an exception means the request itself failed.
    """
    *_, owner, name, _tool_id, _version = tool_id.split("/")
    install_info = ts.repositories.get_repository_revision_install_info(name, owner, changeset_revision)
    return install_info[1].get("changeset_revision")


def _assert_tool_id_in_changeset(
    tool_id: str, changeset_revision: str, repos: dict[str, Any], ts: ToolShedInstance
) -> str | None:
    """Check that the pinned ``changeset_revision`` actually provides ``tool_id``.

    When a native ``.ga`` workflow references a tool it also pins a
    ``tool_shed_repository`` changeset revision, and Galaxy installs that
    revision (or, if it is no longer installable, the revision the Tool Shed
    resolves it to) when bootstrapping the workflow's tests. If the installed
    revision does not provide the referenced tool version the tool is never
    installed and the workflow fails to run, so verify the two agree.
    """
    matching_revision = _find_revision(repos, changeset_revision)
    if matching_revision is None:
        try:
            resolved_revision = _resolve_installed_changeset(tool_id, changeset_revision, ts)
        except Exception as e:
            return (
                f"The ToolShed returned an error when resolving changeset_revision {changeset_revision} "
                f"of {tool_id}: {e}"
            )
        matching_revision = _find_revision(repos, resolved_revision) if resolved_revision else None

    if matching_revision is None:
        return (
            f"The tool {tool_id} references changeset_revision {changeset_revision}, "
            "which is not an installable revision of the repository."
        )

    for tool in matching_revision.get("tools", []):
        if tool_id == tool.get("guid"):
            return None

    # The referenced version is not provided by the pinned changeset. Point at
    # the revision(s) that do provide it so the mismatch is actionable.
    providing_revisions = [
        repo["changeset_revision"]
        for repo in repos.values()
        if isinstance(repo, dict)
        and repo.get("changeset_revision")
        and any(tool_id == tool.get("guid") for tool in repo.get("tools", []))
    ]
    message = (
        f"The tool {tool_id} is not provided by the pinned changeset_revision "
        f"{changeset_revision} of the repository (the tool_shed_repository revision "
        "and the tool version in the workflow do not match)."
    )
    if providing_revisions:
        message += f" This version is provided by changeset_revision {', '.join(providing_revisions)}."
    return message


def _iter_tool_steps(wf_dict: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """Yield every tool step in a workflow, recursing into subworkflows."""
    steps = wf_dict.get("steps", {})
    if isinstance(steps, dict):
        steps = steps.values()
    for step in steps:
        if is_subworkflow_reference(step):
            # Not embedded, a linked subworkflow is linted where it is published.
            continue
        if step.get("type", "tool") == "tool" and not step.get("run", {}).get("class") == "GalaxyWorkflow":
            yield step
        elif step.get("subworkflow"):  # GA SWF
            yield from _iter_tool_steps(step["subworkflow"])
        elif step.get("run", {}).get("class") == "GalaxyWorkflow":  # gxformat2 SWF
            yield from _iter_tool_steps(step["run"])


def _lint_tool_ids(path: str, lint_context: WorkflowLintContext) -> None:
    with open(path) as f:
        workflow_dict = ordered_load(f)
    ts = toolshed.ToolShedInstance(url=MAIN_TOOLSHED_URL)
    failed = False
    for step in _iter_tool_steps(workflow_dict):
        tool_shed_repository = step.get("tool_shed_repository")
        if not tool_shed_repository:
            # Nothing to validate the tool_id/version against (e.g. built-in tools
            # or gxformat2 steps without a pinned repository), so skip the check.
            continue
        changeset_revision = tool_shed_repository.get("changeset_revision")
        warning_msg = assert_valid_tool_id_in_tool_shed(step["tool_id"], ts, changeset_revision)
        if warning_msg:
            lint_context.error(warning_msg)
            failed = True
    if not failed:
        lint_context.valid("All tool ids appear to be valid.")
    return None


def _lint_tool_versions(path: str, lint_context: WorkflowLintContext) -> None:
    """Check that each step's tool_version matches the version encoded in its tool_id."""
    with open(path) as f:
        workflow_dict = ordered_load(f)
    failed = False
    for step in _iter_tool_steps(workflow_dict):
        tool_id = step.get("tool_id")
        tool_version = step.get("tool_version")
        if not tool_id or "/repos/" not in tool_id:
            # Only tool shed tool ids encode the version, so nothing to compare against.
            continue
        version_in_tool_id = tool_id.rsplit("/", 1)[1]
        if tool_version is not None and tool_version != version_in_tool_id:
            lint_context.error(
                f"The tool_version '{tool_version}' does not match the version '{version_in_tool_id}' "
                f"encoded in tool_id {tool_id}."
            )
            failed = True
    if not failed:
        lint_context.valid("Tool versions appear to match tool ids.")
    return None


def _lint_linked_subworkflows(path: str, lint_context: LintContext) -> None:
    """Check that linked subworkflow steps reference content Galaxy can resolve, pinned to a version."""
    with open(path) as f:
        workflow_dict = ordered_load(f)
    for step in iter_workflow_steps(workflow_dict):
        url = linked_subworkflow_url(step)
        if url is None:
            if "run" not in step and is_subworkflow_reference(step):
                lint_context.error(
                    f"Subworkflow step {step.get('label') or step.get('id')} neither embeds a subworkflow "
                    "nor references one by URL, TRS URL or trs_server/trs_tool_id/trs_version_id."
                )
            continue
        match = TRS_URL_REGEX.match(url)
        if match:
            version = match["version_id"]
            if version in UNPINNED_TRS_VERSIONS:
                lint_context.warn(
                    f"Linked subworkflow {url} references TRS version '{version}', "
                    "which looks like a branch rather than a pinned release."
                )
            else:
                lint_context.valid(f"Linked subworkflow {url} is pinned to TRS version '{version}'.")
        elif step.get("content_source") == "trs_url" or "/ga4gh/trs/" in url:
            lint_context.error(
                f"Linked subworkflow {url} is not a valid TRS URL, "
                "expected <server>/ga4gh/trs/v2/tools/<tool_id>/versions/<version>."
            )
        elif not url.startswith("base64://"):
            lint_context.info(f"Linked subworkflow {url} is not a TRS URL, its content is not pinned to a version.")


def _lint_required_files_workflow_dir(path: str, lint_context: WorkflowLintContext) -> None:
    # Check all required files are present
    required_files = ["README.md", "CHANGELOG.md", ".dockstore.yml"]
    for required_file in required_files:
        if not os.path.exists(os.path.join(path, required_file)):
            lint_context.error(f"The file {required_file} is missing but required.")


def _get_changelog_version_heading(path: str) -> str | None:
    if not os.path.exists(os.path.join(path, "CHANGELOG.md")):
        return None
    with open(os.path.join(path, "CHANGELOG.md")) as f:
        for line in f:
            if line.startswith("## ["):
                return line.rstrip()
    return None


def _get_changelog_version(path: str) -> str:
    heading = _get_changelog_version_heading(path)
    match = CHANGELOG_VERSION_HEADING.match(heading or "")
    return match.group(1) if match else ""


def _valid_changelog_version_heading(heading: str | None) -> bool:
    dated_heading = DATED_CHANGELOG_VERSION_HEADING.fullmatch(heading or "")
    if not dated_heading:
        return False
    try:
        date.fromisoformat(dated_heading.group(1))
    except ValueError:
        return False
    return True


def _lint_changelog_version(path: str, lint_context: WorkflowLintContext) -> None:
    # Check the version can be get from the CHANGELOG.md
    if not os.path.exists(os.path.join(path, "CHANGELOG.md")):
        return
    heading = _get_changelog_version_heading(path)
    if not CHANGELOG_VERSION_HEADING.match(heading or ""):
        lint_context.error(
            "No version found in CHANGELOG. The version should be in a line that starts like '## [version number]'"
        )
        return

    if not _valid_changelog_version_heading(heading):
        lint_context.error(
            f"The newest CHANGELOG heading must match '## [version] - YYYY-MM-DD' with a valid date, found {heading!r}."
        )


def _lint_release(path, lint_context):
    with open(path) as f:
        workflow_dict = ordered_load(f)
    if "release" not in workflow_dict:
        lint_context.error(f"The workflow {path} has no release")
    else:
        # Try to get the version from the CHANGELOG:
        version = _get_changelog_version(os.path.dirname(path))
        if version != "" and workflow_dict.get("release") != version:
            lint_context.error(f"The release of workflow {path} does not match the version in the CHANGELOG.")


def _lint_dockstore_config_best_practices(path: str, lint_context: WorkflowLintContext) -> None:
    dockstore_yaml = None
    try:
        with open(path) as f:
            dockstore_yaml = yaml.safe_load(f)
    except Exception:
        return

    if not isinstance(dockstore_yaml, dict):
        return

    workflow_entries = dockstore_yaml.get("workflows")
    if not isinstance(workflow_entries, list):
        return

    for workflow_entry in workflow_entries:
        _lint_dockstore_workflow_entry_best_practices(lint_context, os.path.dirname(path), workflow_entry)


def _lint_dockstore_workflow_entry_best_practices(
    lint_context: WorkflowLintContext, directory: str, workflow_entry: dict[str, Any]
) -> None:
    for recommended_key in ["testParameterFiles", "name"]:
        if recommended_key not in workflow_entry:
            lint_context.error(f"{DOCKSTORE_REGISTRY_CONF} workflow entry missing recommended key {recommended_key}")

    workflow_name = workflow_entry.get("name", "")
    # Check there is at least one author
    if len(workflow_entry.get("authors", [])) == 0:
        lint_context.error(f"Workflow {workflow_name} have no 'authors' in the {DOCKSTORE_REGISTRY_CONF}.")
