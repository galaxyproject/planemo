import os

import pytest
import requests
import responses
from bioblend.toolshed import ToolShedInstance
from gxformat2.linting import Linter

from planemo.galaxy.workflows import MAIN_TOOLSHED_URL
from planemo.workflow_lint import (
    assert_valid_tool_id_in_tool_shed,
    input_labels,
    WorkflowLintContext,
)
from .test_utils import TEST_DATA_DIR

REPOSITORIES_URL = f"{MAIN_TOOLSHED_URL}/api/repositories"
TOOL_ID_PREFIX = "toolshed.g2.bx.psu.edu/repos/iuc/example/example"
SUPERSEDED_REVISION = "aaaaaaaaaaaa"


def _lint_superseded_pin(tool_version, **install_info_response):
    """Lint a pin that is missing from the current revisions of a mocked Tool Shed repository."""
    metadata = {
        f"{index}:{revision}": {
            "changeset_revision": revision,
            "tools": [{"guid": f"{TOOL_ID_PREFIX}/{version}"}],
        }
        for index, (revision, version) in enumerate([("bbbbbbbbbbbb", "1.0"), ("cccccccccccc", "2.0")])
    }
    with responses.RequestsMock() as mock:
        mock.get(REPOSITORIES_URL, json=[{"id": "repo_id"}])
        mock.get(f"{REPOSITORIES_URL}/repo_id/metadata", json=metadata)
        mock.get(
            f"{REPOSITORIES_URL}/get_repository_revision_install_info",
            match=[
                responses.matchers.query_param_matcher(
                    {"name": "example", "owner": "iuc", "changeset_revision": SUPERSEDED_REVISION}
                )
            ],
            **install_info_response,
        )
        ts = ToolShedInstance(url=MAIN_TOOLSHED_URL)
        return assert_valid_tool_id_in_tool_shed(f"{TOOL_ID_PREFIX}/{tool_version}", ts, SUPERSEDED_REVISION)


def test_superseded_changeset_resolves_to_referenced_version():
    install_info = [{"id": "repo_id"}, {"changeset_revision": "bbbbbbbbbbbb"}, {}]
    assert _lint_superseded_pin("1.0", json=install_info) is None


def test_superseded_changeset_resolves_to_other_version():
    install_info = [{"id": "repo_id"}, {"changeset_revision": "bbbbbbbbbbbb"}, {}]
    message = _lint_superseded_pin("2.0", json=install_info)
    assert f"is not provided by the pinned changeset_revision {SUPERSEDED_REVISION}" in message
    assert "This version is provided by changeset_revision cccccccccccc." in message


def test_unresolvable_changeset_is_not_installable():
    # What the Tool Shed returns for a hash it does not know.
    message = _lint_superseded_pin("1.0", json=[{"id": "repo_id"}, {}, {}])
    assert "which is not an installable revision of the repository" in message


@pytest.mark.parametrize(
    "failure",
    [{"status": 503}, {"body": requests.exceptions.ReadTimeout("timed out")}],
    ids=["server_error", "timeout"],
)
def test_tool_shed_failure_is_not_reported_as_uninstallable(failure):
    message = _lint_superseded_pin("1.0", **failure)
    assert f"The ToolShed returned an error when resolving changeset_revision {SUPERSEDED_REVISION}" in message
    assert "not an installable revision" not in message


def test_input_labels():
    wf_example_1 = os.path.join(TEST_DATA_DIR, "wf_repos", "basic_format2_ok", "basic_format2.gxwf.yml")
    labels = input_labels(wf_example_1)
    assert "the_input" in labels
    # verify non-input labels excluded
    assert "cat" not in labels

    wf_example_1 = os.path.join(TEST_DATA_DIR, "wf_repos", "basic_native_ok", "basic_native.yml")
    labels = input_labels(wf_example_1)
    assert "the_input" in labels
    # verify non-input labels excluded
    assert "cat" not in labels


def test_gxformat2_context_aggregation(capsys):
    context = WorkflowLintContext("error")
    context.training_topic = "transcriptomics"

    def lint_nested(target, lint_context):
        with lint_context.gxformat2_context() as workflow_context:
            child = workflow_context.child("steps").child("a/~").child("run")
            assert child.training_topic == "transcriptomics"
            child.warn("Nested warning", linter=Linter)
            child.error("Nested error", linter="NestedRule", json_pointer="/explicit")

    context.lint("lint_nested", lint_nested, None)
    assert context.failed("error")
    assert context.failed("warn")
    assert context.warn_messages[0].json_pointer == "/steps/a~1~0/run"
    assert context.warn_messages[0].linter == "Linter"
    assert context.error_messages[0].json_pointer == "/explicit"
    assert capsys.readouterr().out == ".. ERROR (NestedRule): Nested error [/explicit]\n"
    context.lint("lint_next", lambda target, ctx: ctx.info("Next phase"), None)
    assert len(context.message_list) == 3
    assert not capsys.readouterr().out
