"""Tests for the ``workflow_lint`` command."""

import glob
import os

from .test_utils import (
    CliTestCase,
    skip_if_toolshed_down,
    TEST_DATA_DIR,
)


class CmdWorkflowLintTestCase(CliTestCase):
    def test_gxformat2_examples_as_repos(self):
        repos = glob.glob(_wf_repo("from_format2") + "/*")
        for repo in repos:
            repo_basename = os.path.basename(repo)
            try:
                expected_exit_code = int(repo_basename[0])
            except ValueError:
                # not a repo, just skip.
                continue
            lint_cmd = ["workflow_lint", "--skip", "tests,best_practices", repo]
            self._check_exit_code(lint_cmd, exit_code=expected_exit_code)

    def test_fail_level(self):
        # ensure missing tests normally cause it to fail...
        repo = _wf_repo("from_format2/0_basic_format2")
        lint_cmd = ["workflow_lint", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        # ... but not if fail_level is error
        repo = _wf_repo("from_format2/0_basic_format2")
        lint_cmd = ["workflow_lint", "--fail_level", "error", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        # ... unless the IWC profile makes missing tests an error
        lint_cmd = [
            "workflow_lint",
            "--iwc",
            "--skip",
            "best_practices,required_files,dockstore_best_practices,release",
            "--fail_level",
            "error",
            repo,
        ]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert result.exit_code == 1
        assert (
            "ERROR: Workflow missing test cases. No test file found, expected 0_basic_format2-tests.yml "
            "next to the workflow." in result.output
        )

    def test_missing_test_cases_message(self):
        with self._isolate_with_test_data("wf_repos/from_format2/0_basic_format2") as f:
            os.rename(os.path.join(f, "0_basic_format2.yml"), os.path.join(f, "example.gxwf.yml"))
            # Only the last extension is replaced, so this file is not discovered.
            with open(os.path.join(f, "example-tests.yml"), "w") as fh:
                fh.write("[]\n")
            lint_cmd = ["workflow_lint", "--skip", "best_practices", f]
            result = self._runner.invoke(self._cli.planemo, lint_cmd)
            assert (
                "WARNING: Workflow missing test cases. No test file found, expected example.gxwf-tests.yml "
                "next to the workflow." in result.output
            )

            with open(os.path.join(f, "example.gxwf-tests.yml"), "w") as fh:
                fh.write("[]\n")
            result = self._runner.invoke(self._cli.planemo, lint_cmd)
            assert (
                "WARNING: Workflow missing test cases. Test file example.gxwf-tests.yml defines no tests."
                in result.output
            )

    def test_workflow_test_linting(self):
        repo = _wf_repo("basic_format2_ok")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_native_ok")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_input_misspelled")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_input_missing")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_output_misnamed")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_missing_input")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

    def test_workflow_test_linting_control(self):
        # if we skip the tests linting - the above failures should pass
        repo = _wf_repo("basic_format2_input_misspelled")
        lint_cmd = ["workflow_lint", "--skip", "tests,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_input_missing")
        lint_cmd = ["workflow_lint", "--skip", "tests,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_output_misnamed")
        lint_cmd = ["workflow_lint", "--skip", "tests,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_missing_input")
        lint_cmd = ["workflow_lint", "--skip", "tests,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

    def test_workflow_dockstore_linting(self):
        repo = _wf_repo("basic_format2_dockstore")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_empty")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_dockstore_invalid_yaml")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_dockstore_wrong_descriptor")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_dockstore_wrong_test_file")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

        repo = _wf_repo("basic_format2_dockstore_misspelled_primary_key")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=1)

    def test_workflow_dockstore_linting_control(self):
        # run same tests as above but make sure if we skip dockstore they
        # all pass
        repo = _wf_repo("basic_format2_dockstore")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_empty")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_invalid_yaml")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_wrong_descriptor")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_wrong_test_file")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_dockstore_misspelled_primary_key")
        lint_cmd = ["workflow_lint", "--skip", "dockstore,best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

    def test_lint_test_examples(self):
        tags_wf = os.path.join(TEST_DATA_DIR, "wf10-tags-and-rules.gxwf.yml")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", tags_wf]
        self._check_exit_code(lint_cmd, exit_code=0)

    def test_best_practices_linting_gx(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf14-unlinted-best-practices.yml"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)

        warnings = [
            "Workflow is not annotated.",
            "Workflow does not specify a creator.",
            "Workflow does not specify a license.",
            "Workflow step input has no annotation.",
            "Workflow missing test cases.",
            "Workflow step input specifies an untyped parameter as an input.",
            "Workflow step input specifies an untyped parameter in the post-job actions.",
        ]

        for warning in warnings:
            assert warning in result.output

    def test_best_practices_linting_ga(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf14-unlinted-best-practices.ga"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)

        warnings = [
            "Workflow is not annotated.",
            "Workflow does not specify a creator.",
            "Workflow does not specify a license.",
            "Workflow step 0 has no annotation.",
            "Workflow step 0 has no label.",
            "Workflow missing test cases.",
            "Workflow step 1 specifies an untyped parameter as an input.",
            "Workflow step 1 specifies an untyped parameter in the post-job actions.",
        ]

        for warning in warnings:
            assert warning in result.output

    def test_best_practices_linting_ga_dict_tool_state(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf14-unlinted-best-practices-dict-tool-state.ga"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)

        warnings = [
            "Workflow is not annotated.",
            "Workflow does not specify a creator.",
            "Workflow does not specify a license.",
            "Workflow step 0 has no annotation.",
            "Workflow step 0 has no label.",
            "Workflow missing test cases.",
            "Workflow step 1 specifies an untyped parameter as an input.",
            "Workflow step 1 specifies an untyped parameter in the post-job actions.",
        ]

        for warning in warnings:
            assert warning in result.output

    def test_author_identifier_best_practices_linting_ga(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf19-unlinted-author-identifier-best-practices.ga"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)

        warnings = [
            # gxformat2 0.30.0 changed the rest of this message
            'Creator identifier "0000-0002-1825-0097" should be a fully qualified URI',
        ]

        for warning in warnings:
            assert warning in result.output

    def test_assertion_linting(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf15-test-assertions.yml"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert (
            "Invalid assertion in tests: assert_has_text got an unexpected keyword argument 'non_existent_attribute'"
            in result.output
        )

    def test_json_value_out(self):
        workflow_path = "/".join((TEST_DATA_DIR, "json_value_out.yml"))
        lint_cmd = ["workflow_lint", workflow_path, "--fail_level", "error"]
        self._check_exit_code(lint_cmd, exit_code=0)

    @skip_if_toolshed_down
    def test_tool_id_linting_wrong_version(self):
        workflow_path = "/".join(
            (TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_unexisting_version_of_tool.ga")
        )
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert (
            "ERROR: The tool toolshed.g2.bx.psu.edu/repos/bgruening/text_processing/tp_head_tool/0.1.0 is not in the toolshed"
            in result.output
        )

    @skip_if_toolshed_down
    def test_tool_id_linting_wrong_tool(self):
        workflow_path = "/".join((TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_unexisting_tool.ga"))
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "ERROR: The ToolShed returned an error when searching" in result.output

    @skip_if_toolshed_down
    def test_tool_id_linting_mismatched_changeset(self):
        # tp_easyjoin_tool/1.1.0 is a valid tool version, but the pinned
        # changeset_revision (288462ec2630) only provides version 1.0.0.
        workflow_path = "/".join(
            (TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_mismatched_changeset.ga")
        )
        lint_cmd = ["workflow_lint", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert (
            "ERROR: The tool toolshed.g2.bx.psu.edu/repos/bgruening/text_processing/tp_easyjoin_tool/1.1.0 "
            "is not provided by the pinned changeset_revision 288462ec2630" in result.output
        )

    @skip_if_toolshed_down
    def test_tool_id_linting_matching_changeset(self):
        # tp_easyjoin_tool/1.1.0 is provided by changeset_revision 20344ce0c811.
        workflow_path = "/".join((TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_matching_changeset.ga"))
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "All tool ids appear to be valid." in result.output

    @skip_if_toolshed_down
    def test_tool_id_linting_superseded_changeset(self):
        # 5ac8a4bf7a8d is no longer an installable revision of iuc/map_param_value: a
        # later commit kept version 0.2.0, so the Tool Shed moved its metadata to
        # 022a635f2283. Galaxy installs that revision for the old pin, so the lint passes.
        workflow_path = "/".join(
            (TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_superseded_changeset.ga")
        )
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "not an installable revision" not in result.output
        assert "All tool ids appear to be valid." in result.output

    @skip_if_toolshed_down
    def test_tool_id_linting_unknown_changeset(self):
        # A hash the Tool Shed cannot resolve to any installable revision is still an error.
        workflow_path = "/".join((TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_unknown_changeset.ga"))
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert (
            "ERROR: The tool toolshed.g2.bx.psu.edu/repos/iuc/map_param_value/map_param_value/0.2.0 "
            "references changeset_revision 000000000000, which is not an installable revision" in result.output
        )

    def test_tool_id_linting_without_tool_shed_repository(self):
        # A tool step without a tool_shed_repository has nothing to validate the
        # tool_id/version against, so the check is skipped even for an otherwise
        # invalid toolshed tool_id.
        workflow_path = "/".join(
            (TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_without_tool_shed_repository.ga")
        )
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "not in the toolshed" not in result.output
        assert "All tool ids appear to be valid." in result.output

    def test_tool_version_linting_mismatch(self):
        # tool_id encodes version 1.1.0 but the step's tool_version is 1.0.0.
        workflow_path = "/".join(
            (TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_mismatched_tool_version.ga")
        )
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert (
            "ERROR: The tool_version '1.0.0' does not match the version '1.1.0' encoded in tool_id "
            "toolshed.g2.bx.psu.edu/repos/bgruening/text_processing/tp_easyjoin_tool/1.1.0" in result.output
        )

    def test_tool_version_linting_match(self):
        # tool_id and tool_version agree in this fixture.
        workflow_path = "/".join((TEST_DATA_DIR, "wf_repos", "autoupdate_tests", "workflow_with_matching_changeset.ga"))
        lint_cmd = ["workflow_lint", "--skip", "best_practices", workflow_path]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "Tool versions appear to match tool ids." in result.output

    def test_workflow_linting_asserts(self):
        repo = _wf_repo("basic_format2_ok_collection")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_ok_list")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

        repo = _wf_repo("basic_format2_wrong_assert_list")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "ERROR: Invalid assertion in tests: assert_has_text missing a required argument: 'text'" in result.output

        repo = _wf_repo("basic_format2_collection_wrong_assert_list")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "ERROR: Invalid assertion in tests: assert_has_line missing a required argument: 'line'" in result.output

        repo = _wf_repo("basic_format2_collection_wrong_assert")
        lint_cmd = ["workflow_lint", "--skip", "best_practices", repo]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)
        assert "ERROR: Invalid assertion in tests: assert_has_line missing a required argument: 'line'" in result.output

    @skip_if_toolshed_down
    def test_workflow_linting_iwc(self):
        # Check the output of workflow_lint --iwc on a basic workflow with .dockstore
        for repo in [
            _wf_repo("basic_format2_dockstore"),
            _wf_repo(os.path.join("basic_format2_dockstore", "basic_format2.gxwf.yml")),
        ]:
            lint_cmd = ["workflow_lint", "--skip", "best_practices", "--iwc", repo]
            result = self._runner.invoke(self._cli.planemo, lint_cmd)

            errors = [
                "The file README.md is missing but required.",
                "The file CHANGELOG.md is missing but required.",
                ".dockstore.yml workflow entry missing recommended key name",
                "Workflow  have no 'authors' in the .dockstore.yml.",
                "has no release",
            ]

            for error in errors:
                assert error in result.output

        # Check that skipping the good steps makes it work
        lint_cmd = [
            "workflow_lint",
            "--iwc",
            "--skip",
            "best_practices,required_files,dockstore_best_practices,release",
            repo,
        ]
        self._check_exit_code(lint_cmd, exit_code=0)

        # Check the output of workflow_lint --iwc on a good workflow but with an issue with the release
        repo = _wf_repo("basic_wf_iwc_invalid_version")
        lint_cmd = ["workflow_lint", "--iwc", repo]
        result = self._runner.invoke(self._cli.planemo, lint_cmd)

        errors = ["The release of workflow", " does not match the version in the CHANGELOG."]

        for error in errors:
            assert error in result.output

        # Check that skipping the good steps makes it work
        lint_cmd = ["workflow_lint", "--iwc", "--skip", "release", repo]
        self._check_exit_code(lint_cmd, exit_code=0)

    def test_linked_subworkflow_linting(self):
        # Linked subworkflows are linted where they are published, so linting the parent
        # must neither fetch them nor flag Galaxy's content_source step key.
        for name in (
            "wf_linked_subworkflow_url.ga",
            "wf_linked_subworkflow_trs.ga",
            "wf_linked_subworkflow_url.gxwf.yml",
        ):
            workflow_path = os.path.join(TEST_DATA_DIR, name)
            lint_cmd = ["workflow_lint", "--skip", "tests,tool_ids,best_practices", workflow_path]
            result = self._check_exit_code(lint_cmd, exit_code=0)
            assert "Schema validation" not in result.output

    def test_iwc_changelog_heading_requires_iso_date(self):
        lint_cmd = ["workflow_lint", "--iwc", "--skip", "required_files", "."]
        error_message = "The newest CHANGELOG heading must match '## [version] - YYYY-MM-DD' with a valid date"

        with self._isolate():
            for heading in (
                "## [1.5]",
                "## [1.5] 2026-07-06",
                "## [1.5] - not a date",
                "## [1.5] - 2026-02-30",
                "## [1.5] \u2013 2026-07-06",
            ):
                with open("CHANGELOG.md", "w") as changelog:
                    changelog.write(f"# Changelog\n\n{heading}\n")

                result = self._runner.invoke(self._cli.planemo, lint_cmd)
                assert result.exit_code == 1
                assert error_message in result.output
                assert f"found {heading!r}." in result.output

            with open("CHANGELOG.md", "w") as changelog:
                changelog.write("# Changelog\n\n## [1.5] - 2026-07-06 \n")

            # Trailing whitespace is invisible in most editors, so it is not an error.
            self._check_exit_code(lint_cmd, exit_code=0)

            with open("CHANGELOG.md", "w") as changelog:
                changelog.write("# Changelog\n\n## [1.5] - not a date\n")

            self._check_exit_code(["workflow_lint", "."], exit_code=0)


def _wf_repo(rel_path):
    return os.path.join(TEST_DATA_DIR, "wf_repos", rel_path)
