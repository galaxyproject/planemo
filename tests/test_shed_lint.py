import os
import shutil
from os.path import (
    join,
    realpath,
)
from shutil import (
    copyfile,
    move,
)

import responses

from planemo import shed
from .test_utils import (
    CliTestCase,
    skip_if_environ,
    TEST_TOOLS_DIR,
)


class ShedLintTestCase(CliTestCase):
    def test_valid_repos(self):
        with self._isolate_repo("single_tool"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"])
        with self._isolate_repo("multi_repos_nested"):
            self._check_exit_code(["shed_lint", "--recursive"])
        with self._isolate_repo("package_1"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"])
        with self._isolate_repo("suite_1"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"])
        with self._isolate_repo("workflow_1"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"])

    def test_invalid_repos(self):
        # And now
        with self._isolate_repo("bad_readme_rst"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_readme_md"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=0)
        with self._isolate_repo("bad_repo_name"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_missing_include"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_missing_tool_deps"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_missing_repo_deps"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_package_category"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
        with self._isolate_repo("bad_invalid_yaml"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=254)

    def test_shed_metadata_rejected_by_shed_is_an_error(self):
        # https://github.com/galaxyproject/planemo/issues/1112: the tool shed
        # rejects this name with a 400, so CI running --fail_level error -- the
        # usual way to tolerate style warnings -- must still catch it.
        with self._isolate_repo("bad_repo_name"):
            self._check_exit_code(
                ["shed_lint", "--skip", "shed_remote_repository_url", "--fail_level", "error"], exit_code=1
            )
        with self._isolate_repo("bad_unknown_category"):
            self._check_exit_code(
                ["shed_lint", "--skip", "shed_remote_repository_url", "--fail_level", "error"], exit_code=1
            )

    def test_shed_metadata_conventions_stay_warnings(self):
        # A package outside "Tool Dependency Packages" still uploads fine, so
        # it must not be promoted alongside the checks above.
        with self._isolate_repo("bad_package_category"):
            self._check_exit_code(
                ["shed_lint", "--skip", "shed_remote_repository_url", "--fail_level", "error"], exit_code=0
            )

    def test_shed_yaml_missing_name_and_unknown_keys_warn(self):
        skip_remote = ["--skip", "shed_remote_repository_url"]
        with self._isolate_repo("single_tool") as f:
            shed_yml = join(f, ".shed.yml")
            with open(shed_yml) as fh:
                lines = fh.readlines()
            # drop the name and misspell it instead, as in tools-iuc's pdfimages
            lines = [line for line in lines if not line.startswith("name:")] + ['ename: "single_tool"\n']
            with open(shed_yml, "w") as fh:
                fh.writelines(lines)
            r = self._check_exit_code(["shed_lint"] + skip_remote, exit_code=1)
            assert ".shed.yml has no 'name'" in r.output
            assert "Planemo ignores unknown keys in .shed.yml: ename." in r.output
            # warnings only: the directory-name fallback is valid
            self._check_exit_code(["shed_lint", "--fail_level", "error"] + skip_remote)
        # a repositories config needs no top-level name
        with self._isolate_repo("single_tool") as f:
            shed_yml = join(f, ".shed.yml")
            with open(shed_yml) as fh:
                lines = [line for line in fh if not line.startswith("name:")]
            with open(shed_yml, "w") as fh:
                fh.writelines(lines + ["repositories:\n", "  single_tool:\n", "    include: ['**']\n"])
            r = self._check_exit_code(["shed_lint"] + skip_remote)
            assert "has no 'name'" not in r.output
            assert "unknown keys" not in r.output
        # an empty repositories key still falls back to the directory name
        with self._isolate_repo("single_tool") as f:
            shed_yml = join(f, ".shed.yml")
            with open(shed_yml) as fh:
                lines = [line for line in fh if not line.startswith("name:")]
            with open(shed_yml, "w") as fh:
                fh.writelines(lines + ["repositories:\n"])
            r = self._check_exit_code(["shed_lint"] + skip_remote, exit_code=1)
            assert ".shed.yml has no 'name'" in r.output

    def test_shed_yaml_unknown_keys_warn_once_per_file(self):
        # two repositories realized from one .shed.yml: the file is checked once
        with self._isolate_repo("single_tool") as f:
            shed_yml = join(f, ".shed.yml")
            with open(shed_yml) as fh:
                lines = [line for line in fh if not line.startswith("name:")]
            repositories = ["repositories:\n", "  single_tool_a:\n", "    include: ['**']\n"]
            repositories += ["  single_tool_b:\n", "    include: ['**']\n", "maintainer: someone\n"]
            with open(shed_yml, "w") as fh:
                fh.writelines(lines + repositories)
            r = self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
            assert r.output.count("Linting repository") == 2
            assert r.output.count("Planemo ignores unknown keys in .shed.yml: maintainer.") == 1

    def test_tool_linting(self):
        # Make sure bad_invalid_tool_xml only when used with --tools.
        with self._isolate_repo("bad_invalid_tool_xml"):
            self._check_exit_code(["shed_lint"], exit_code=0)
        with self._isolate_repo("bad_invalid_tool_xml"):
            self._check_exit_code(["shed_lint", "--tools"], exit_code=1)
        with self._isolate_repo("bad_tool_no_citations"):
            self._check_exit_code(["shed_lint", "--tools"], exit_code=1)

    def test_tool_linting_required_files(self):
        # Regression test for https://github.com/galaxyproject/planemo/issues/1646:
        # a sibling file declared in <required_files> must be found in the
        # realized repository even though shed_lint copies files into a temp dir.
        with self._isolate_repo("single_tool_required_files"):
            self._check_exit_code(["shed_lint", "--tools", "--skip", "shed_remote_repository_url"])

    @responses.activate
    def test_tool_linting_doi(self):
        """--doi reaches the tool linters through shed_lint."""
        responses.add(responses.GET, "https://doi.org/10.1093/bioinformatics/bts573", status=200)
        # shed_lint's version check queries the main Tool Shed; an empty result makes it a no-op
        responses.add(responses.GET, "https://toolshed.g2.bx.psu.edu/api/repositories", json=[])
        skip_remote = ["--skip", "shed_remote_repository_url"]
        with self._isolate_repo("single_tool_required_files"):
            result = self._check_exit_code(["shed_lint", "--tools"] + skip_remote)
            assert "is a valid DOI" not in result.output
        with self._isolate_repo("single_tool_required_files"):
            result = self._check_exit_code(["shed_lint", "--tools", "--doi"] + skip_remote)
            assert "10.1093/bioinformatics/bts573 is a valid DOI" in result.output

    @skip_if_environ("PLANEMO_SKIP_SLOW_TESTS")
    def test_tool_linting_conda_requirements(self):
        """--conda_requirements reaches the tool linters through shed_lint."""
        skip_remote = ["--skip", "shed_remote_repository_url"]
        with self._isolate_repo("single_tool_required_files") as f:
            shutil.copy(os.path.join(TEST_TOOLS_DIR, "bwa_without_requirements.xml"), f)
            result = self._check_exit_code(["shed_lint", "--tools"] + skip_remote)
            assert "Conda" not in result.output
            result = self._check_exit_code(
                ["shed_lint", "--tools", "--conda_requirements"] + skip_remote,
                exit_code=self.non_zero_exit_code,
            )
            # a usage error would also be non-zero, so pin the linter's own message
            assert "No valid package requirement tags found to check against Conda." in result.output

    def test_invalid_nested(self):
        # Created a nested repository with one good and one
        # invalid repository and make sure it runs and produces
        # a 254 (it ran to completion but one or more things failed
        # )
        with self._isolate() as f:
            for name in ["bad_invalid_yaml", "single_tool_exclude"]:
                self._copy_repo(name, join(f, name))
                self._copy_repo(name, join(f, name))
            self._check_exit_code(["shed_lint", "-r"], exit_code=254)

    def test_fail_fast_on_realization_error(self):
        # A malformed repository definition is rejected immediately.
        with self._isolate() as f:
            for name in ["bad_invalid_yaml", "single_tool_exclude"]:
                self._copy_repo(name, join(f, name))
            r = self._check_exit_code(["shed_lint", "-r", "--fail_fast"], exit_code=1)
            assert isinstance(r.exception, RuntimeError)

    def test_fail_fast_on_lint_failure(self):
        # A normal lint failure should stop both the remaining linters for the
        # repository and traversal of subsequent repositories.
        with self._isolate() as f:
            bad_repo = join(f, "a_bad_repo")
            good_repo = join(f, "b_good_repo")
            self._copy_repo("bad_missing_include", bad_repo)
            self._copy_repo("single_tool", good_repo)

            error_level_result = self._check_exit_code(
                [
                    "shed_lint",
                    "-r",
                    "--fail_fast",
                    "--fail_level",
                    "error",
                    "--skip",
                    "version_bumped",
                ]
            )
            assert ".shed.yml found and appears to be valid YAML." in error_level_result.output
            assert f"Linting repository {realpath(good_repo)}" in error_level_result.output

            r = self._check_exit_code(
                [
                    "shed_lint",
                    "-r",
                    "--fail_fast",
                    "--skip",
                    "version_bumped",
                ],
                exit_code=1,
            )

            assert f"Linting repository {realpath(bad_repo)}" in r.output
            assert "Failed to expand inclusions" in r.output
            assert ".shed.yml found and appears to be valid YAML." not in r.output
            assert f"Linting repository {realpath(good_repo)}" not in r.output
            assert not isinstance(r.exception, RuntimeError)
            assert "Traceback" not in r.output

            # The warning that stops the run is shown even when --report_level
            # would otherwise hide it.
            hidden_level_result = self._check_exit_code(
                [
                    "shed_lint",
                    "-r",
                    "--fail_fast",
                    "--report_level",
                    "error",
                    "--skip",
                    "version_bumped",
                ],
                exit_code=1,
            )
            assert "WARNING: Failed to expand inclusions" in hidden_level_result.output
            assert f"Linting repository {realpath(good_repo)}" not in hidden_level_result.output

    def test_fail_fast_while_linting_tools(self):
        # A repository can contain multiple tools, so stopping repository
        # traversal alone is not sufficient to implement --fail_fast.
        with self._isolate_repo("single_tool") as f:
            first_bad_tool = join(f, "first_bad_tool.xml")
            second_bad_tool = join(f, "second_bad_tool.xml")
            move(join(f, "cat.xml"), first_bad_tool)
            copyfile(first_bad_tool, second_bad_tool)

            r = self._check_exit_code(
                ["shed_lint", "--tools", "--fail_fast", "--skip", "version_bumped"],
                exit_code=1,
            )

            assert r.output.count("+Linting tool ") == 1
            assert "No citations found" in r.output
            assert "Traceback" not in r.output

    def test_fail_fast_does_not_stop_other_repository_commands(self):
        # A non-zero return code only means failure to shed_lint (shed_diff
        # returns 1 for "differences found", shed_create for "already exists"),
        # so --fail_fast must not stop traversal for other callers.
        with self._isolate_repo("multi_repos_nested") as f:
            visited = []

            def function(realized_repository):
                visited.append(realized_repository.real_path)
                return 1

            ctx = self.test_context
            shed.for_each_repository(ctx, function, [f], recursive=True, fail_fast=True)
            assert len(visited) == 2
            del visited[:]
            shed.for_each_repository(ctx, function, [f], recursive=True, fail_fast=True, stop_on_failure=True)
            assert len(visited) == 1

    def test_ensure_metadata(self):
        with self._isolate_repo("single_tool"):
            self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"])
        with self._isolate_repo("single_tool_exclude"):
            result = self._check_exit_code(
                ["shed_lint", "--skip", "shed_remote_repository_url", "--ensure_metadata"], exit_code=1
            )
            assert "Missing shed metadata field [long_description] for repository" in result.output

    def test_ensure_metadata_missing_field_is_warning(self):
        # A mandatory field absent from .shed.yml (single_tool has no
        # long_description) must be reported as a warning instead of crashing
        # shed_lint with a KeyError.
        with self._isolate_repo("single_tool"):
            result = self._check_exit_code(
                [
                    "shed_lint",
                    "--ensure_metadata",
                    "--fail_level",
                    "error",
                    "--skip",
                    "shed_remote_repository_url",
                ],
                exit_code=0,
            )
            assert "Missing shed metadata field [long_description] for repository" in result.output
            assert "Found all shed metadata fields" not in result.output

    def test_ensure_metadata_empty_field_is_warning(self):
        with self._isolate_repo("single_tool") as f:
            with open(join(f, ".shed.yml"), "a") as fh:
                fh.write("long_description:\n")
            result = self._check_exit_code(
                [
                    "shed_lint",
                    "--ensure_metadata",
                    "--fail_level",
                    "error",
                    "--skip",
                    "shed_remote_repository_url",
                ],
                exit_code=0,
            )
            assert "shed metadata field [long_description] was given, but is empty" in result.output
            assert "Found all shed metadata fields" not in result.output

    def test_tool_data_tables_valid(self):
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["hg38\tHuman hg38\t/data/hg38.len"], ["dm6\tFly dm6\t/data/dm6.len"])
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "warn", "--skip", "shed_remote_repository_url"],
                exit_code=0,
            )
            assert "tool-data/test_table.loc.sample matches the 3 column(s) of data table 'test_table'" in result.output
            assert "test-data/test_table.loc matches the 3 column(s) of data table 'test_table'" in result.output

    def test_tool_data_tables_too_few_fields_is_error(self):
        # Galaxy skips lines with fewer fields than columns, e.g. a stray
        # character or values separated by spaces instead of TABs.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(
                f, ["hg38 Human_hg38 /data/hg38.len", "s", "dm6,Fly dm6,/data/dm6.len", "hg19\tHuman hg19"], []
            )
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "tool-data/test_table.loc.sample line 6 has 1 TAB-separated field(s)" in result.output
            assert "separated by spaces instead of TABs" in result.output
            assert "tool-data/test_table.loc.sample line 7 has 1 TAB-separated field(s)" in result.output
            assert "tool-data/test_table.loc.sample line 8 has 1 TAB-separated field(s)" in result.output
            assert "separated by commas instead of TABs" in result.output
            # The line uses TABs and just misses a field: no separator hint.
            assert (
                "tool-data/test_table.loc.sample line 9 has 2 TAB-separated field(s), "
                "data table 'test_table' has 3 column(s); Galaxy will skip this line.\n"
            ) in result.output

    def test_tool_data_tables_extra_fields_is_error(self):
        # Repeated TABs used for alignment load as empty, shifted values.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, [], ["hg38\t\t\tHuman hg38\t\ta_path"])
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "test-data/test_table.loc line 1 has 6 TAB-separated field(s)" in result.output

    def test_tool_data_tables_trailing_separator_is_warning(self):
        # Galaxy ignores empty fields after the last column.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["hg38\tHuman hg38\t/data/hg38.len\t"], [])
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=0,
            )
            assert "WARNING: tool-data/test_table.loc.sample line 6 has 4 TAB-separated field(s)" in result.output
            assert "the extra fields at the end are empty (trailing TAB?)" in result.output
            self._check_exit_code(
                ["shed_lint", "--fail_level", "warn", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )

    def test_tool_data_tables_column_elements_and_separator(self):
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(
                f,
                ["hg38|Human hg38|/data/hg38.len", "hg19|/data/hg19.len", "dm6\tFly dm6\t/data/dm6.len"],
                [],
                columns='<column name="value" index="0" /><column name="len_path" index="2" />',
                separator="|",
                comment_char=";",
            )
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            # The ;-comment header (lines 1-5) and the valid line 6 are not reported.
            for line_number in range(1, 7):
                assert f"line {line_number} has" not in result.output
            assert "tool-data/test_table.loc.sample line 7 has 2 '|'-separated field(s)" in result.output
            assert "tool-data/test_table.loc.sample line 8 has 1 '|'-separated field(s)" in result.output
            assert "separated by TABs instead of '|'s" in result.output

    def test_tool_data_tables_empty_column_name_counts(self):
        # Like Galaxy, an empty name in <columns> still takes up a column.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(
                f, ["hg38\tHuman hg38\t/data/hg38.len"], [], columns="<columns>value, name, len_path,</columns>"
            )
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "line 6 has 3 TAB-separated field(s), data table 'test_table' has 4 column(s)" in result.output

    def test_tool_data_tables_loc_sample_outside_tool_data(self):
        # Galaxy installs .loc.sample files from anywhere in the repository.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["s"], [], sample_dir=".")
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "ERROR: test_table.loc.sample line 6 has 1 TAB-separated field(s)" in result.output

    def test_tool_data_tables_configs_outside_root(self):
        # The Tool Shed reads tool_data_table_conf.xml.sample from anywhere in
        # the repository, and planemo test finds the .test file in test-data/.
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["s"], ["s"], sample_config_dir="tool-data", test_config_dir="test-data")
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "ERROR: tool-data/test_table.loc.sample line 6 has 1 TAB-separated field(s)" in result.output
            assert "ERROR: test-data/test_table.loc line 1 has 1 TAB-separated field(s)" in result.output

    def test_tool_data_tables_broken_config_is_error(self):
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["s"], [])
            with open(join(f, "tool_data_table_conf.xml.test"), "w") as fh:
                fh.write("<tables><table>")
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )
            assert "ERROR: Failed to parse tool_data_table_conf.xml.test" in result.output
            # The other table config is still checked.
            assert "ERROR: tool-data/test_table.loc.sample line 6" in result.output

    def test_tool_data_tables_without_columns_is_warning(self):
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["s"], [], columns="")
            result = self._check_exit_code(
                ["shed_lint", "--fail_level", "error", "--skip", "shed_remote_repository_url"],
                exit_code=0,
            )
            assert (
                "WARNING: Data table 'test_table' in tool_data_table_conf.xml.sample does not define any columns."
                in result.output
            )
            self._check_exit_code(
                ["shed_lint", "--fail_level", "warn", "--skip", "shed_remote_repository_url"],
                exit_code=1,
            )

    def test_tool_data_tables_reported_once_per_directory(self):
        # A suite .shed.yml gives several repositories that share the files.
        with self._isolate_repo("multi_repos_flat_flag_suite") as f:
            _write_data_table_repo(f, ["s"], [])
            result = self._check_exit_code(["shed_lint", "--skip", "shed_remote_repository_url"], exit_code=1)
            assert result.output.count("Linting repository") == 3
            assert result.output.count("tool-data/test_table.loc.sample line 6") == 1

    def test_tool_data_tables_skip(self):
        with self._isolate_repo("single_tool") as f:
            _write_data_table_repo(f, ["s"], [])
            self._check_exit_code(
                ["shed_lint", "--skip", "shed_remote_repository_url,tool_data_tables"],
                exit_code=0,
            )


def _write_data_table_repo(
    path,
    sample_lines,
    test_lines,
    columns="<columns>value, name, len_path</columns>",
    separator=None,
    sample_dir="tool-data",
    sample_config_dir=".",
    test_config_dir=".",
    comment_char="#",
):
    """Add a 3-column data table with a .loc.sample and a test .loc to a repository."""
    separator_attribute = f' separator="{separator}"' if separator else ""
    table = f"""<tables>
    <table name="test_table" comment_char="{comment_char}"{separator_attribute}>
        {columns}
        <file path="%s" />
    </table>
</tables>
"""
    for config_dir in (sample_config_dir, test_config_dir):
        os.makedirs(join(path, config_dir), exist_ok=True)
    with open(join(path, sample_config_dir, "tool_data_table_conf.xml.sample"), "w") as fh:
        fh.write(table % "tool-data/test_table.loc")
    # ${__HERE__} is the directory of the table config.
    test_loc = os.path.relpath(join("test-data", "test_table.loc"), test_config_dir)
    with open(join(path, test_config_dir, "tool_data_table_conf.xml.test"), "w") as fh:
        fh.write(table % f"${{__HERE__}}/{test_loc}")
    os.makedirs(join(path, sample_dir), exist_ok=True)
    header = "{0}This is a sample file.\n{0}\n{0}<value>\t\t<name>\t\t<len_path>\n{0}\n{0}\n".format(comment_char)
    with open(join(path, sample_dir, "test_table.loc.sample"), "w") as fh:
        fh.write(header + "".join(f"{line}\n" for line in sample_lines))
    with open(join(path, "test-data", "test_table.loc"), "w") as fh:
        fh.write("".join(f"{line}\n" for line in test_lines))
