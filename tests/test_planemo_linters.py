from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import pytest
from galaxy.tool_util.lint import (
    lint_tool_source_with_modules,
    LintContext,
)
from galaxy.tool_util.parser import get_tool_source

from planemo.lint import build_lint_args
from planemo.linters import (
    biocontainer_registered,
    conda_requirements,
    doi,
    security,
    urls,
)
from planemo.shed_lint import (
    lint_shed_version,
    lint_tool_dependencies_urls,
    REPOSITORY_LINTER_NAMES,
)
from .test_utils import (
    PROJECT_TEMPLATES_DIR,
    TEST_REPOS_DIR,
    TEST_TOOLS_DIR,
)


def _tool_source(directory, name):
    return get_tool_source(str(Path(directory) / name))


def _messages(lint_ctx):
    return [(message.level, message.message, message.linter) for message in lint_ctx.message_list]


def test_doi_linter_checks_each_citation_once():
    tool_source = _tool_source(TEST_TOOLS_DIR, "invalid_doi.xml")
    responses = [mock.Mock(status_code=200), mock.Mock(status_code=404)]
    lint_ctx = LintContext("all")

    with mock.patch("planemo.linters.doi.requests.get", side_effect=responses) as get:
        lint_tool_source_with_modules(lint_ctx, tool_source, [doi])

    assert get.call_count == 2
    assert all(call.kwargs["timeout"] == 5 for call in get.call_args_list)
    assert _messages(lint_ctx) == [
        ("error", "doi:10.1101/666666 is not a valid DOI", "DoiInvalid"),
        (
            "error",
            "doi:10.1101/014043 is valid, but Galaxy expects DOI without 'doi:' prefix",
            "DoiPrefix",
        ),
    ]


def test_doi_linter_can_be_skipped_by_module_name():
    tool_source = _tool_source(TEST_TOOLS_DIR, "invalid_doi.xml")
    lint_ctx = LintContext("all", skip_types=["doi"])

    with mock.patch("planemo.linters.doi.requests.get") as get:
        lint_tool_source_with_modules(lint_ctx, tool_source, [doi])

    get.assert_not_called()
    assert lint_ctx.message_list == []


def test_doi_linter_reports_request_failures_without_crashing():
    tool_source = _tool_source(TEST_TOOLS_DIR, "invalid_doi.xml")
    lint_ctx = LintContext("all")

    with mock.patch(
        "planemo.linters.doi.requests.get",
        side_effect=doi.requests.exceptions.ConnectionError("offline"),
    ) as get:
        lint_tool_source_with_modules(lint_ctx, tool_source, [doi])

    assert get.call_count == 2
    assert _messages(lint_ctx) == [
        (
            "warning",
            "Error 'offline' accessing https://doi.org/10.1101/014043",
            "DoiUnexpectedResponse",
        ),
        (
            "warning",
            "Error 'offline' accessing https://doi.org/10.1101/666666",
            "DoiUnexpectedResponse",
        ),
    ]


def test_url_linter_checks_each_help_url_once():
    tool_source = _tool_source(TEST_TOOLS_DIR, "url.xml")
    response = mock.Mock(status_code=200)
    response.iter_content.side_effect = lambda _: iter([b"content"])
    lint_ctx = LintContext("all")

    with mock.patch("planemo.lint.requests.get", return_value=response) as get:
        lint_tool_source_with_modules(lint_ctx, tool_source, [urls])

    assert get.call_count == 2
    assert all(call.kwargs["timeout"] == 5 for call in get.call_args_list)
    assert _messages(lint_ctx) == [
        ("info", "URL OK http://galaxyproject.org/", "URLValid"),
        ("info", "URL OK https://galaxyproject.org/", "URLValid"),
    ]


def test_tool_dependency_url_linter_reuses_hardened_url_check():
    realized_repository = SimpleNamespace(real_path=str(Path(TEST_REPOS_DIR) / "package_1"))
    response = mock.Mock(status_code=200)
    response.iter_content.side_effect = lambda _: iter([b"content"])
    lint_ctx = LintContext("all")

    with mock.patch("planemo.lint.requests.get", return_value=response) as get:
        lint_tool_dependencies_urls(realized_repository, lint_ctx)

    assert get.call_count == 5
    assert all(call.kwargs["timeout"] == 5 for call in get.call_args_list)
    assert all(message.level == "info" for message in lint_ctx.message_list)


def test_repository_linter_names_are_valid_skip_targets():
    ctx = mock.Mock(global_config={})

    with mock.patch("planemo.lint.error") as error:
        lint_args = build_lint_args(
            ctx,
            skip=["shed_remote_repository_url"],
            extra_linter_names=REPOSITORY_LINTER_NAMES,
        )

    error.assert_not_called()
    assert lint_args["skip_types"] == ["shed_remote_repository_url"]


def test_conda_linter_checks_each_requirement_once():
    tool_source = _tool_source(TEST_TOOLS_DIR, "bwa_invalid_version.xml")
    lint_ctx = LintContext("all")

    with mock.patch("planemo.linters.conda_requirements.best_practice_search", return_value=(None, None)) as search:
        lint_tool_source_with_modules(lint_ctx, tool_source, [conda_requirements])

    search.assert_called_once()
    assert _messages(lint_ctx) == [
        (
            "warning",
            "Requirement [bwa@0.4.12] doesn't match any recipe in a best practice "
            "Conda channel [['conda-forge', 'bioconda']].",
            "CondaRequirementMissing",
        )
    ]


def test_conda_linter_distinguishes_inexact_from_missing_requirements():
    tool_source = _tool_source(TEST_TOOLS_DIR, "bwa_invalid_version.xml")
    lint_ctx = LintContext("all")
    best_hit = {"channel": "bioconda", "version": "0.7.10"}

    with mock.patch(
        "planemo.linters.conda_requirements.best_practice_search",
        return_value=(best_hit, False),
    ) as search:
        lint_tool_source_with_modules(lint_ctx, tool_source, [conda_requirements])

    search.assert_called_once()
    assert _messages(lint_ctx) == [
        (
            "warning",
            "Requirement [bwa@0.4.12] doesn't exactly match available version "
            "[0.7.10] in best practice Conda channel [bioconda].",
            "CondaRequirementInexact",
        )
    ]


def test_conda_linter_reports_missing_requirements_without_searching():
    tool_source = _tool_source(TEST_TOOLS_DIR, "bwa_without_requirements.xml")
    lint_ctx = LintContext("all")

    with mock.patch("planemo.linters.conda_requirements.best_practice_search") as search:
        lint_tool_source_with_modules(lint_ctx, tool_source, [conda_requirements])

    search.assert_not_called()
    assert _messages(lint_ctx) == [
        (
            "warning",
            "No valid package requirement tags found to check against Conda.",
            "CondaRequirementsMissing",
        )
    ]


def test_biocontainer_linter_resolves_requirement_set_once():
    tool_source = _tool_source(Path(PROJECT_TEMPLATES_DIR) / "seqtk_complete", "seqtk_seq.xml")
    lint_ctx = LintContext("all")

    with mock.patch(
        "planemo.linters.biocontainer_registered.mulled_container_name",
        return_value="quay.io/biocontainers/seqtk:1.2",
    ) as resolve:
        lint_tool_source_with_modules(lint_ctx, tool_source, [biocontainer_registered])

    resolve.assert_called_once()
    assert _messages(lint_ctx) == [
        (
            "info",
            "BioContainer best-practice container found [quay.io/biocontainers/seqtk:1.2].",
            "BiocontainerValid",
        )
    ]


def test_biocontainer_linter_reports_missing_requirements_without_resolving():
    tool_source = _tool_source(TEST_TOOLS_DIR, "bwa_without_requirements.xml")
    lint_ctx = LintContext("all")

    with mock.patch("planemo.linters.biocontainer_registered.mulled_container_name") as resolve:
        lint_tool_source_with_modules(lint_ctx, tool_source, [biocontainer_registered])

    resolve.assert_not_called()
    assert _messages(lint_ctx) == [
        (
            "warning",
            "No valid package requirement tags found to infer BioContainer from.",
            "BiocontainerRequirementsMissing",
        )
    ]


def test_biocontainer_linter_reports_missing_container_once():
    tool_source = _tool_source(Path(PROJECT_TEMPLATES_DIR) / "seqtk_complete", "seqtk_seq.xml")
    lint_ctx = LintContext("all")

    with mock.patch(
        "planemo.linters.biocontainer_registered.mulled_container_name",
        return_value=None,
    ) as resolve:
        lint_tool_source_with_modules(lint_ctx, tool_source, [biocontainer_registered])

    resolve.assert_called_once()
    assert _messages(lint_ctx) == [
        (
            "warning",
            "Failed to find a BioContainer registered for these requirements.",
            "BiocontainerMissing",
        )
    ]


def test_security_linter_flags_raw_identifier():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_raw_identifier.xml")
    lint_ctx = LintContext("all")

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    assert _messages(lint_ctx) == [
        (
            "info",
            "$collection1.name is the raw element identifier of the collection (line 3 of <command>); consider "
            "$collection1.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
        (
            "info",
            "$pair.name is the raw element identifier of the collection (line 5 of <command>); consider "
            "$pair.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
        (
            "info",
            "$collection1.keys() returns raw element identifiers (line 7 of <command>); clean each key before interpolating it",
            "SecurityRawCollectionName",
        ),
        (
            "info",
            r"Raw value of $collection1.element_identifier reaches the command (line 2 of <command>); consider "
            r"$collection1.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_flags_disabled_sanitization():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_sanitize_disabled.xml")
    lint_ctx = LintContext("all")

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    assert _messages(lint_ctx) == [
        (
            "info",
            "Sanitizer for param 'permissive_text' allows shell metacharacters (''') and the value is used "
            "inside single quotes (line 2 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
        (
            "info",
            "Sanitization is disabled for param 'free_text' (<sanitizer sanitize=\"false\"/>); any "
            "character can reach the command, restrict the valid characters or clean the value at use",
            "SecuritySanitizerDisabled",
        ),
        (
            "info",
            '<options sanitize="false"/> disables sanitization for all tool inputs; any character '
            "can reach the command, remove it or clean values at use",
            "SecurityToolSanitizeOff",
        ),
    ]


def test_security_linter_flags_column_and_tag_values():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_data_column_group_tag.xml")
    lint_ctx = LintContext("all")

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    assert _messages(lint_ctx) == [
        (
            "info",
            "Raw value of data_column param 'columnvalue' reaches the command (line 3 of <command>); Galaxy "
            "sanitizes only a plain placeholder, not .value, iterated values or Python expressions: clean the "
            "value before interpolating it",
            "SecurityDataColumn",
        ),
        (
            "info",
            "Raw value of group_tag param 'tagvalue' reaches the command (line 2 of <command>); Galaxy "
            "sanitizes only a plain placeholder, not .value, iterated values or Python expressions: clean the "
            "value before interpolating it",
            "SecurityGroupTag",
        ),
    ]


def test_security_linter_flags_unquoted_text():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_unquoted_param.xml")
    lint_ctx = LintContext("all")

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    # 'checked_text' is restricted by a regex validator and not reported.
    assert _messages(lint_ctx) == [
        (
            "info",
            "Value of text param 'textparam' is interpolated unquoted in the command (line 2 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_stays_quiet_on_clean_tool():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_clean_tool.xml")
    lint_ctx = LintContext("all")

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    assert lint_ctx.message_list == []


def test_security_linter_can_be_skipped_by_module_name():
    tool_source = _tool_source(TEST_TOOLS_DIR, "security_raw_identifier.xml")
    lint_ctx = LintContext("all", skip_types=["security"])

    lint_tool_source_with_modules(lint_ctx, tool_source, [security])

    assert lint_ctx.message_list == []


SECURITY_LOOP_TOOL = """<tool id="security_loop_scope" name="Security Loop Scope" version="1.0">
    <command><![CDATA[
{command}
    ]]></command>
    <inputs>
        <param name="coll" type="data_collection" collection_type="list:paired"/>
        <repeat name="rep" title="r">
            <param name="txt" type="text"/>
        </repeat>
    </inputs>
    <outputs />
</tool>
"""


def _lint_loop_tool(tmp_path, command):
    (tmp_path / "loop_tool.xml").write_text(SECURITY_LOOP_TOOL.format(command=command))
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "loop_tool.xml"), [security])
    return _messages(lint_ctx)


@pytest.mark.parametrize(
    "command, name_line, txt_line",
    [
        pytest.param(
            "#for $i in $coll:\necho '${i.name}';\n#end for\n#for $i in $rep:\ntool --opt $i.txt;\n#end for",
            3,
            6,
            id="collection-loop-then-repeat-loop",
        ),
        pytest.param(
            "#for $i in $rep:\ntool --opt $i.txt;\n#end for\n#for $i in $coll:\necho '${i.name}';\n#end for",
            6,
            3,
            id="repeat-loop-then-collection-loop",
        ),
        pytest.param(
            "#for $n, $i in enumerate($coll):\necho '${i.name}' $n;\n#end for\n"
            "#for $i in $rep:\ntool --opt $i.txt;\n#end for",
            3,
            6,
            id="enumerate-loop-then-repeat-loop",
        ),
    ],
)
def test_security_linter_scopes_loop_variables_to_their_body(tmp_path, command, name_line, txt_line):
    assert _lint_loop_tool(tmp_path, command) == [
        (
            "info",
            f"$i.name is the raw element identifier of the collection (line {name_line} of <command>); "
            "consider $i.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
        (
            "info",
            f"Value of text param 'rep.txt' is interpolated unquoted in the command (line {txt_line} of "
            "<command>); default sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


# Cheetah compiles #for into a Python for, so a loop variable keeps its last
# value after #end for, until a later loop binds the same name again.
@pytest.mark.parametrize(
    "command, name_line",
    [
        pytest.param(
            "#for $i in $coll:\necho hi;\n#end for\necho '$i.name';",
            5,
            id="reference-after-loop",
        ),
        pytest.param(
            "#for $i in $coll:\necho hi;\n#end for\n#for $j in $rep:\necho hi;\n#end for\necho '$i.name';",
            8,
            id="reference-after-loop-of-another-variable",
        ),
        pytest.param(
            "#for $i in $rep:\necho hi;\n#end for\n#for $i in $coll:\necho hi;\n#end for\necho '$i.name';",
            8,
            id="later-loop-rebinds-the-name",
        ),
        pytest.param(
            # After the inner #end for, $i holds the last collection element,
            # not the outer repeat, so $i.txt no longer reaches rep.txt.
            "#for $i in $rep:\n#for $i in $coll:\necho '${i.name}';\n#end for\ntool --opt $i.txt;\n#end for",
            4,
            id="inner-loop-shadows-outer-variable",
        ),
    ],
)
def test_security_linter_keeps_loop_variable_bound_after_its_loop(tmp_path, command, name_line):
    assert _lint_loop_tool(tmp_path, command) == [
        (
            "info",
            f"$i.name is the raw element identifier of the collection (line {name_line} of <command>); "
            "consider $i.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
    ]


@pytest.mark.parametrize(
    "command",
    [
        pytest.param(
            "#for $i in $coll:\n#for $i in range(3):\necho '${i.name}';\n#end for\n#end for",
            id="inner-loop-of-unknown-form-shadows-outer-variable",
        ),
        pytest.param(
            "#for $i in $rep:\ntool --opt '$i.txt';\n#end for\n#for $i in $coll:\ntool --opt $i.txt;\n#end for",
            id="same-name-in-another-loop-is-another-value",
        ),
        pytest.param(
            "#for $i in $coll:\necho hi;\n#end for\n#for $i in $rep:\necho hi;\n#end for\necho '$i.name';",
            id="later-loop-rebinds-the-name-to-a-repeat",
        ),
        pytest.param(
            "echo '$i.name';\n#for $i in $coll:\necho hi;\n#end for",
            id="reference-before-loop",
        ),
        pytest.param(
            "#* #for $i in $coll: *#\n## #for $i in $coll:\n# for $i in $coll:\necho '$i.name';",
            id="commented-out-or-literal-for-binds-nothing",
        ),
    ],
)
def test_security_linter_resolves_loop_variables_only_where_bound(tmp_path, command):
    assert _lint_loop_tool(tmp_path, command) == []


def test_security_loop_bindings_persist_after_their_loop():
    # Loop variables keep their last value after #end for, so past the inner
    # loop's body start every position sees the bindings of both loops.
    text = "$a\n#for $a in $coll:\n## end for comment\n#for $b in $a:\n$b\n#end for\n$a\n#end for\n$a\n"

    scopes = security._loop_bindings(text)

    def bindings_at(pos):
        scope = security._scope_at(scopes, pos)
        return (scope.bindings, scope.depths) if scope else None

    both = ({"a": "coll", "b": "coll"}, {"a": 1, "b": 2})
    assert bindings_at(text.index("$a\n")) is None
    assert bindings_at(text.index("## end")) == ({"a": "coll"}, {"a": 1})
    assert bindings_at(text.index("$b\n")) == both
    assert bindings_at(text.index("$a\n#end for")) == both
    assert bindings_at(text.rindex("$a")) == both


SECURITY_TEMPLATE_TOOL = """<tool id="security_template_tool" name="Security Template Tool" version="1.0">
    <command><![CDATA[
{command}
    ]]></command>
    <inputs>
{inputs}
    </inputs>
    <outputs />
</tool>
"""


def _lint_template_tool(tmp_path, command, inputs):
    (tmp_path / "template_tool.xml").write_text(SECURITY_TEMPLATE_TOOL.format(command=command, inputs=inputs))
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "template_tool.xml"), [security])
    return _messages(lint_ctx)


def test_security_linter_ignores_name_on_plain_data_input(tmp_path):
    # .name on a plain data param is the sanitized upload name, not a raw
    # element identifier, so it is not flagged.
    messages = _lint_template_tool(
        tmp_path,
        "ln -s '$input1.name' 'out/'",
        '<param name="input1" type="data" format="txt"/>',
    )

    assert messages == []


def test_security_linter_ignores_if_conditions_but_not_bodies(tmp_path):
    # References in a Cheetah #if condition are not shell commands, but the
    # body of the directive is. The condition holds a collection name so that
    # treating the condition as shell text fails this test.
    messages = _lint_template_tool(
        tmp_path,
        "#if $coll.name:\ntool --opt $txt;\n#end if",
        '<param name="coll" type="data_collection" collection_type="list"/>' '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 3 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_cheetah_line_comment_silences_only_its_line(tmp_path):
    # A ## comment renders nothing on its own line; the next line still runs.
    messages = _lint_template_tool(
        tmp_path,
        "## note\ntool --opt $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 3 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_block_comment_is_inert(tmp_path):
    # A #* ... *# comment renders nothing, so a reference inside it is not
    # reported, while the line after it is.
    messages = _lint_template_tool(
        tmp_path,
        "#* '$coll.element_identifier' *#\ntool --opt $txt",
        '<param name="coll" type="data_collection" collection_type="list"/>' '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 3 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_only_treats_word_boundary_hash_as_comment(tmp_path):
    # A # in the middle of a word is a literal character, not a comment.
    messages = _lint_template_tool(
        tmp_path,
        "tool --comment=# --opt $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 2 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_bash_comment_silences_rest_of_line_only(tmp_path):
    # A bash comment hides what follows it on the same line, but the next
    # line of the rendered script still runs.
    messages = _lint_template_tool(
        tmp_path,
        "echo hi # '$coll.element_identifier'\ntool --opt $txt",
        '<param name="coll" type="data_collection" collection_type="list"/>' '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 3 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_flags_brace_reference(tmp_path):
    # ${txt} is another way to reference a parameter value.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt ${txt}",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 2 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_flags_shlex_quote_inside_quotes(tmp_path):
    # Inside quotes, shlex.quote's output breaks out of the surrounding
    # context, so the call is not recognized as cleaning.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$( shlex.quote($coll.element_identifier) )'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == [
        (
            "info",
            r"Raw value of $coll.element_identifier reaches the command (line 2 of <command>); consider "
            r"$coll.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_flags_disabled_sanitization_on_hidden_param(tmp_path):
    # Hidden params carry user-controlled values, so their sanitization is
    # checked like any other text-like param.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $h",
        '<param name="h" type="hidden"><sanitizer sanitize="false"/></param>',
    )

    assert messages == [
        (
            "info",
            "Sanitization is disabled for param 'h' (<sanitizer sanitize=\"false\"/>); any "
            "character can reach the command, restrict the valid characters or clean the value at use",
            "SecuritySanitizerDisabled",
        ),
    ]


def test_security_linter_binds_enumerate_variables(tmp_path):
    # The enumerate() form binds the value variable to the collection on its
    # own, without a second loop.
    messages = _lint_loop_tool(tmp_path, "#for $n, $i in enumerate($coll):\necho '$i.name' '$n';\n#end for")

    assert messages == [
        (
            "info",
            "$i.name is the raw element identifier of the collection (line 3 of <command>); consider "
            "$i.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
    ]


def test_security_linter_derives_param_name_from_argument(tmp_path):
    # A param declared only with argument= is registered under the name
    # Galaxy derives from the flag.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $my_opt",
        '<param argument="--my-opt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'my_opt' is interpolated unquoted in the command (line 2 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_flags_valid_character_that_is_also_mapped(tmp_path):
    # A character in the valid set passes through even when the mapping would
    # rewrite it: Galaxy checks the valid set first.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$txt'",
        '<param name="txt" type="text"><sanitizer>\n'
        '<valid initial="default"><add value="&apos;"/></valid>\n'
        '<mapping initial="default"/>\n'
        "</sanitizer></param>",
    )

    assert messages == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters (''') and the value is used inside "
            "single quotes (line 2 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_flags_mapping_target_metacharacter(tmp_path):
    # The mapping target is emitted verbatim for values that are not in the
    # valid set, so a metacharacter target reaches the command.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$txt'",
        '<param name="txt" type="text"><sanitizer>\n'
        '<mapping initial="none"><add source="&apos;" target="&apos;"/></mapping>\n'
        "</sanitizer></param>",
    )

    assert messages == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters (''') and the value is used inside "
            "single quotes (line 2 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_flags_dangerous_invalid_char_despite_mapping(tmp_path):
    # invalid_char is emitted for every character that is neither valid nor
    # mapped, so it reaches the command regardless of the mapping.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$txt'",
        '<param name="txt" type="text"><sanitizer invalid_char="&apos;">\n'
        '<mapping initial="default"/>\n'
        "</sanitizer></param>",
    )

    assert messages == [
        (
            "info",
            "invalid_char for param 'txt' contains a shell metacharacter and the value is used inside "
            "single quotes (line 2 of <command>); invalid input characters are rewritten to it",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_accepts_word_class_validator_with_dots(tmp_path):
    # Word and digit escapes, dots and dashes stay safe in a validator class,
    # while whitespace escapes do not (see the backslash-s case above).
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $txt",
        r'<param name="txt" type="text"><validator type="regex">^[\w.-]+$</validator></param>',
    )

    assert messages == []


def test_security_linter_flags_validator_with_whitespace_escape(tmp_path):
    # \s allows the spaces that unquoted interpolation relies on, so it does
    # not restrict the param to safe characters.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $txt",
        r'<param name="txt" type="text"><validator type="regex">^[\w\s]+$</validator></param>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 2 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_flags_unsafe_re_sub_class(tmp_path):
    # A re.sub class that keeps shell metacharacters behind (;) is not
    # recognized as cleaning.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt '$( re.sub(r'[^\\w;]', '_', $coll.element_identifier) )'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == [
        (
            "info",
            r"Raw value of $coll.element_identifier reaches the command (line 2 of <command>); consider "
            r"$coll.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_cheetah_comments_inside_quotes_do_not_flip_quote_state(tmp_path):
    # Cheetah removes ## and #* comments wherever they appear, even between
    # shell quotes, so their quotes cannot pair with the shell's: an
    # apostrophe inside a comment must not close the surrounding quote.
    # P1: the ## comment's apostrophe must not close the awk script's quote,
    # which would leave $txt quoted and hide the finding.
    messages = _lint_template_tool(
        tmp_path,
        "awk '\n## skip the header, it's not data\nNR > 1 { print }\n' $txt > out.txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 5 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]

    # Same for a #* block comment.
    messages = _lint_template_tool(
        tmp_path,
        "awk '\n#* it's a block *#\nNR > 1\n' $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 5 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_comment_apostrophe_keeps_shlex_quote_untrusted(tmp_path):
    # The comment's apostrophe must not make a later shlex.quote(...) call
    # look like it sits outside quotes: it does not, so the call is not
    # recognized as cleaning and the raw identifier is reported.
    messages = _lint_template_tool(
        tmp_path,
        "python -c '\n## it's fine\nprint(1)\n' && echo '$( shlex.quote($coll.element_identifier) )'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == [
        (
            "info",
            r"Raw value of $coll.element_identifier reaches the command (line 5 of <command>); consider "
            r"$coll.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_directive_line_inside_quotes_does_not_flip_quote_state(tmp_path):
    # Cheetah processes its directives everywhere, so a #set line between
    # shell quotes (holding an apostrophe) renders nothing: the following
    # $txt stays unquoted and the directive's quotes cannot pair with it.
    messages = _lint_template_tool(
        tmp_path,
        "python3 -c '\n#set $q = \"it's\"\nprint(1)\n' $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 5 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_cheetah_comment_inside_quotes_hides_reference(tmp_path):
    # A ## comment between double quotes renders nothing (Cheetah does not
    # know about shell quotes), so the reference inside it is not reported.
    messages = _lint_template_tool(
        tmp_path,
        'echo "x ## $coll.element_identifier"',
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == []


def test_security_linter_unknown_hash_word_is_bash_comment(tmp_path):
    # A word after # that is no Cheetah directive name is passed through by
    # Cheetah and starts a bash comment, so the rest of the line is inert.
    messages = _lint_template_tool(
        tmp_path,
        "tool #x '$coll.element_identifier'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == []


def test_security_linter_binds_loop_variables_without_dollar(tmp_path):
    # Cheetah accepts '#for i in $coll:' without the $ on the loop variable.
    messages = _lint_template_tool(
        tmp_path,
        "#for i in $coll:\necho '$i.name';\n#end for",
        '<param name="coll" type="data_collection" collection_type="list:paired"/>',
    )

    assert messages == [
        (
            "info",
            "$i.name is the raw element identifier of the collection (line 3 of <command>); consider "
            "$i.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
    ]


def test_security_linter_binds_enumerate_variables_without_dollar(tmp_path):
    # The enumerate() form binds both loop variables without the $.
    messages = _lint_template_tool(
        tmp_path,
        "#for n, i in enumerate($coll):\necho '$i.name' $n;\n#end for",
        '<param name="coll" type="data_collection" collection_type="list:paired"/>',
    )

    assert messages == [
        (
            "info",
            "$i.name is the raw element identifier of the collection (line 3 of <command>); consider "
            "$i.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        ),
    ]


def test_security_linter_midword_cheetah_comment_silences_its_line(tmp_path):
    # Cheetah starts a ## comment wherever one appears, not only at a word
    # boundary: everything after it on the line renders nothing.
    messages = _lint_template_tool(
        tmp_path,
        "tool --x=1## '$coll.element_identifier'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == []

    # ... and its quotes cannot pair with later shell quotes.
    messages = _lint_template_tool(
        tmp_path,
        "tool --x=1## don't\ntool --opt $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 3 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_flags_mapping_target_metacharacter_from_safe_source(tmp_path):
    # A mapped character whose source is not itself a metacharacter still
    # emits its target verbatim for values that are not in the valid set.
    messages = _lint_template_tool(
        tmp_path,
        'echo "$txt"',
        '<param name="txt" type="text"><sanitizer><mapping initial="none">'
        '<add source="@" target="$"/></mapping></sanitizer></param>',
    )

    assert messages == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters ('$') and the value is used inside "
            "double quotes (line 2 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_flags_multicharacter_invalid_char(tmp_path):
    # An invalid_char holding several characters is dangerous when any of
    # them is a shell metacharacter.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$txt'",
        '<param name="txt" type="text"><sanitizer invalid_char="&apos;;"/></param>',
    )

    assert messages == [
        (
            "info",
            "invalid_char for param 'txt' contains a shell metacharacter and the value is used inside "
            "single quotes (line 2 of <command>); invalid input characters are rewritten to it",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_flags_re_sub_with_trailing_anchor(tmp_path):
    # A re.sub pattern that only starts with the safe class keeps other
    # characters (here through the $ anchor) in place, so it is not cleaning.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt '$( re.sub(r'[^\\w.-]+$', '', $coll.element_identifier) )'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == [
        (
            "info",
            r"Raw value of $coll.element_identifier reaches the command (line 2 of <command>); consider "
            r"$coll.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_bash_comment_apostrophe_keeps_shlex_quote_untrusted(tmp_path):
    # A bash comment only affects its own line, and its quotes are not
    # rendered: the apostrophe in '# don't touch' must not pair with the
    # quote around the shlex.quote call on the next line, which stays inside
    # quotes and is not recognized as cleaning.
    messages = _lint_template_tool(
        tmp_path,
        "# don't touch\necho '$( shlex.quote($coll.element_identifier) )'",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == [
        (
            "info",
            r"Raw value of $coll.element_identifier reaches the command (line 3 of <command>); consider "
            r"$coll.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. "
            r"re.sub(r'[^\w.-]', '_', ...), before interpolating",
            "SecurityRawIdentifier",
        ),
    ]


def test_security_linter_accepts_unquoted_shlex_quote(tmp_path):
    # An unquoted shlex.quote call is the recognized cleaning idiom.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $( shlex.quote($coll.element_identifier) )",
        '<param name="coll" type="data_collection" collection_type="list"/>',
    )

    assert messages == []


# The common IUC sanitizer: every printable character except the single quote.
PRINTABLE_NO_QUOTE_PARAM = (
    '<param name="txt" type="hidden"><sanitizer>'
    '<valid initial="string.printable"><remove value="&apos;"/></valid>'
    "</sanitizer></param>"
)


# The full set of metacharacters minus the single quote, which the sanitizer removes.
FULL_SET = "('\"#$&;<>\\`|') and the value is used "


@pytest.mark.parametrize(
    "command, expected",
    [
        pytest.param("echo '$txt'", None, id="single-quotes-only-need-the-quote"),
        pytest.param(
            'echo "$txt"',
            "('\"$\\`') and the value is used inside double quotes (line 2 of <command>)",
            id="double-quotes-need-expansion-characters",
        ),
        pytest.param(
            "echo $txt",
            "('\"#$&;<>\\`|') and the value is used unquoted (line 2 of <command>)",
            id="unquoted-needs-every-metacharacter",
        ),
        pytest.param(
            "#set $v = $txt\necho '$v'",
            "('\"#$&;<>\\`|') and the value is used in a Cheetah directive (line 2 of <command>)",
            id="directive-use-can-flow-anywhere",
        ),
        pytest.param(
            "echo '$txt'\necho \"$txt\"",
            "('\"$\\`') and the value is used inside double quotes (line 3 of <command>)",
            id="location-is-the-first-unsafe-use",
        ),
        pytest.param(
            'echo "${txt}"\necho "$txt"',
            "('\"$\\`') and the value is used inside double quotes (line 2 of <command>)",
            id="location-is-the-first-use-whatever-its-form",
        ),
        pytest.param("echo hi", None, id="value-not-used-in-command"),
        pytest.param("#if $txt == 'a':\necho hi\n#end if", None, id="condition-is-not-rendered"),
        pytest.param("echo $( re.sub(r'[^\\w.-]', '_', str($txt)) )", None, id="cleaned-value"),
        pytest.param(
            "sh -c 'echo $txt'",
            FULL_SET + "in a string that another shell or interpreter parses again (line 2 of <command>)",
            id="sh-c-parses-its-argument-again",
        ),
        pytest.param(
            'echo "\\$(cat $txt)"',
            FULL_SET + "in a string that another shell or interpreter parses again (line 2 of <command>)",
            id="command-substitution-parses-again",
        ),
        pytest.param(
            "python -c '\nprint(\"$txt\")\n'",
            FULL_SET + "in a string that another shell or interpreter parses again (line 3 of <command>)",
            id="inline-script-opened-on-an-earlier-line",
        ),
        pytest.param(
            "perl -n\n-e '$txt'",
            FULL_SET + "in a string that another shell or interpreter parses again (line 3 of <command>)",
            id="interpreter-named-on-an-earlier-line-of-the-command",
        ),
        pytest.param(
            "python -c 'print(1)' && echo '$txt'",
            None,
            id="interpreter-of-a-previous-command-does-not-count",
        ),
        pytest.param(
            'echo "${txt.strip()}"',
            FULL_SET + "in a form the linter cannot follow (line 2 of <command>)",
            id="unrecognized-reference-gets-the-full-set",
        ),
        pytest.param(
            "echo '$getVar(\"txt\")'",
            FULL_SET + "in a form the linter cannot follow (line 2 of <command>)",
            id="lookup-by-name-gets-the-full-set",
        ),
        pytest.param(
            "#if $txt: echo $txt",
            FULL_SET + "unquoted (line 2 of <command>)",
            id="one-line-condition-renders-its-body",
        ),
        pytest.param(
            "echo #if $txt then $txt else ''#",
            FULL_SET + "in a Cheetah directive (line 2 of <command>)",
            id="inline-condition-renders-its-value",
        ),
        pytest.param(
            'echo don\'t\necho "$txt"',
            FULL_SET + "in a template whose quotes do not balance (line 3 of <command>)",
            id="unbalanced-quotes-get-the-full-set",
        ),
    ],
)
def test_security_linter_permissive_sanitizer_depends_on_use(tmp_path, command, expected):
    # Only characters that can escape the shell context of a use are reported.
    # (Raw reads such as ${txt.strip()} have their own check.)
    messages = [
        message
        for message in _lint_template_tool(tmp_path, command, PRINTABLE_NO_QUOTE_PARAM)
        if message[2] != "SecurityRawParamValue"
    ]

    if expected is None:
        assert messages == []
    else:
        assert messages == [
            (
                "info",
                f"Sanitizer for param 'txt' allows shell metacharacters {expected}; restrict the valid "
                "characters or clean the value at use",
                "SecurityPermissiveSanitizer",
            ),
        ]


def test_security_linter_does_not_report_newline(tmp_path):
    # Galaxy replaces every newline of the rendered command line with a space
    # before running it, so a newline in a value is plain whitespace.
    messages = _lint_template_tool(
        tmp_path,
        "tool --opt $txt",
        '<param name="txt" type="hidden"><sanitizer><valid initial="default"><add value="&#10;"/></valid>'
        "</sanitizer></param>",
    )

    assert messages == []


def test_security_linter_ignores_invalid_char_safe_in_its_context(tmp_path):
    # A single quote cannot end a double-quoted string.
    messages = _lint_template_tool(
        tmp_path,
        'echo "$txt"',
        '<param name="txt" type="text"><sanitizer invalid_char="&apos;"/></param>',
    )

    assert messages == []


@pytest.mark.parametrize(
    "line",
    ['#elif $c == "it\'s":', "#continue it's", "#except it's", "#finally it's", "#super it's", "#@decorator it's"],
)
def test_security_linter_directive_inside_quotes_does_not_flip_quote_state(tmp_path, line):
    # Cheetah processes these directives even inside shell quotes, so the
    # apostrophe on their line never reaches the shell and the quote closes on
    # the next line.
    messages = _lint_template_tool(
        tmp_path,
        f"echo 'start\n{line}\n' && tool $txt",
        '<param name="txt" type="text"/><param name="c" type="text"/>',
    )

    assert messages == [
        (
            "info",
            "Value of text param 'txt' is interpolated unquoted in the command (line 4 of <command>); default "
            "sanitization still allows spaces, quote it or restrict the valid characters",
            "SecurityUnquotedParam",
        ),
    ]


def test_security_linter_bare_at_sign_is_not_a_directive(tmp_path):
    # '#@' only starts a Cheetah decorator when an identifier follows it, so
    # here the apostrophe is shell text and closes the quote.
    messages = _lint_template_tool(
        tmp_path,
        "echo 'start\n#@ it's\n' && tool $txt",
        '<param name="txt" type="text"/>',
    )

    assert messages == []


def test_security_linter_skips_quotes_inside_cheetah_placeholders(tmp_path):
    # The quotes in ${t.replace('"', '')} are Python code that Cheetah
    # evaluates, so '$txt' stays inside single quotes. (The validator keeps
    # the raw read of t safe.)
    messages = _lint_template_tool(
        tmp_path,
        "echo \"${t.replace('\"', '')}\" '$txt'",
        PRINTABLE_NO_QUOTE_PARAM + '<param name="t" type="text"><validator type="regex">^[\\w]+$</validator></param>',
    )

    assert messages == []


def test_security_linter_reports_the_characters_of_the_worst_use(tmp_path):
    # ';' is harmless in the double-quoted use but not in the unquoted one, so
    # the unquoted use is the one reported, with the characters unsafe there.
    messages = _lint_template_tool(
        tmp_path,
        'echo "$txt"\ntool $txt',
        '<param name="txt" type="hidden"><sanitizer><valid initial="default">'
        '<add value="&quot;"/><add value=";"/></valid></sanitizer></param>',
    )

    assert messages == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters ('\";') and the value is used unquoted "
            "(line 3 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_reports_alias_of_a_conditional(tmp_path):
    # An alias of the conditional hides the reference from the linter, so the
    # use gets the full set instead of being dropped.
    messages = _lint_template_tool(
        tmp_path,
        "#set $r = $cond\necho '$r.txt'",
        '<conditional name="cond"><param name="sel" type="select"><option value="a">a</option></param>'
        '<when value="a">' + PRINTABLE_NO_QUOTE_PARAM + "</when></conditional>",
    )

    assert messages == [
        (
            "info",
            "Sanitizer for param 'cond.txt' allows shell metacharacters ('\"#$&;<>\\`|') and the value is used "
            "in a form the linter cannot follow (line 3 of <command>); restrict the valid characters or clean "
            "the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


def test_security_linter_reference_to_another_param_is_not_an_unknown_use(tmp_path):
    # $txt is the top-level param, recognized as such, so it is not taken for
    # an unrecognized use of cond.txt, whose only use is single-quoted.
    messages = _lint_template_tool(
        tmp_path,
        "echo '$cond.txt' \"$txt\"",
        '<conditional name="cond"><param name="sel" type="select"><option value="a">a</option></param>'
        '<when value="a">' + PRINTABLE_NO_QUOTE_PARAM + '</when></conditional><param name="txt" type="text"/>',
    )

    assert messages == []


def test_security_linter_escaped_dollar_is_not_a_placeholder(tmp_path):
    # \$( is a literal $( for Cheetah, so its parenthesis does not hide the
    # quote that closes the single-quoted string.
    messages = _lint_template_tool(tmp_path, "echo '\\$(x';\necho \"$txt\" ')'", PRINTABLE_NO_QUOTE_PARAM)

    assert messages == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters ('\"$\\`') and the value is used inside "
            "double quotes (line 3 of <command>); restrict the valid characters or clean the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


CONFIGFILE_TOOL = """<tool id="configfile_tool" name="Configfile Tool" version="1.0">
    <command><![CDATA[
Rscript '$script'
    ]]></command>
    <configfiles>
        <configfile name="script"><![CDATA[
groups <- c($txt)
        ]]></configfile>
    </configfiles>
    <inputs>
{inputs}
    </inputs>
    <outputs />
</tool>
"""


def test_security_linter_reports_use_in_configfile(tmp_path):
    # A configfile can be a script in any language that the command runs, so
    # a value used there gets the full set.
    (tmp_path / "configfile_tool.xml").write_text(CONFIGFILE_TOOL.format(inputs=PRINTABLE_NO_QUOTE_PARAM))
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "configfile_tool.xml"), [security])

    assert _messages(lint_ctx) == [
        (
            "info",
            "Sanitizer for param 'txt' allows shell metacharacters ('\"#$&;<>\\`|') and the value is used "
            'in a configfile (line 2 of <configfile name="script">); restrict the valid characters or clean '
            "the value at use",
            "SecurityPermissiveSanitizer",
        ),
    ]


SHED_VERSION_TOOL = """<tool id="shed_version_tool" name="Shed Version Tool" version="1.0+galaxy10">
    <command>echo hi</command>
    <inputs />
    <outputs />
</tool>
"""


@dataclass
class _ShedRepository:
    path: str
    owner: str = "iuc"
    name: str = "shed_version"


class _FakeShedRepositories:
    def __init__(self, ts_version):
        self.ts_version = ts_version

    def get_repositories(self, name, owner):
        return [{"name": name, "owner": owner}]

    def get_ordered_installable_revisions(self, name, owner):
        return ["abc123"]

    def get_repository_revision_install_info(self, name, owner, revision):
        return {}, {"valid_tools": [{"id": "shed_version_tool", "version": self.ts_version}]}, {}


class _FakeToolShed:
    def __init__(self, ts_version):
        self.repositories = _FakeShedRepositories(ts_version)


@pytest.mark.parametrize(
    "ts_version, expected",
    [
        ("1.0+galaxy9", []),
        (
            "1.0+galaxy10",
            [
                (
                    "error",
                    "shed_version_tool: version 1.0+galaxy10 is less or equal than version of the latest installable revision 1.0+galaxy10",
                    "ShedVersion",
                )
            ],
        ),
    ],
)
def test_shed_version_compares_galaxy_suffix_numerically(tmp_path, ts_version, expected):
    (tmp_path / "shed_version_tool.xml").write_text(SHED_VERSION_TOOL)
    lint_ctx = LintContext("all")

    with mock.patch("planemo.shed_lint.tool_shed_instance", return_value=_FakeToolShed(ts_version)):
        lint_ctx.lint("shed_version", lint_shed_version, _ShedRepository(str(tmp_path)))

    assert _messages(lint_ctx) == expected


TAG_PARAM = '<param name="tag" type="group_tag" data_ref="coll" multiple="true"/>'
TAG_INPUTS = '<param name="coll" type="data_collection" collection_type="list"/>' + TAG_PARAM


def _raw_tag_message(line, name):
    return (
        "info",
        f"Raw value of group_tag param '{name}' reaches the command (line {line} of <command>); Galaxy sanitizes "
        "only a plain placeholder, not .value, iterated values or Python expressions: clean the value before "
        "interpolating it",
        "SecurityGroupTag",
    )


@pytest.mark.parametrize(
    "command, inputs, expected",
    [
        # Galaxy renders the plain placeholder through to_param_dict_string,
        # which sanitizes it.
        pytest.param("echo '$tag'", TAG_INPUTS, None, id="plain-placeholder"),
        pytest.param("echo '${tag}'", TAG_INPUTS, None, id="plain-brace-placeholder"),
        pytest.param("#if $tag.value == 'x':\necho hi;\n#end if", TAG_INPUTS, None, id="condition"),
        pytest.param("echo '$tag.value'", TAG_INPUTS, (2, "tag"), id="value-attribute"),
        pytest.param("echo '${tag.value}'", TAG_INPUTS, (2, "tag"), id="value-attribute-in-braces"),
        pytest.param("#for $t in $tag:\necho '$t';\n#end for", TAG_INPUTS, (2, "tag"), id="iterated"),
        pytest.param("echo '${\",\".join($tag)}'", TAG_INPUTS, (2, "tag"), id="python-expression"),
        pytest.param("#set $v = $tag.value\necho '$v';", TAG_INPUTS, (2, "tag"), id="alias"),
        # str() calls the wrapper's __str__, which sanitizes like the placeholder.
        pytest.param("#set $v = str($tag)\necho '$v';", TAG_INPUTS, None, id="str-in-directive"),
        pytest.param("echo '${str( $tag ) + \"x\"}'", TAG_INPUTS, None, id="str-in-expression"),
        pytest.param("#set $v = str($tag.value)\necho '$v';", TAG_INPUTS, (2, "tag"), id="str-of-value"),
        pytest.param("#set $v = mystr($tag)\necho '$v';", TAG_INPUTS, (2, "tag"), id="other-call"),
        pytest.param(
            "#for $r in $rep:\necho '$r.tag';\n#end for",
            f'<repeat name="rep" title="r">{TAG_INPUTS}</repeat>',
            None,
            id="plain-placeholder-through-repeat",
        ),
        pytest.param(
            "#for $r in $rep:\necho '$r.tag.value';\n#end for",
            f'<repeat name="rep" title="r">{TAG_INPUTS}</repeat>',
            (3, "rep.tag"),
            id="value-attribute-through-repeat",
        ),
    ],
)
def test_security_linter_flags_only_raw_reads_of_group_tag(tmp_path, command, inputs, expected):
    messages = _lint_template_tool(tmp_path, command, inputs)
    assert messages == ([] if expected is None else [_raw_tag_message(*expected)])


def _collection_name_message(base, line):
    return (
        "info",
        f"${base}.name is the raw element identifier of the collection (line {line} of <command>); consider "
        f"${base}.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
        "SecurityRawCollectionName",
    )


def _collection_param(collection_type):
    attribute = "" if collection_type is None else f' collection_type="{collection_type}"'
    return f'<param name="coll" type="data_collection"{attribute}/>'


@pytest.mark.parametrize(
    "collection_type, command, expected",
    [
        # The collection's own name is its raw identifier, whatever its type.
        pytest.param("list", "echo '$coll.name';", ("coll", 2), id="collection-itself"),
        # Iterating a flat collection yields datasets, whose name Galaxy sanitizes.
        pytest.param("list", "#for $i in $coll:\necho '$i.name';\n#end for", None, id="list-element"),
        pytest.param("paired", "#for $i in $coll:\necho '$i.name';\n#end for", None, id="paired-element"),
        pytest.param("list", "#for $i in $coll:\necho '$i.keys()';\n#end for", None, id="list-element-keys"),
        # Iterating a nested collection yields sub-collections, whose name is raw.
        pytest.param("list:paired", "#for $i in $coll:\necho '$i.name';\n#end for", ("i", 3), id="sub-collection"),
        pytest.param(
            "list,list:paired", "#for $i in $coll:\necho '$i.name';\n#end for", ("i", 3), id="any-nested-alternative"
        ),
        # Without a collection_type the input accepts nested collections too.
        pytest.param(None, "#for $i in $coll:\necho '$i.name';\n#end for", ("i", 3), id="unknown-type"),
        pytest.param(
            "list:paired",
            "#for $i in $coll:\n#for $j in $i:\necho '$j.name';\n#end for\n#end for",
            None,
            id="dataset-of-sub-collection",
        ),
        pytest.param(
            "list:list:paired",
            "#for $i in $coll:\n#for $j in $i:\necho '$j.name';\n#end for\n#end for",
            ("j", 4),
            id="sub-sub-collection",
        ),
        pytest.param(
            "list:paired",
            "#for $n, $i in enumerate($coll):\necho '$i.name' $n;\n#end for",
            ("i", 3),
            id="enumerated-sub-collection",
        ),
        pytest.param(
            "list", "#for $n, $i in enumerate($coll):\necho '$i.name' $n;\n#end for", None, id="enumerated-dataset"
        ),
    ],
)
def test_security_linter_flags_name_of_collections_only(tmp_path, collection_type, command, expected):
    messages = _lint_template_tool(tmp_path, command, _collection_param(collection_type))
    assert messages == ([] if expected is None else [_collection_name_message(*expected)])


def test_security_linter_flags_keys_of_sub_collection(tmp_path):
    messages = _lint_template_tool(
        tmp_path, "#for $i in $coll:\necho '$i.keys()';\n#end for", _collection_param("list:list")
    )
    assert messages == [
        (
            "info",
            "$i.keys() returns raw element identifiers (line 3 of <command>); clean each key before interpolating it",
            "SecurityRawCollectionName",
        )
    ]


TEXT_PARAM = '<param name="txt" type="text"/>'


def _raw_text_message(line, ptype="text", where="the command", label="<command>"):
    return (
        "info",
        f"Raw value of {ptype} param 'txt' reaches {where} (line {line} of {label}); .value and string "
        "methods such as .strip() bypass Galaxy's sanitization: use the plain placeholder, clean the value, "
        "or restrict it with a regex validator",
        "SecurityRawParamValue",
    )


@pytest.mark.parametrize(
    "command, inputs, line",
    [
        # The plain placeholder goes through to_param_dict_string, which sanitizes.
        pytest.param("echo '$txt'", TEXT_PARAM, None, id="plain-placeholder"),
        pytest.param("echo '${str($txt)}'", TEXT_PARAM, None, id="str-call"),
        pytest.param("#if $txt.strip():\necho hi;\n#end if", TEXT_PARAM, None, id="condition"),
        # InputValueWrapper.__getattr__ returns attributes of the raw value.
        pytest.param("echo '$txt.value'", TEXT_PARAM, 2, id="value-attribute"),
        pytest.param("echo '${txt.strip()}'", TEXT_PARAM, 2, id="string-method"),
        pytest.param("#for $t in $txt.split():\necho '$t';\n#end for", TEXT_PARAM, 2, id="split-loop"),
        pytest.param(
            "#set $s = $txt.replace('\"', '\\\\\"')\necho \"$s\";", TEXT_PARAM, 2, id="replace-is-no-cleaning"
        ),
        pytest.param("#set $s = '%s' % $txt.value\necho '$s';", TEXT_PARAM, 2, id="formatted-value"),
        pytest.param(
            "#set $s = re.sub(r'[^\\w.-]', '_', $txt.value)\necho '$s';", TEXT_PARAM, None, id="cleaned-value"
        ),
        pytest.param(
            "echo '$txt.value'",
            '<param name="txt" type="text"><validator type="regex">^[\\w.-]+$</validator></param>',
            None,
            id="safe-validator",
        ),
        pytest.param(
            "echo '$txt.value'",
            '<param name="txt" type="text"><validator type="regex">[\\w.-]+</validator></param>',
            2,
            id="unanchored-validator",
        ),
        pytest.param("echo '$num.value'", '<param name="num" type="integer"/>', None, id="integer"),
    ],
)
def test_security_linter_flags_raw_reads_of_text(tmp_path, command, inputs, line):
    messages = _lint_template_tool(tmp_path, command, inputs)
    assert messages == ([] if line is None else [_raw_text_message(line)])


def test_security_linter_flags_raw_reads_of_hidden(tmp_path):
    messages = _lint_template_tool(tmp_path, "echo '${txt.strip()}'", '<param name="txt" type="hidden"/>')
    assert messages == [_raw_text_message(2, ptype="hidden")]


def test_security_linter_raw_read_of_unsanitized_text_is_reported_once(tmp_path):
    # Sanitization is off anyway: the sanitizer finding covers the raw read.
    messages = _lint_template_tool(
        tmp_path, "echo '$txt.value'", '<param name="txt" type="text"><sanitizer sanitize="false"/></param>'
    )
    assert [linter for _, _, linter in messages] == ["SecuritySanitizerDisabled"]


def _raw_identifier_message(base, line, label="<command>", where="the command"):
    return (
        "info",
        f"Raw value of {base}.element_identifier reaches {where} (line {line} of {label}); consider "
        f"{base}.safe_element_identifier (Galaxy 26.2+) or clean it, e.g. re.sub(r'[^\\w.-]', '_', ...), "
        "before interpolating",
        "SecurityRawIdentifier",
    )


@pytest.mark.parametrize(
    "command, expected",
    [
        # Inside Python code (directives, ${...}) a loop variable needs no $.
        pytest.param(
            "#set $names = \",\".join([str(e.element_identifier).replace(',', '_') for e in $coll])\necho '$names';",
            ("e", 2),
            id="comprehension-in-directive",
        ),
        pytest.param(
            "echo '${\",\".join(e.element_identifier for e in $coll)}'", ("e", 2), id="generator-in-placeholder"
        ),
        pytest.param(
            "#for e in $coll:\n#set $n = e.element_identifier\necho '$n';\n#end for", ("e", 3), id="bare-loop-variable"
        ),
        # Outside Python code a bare name is literal text.
        pytest.param("echo e.element_identifier", None, id="literal-text"),
        pytest.param(
            "#set $names = [re.sub(r'[^\\w.-]', '_', e.element_identifier) for e in $coll]\necho '$names';",
            None,
            id="cleaned",
        ),
    ],
)
def test_security_linter_flags_bare_identifiers_in_python_code(tmp_path, command, expected):
    messages = _lint_template_tool(tmp_path, command, _collection_param("list"))
    assert messages == ([] if expected is None else [_raw_identifier_message(*expected)])


def test_security_linter_flags_bare_name_of_sub_collection(tmp_path):
    messages = _lint_template_tool(
        tmp_path, "#for e in $coll:\n#set $n = e.name\necho '$n';\n#end for", _collection_param("list:paired")
    )
    assert messages == [_collection_name_message("e", 3)]


CONFIGFILE_TEMPLATE_TOOL = """<tool id="configfile_template" name="Configfile Template" version="1.0">
    <command><![CDATA[
Rscript '$script'
    ]]></command>
    <configfiles>
        <configfile name="script"><![CDATA[
{configfile}
        ]]></configfile>
    </configfiles>
    <inputs>
{inputs}
    </inputs>
    <outputs />
</tool>
"""

SCRIPT_LABEL = '<configfile name="script">'


def _lint_configfile_tool(tmp_path, configfile, inputs):
    (tmp_path / "configfile_template.xml").write_text(
        CONFIGFILE_TEMPLATE_TOOL.format(configfile=configfile, inputs=inputs)
    )
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "configfile_template.xml"), [security])
    return _messages(lint_ctx)


@pytest.mark.parametrize(
    "configfile, expected",
    [
        pytest.param('names <- c("$coll.element_identifier")', ("$coll", 2), id="r-string"),
        # A configfile is not a shell script: '#' does not silence the rest of
        # the line, and shlex.quote does not make a value safe in it.
        pytest.param("# sample: $coll.element_identifier", ("$coll", 2), id="hash-line"),
        pytest.param("x = $shlex.quote($coll.element_identifier)", ("$coll", 2), id="shlex-quote"),
        pytest.param("#set $n = re.sub(r'[^\\w.-]', '_', $coll.element_identifier)\nname <- '$n'", None, id="cleaned"),
    ],
)
def test_security_linter_flags_raw_identifiers_in_configfiles(tmp_path, configfile, expected):
    messages = _lint_configfile_tool(tmp_path, configfile, _collection_param("list"))
    if expected is None:
        assert messages == []
    else:
        base, line = expected
        assert messages == [_raw_identifier_message(base, line, label=SCRIPT_LABEL, where="a configfile")]


def test_security_linter_flags_collection_name_in_configfile(tmp_path):
    messages = _lint_configfile_tool(tmp_path, "label <- '$coll.name'", _collection_param("list"))
    assert messages == [
        (
            "info",
            f"$coll.name is the raw element identifier of the collection (line 2 of {SCRIPT_LABEL}); consider "
            "$coll.safe_element_identifier (Galaxy 26.2+) or clean it before interpolating",
            "SecurityRawCollectionName",
        )
    ]


def test_security_linter_flags_raw_reads_in_configfile(tmp_path):
    messages = _lint_configfile_tool(tmp_path, "label <- '${txt.strip()}'", TEXT_PARAM)
    assert messages == [_raw_text_message(2, where="a configfile", label=SCRIPT_LABEL)]


def test_security_linter_attribute_naming_a_child_param_is_no_raw_read(tmp_path):
    # 'x' is a text param in one branch and a conditional in the other, so
    # $c.x.y navigates to a child param, not to an attribute of a raw value.
    inputs = (
        '<conditional name="c"><param name="mode" type="select">'
        '<option value="a">a</option><option value="b">b</option></param>'
        '<when value="a"><param name="x" type="text"/></when>'
        '<when value="b"><conditional name="x"><param name="y" type="select"><option value="1">1</option></param>'
        '<when value="1"/></conditional></when></conditional>'
    )
    messages = _lint_template_tool(tmp_path, "echo '$c.x.y' '$c.x'", inputs)
    assert messages == []


def test_security_linter_labels_configfile_by_filename(tmp_path):
    tool = CONFIGFILE_TEMPLATE_TOOL.format(
        configfile="name <- '$coll.element_identifier'", inputs=_collection_param("list")
    )
    (tmp_path / "configfile_template.xml").write_text(tool.replace('name="script"', 'filename="script.R"'))
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "configfile_template.xml"), [security])
    assert _messages(lint_ctx) == [
        _raw_identifier_message("$coll", 2, label='<configfile filename="script.R">', where="a configfile")
    ]


def test_security_linter_raw_read_with_tool_sanitize_off_is_reported_once(tmp_path):
    tool = SECURITY_TEMPLATE_TOOL.format(command="echo '$txt.value'", inputs=TEXT_PARAM)
    (tmp_path / "template_tool.xml").write_text(tool.replace("<inputs>", '<options sanitize="false"/>\n    <inputs>'))
    lint_ctx = LintContext("all")
    lint_tool_source_with_modules(lint_ctx, _tool_source(tmp_path, "template_tool.xml"), [security])
    assert [linter for _, _, linter in _messages(lint_ctx)] == ["SecurityToolSanitizeOff"]
