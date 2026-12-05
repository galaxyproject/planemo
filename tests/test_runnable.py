"""Tests for runnable type detection."""

# Planemo's normal startup loads the Galaxy package before importing runnable.
from planemo.galaxy import galaxy_config  # noqa: F401
from planemo.runnable import (
    for_path,
    RunnableType,
)


def test_yaml_galaxy_tool_is_a_runnable(tmp_path):
    tool_path = tmp_path / "minimal.yml"
    tool_path.write_text("class: GalaxyTool\nid: minimal\nname: Minimal\nversion: '1.0'\n")

    assert for_path(str(tool_path)).type == RunnableType.galaxy_tool


def test_test_command_discovers_nested_tools(tmp_path, monkeypatch):
    from click.testing import CliRunner

    from planemo.cli import planemo

    tool = '<tool id="minimal" name="Minimal" version="1.0"><command>echo test</command></tool>'
    nested = tmp_path / "tools"
    nested.mkdir()
    local = tmp_path / "local.xml"
    child = nested / "child.xml"
    for path in (local, child):
        path.write_text(tool)

    def run_test(ctx, runnables, **kwds):
        received.extend(runnable.path for runnable in runnables)
        return 0

    monkeypatch.setattr("planemo.commands.cmd_test.test_runnables", run_test)
    runner = CliRunner()
    args = ["--directory", str(tmp_path), "test", str(tmp_path)]
    for extra, expected in (([], [str(local), str(child)]), (["--no_recursive"], [str(local)])):
        received = []
        result = runner.invoke(planemo, args + extra)
        assert result.exit_code == 0, result.output
        assert sorted(received) == sorted(expected)
