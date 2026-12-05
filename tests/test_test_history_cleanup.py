from contextlib import nullcontext
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
from click.testing import CliRunner

from planemo.cli import planemo
from planemo.commands import cmd_test  # Import in the same order as the CLI.
from planemo.engine.galaxy import LocalManagedGalaxyEngine
from planemo.runnable import ExternalGalaxyToolTestCase


@pytest.mark.parametrize("test_args, retain", [([], False), (["--no_history_cleanup"], True)])
def test_history_cleanup_policy_reaches_galaxy_interactor(tmp_path, monkeypatch, test_args, retain):
    wrapper = tmp_path / "tool.xml"
    wrapper.write_text('<tool id="sample" name="Sample" version="1.0"><command>echo test</command></tool>')
    config = SimpleNamespace(galaxy_url="http://localhost", user_api_key="test", master_api_key="test")
    monkeypatch.setattr(LocalManagedGalaxyEngine, "ensure_runnables_served", lambda *args: nullcontext(config))
    monkeypatch.setattr("planemo.engine.galaxy.interactor.GalaxyInteractorApi", Mock())

    def verify(*args, register_job_data, no_history_cleanup, **kwds):
        register_job_data({"status": "success"})

    interactor = Mock(side_effect=verify)
    monkeypatch.setattr("planemo.engine.galaxy.interactor.verify_tool", interactor)

    def test_runnables(ctx, runnables, original_paths, **kwds):
        engine = LocalManagedGalaxyEngine(ctx, **kwds)
        test = ExternalGalaxyToolTestCase(runnables[0], "sample", "1.0", 0, {})
        results = engine._run_test_cases([test], test_timeout=5)
        return 0 if results[0]["data"]["status"] == "success" else 1

    monkeypatch.setattr(cmd_test, "test_runnables", test_runnables)
    args = ["--directory", str(tmp_path), "test", str(wrapper), *test_args]
    result = CliRunner().invoke(planemo, args)
    assert result.exit_code == 0, result.exception
    assert interactor.call_args.kwargs["no_history_cleanup"] is retain
