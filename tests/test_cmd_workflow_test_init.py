"""Tests for the ``workflow_test_init`` command."""

import os
from pathlib import Path
from unittest.mock import Mock

import pytest
import yaml
from bioblend import ConnectionError
from bioblend.galaxy import GalaxyInstance
from bioblend.galaxy.datasets import DatasetStateException
from click.testing import CliRunner
from requests.exceptions import ChunkedEncodingError

from planemo.cli import planemo
from .test_utils import CliTestCase


class CmdWorkflowTestInitTestCase(CliTestCase):
    def test_plain_init(self):
        with self._isolate_with_test_data("wf_repos/from_format2/0_basic_native") as f:
            init_cmd = ["workflow_test_init", "0_basic_native.yml"]
            self._check_exit_code(init_cmd)
            test_path = os.path.join(f, "0_basic_native_tests.yml")
            assert os.path.exists(test_path)
            with open(test_path) as stream:
                test_config = yaml.safe_load(stream)
            job = test_config[0]["job"]
            assert isinstance(job, dict)

    def test_init_split_test(self):
        with self._isolate_with_test_data("wf_repos/from_format2/0_basic_native") as f:
            init_cmd = ["workflow_test_init", "--split_test", "0_basic_native.yml"]
            self._check_exit_code(init_cmd)
            test_path = os.path.join(f, "0_basic_native_tests.yml")
            assert os.path.exists(test_path)
            with open(test_path) as stream:
                test_config = yaml.safe_load(stream)
            assert isinstance(test_config, list)
            job_path = os.path.join(f, "0_basic_native_job1.yml")
            assert os.path.exists(job_path)
            with open(job_path) as stream:
                job = yaml.safe_load(stream)
            assert isinstance(job, dict)
            assert "the_input" in job
            assert job.get("the_input").get("path") == "todo_test_data_path.ext"

    def test_cannot_overwrite(self):
        with self._isolate_with_test_data("wf_repos/from_format2/0_basic_native") as f:
            init_cmd = ["workflow_test_init", "0_basic_native.yml"]
            test_path = os.path.join(f, "0_basic_native_tests.yml")
            with open(test_path, "w") as f:
                f.write("already exists")
            self._check_exit_code(init_cmd, exit_code=1)

    def test_force(self):
        with self._isolate_with_test_data("wf_repos/from_format2/0_basic_native") as f:
            init_cmd = ["workflow_test_init", "--force", "0_basic_native.yml"]
            test_path = os.path.join(f, "0_basic_native_tests.yml")
            with open(test_path, "w") as f:
                f.write("already exists")
            self._check_exit_code(init_cmd)

    def test_allow_missing_test_data_requires_invocation(self):
        result = self._check_exit_code(["workflow_test_init", "--allow_missing_test_data", "workflow.ga"], exit_code=2)
        assert "--allow_missing_test_data requires --from_invocation" in result.stderr


@pytest.fixture
def invocation_init(monkeypatch, tmp_path):
    galaxy = GalaxyInstance("https://example.invalid", key="test-key")
    monkeypatch.setattr("planemo.galaxy.workflows.gi", lambda **kwds: galaxy)
    monkeypatch.setattr(galaxy.workflows, "_get", Mock(return_value={"name": "Example workflow"}))
    monkeypatch.chdir(tmp_path)

    def init_invocation(invocation, *options, **datasets):
        def show_dataset(dataset_id):
            state = datasets.get(dataset_id, "ok")
            if state == "missing":
                raise ConnectionError("Dataset unavailable", status_code=404)
            return {"state": state, "extension": "txt", "file_ext": "txt", "download_url": f"/data/{dataset_id}"}

        def make_get_request(url, **kwargs):
            def content():
                yield b"synthetic data\n"
                if "/data/broken?" in url:
                    raise ChunkedEncodingError("Incomplete stream")

            return Mock(iter_content=Mock(return_value=content()))

        monkeypatch.setattr(galaxy.invocations, "show_invocation", Mock(return_value=invocation))
        monkeypatch.setattr(galaxy.datasets, "show_dataset", show_dataset)
        monkeypatch.setattr(galaxy, "make_get_request", make_get_request)
        return CliRunner().invoke(
            planemo,
            [
                "workflow_test_init",
                "invocation-id",
                "--from_invocation",
                "--galaxy_url",
                "https://example.invalid",
                "--galaxy_user_key",
                "test-key",
                *options,
            ],
        )

    return galaxy, init_invocation


@pytest.mark.parametrize("options", [[], ["--allow_missing_test_data"]])
def test_init_from_invocation_writes_available_data(invocation_init, options):
    _, init_invocation = invocation_init
    result = init_invocation(
        {
            "workflow_id": "workflow-id",
            "inputs": {"0": {"src": "hda", "id": "input", "label": "input"}},
            "input_step_parameters": {},
            "outputs": {"failed": {"id": "failed"}, "success": {"id": "success"}},
            "output_collections": {},
        },
        *options,
        failed="error",
    )

    assert result.exit_code == 1, result.output
    assert Path("Example-workflow.ga").is_file()
    assert Path("test-data/input.txt").read_bytes() == b"synthetic data\n"
    assert not Path("test-data/failed.txt").exists()
    test_path = Path("Example-workflow-tests.yml")
    if options:
        assert "failed" in result.stderr
        assert isinstance(result.exception, SystemExit)
        assert yaml.safe_load(test_path.read_text())[0]["outputs"] == {"success": {"path": "test-data/success.txt"}}
        assert Path("test-data/success.txt").read_bytes() == b"synthetic data\n"
    else:
        assert isinstance(result.exception, DatasetStateException)
        assert not test_path.exists()
        assert not Path("test-data/success.txt").exists()


def test_init_from_invocation_with_missing_collection_elements(invocation_init, monkeypatch):
    galaxy, init_invocation = invocation_init

    def element(identifier):
        return {
            "element_type": "hda",
            "element_identifier": identifier,
            "object": {"id": identifier, "file_ext": "txt"},
        }

    def collection(collection_id):
        if collection_id == "missing-collection":
            raise ConnectionError("Collection unavailable", status_code=404)
        if collection_id == "input-collection":
            return {"collection_type": "list", "elements": [element("broken"), element("good-input")]}
        return {
            "collection_type": "list:list",
            "elements": [
                {
                    "element_type": "dataset_collection",
                    "element_identifier": "nested",
                    "object": {"elements": [element("paused"), element("good-output"), element("another-output")]},
                }
            ],
        }

    monkeypatch.setattr(galaxy.dataset_collections, "show_dataset_collection", collection)
    result = init_invocation(
        {
            "workflow_id": "workflow-id",
            "inputs": {
                "0": {"src": "hda", "id": "missing", "label": "missing input"},
                "1": {"src": "hdca", "id": "input-collection", "label": "inputs"},
            },
            "input_step_parameters": {"parameter": {"parameter_value": 5}},
            "outputs": {},
            "output_collections": {"missing outputs": {"id": "missing-collection"}, "outputs": {"id": "collection"}},
        },
        "--allow_missing_test_data",
        "--split_test",
        missing="missing",
        paused="paused",
    )

    assert result.exit_code == 1, result.output
    assert "4 skipped" in result.stderr
    for label in ("missing input", "inputs_broken.txt", "missing outputs", "outputs_paused.txt"):
        assert label in result.stderr
    test = yaml.safe_load(Path("Example-workflow-tests.yml").read_text())[0]
    assert test["job"] == "Example-workflow-job1.yml"
    job = yaml.safe_load(Path(test["job"]).read_text())
    assert job == {
        "parameter": 5,
        "inputs": {
            "class": "Collection",
            "collection_type": "list",
            "elements": [{"class": "File", "identifier": "good-input", "path": "test-data/inputs_good-input.txt"}],
        },
    }
    assert test["outputs"] == {
        "outputs": {
            "element_tests": {
                "nested": {
                    "elements": {
                        "good-output": {"path": "test-data/outputs_good-output.txt"},
                        "another-output": {"path": "test-data/outputs_another-output.txt"},
                    }
                }
            }
        }
    }
    assert {file.name for file in Path("test-data").iterdir()} == {
        "inputs_good-input.txt",
        "outputs_good-output.txt",
        "outputs_another-output.txt",
    }


def test_init_from_invocation_with_no_missing_data(invocation_init):
    _, init_invocation = invocation_init
    result = init_invocation(
        {
            "workflow_id": "workflow-id",
            "inputs": {},
            "input_step_parameters": {},
            "outputs": {"success": {"id": "success"}},
            "output_collections": {},
        },
        "--allow_missing_test_data",
    )

    assert result.exit_code == 0, result.output
    assert Path("Example-workflow-tests.yml").is_file()
    assert Path("test-data/success.txt").is_file()
