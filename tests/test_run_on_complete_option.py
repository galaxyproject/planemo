"""Tests for the ``planemo run --on_complete`` option."""

import json

import click
import pytest

from planemo.options import parse_on_complete

DISPATCH = {"github_dispatch": {"repository": "galaxyproject/idc", "event_type": "idc-build-complete"}}
NOTIFY = {"send_notification": {}}


def test_parse_single_object():
    assert parse_on_complete([json.dumps(DISPATCH)]) == [DISPATCH]


def test_parse_list_and_repeats_are_combined():
    assert parse_on_complete([json.dumps([DISPATCH]), json.dumps(NOTIFY)]) == [DISPATCH, NOTIFY]


def test_parse_file(tmp_path):
    json_file = tmp_path / "actions.json"
    json_file.write_text(json.dumps([DISPATCH, NOTIFY]))
    yaml_file = tmp_path / "actions.yaml"
    yaml_file.write_text("- send_notification: {}\n")
    assert parse_on_complete([f"@{json_file}"]) == [DISPATCH, NOTIFY]
    assert parse_on_complete([f"@{yaml_file}"]) == [NOTIFY]


@pytest.mark.parametrize(
    "value",
    [
        '{"a": 1, "b": 2}',
        '[{"a": 1}, "b"]',
        "[{}]",
        "just a string",
        "{unclosed: [",
        "@/nonexistent/on_complete.json",
    ],
)
def test_parse_rejects_invalid(value):
    with pytest.raises(click.BadParameter):
        parse_on_complete([value])
