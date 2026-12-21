import json
import os
import xml.etree.ElementTree as ET
from types import SimpleNamespace

import pytest
import responses
from galaxy.util import parse_xml_string
from galaxy.util.unittest_utils import skip_if_github_down

from planemo import autoupdate
from planemo.autoupdate import (
    check_anaconda_api,
    get_newest_tool_id,
    get_requirements,
    get_tokens,
    update_xml,
)
from planemo.galaxy.config import get_shed_tools_conf_string_for_tool_ids
from planemo.galaxy.workflows import (
    get_tool_ids_for_workflow,
    get_toolshed_url_for_tool_id,
)
from .test_utils import (
    skip_if_testtoolshed_down,
    TEST_DATA_DIR,
)


def test_get_newest_tool_id():
    tool_ids = [
        "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.8a+galaxy0",
        "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.8a",
    ]
    assert get_newest_tool_id(tool_ids) == tool_ids[0]


def test_get_newest_tool_id_galaxy_suffix_is_numeric():
    tool_ids = [
        "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.8a+galaxy10",
        "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.8a+galaxy9",
    ]
    assert get_newest_tool_id(tool_ids) == tool_ids[0]


@skip_if_github_down
def test_get_toolshed_url_for_tool_id():
    assert get_toolshed_url_for_tool_id("github.com/repos/iuc/tool/1") == "https://github.com"


@skip_if_testtoolshed_down
def test_get_shed_tools_conf_string_for_workflow():
    test_artifact = os.path.join(TEST_DATA_DIR, "wf_same_name_outputs.ga")
    with open(test_artifact) as wf:
        wf_dict = json.load(wf)
        wf_dict["steps"]["3"]["tool_id"] = wf_dict["steps"]["3"]["tool_id"].replace("toolshed", "testtoolshed")
    tool_ids = get_tool_ids_for_workflow(wf_dict=wf_dict)
    xml_string = get_shed_tools_conf_string_for_tool_ids(tool_ids)
    element = parse_xml_string(xml_string)
    tool_shed_entries = element.findall("tool_shed")
    assert len(tool_shed_entries) == 2
    assert tool_shed_entries[0].attrib["url"] == "https://toolshed.g2.bx.psu.edu"
    assert tool_shed_entries[0].attrib["name"] == "toolshed.g2.bx.psu.edu"
    assert tool_shed_entries[1].attrib["url"] == "https://testtoolshed.g2.bx.psu.edu"
    assert tool_shed_entries[1].attrib["name"] == "testtoolshed.g2.bx.psu.edu"


COREOGRAPH = "toolshed.g2.bx.psu.edu/repos/perssond/coreograph/unet_coreograph"


def _revision(numeric_revision, version, **kwds):
    return {"numeric_revision": numeric_revision, "tools": [{"guid": f"{COREOGRAPH}/{version}"}], **kwds}


def _find_updated(current, repos):
    return autoupdate.find_updated_tool_id(f"{COREOGRAPH}/{current}", repos)


def test_find_updated_tool_id_uses_latest_revision():
    # an older revision carries a version that sorts higher than the one in the latest revision
    repos = {
        "1:57f1260ca94e": _revision(1, "2.2.8.3"),
        "2:224e0cf4aaeb": _revision(2, "2.2.8+galaxy0"),
        "3:ee92746d141a": _revision(3, "2.2.8+galaxy1"),
    }
    assert _find_updated("2.2.8+galaxy1", repos) is None
    assert _find_updated("2.2.8+galaxy0", repos) == f"{COREOGRAPH}/2.2.8+galaxy1"


def test_outdated_tools(monkeypatch):
    repos = {"2:224e0cf4aaeb": _revision(2, "2.2.8+galaxy0"), "3:ee92746d141a": _revision(3, "2.2.8+galaxy1")}
    monkeypatch.setattr(autoupdate, "find_repos_from_tool_id", lambda tool_id, ts: ("", repos))
    wf_dict = {"steps": {"0": {"type": "tool", "tool_id": f"{COREOGRAPH}/2.2.8+galaxy0"}}}
    assert autoupdate.outdated_tools(SimpleNamespace(log=print), wf_dict, []) == {
        COREOGRAPH: {"current": f"{COREOGRAPH}/2.2.8+galaxy0", "updated": f"{COREOGRAPH}/2.2.8+galaxy1"}
    }


def test_find_updated_tool_id_skips_uninstallable_revision():
    repos = {
        "2:224e0cf4aaeb": _revision(2, "2.2.8+galaxy0"),
        "3:ee92746d141a": _revision(3, "2.2.8+galaxy1", downloadable=False),
    }
    assert _find_updated("2.2.8+galaxy0", repos) is None


def _wf(*versions, subworkflow_versions=()):
    steps = {str(i): {"type": "tool", "tool_id": f"{COREOGRAPH}/{v}"} for i, v in enumerate(versions)}
    if subworkflow_versions:
        steps["sub"] = {"type": "subworkflow", "subworkflow": _wf(*subworkflow_versions)}
    return {"steps": steps}


def test_updated_tools():
    assert autoupdate.updated_tools(_wf("2.2.8+galaxy0"), _wf("2.2.8+galaxy0")) == {}
    assert autoupdate.updated_tools(_wf("2.2.8+galaxy0"), _wf("2.2.8+galaxy1")) == {
        COREOGRAPH: {"current": f"{COREOGRAPH}/2.2.8+galaxy0", "updated": f"{COREOGRAPH}/2.2.8+galaxy1"}
    }
    assert autoupdate.updated_tools(
        _wf(subworkflow_versions=["2.2.8+galaxy0"]), _wf(subworkflow_versions=["2.2.8+galaxy1"])
    ) == {COREOGRAPH: {"current": f"{COREOGRAPH}/2.2.8+galaxy0", "updated": f"{COREOGRAPH}/2.2.8+galaxy1"}}


def test_updated_tools_to_version_used_by_another_step():
    assert autoupdate.updated_tools(_wf("2.2.8+galaxy0", "2.2.8+galaxy1"), _wf("2.2.8+galaxy1", "2.2.8+galaxy1")) == {
        COREOGRAPH: {"current": f"{COREOGRAPH}/2.2.8+galaxy0", "updated": f"{COREOGRAPH}/2.2.8+galaxy1"}
    }
    assert autoupdate.updated_tools(_wf("2.2.8+galaxy0", "2.2.8+galaxy1"), _wf("2.2.8+galaxy0", "2.2.8+galaxy1")) == {}


def test_find_updated_tool_id_never_downgrades():
    repos = {"1:57f1260ca94e": _revision(1, "2.2.8.3"), "3:ee92746d141a": _revision(3, "2.2.8+galaxy1")}
    assert _find_updated("2.2.8.3", repos) is None


def test_find_updated_tool_id_skips_malicious_revision():
    repos = {
        "2:224e0cf4aaeb": _revision(2, "2.2.8+galaxy0"),
        "3:ee92746d141a": _revision(3, "2.2.8+galaxy1", malicious=True),
    }
    assert _find_updated("2.2.8+galaxy0", repos) is None


def test_find_updated_tool_id_orders_revisions_numerically():
    repos = {"10:ee92746d141a": _revision(10, "2.2.8+galaxy1"), "9:224e0cf4aaeb": _revision(9, "2.2.8+galaxy0")}
    assert _find_updated("2.2.8+galaxy0", repos) == f"{COREOGRAPH}/2.2.8+galaxy1"


def test_updated_tools_from_gxformat2_original():
    original = {"class": "GalaxyWorkflow", "steps": [{"tool_id": f"{COREOGRAPH}/2.2.8+galaxy0"}]}
    assert autoupdate.updated_tools(original, _wf("2.2.8+galaxy1")) == {
        COREOGRAPH: {"current": f"{COREOGRAPH}/2.2.8+galaxy0", "updated": f"{COREOGRAPH}/2.2.8+galaxy1"}
    }


ANACONDA_PACKAGE_URL = "https://api.anaconda.org/package"


def _anaconda_file(version, subdir="linux-64", labels=("main",)):
    return {"version": version, "labels": list(labels), "attrs": {"subdir": subdir}}


@responses.activate
def test_check_anaconda_api():
    responses.add(responses.GET, f"{ANACONDA_PACKAGE_URL}/conda-forge/meryl", status=404)
    responses.add(
        responses.GET,
        f"{ANACONDA_PACKAGE_URL}/bioconda/meryl",
        json={
            "files": [
                _anaconda_file("1.3"),
                _anaconda_file("1.4.2", subdir="noarch"),
                _anaconda_file("2013", labels=("broken", "cf201901")),
                _anaconda_file("1.5", subdir="osx-64"),
            ]
        },
    )
    # the name is looked up in lower case, like conda does; channel names are stripped
    assert check_anaconda_api("Meryl", ["conda-forge", " bioconda", ""]) == "1.4.2"


@responses.activate
def test_check_anaconda_api_not_found():
    responses.add(responses.GET, f"{ANACONDA_PACKAGE_URL}/bioconda/nonexistent", status=404)
    with pytest.raises(Exception, match="No conda package found for nonexistent"):
        check_anaconda_api("nonexistent", ["bioconda"])


def test_get_requirements_strips_names():
    xml_tree = parse_xml_string(
        """<tool><requirements>
            <requirement type="package" version="@TOOL_VERSION@">
                pharokka
            </requirement>
            <requirement type="package" version="1.35"> tar </requirement>
        </requirements></tool>""",
        strip_whitespace=False,
    ).getroottree()
    requirements, main_req = get_requirements(xml_tree)
    assert main_req == "pharokka"
    assert list(requirements) == ["tar"]


def _update_macros(tmp_path, xml_text, make_updates):
    macros_path = tmp_path / "macros.xml"
    macros_path.write_text(xml_text)
    xml_tree = ET.parse(macros_path)
    requirements, _ = get_requirements(xml_tree)
    tokens = get_tokens(xml_tree)
    update_xml(str(macros_path), xml_tree, make_updates(requirements, tokens), None, is_macro=True)
    return macros_path.read_text()


def test_update_xml_token_with_regex_characters(tmp_path):
    xml_text = _update_macros(
        tmp_path,
        '<macros>\n    <token name="@TOOL_VERSION@">1.0+abc</token>\n</macros>\n',
        lambda requirements, tokens: [{"type": "token", "tag": tokens["@TOOL_VERSION@"]["tag"], "value": "2.0"}],
    )
    assert '<token name="@TOOL_VERSION@">2.0</token>' in xml_text


def test_update_xml_requirement_keeps_attributes_after_version(tmp_path):
    xml_text = _update_macros(
        tmp_path,
        '<macros>\n    <requirements>\n        <requirement type="package" version="1.0" name="x">samtools</requirement>\n'
        "    </requirements>\n</macros>\n",
        lambda requirements, tokens: [{"type": "requirement", "tag": requirements["samtools"]["tag"], "value": "2.0"}],
    )
    assert '<requirement type="package" version="2.0" name="x">samtools</requirement>' in xml_text


def test_update_xml_multiline_token(tmp_path):
    xml_text = _update_macros(
        tmp_path,
        '<macros>\n    <token name="@TOOL_VERSION@">\n        1.0.0\n    </token>\n'
        '    <token name="@VERSION_SUFFIX@">3</token>\n</macros>\n',
        lambda requirements, tokens: [
            {"type": "token", "tag": tokens["@TOOL_VERSION@"]["tag"], "value": "1.1.0"},
            {"type": "token", "tag": tokens["@VERSION_SUFFIX@"]["tag"], "value": "0"},
        ],
    )
    assert '<token name="@TOOL_VERSION@">1.1.0</token>' in xml_text
    assert '<token name="@VERSION_SUFFIX@">0</token>' in xml_text


def test_get_tokens_strips_values():
    xml_tree = parse_xml_string(
        """<macros>
            <token name="@TOOL_VERSION@">
                1.0.0
            </token>
        </macros>""",
        strip_whitespace=False,
    ).getroottree()
    assert get_tokens(xml_tree)["@TOOL_VERSION@"]["text"] == "1.0.0"
