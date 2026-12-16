"""Unit tests for :mod:`planemo.galaxy.test_data_mirrors`."""

import copy
import os
from unittest import mock

import requests
import responses
import yaml

from planemo.galaxy.activity import stage_in
from planemo.galaxy.test_data_mirrors import (
    hash_mirrors,
    HashMirrors,
)
from planemo.runnable import (
    Runnable,
    RunnableType,
)
from .test_utils import (
    create_test_context,
    TEST_DATA_DIR,
)

MIRROR = "https://mirror.example.org/test-data/"
SECOND_MIRROR = "https://mirror2.example.org/"
SHA1 = "9cda46eac7cbb29508975327e410f729a4f1681c"
SHA256 = "1c23617b5ec39bb5a711fa8b20fa4ab7bcb18e6fcdb8d085f1b623c773037fd8"
ORIGINAL = "https://zenodo.org/records/1/files/reads.fastq.gz?download=1"


def _file(location=ORIGINAL, **kwd):
    return {"class": "File", "location": location, **kwd}


@responses.activate
def test_mirror_url_prefers_stronger_hash_and_tries_each_mirror():
    responses.add(responses.HEAD, f"{MIRROR}sha256/{SHA256[:2]}/{SHA256}", status=404)
    responses.add(responses.HEAD, f"{SECOND_MIRROR}sha256/{SHA256[:2]}/{SHA256}", status=200)
    mirrors = HashMirrors([MIRROR.rstrip("/"), SECOND_MIRROR])
    hashes = [
        {"hash_function": "SHA-1", "hash_value": SHA1},
        {"hash_function": "SHA-256", "hash_value": SHA256.upper()},
    ]
    assert mirrors.mirror_url(hashes) == f"{SECOND_MIRROR}sha256/{SHA256[:2]}/{SHA256}"
    # cached, no further requests
    assert mirrors.mirror_url(hashes) == f"{SECOND_MIRROR}sha256/{SHA256[:2]}/{SHA256}"
    assert len(responses.calls) == 2


@responses.activate
def test_mirror_url_none_if_no_mirror_has_file():
    responses.add(responses.HEAD, f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}", status=404)
    responses.add(
        responses.HEAD, f"{SECOND_MIRROR}sha1/{SHA1[:2]}/{SHA1}", body=requests.ConnectionError("unreachable")
    )
    mirrors = HashMirrors([MIRROR, SECOND_MIRROR])
    assert mirrors.mirror_url([{"hash_function": "SHA-1", "hash_value": SHA1}]) is None
    assert mirrors.mirror_url([{"hash_function": "SHA-3", "hash_value": SHA1}]) is None


@responses.activate
def test_mirror_url_skips_malformed_hash_values():
    responses.add(responses.HEAD, f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}", status=200)
    mirrors = HashMirrors([MIRROR])
    malformed = [
        {"hash_function": "SHA-256", "hash_value": "../../" + SHA256[6:]},
        {"hash_function": "SHA-512", "hash_value": SHA256},
        {"hash_function": "SHA-1", "hash_value": f"{SHA1}\n"},
        {"hash_function": "MD5", "hash_value": "g" * 32},
    ]
    assert mirrors.mirror_url(malformed) is None
    assert len(responses.calls) == 0
    # a malformed stronger hash does not stop a well-formed weaker one from being used
    hashes = [{"hash_function": "SHA-256", "hash_value": SHA1}, {"hash_function": "SHA-1", "hash_value": SHA1}]
    assert mirrors.mirror_url(hashes) == f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}"
    assert len(responses.calls) == 1


@responses.activate
def test_unreachable_mirror_is_not_asked_again():
    responses.add(responses.HEAD, f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}", body=requests.ConnectionError("unreachable"))
    mirrors = HashMirrors([MIRROR])
    assert mirrors.mirror_url([{"hash_function": "SHA-1", "hash_value": SHA1}]) is None
    assert mirrors.mirror_url([{"hash_function": "SHA-256", "hash_value": SHA256}]) is None
    assert len(responses.calls) == 1


@responses.activate
def test_rewrite_job():
    responses.add(responses.HEAD, f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}", status=200)
    hashes = [{"hash_function": "SHA-1", "hash_value": SHA1}]
    job = {
        "reads": _file(hashes=hashes),
        "named": _file(hashes=hashes, name="my reads"),
        "unhashed": _file(),
        "local": _file(location="reads.fastq.gz", hashes=hashes),
        "collection": {
            "class": "Collection",
            "collection_type": "list:paired",
            "elements": [
                {
                    "class": "Collection",
                    "type": "paired",
                    "identifier": "sample1",
                    "elements": [_file(identifier="forward", hashes=hashes)],
                }
            ],
        },
        # galaxy-tool-util takes nesting from the collection type, not from class: Collection
        "nested_without_class": {
            "class": "Collection",
            "collection_type": "list:list:paired",
            "elements": [
                {
                    "identifier": "batch1",
                    "elements": [{"identifier": "sample1", "elements": [_file(identifier="forward", hashes=hashes)]}],
                }
            ],
        },
        "list": [_file(hashes=hashes)],
        # uploaded as JSON objects by galaxy-tool-util, so their content must not change
        "list_of_lists": [[_file(hashes=hashes)]],
        "collection_in_list": [{"class": "Collection", "collection_type": "list", "elements": [_file(hashes=hashes)]}],
        # already in Galaxy, not uploaded
        "galaxy_id": _file(hashes=hashes, galaxy_id="f2db41e1fa331b3e"),
        "empty_name": _file(hashes=hashes, name=""),
        "path": {"class": "File", "location": "", "path": ORIGINAL, "hashes": hashes},
        # staged without name and hashes by galaxy-tool-util, so Galaxy could not check a mirror copy
        "record": {"reads": _file(hashes=hashes)},
        "composite": _file(hashes=hashes, composite_data=[ORIGINAL]),
    }
    unchanged = {key: copy.deepcopy(job[key]) for key in ("list_of_lists", "collection_in_list", "galaxy_id")}
    assert HashMirrors([MIRROR]).rewrite_job(job) == 7
    mirror_url = f"{MIRROR}sha1/{SHA1[:2]}/{SHA1}"
    assert job["reads"] == _file(location=mirror_url, hashes=hashes, name="reads.fastq.gz?download=1")
    assert job["named"] == _file(location=mirror_url, hashes=hashes, name="my reads")
    assert job["unhashed"] == _file()
    assert job["local"] == _file(location="reads.fastq.gz", hashes=hashes)
    element = job["collection"]["elements"][0]["elements"][0]
    assert element["location"] == mirror_url
    assert element["identifier"] == "forward"
    nested_element = job["nested_without_class"]["elements"][0]["elements"][0]["elements"][0]
    assert nested_element["location"] == mirror_url
    assert job["list"][0]["location"] == mirror_url
    for key, value in unchanged.items():
        assert job[key] == value
    assert job["empty_name"]["name"] == "reads.fastq.gz?download=1"
    assert job["path"]["path"] == mirror_url
    assert job["record"] == {"reads": _file(hashes=hashes)}
    assert job["composite"] == _file(hashes=hashes, composite_data=[ORIGINAL])


class FakeGalaxy:
    """The Galaxy API that stage_in uploads to, recording the payload of each upload.

    Staging runs through the real PlanemoStagingInterface and galaxy-tool-util, so the
    tests check what Galaxy would be asked to fetch.
    """

    def __init__(self, version_major="25.0"):
        self.uploads = []
        self.config = mock.MagicMock()
        self.config.version_major = version_major
        self.config.use_path_paste = False
        user_gi = self.config.user_gi
        user_gi.url = "https://galaxy.example.org/api"
        user_gi.make_post_request.side_effect = self._post
        user_gi.jobs.show_job.return_value = {"state": "ok", "outputs": {}, "output_collections": {}}

    def _post(self, url, payload, files_attached=False):
        if url.endswith("/dataset_collections"):
            return {"id": "hdca1"}
        self.uploads.append(payload)
        index = len(self.uploads)
        return {"outputs": [{"id": f"hda{index}"}], "jobs": [{"id": f"job{index}"}]}

    @property
    def fetched(self):
        """The url, name and hashes of each dataset uploaded through the fetch API."""
        elements = [upload["targets"][0]["elements"][0] for upload in self.uploads]
        return [(element["url"], element["name"], element.get("hashes")) for element in elements]


def _stage(tmp_path, job, galaxy, **kwds):
    job_path = tmp_path / "job.yml"
    job_path.write_text(yaml.safe_dump(job))
    runnable = Runnable(os.path.join(TEST_DATA_DIR, "wf2.ga"), RunnableType.galaxy_workflow)
    hash_mirrors.cache_clear()
    stage_in(create_test_context(), runnable, galaxy.config, str(job_path), history_id="historyid123", **kwds)


SHA256_HASHES = [{"hash_function": "SHA-256", "hash_value": SHA256}]
SHA256_MIRROR_URL = f"{MIRROR}sha256/{SHA256[:2]}/{SHA256}"


@responses.activate
def test_stage_in_fetches_from_mirror(tmp_path):
    responses.add(responses.HEAD, SHA256_MIRROR_URL, status=200)
    job = {
        "input": _file(hashes=SHA256_HASHES),
        "pairs": {
            "class": "Collection",
            "collection_type": "list:paired",
            "elements": [{"identifier": "sample1", "elements": [_file(identifier="forward", hashes=SHA256_HASHES)]}],
        },
    }
    galaxy = FakeGalaxy()
    _stage(tmp_path, job, galaxy, test_data_mirror=(MIRROR,))
    # same name and hashes as without a mirror, so Galaxy verifies the mirror copy
    assert galaxy.fetched == [
        (SHA256_MIRROR_URL, "reads.fastq.gz?download=1", SHA256_HASHES),
        (SHA256_MIRROR_URL, "reads.fastq.gz?download=1", SHA256_HASHES),
    ]


@responses.activate
def test_stage_in_fetches_from_origin_without_mirror_copy(tmp_path):
    responses.add(responses.HEAD, SHA256_MIRROR_URL, status=404)
    galaxy = FakeGalaxy()
    _stage(tmp_path, {"input": _file(hashes=SHA256_HASHES)}, galaxy, test_data_mirror=(MIRROR,))
    assert galaxy.fetched == [(ORIGINAL, "reads.fastq.gz?download=1", SHA256_HASHES)]


def test_stage_in_without_mirror_fetches_from_origin(tmp_path):
    galaxy = FakeGalaxy()
    _stage(tmp_path, {"input": _file(hashes=SHA256_HASHES)}, galaxy)
    assert galaxy.fetched == [(ORIGINAL, "reads.fastq.gz?download=1", SHA256_HASHES)]


def test_stage_in_without_fetch_api_does_not_use_mirror(tmp_path):
    # the legacy upload API used before Galaxy 20.09 does not send hashes, so Galaxy
    # would not verify a mirror copy; no request may reach the mirror
    galaxy = FakeGalaxy(version_major="20.05")
    with responses.RequestsMock() as mirror:
        _stage(tmp_path, {"input": _file(hashes=SHA256_HASHES)}, galaxy, test_data_mirror=(MIRROR,))
        assert len(mirror.calls) == 0
    assert [upload["inputs"]["files_0|url_paste"] for upload in galaxy.uploads] == [ORIGINAL]
