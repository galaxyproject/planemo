"""Fetch remote test data from mirrors that address files by their content hash.

A mirror serves each file at ``<mirror>/<hash function>/<first 2 hex chars>/<hash value>``,
with the hash in lowercase hex, e.g.
``https://depot.galaxyproject.org/iwc-test-data/sha1/9c/9cda46eac7cbb29508975327e410f729a4f1681c``.
Job inputs with a remote ``location`` and declared ``hashes`` are pointed at the
first mirror that has a matching file, and keep their original URL if none has.
Galaxy verifies the declared hashes when fetching, so the mirror does not need to be
trusted. The mirror must be reachable from Galaxy, not just from planemo.
"""

import functools
import os
import re
from typing import (
    Any,
    Dict,
    List,
    Optional,
    Set,
    Tuple,
)

import requests

from planemo.io import info

# Galaxy hash function names, with the mirror directory and hex digest length for each,
# in order of preference
HASH_FUNCTIONS = {
    "SHA-256": ("sha256", 64),
    "SHA-512": ("sha512", 128),
    "SHA-1": ("sha1", 40),
    "MD5": ("md5", 32),
}
# (connect, read) timeouts in seconds
TIMEOUT = (3, 10)


class HashMirrors:
    """Look up remote files on mirrors by the hashes declared for them."""

    def __init__(self, mirrors: List[str], session: Optional[requests.Session] = None) -> None:
        self.mirrors = [mirror if mirror.endswith("/") else f"{mirror}/" for mirror in mirrors]
        self.session = session or requests.Session()
        self._available: Dict[str, bool] = {}
        # mirrors that could not be reached, not asked again
        self._unreachable: Set[str] = set()

    def mirror_url(self, hashes: List[Dict[str, Any]]) -> Optional[str]:
        """Return the URL of a mirror copy of the file with ``hashes``, or None if no mirror has one."""
        declared = {
            entry.get("hash_function"): str(entry.get("hash_value")).lower()
            for entry in hashes
            if isinstance(entry, dict) and entry.get("hash_value")
        }
        for function, (directory, length) in HASH_FUNCTIONS.items():
            value = declared.get(function)
            # the value becomes part of the URL, so only accept a well-formed digest
            if value is None or not re.fullmatch(f"[0-9a-f]{{{length}}}", value):
                continue
            for mirror in self.mirrors:
                url = f"{mirror}{directory}/{value[:2]}/{value}"
                if self._is_available(mirror, url):
                    return url
        return None

    def _is_available(self, mirror: str, url: str) -> bool:
        if mirror in self._unreachable:
            return False
        if url not in self._available:
            try:
                response = self.session.head(url, timeout=TIMEOUT, allow_redirects=True)
                self._available[url] = response.status_code == 200
            except requests.RequestException as e:
                info(f"Not using test data mirror {mirror}: {e}")
                self._unreachable.add(mirror)
                return False
        return self._available[url]

    def rewrite_job(self, job: Dict[str, Any]) -> int:
        """Point remote files in ``job`` at mirror copies, returning how many were rewritten.

        The walk follows galaxy-tool-util's ``galactic_job_json``, so that only Files it
        uploads with their ``name`` and ``hashes`` are rewritten: job inputs, Files directly
        in a list, and the Files of a collection, at whatever depth its ``collection_type``
        gives. Everything else keeps its original location: Files in records (uploaded
        without name or hashes), composite Files (their own location is not uploaded and
        their parts carry no hashes), Files and collections with a ``galaxy_id`` (not
        uploaded), and anything in a list other than a File (uploaded as a JSON object,
        whose content must not change).
        """
        rewritten = 0
        for value in job.values():
            if isinstance(value, list):
                rewritten += sum(self._rewrite_file(item) for item in value)
            elif _is_class(value, "Collection"):
                if not value.get("galaxy_id") and isinstance(value.get("collection_type"), str):
                    rewritten += self._rewrite_elements(value, value["collection_type"])
            else:
                rewritten += self._rewrite_file(value)
        return rewritten

    def _rewrite_elements(self, collection: Dict[str, Any], collection_type: str) -> int:
        elements = collection.get("elements")
        if not isinstance(elements, list):
            return 0
        if ":" not in collection_type:
            return sum(self._rewrite_file(element) for element in elements)
        # as in galaxy-tool-util, the collection type says an element is a nested
        # collection, whether or not the element has class: Collection
        sub_collection_type = collection_type.split(":", 1)[1]
        return sum(
            self._rewrite_elements(element, sub_collection_type) for element in elements if isinstance(element, dict)
        )

    def _rewrite_file(self, file: Any) -> int:
        if not _is_class(file, "File") or file.get("galaxy_id") or not file.get("hashes") or file.get("composite_data"):
            return 0
        # same choice as galaxy-tool-util's staging
        key = "location" if file.get("location") else "path"
        location = file.get(key)
        if not isinstance(location, str) or not location.startswith(("http://", "https://")):
            return 0
        url = self.mirror_url(file["hashes"])
        if not url:
            return 0
        info(f"Using mirror copy {url} of {location}")
        if not file.get("name"):
            # the dataset name galaxy-tool-util would derive from the original URL
            file["name"] = os.path.basename(location)
        file[key] = url
        return 1


def _is_class(value: Any, cls: str) -> bool:
    return isinstance(value, dict) and value.get("class") == cls


@functools.lru_cache(maxsize=None)
def hash_mirrors(mirrors: Tuple[str, ...]) -> HashMirrors:
    """Return a :class:`HashMirrors` shared by all jobs staged by this process."""
    return HashMirrors(list(mirrors))
