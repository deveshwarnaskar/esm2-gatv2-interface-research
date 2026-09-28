"""Network failures must not silently change the scientific cohort."""

import hashlib
import json
from collections import Counter
from types import SimpleNamespace

import pytest
import requests

from interface_esm.data import cohort, curation


def test_transient_proxy_denials_are_retried(tmp_path, monkeypatch):
    calls = []

    def open_source(url):
        calls.append(url)
        if len(calls) < 3:
            raise requests.exceptions.ProxyError("Tunnel connection failed: 403 Forbidden")
        return b"pinned PDB bytes"

    monkeypatch.setattr(curation, "_fetch_bounded", open_source)
    monkeypatch.setattr(curation.time, "sleep", lambda seconds: None)
    path = tmp_path / "bound.pdb"
    observed = curation.download("https://example.org/bound.pdb", path)
    assert observed == hashlib.sha256(b"pinned PDB bytes").hexdigest()
    assert path.read_bytes() == b"pinned PDB bytes"
    assert len(calls) == 3


def test_persistent_proxy_denial_aborts_without_publishing_file(tmp_path, monkeypatch):
    calls = []

    def deny(url):
        calls.append(url)
        raise requests.exceptions.ProxyError("Tunnel connection failed: 403 Forbidden")

    monkeypatch.setattr(curation, "_fetch_bounded", deny)
    monkeypatch.setattr(curation.time, "sleep", lambda seconds: None)
    path = tmp_path / "bound.pdb"
    with pytest.raises(curation.SourceUnavailable, match="Official source unavailable"):
        curation.download("https://example.org/bound.pdb", path)
    assert len(calls) == 4
    assert not path.exists()


def test_missing_official_pdb_is_a_distinct_input_error(tmp_path, monkeypatch):
    calls = []

    def missing(url):
        calls.append(url)
        response = requests.Response()
        response.status_code = 404
        raise requests.exceptions.HTTPError("Not Found", response=response)

    monkeypatch.setattr(curation, "_fetch_bounded", missing)
    path = tmp_path / "bound.pdb"
    with pytest.raises(requests.exceptions.HTTPError) as error:
        curation.download("https://example.org/bound.pdb", path)
    assert error.value.response.status_code == 404
    assert len(calls) == 1
    assert not path.exists()


def test_cdn_encoded_transfer_is_decoded_before_pdb_cache(tmp_path, monkeypatch):
    class EncodedResponse:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size):
            # requests yields decoded content, unlike response.raw.read().
            yield b"CRYST1  decoded PDB\n"

        @property
        def raw(self):
            raise AssertionError("Compressed wire bytes must not enter the PDB cache")

    class Session:
        def get(self, url, timeout, stream):
            assert stream is True
            return EncodedResponse()

    monkeypatch.setattr(curation._source_sessions, "session", Session(), raising=False)
    path = tmp_path / "decoded.pdb"
    curation.download("https://example.org/decoded.pdb", path)
    assert path.read_bytes() == b"CRYST1  decoded PDB\n"


def test_early_prefilter_shortfall_gets_write_once_evidence(tmp_path):
    accepted = [(SimpleNamespace(split="train", example_id="accepted-1"), {})]
    path = cohort.record_prefilter_failure(
        tmp_path, (640, 90, 90), accepted,
        [{"id": "excluded-1", "split": "val", "reason": "Homologous partners"}],
        Counter(train=100, val=20), "val", 12000,
    )
    evidence = json.loads(path.read_text())
    assert evidence["failed_split"] == "val"
    assert evidence["accepted_ids"] == ["accepted-1"]
    assert evidence["requested"] == [640, 90, 90]
    assert cohort.record_prefilter_failure(
        tmp_path, (640, 90, 90), accepted,
        [{"id": "excluded-1", "split": "val", "reason": "Homologous partners"}],
        Counter(train=100, val=20), "val", 12000,
    ) == path
