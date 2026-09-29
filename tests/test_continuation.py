"""The one-command continuation must reject missing or wrong data before runs."""

import hashlib
import pytest
from interface_esm import continuation


def test_missing_source_preflight_creates_no_study(tmp_path):
    study = tmp_path / "new-study"
    with pytest.raises(FileNotFoundError, match="Required PINDER"):
        continuation.continue_study(
            tmp_path / "index.parquet", tmp_path / "cache",
            tmp_path / "manifest.json", study, [tmp_path / "pilot.json"],
            preflight_only=True,
        )
    assert not study.exists()


def test_source_checksums_and_historical_identity_are_checked(tmp_path, monkeypatch):
    index = tmp_path / "index.parquet"
    metadata = tmp_path / "metadata.parquet"
    historical = tmp_path / "pilot.json"
    index.write_bytes(b"pinned index fixture")
    metadata.write_bytes(b"pinned metadata fixture")
    historical.write_text("{}")
    monkeypatch.setattr(continuation, "read_manifest",
                        lambda path: {"sha256": "old-manifest-sha"})
    index_sha = hashlib.sha256(index.read_bytes()).hexdigest()
    metadata_sha = hashlib.sha256(metadata.read_bytes()).hexdigest()
    observed = continuation.preflight(
        index, metadata, [historical],
        index_sha=index_sha, metadata_sha=metadata_sha,
    )
    assert observed["historical_manifest_hashes"] == ["old-manifest-sha"]
    with pytest.raises(ValueError, match="checksum mismatch"):
        continuation.preflight(
            index, metadata, [historical],
            index_sha="wrong", metadata_sha=metadata_sha,
        )


def test_reused_manifest_must_match_declared_amended_budget(monkeypatch):
    hashes = {"index_sha256": "index", "metadata_sha256": "metadata",
              "historical_manifest_hashes": ["pilot", "expanded"]}
    document = {"payload": {"metadata": {
        **hashes, "requested": [640, 90, 90],
        "counts": {"train": 220, "val": 35, "test": 38},
    }}}
    monkeypatch.setattr(continuation, "read_manifest", lambda path: document)
    assert continuation.locked_manifest("unused.json", hashes, (640, 90, 90)) is document
    with pytest.raises(ValueError, match="different pre-filter budget"):
        continuation.locked_manifest("unused.json", hashes, (640, 120, 120))
