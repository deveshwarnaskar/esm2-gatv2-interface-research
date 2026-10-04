"""Bounded, checksum-verified download of pinned PINDER parquet inventory sources.

The curation downloader's 20 MiB per-file cap is intended for PDB records. Full
release parquet files need a separate, explicit bound and streaming hash check.
"""
import argparse
import hashlib
from pathlib import Path
import requests

from interface_esm.data.cohort import INDEX_SHA, INDEX_URL, METADATA_SHA

MAX_BYTES = 256 * 1024 * 1024
SOURCES = (
    (INDEX_URL, INDEX_SHA, "index.parquet"),
    ("https://pinderdata.org/2024-02/metadata.parquet", METADATA_SHA, "metadata.parquet"),
)


def fetch(url, expected, path):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".partial")
    h = hashlib.sha256()
    n = 0
    try:
        with requests.get(url, stream=True, timeout=(15, 120)) as response:
            response.raise_for_status()
            with tmp.open("wb") as out:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if not chunk:
                        continue
                    n += len(chunk)
                    if n > MAX_BYTES:
                        raise ValueError(f"PINDER parquet exceeds {MAX_BYTES} byte bound")
                    h.update(chunk)
                    out.write(chunk)
        if h.hexdigest() != expected:
            raise ValueError(f"SHA256 mismatch for {url}: {h.hexdigest()}")
        tmp.replace(path)
        print(f"{path}: {n} bytes, SHA256 {expected}", flush=True)
    finally:
        tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("directory", type=Path)
    out = p.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    for url, expected, name in SOURCES:
        fetch(url, expected, out / name)
