"""Checksum manifest for Zenodo processed-data archives."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ManifestEntry:
    """Single file entry in manifest.json."""

    path: str
    sha256: str
    size_bytes: int


def load_manifest(manifest_path: Path) -> list[ManifestEntry]:
    """Load manifest.json from Zenodo archive or data/processed/."""
    with manifest_path.open(encoding="utf-8") as fh:
        data = json.load(fh)
    entries = data.get("files", data)
    return [
        ManifestEntry(
            path=item["path"],
            sha256=item["sha256"].lower(),
            size_bytes=int(item["size_bytes"]),
        )
        for item in entries
    ]


def _sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def verify_manifest(root: Path, manifest_path: Path) -> list[str]:
    """
    Verify files under root against manifest.

    Returns a list of error messages (empty if all OK).
    """
    errors: list[str] = []
    for entry in load_manifest(manifest_path):
        target = root / entry.path
        if not target.is_file():
            errors.append(f"missing: {entry.path}")
            continue
        size = target.stat().st_size
        if size != entry.size_bytes:
            errors.append(f"size mismatch for {entry.path}: expected {entry.size_bytes}, got {size}")
        digest = _sha256_file(target)
        if digest != entry.sha256:
            errors.append(f"checksum mismatch for {entry.path}")
    return errors
