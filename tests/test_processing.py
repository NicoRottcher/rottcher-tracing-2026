"""Tests for processing and manifest utilities."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from rottcher_tracing.io.manifest import load_manifest, verify_manifest
from rottcher_tracing.processing.pipeline import TraceProcessor, run_processing_pipeline


@pytest.fixture
def paths(tmp_path, monkeypatch):
    """Point package paths at a temporary data tree."""
    monkeypatch.setenv("ROTTCHER_REPO_ROOT", str(tmp_path))
    (tmp_path / "pyproject.toml").write_text("[project]\nname = 'test'\n", encoding="utf-8")
    data = tmp_path / "data"
    for sub in ("raw", "interim", "processed"):
        (data / sub).mkdir(parents=True)
    (tmp_path / "outputs" / "figures").mkdir(parents=True)
    return tmp_path


def test_trace_processor_csv(paths: Path):
    raw = paths / "data" / "raw" / "sample.csv"
    pd.DataFrame({"value": [1.0, 2.0, 3.0]}).to_csv(raw, index=False)

    processor = TraceProcessor()
    frame = processor.process_file(raw)
    assert len(frame) == 3


def test_run_processing_pipeline(paths: Path, monkeypatch):
    monkeypatch.setenv("ROTTCHER_REPO_ROOT", str(paths))
    raw = paths / "data" / "raw" / "sample.csv"
    pd.DataFrame({"value": [1.0, 2.0]}).to_csv(raw, index=False)

    from rottcher_tracing.config import load_paths

    p = load_paths()
    out = run_processing_pipeline(p)
    assert out.is_file()
    frame = pd.read_parquet(out)
    assert len(frame) == 2


def test_manifest_verify(paths: Path):
    data_root = paths / "data"
    processed = data_root / "processed"
    processed.mkdir(parents=True, exist_ok=True)
    target = processed / "traces.parquet"
    target.write_bytes(b"test-content")

    import hashlib

    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    manifest = {
        "files": [
            {
                "path": "processed/traces.parquet",
                "sha256": digest,
                "size_bytes": target.stat().st_size,
            }
        ]
    }
    manifest_path = processed / "manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    entries = load_manifest(manifest_path)
    assert len(entries) == 1
    assert verify_manifest(data_root, manifest_path) == []
