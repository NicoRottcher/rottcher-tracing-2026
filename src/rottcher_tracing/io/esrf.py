"""ESRF raw data discovery (download handled by scripts/download_data.py)."""

from __future__ import annotations

from pathlib import Path


def list_raw_files(raw_dir: Path, pattern: str = "*") -> list[Path]:
    """List files under data/raw matching pattern."""
    if not raw_dir.is_dir():
        return []
    return sorted(raw_dir.glob(pattern))
