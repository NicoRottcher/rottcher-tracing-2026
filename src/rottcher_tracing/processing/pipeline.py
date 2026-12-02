"""Processing pipeline: raw → interim → processed."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from rottcher_tracing.config import Paths, load_paths


class TraceProcessor:
    """
    Placeholder processor for membrane Ir tracing data.

    Replace `_process_array` with your instrument-specific logic.
    """

    def process_file(self, raw_path: Path) -> pd.DataFrame:
        """Load one raw file and return a processed dataframe."""
        # Stub: replace with ESRF-specific reader (HDF5, NeXus, etc.)
        if raw_path.suffix.lower() in {".csv", ".txt"}:
            frame = pd.read_csv(raw_path)
        else:
            frame = pd.DataFrame({"source": [raw_path.name], "value": [np.nan]})
        return frame

    def write_interim(self, frame: pd.DataFrame, dest: Path) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        frame.to_parquet(dest, index=False)

    def write_processed(self, frames: list[pd.DataFrame], dest: Path) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        combined.to_parquet(dest, index=False)


def run_processing_pipeline(paths: Paths | None = None) -> Path:
    """
    Process all files in data/raw → interim → data/processed/traces.parquet.

    Returns path to the combined processed file.
    """
    paths = paths or load_paths()
    paths.ensure_dirs()

    processor = TraceProcessor()
    interim_frames: list[pd.DataFrame] = []
    raw_files = sorted(paths.raw.glob("*"))
    raw_files = [p for p in raw_files if p.is_file()]

    for raw_path in raw_files:
        frame = processor.process_file(raw_path)
        interim_path = paths.interim / f"{raw_path.stem}.parquet"
        processor.write_interim(frame, interim_path)
        interim_frames.append(frame)

    processed_path = paths.processed / "traces.parquet"
    processor.write_processed(interim_frames, processed_path)
    return processed_path
