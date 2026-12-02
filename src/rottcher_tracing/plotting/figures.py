"""Matplotlib helpers and example figure generation."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from rottcher_tracing.config import Paths, load_paths


def apply_publication_style() -> None:
    """Apply consistent rcParams for paper figures."""
    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "font.size": 10,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "legend.fontsize": 9,
            "figure.figsize": (3.5, 2.5),
        }
    )


def plot_example_trace(
    processed_path: Path | None = None,
    paths: Paths | None = None,
    output_name: str = "example_trace.pdf",
) -> Path:
    """
    Build an example figure from processed traces.

    Returns path to saved figure under outputs/figures/.
    """
    paths = paths or load_paths()
    paths.ensure_dirs()
    apply_publication_style()

    processed_path = processed_path or paths.processed / "traces.parquet"
    fig, ax = plt.subplots()

    if processed_path.is_file():
        frame = pd.read_parquet(processed_path)
        if "value" in frame.columns and frame["value"].notna().any():
            ax.plot(frame.index, frame["value"], lw=1.2)
        else:
            ax.text(0.5, 0.5, "No trace data", ha="center", va="center", transform=ax.transAxes)
    else:
        ax.text(
            0.5,
            0.5,
            "Run pipeline or download_data.py",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )

    ax.set_xlabel("Index")
    ax.set_ylabel("Signal")
    ax.set_title("Example trace")

    out_path = paths.figures / output_name
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path
