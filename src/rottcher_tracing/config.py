"""Repository paths and configuration loading."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import yaml

_ENV_DATA_DIR = "ROTTCHER_DATA_DIR"
_ENV_REPO_ROOT = "ROTTCHER_REPO_ROOT"

timezone_measurements = 'Europe/Berlin'  # required for ec timestamp localizat

def get_repo_root() -> Path:
    """Return repository root (directory containing pyproject.toml)."""
    if env := os.environ.get(_ENV_REPO_ROOT):
        return Path(env).resolve()
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").is_file():
            return parent
    raise FileNotFoundError(
        "Could not locate repository root. Set ROTTCHER_REPO_ROOT to the project directory."
    )


@dataclass(frozen=True)
class Paths:
    """Standard data and output directories."""

    repo_root: Path
    data_root: Path
    figures: Path
    path_to_raw_data: Path
    path_to_processed_data: Path
    path_to_gas_events_xlsx: Path
    path_to_temp_data: Path
    path_to_ec_data: Path
    path_to_cad_model: Path
    path_to_cad_model_file_stp: Path
    path_to_pkl_data: Path
    path_to_sample_origin_position_json: Path
    path_to_waxs_literature: Path
    path_to_waxs_simulated: Path
    path_to_h5_data_columns_xlsx: Path
    path_to_waxs_image_integration: Path

    def ensure_dirs(self) -> None:
        """Create data and output directories if missing."""
        for path in (
            self.figures,
        ):
            path.mkdir(parents=True, exist_ok=True)


def load_paths(config_path: Path | None = None) -> Paths:
    """
    Load paths from config/paths.yaml (or paths.example.yaml) and environment.

    Environment overrides:
      ROTTCHER_REPO_ROOT — project root
      ROTTCHER_DATA_DIR  — root for data
    """
    repo_root = get_repo_root()
    cfg_file = config_path or repo_root / "config" / "paths.yaml"
    if not cfg_file.is_file():
        cfg_file = repo_root / "config" / "paths.example.yaml"

    data_root = Path(os.environ.get(_ENV_DATA_DIR, repo_root / "data"))

    if cfg_file.is_file():
        with cfg_file.open(encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
        if "data_root" in cfg:
            data_root = Path(cfg["data_root"])
            if not data_root.is_absolute():
                data_root = repo_root / data_root

    data_root = data_root.resolve()

    return Paths(
        repo_root=repo_root,
        data_root=data_root,
        figures=repo_root / "figures",
        # created
        path_to_raw_data = data_root / 'WAXS_XRF',
        path_to_processed_data=data_root / 'WAXS_XRF_INTEGRATED',
        path_to_gas_events_xlsx=data_root / 'GAS' / 'gas_events.xlsx',  # excel file with events if changing gas input
        path_to_temp_data=data_root / 'TEMPERATURE',  # with X1, X3, ... folders
        path_to_ec_data=data_root / 'ELECTROCHEMISTRY',  # with X1, X3, ... folders
        path_to_h5_data_columns_xlsx=data_root / 'h5_data_columns.xlsx',
        path_to_cad_model = data_root / 'CAD_MODEL',  # store data_cross_section.npy
        path_to_cad_model_file_stp = data_root / 'CAD_MODEL' / '20250503_inner_cell_Assembly.stp',  # CAD-Model of the measurement cell
        path_to_pkl_data = data_root / 'EXPERIMENTAL_PROCESSED',
        path_to_sample_origin_position_json = data_root / 'SAMPLE_INFO' / 'sample_origin_position.json',
        path_to_waxs_literature = data_root / 'LITERATURE_DATA' / 'waxs_diffractogram',
        path_to_waxs_simulated = data_root / 'LITERATURE_DATA' / 'waxs_simulated',
        path_to_waxs_image_integration = data_root / 'WAXS_image_integration',

    )

def load_repo_config(yaml_config_name: str = "zenodo") -> dict:
    repo = get_repo_root()
    #for name in ("paths.yaml", "paths.example.yaml"):
    name = "paths.yaml"
    cfg_path = repo / "config" / name
    if cfg_path.is_file():
        with cfg_path.open(encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh) or {}
        if yaml_config_name in cfg:
            return cfg[yaml_config_name]
    return {}
