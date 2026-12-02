#!/usr/bin/env python3
"""Download processed/interim data from Zenodo and verify manifest checksums."""

from __future__ import annotations

import shutil
import tempfile
import zipfile
from pathlib import Path

import requests
import yaml

from rottcher_tracing.config import get_repo_root, load_paths, load_repo_config
from rottcher_tracing.io.manifest import verify_manifest



def load_zenodo_config(yaml_config_name: str = "zenodo") -> dict:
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


def _download(url: str, dest: Path, chunk_size: int = 1 << 20) -> None:
    print(f"Downloading {url}")
    with requests.get(url, stream=True, timeout=120) as response:
        response.raise_for_status()
        total = int(response.headers.get("content-length", 0))
        downloaded = 0
        with dest.open("wb") as fh:
            for chunk in response.iter_content(chunk_size=chunk_size):
                if chunk:
                    fh.write(chunk)
                    downloaded += len(chunk)
                    if total:
                        pct = 100 * downloaded / total
                        print(f"\r  {pct:5.1f}%", end="", flush=True)
    print()


def _extract_archive(archive: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zf:
            zf.extractall(dest)
        return
    suffix = archive.suffix.lower()
    if suffix in {".tar", ".gz", ".tgz", ".bz2", ".xz"}:
        import tarfile

        with tarfile.open(archive) as tf:
            tf.extractall(dest, filter="data")
        return
    raise ValueError(f"Unsupported archive format: {archive}")


def _copy_tree_contents(src: Path, dest: Path) -> None:
    """Copy extracted files into data/processed (and interim if present)."""
    for path in src.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(src)
        # Skip macOS metadata
        if rel.parts and rel.parts[0] == "__MACOSX":
            continue
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)


def download_zenodo(
        url,
        skip_verify,
        yaml_config_name="zenodo",
) -> int:

    zenodo = load_repo_config(yaml_config_name)
    url = url or zenodo.get("download_url")
    if not url or "0000000" in url:
        print("Configure zenodo.download_url in config/paths.yaml (see paths.example.yaml).")
        return 1

    paths = load_paths()
    paths.ensure_dirs()
    path_to_data = paths.data_root # getattr(paths, yaml_config_name)


    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        archive = tmp_path / "zenodo_archive.zip"
        try:
            _download(url, archive)
        except requests.RequestException as exc:
            print(f"Download failed: {exc}")
            return 1

        extract_root = tmp_path / "extracted"
        try:
            _extract_archive(archive, extract_root)
        except (ValueError, OSError) as exc:
            print(f"Extract failed: {exc}")
            return 1

        # If archive has a single top-level folder, use it as root
        children = [p for p in extract_root.iterdir() if p.name != "__MACOSX"]
        src_root = children[0] if len(children) == 1 and children[0].is_dir() else extract_root

        _copy_tree_contents(src_root, path_to_data)

    manifest_name = zenodo.get("manifest_path", "manifest.json")
    manifest_path = path_to_data / manifest_name
    if not manifest_path.is_file():
        manifest_path = paths.data_root / manifest_name

    if skip_verify:
        print("Skipped manifest verification.")
        return 0

    if not manifest_path.is_file():
        print(f"Warning: manifest not found at {manifest_path}")
        return 0

    errors = verify_manifest(paths.data_root, manifest_path)
    if errors:
        print("Manifest verification failed:")
        for err in errors:
            print(f"  - {err}")
        return 1

    print("Manifest verification passed.")
    version = zenodo.get("version", "unknown")
    print(f"{yaml_config_name} data ({version}) ready under {path_to_data}")
    return 0
