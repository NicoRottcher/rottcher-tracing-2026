#!/usr/bin/env python3
"""Build manifest.json for a Zenodo data deposit data/processed."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from rottcher_tracing.config import load_paths, load_repo_config


def _sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def _collect_files(
        data_root: Path,
        #subdirs: tuple[str, ...]
) -> list[dict]:
    entries: list[dict] = []
    #for sub in subdirs:
    base = data_root #/ sub
    if not base.is_dir():
        raise FileNotFoundError(f"{base} is not a directory")
        #continue
    for path in sorted(base.rglob("*")):
        if not path.is_file() or path.name == "manifest.json":
            continue
        rel = path.relative_to(data_root).as_posix()
        entries.append(
            {
                "path": rel,
                "sha256": _sha256_file(path),
                "size_bytes": path.stat().st_size,
            }
        )
    return entries


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--version",
        default="v1.0.0",
        help="Release version tag (stored in manifest metadata)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help=f"Output manifest path (default: data/manifest.json)",
    )
    args = parser.parse_args(argv)

    zenodo = load_repo_config()

    if len(zenodo) == 0:
        raise NameError("No Zenodo configuration found in paths.yaml")

    paths = load_paths()
    output = args.output or paths.data_root / "manifest.json"  #
    files = _collect_files(paths.data_root)

    if not files:
        print(f"No files found under {paths.data_root}.")
        return 1

    if args.version != zenodo.get("version"):
        raise NameError('Version number conflict. Update paths.yaml')

    manifest = {
        "name": zenodo.get("name"),
        "version": args.version,
        "software_release": zenodo.get("download_url"),
        "files": files,
    }

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    print(f"Wrote manifest with {len(files)} file(s): {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
