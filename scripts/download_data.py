import argparse
import sys

from rottcher_tracing.io.zenodo import download_zenodo
from rottcher_tracing.config import load_paths, load_repo_config

def main( argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo",
        default=None,
        help="Data from which repo to download (default: processed)",
    )
    parser.add_argument(
        "--url",
        default=None,
        help="Zenodo archive URL (default: from config/paths*.yaml)",
    )
    parser.add_argument(
        "--skip-verify",
        action="store_true",
        help="Skip manifest checksum verification",
    )
    args = parser.parse_args(argv)

    if args.repo_type == 'zenodo':
        return download_zenodo(
            url=args.url,
            skip_verify=args.skip_verify,
            yaml_config_name=args.repo
        )
    elif args.repo_type == 'esrf':
        yaml = load_repo_config()
        doi = yaml.get("doi", "(not configured)")
        landing = yaml.get("landing_page", "(not configured)")

        paths = load_paths()
        paths.ensure_dirs()
        path_to_data = paths.data_root # getattr(paths, args.repo)

        print("ESRF raw data must be obtained manually from the ESRF repository.")
        print(f"  DOI:          {doi}")
        print(f"  Landing page: {landing}")
        print(f"  Destination:  {path_to_data}")
        print()

        return 0
    else:
        raise NotImplementedError(f'No download routine for repo_type:{args.repo_type}')

if __name__ == "__main__":
    sys.exit(main())
