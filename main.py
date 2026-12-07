"""Run the packaged 16S-to-DigiMicPy workflow."""

import argparse
from pathlib import Path
import tomllib

from digimic_gem import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("config.toml"))
    parser.add_argument("--asv-dir", type=Path, help="Reuse precomputed community ASV/count tables.")
    parser.add_argument("--catalog", type=Path, help="Reuse a GEM catalog with --asv-dir.")
    parser.add_argument("--community", action="append", default=[], help="Select a community (repeatable).")
    args = parser.parse_args()
    if args.catalog and not args.asv_dir:
        parser.error("--catalog requires --asv-dir")
    config_path = args.config.resolve()
    with config_path.open("rb") as stream:
        config = tomllib.load(stream)
    summary = run(
        config, config_path.parent, asv_dir=args.asv_dir,
        catalog=args.catalog, communities=args.community,
    )
    for name, result in summary.items():
        print(name, result)
    return int(any(result["status"] == "failed" for result in summary.values()))


if __name__ == "__main__":
    raise SystemExit(main())
