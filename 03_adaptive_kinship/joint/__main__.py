"""Forward the public study command to the two packages in the supplied checkout."""
import argparse
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(prog="python3 -m joint", add_help=False, allow_abbrev=False,
                                     description=__doc__)
    parser.add_argument("--builder", type=Path, help="Genetic Network Discovery checkout with genetic_kinship")
    args, remaining = parser.parse_known_args()
    if args.builder is None:
        if "-h" in remaining or "--help" in remaining:
            parser.print_help()
            print("Pass --builder DIR --help for the network fit arguments.")
            return
        parser.error("Supply --builder DIR")
    root = args.builder.resolve()
    if not all((root / package / "__init__.py").is_file()
               for package in ("genetic_network", "genetic_kinship")):
        parser.error("Use a Discovery checkout containing genetic_network and genetic_kinship")
    sys.path.insert(0, str(root))
    from genetic_kinship.__main__ import main as fit
    fit(["network", *remaining])


if __name__ == "__main__":
    main()
