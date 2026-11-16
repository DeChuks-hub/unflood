"""Command-line entry point: ``ambaliya info`` (more commands are added as the pipeline grows)."""

from __future__ import annotations

import argparse
import sys


def _info(_args) -> int:
    import numpy

    import ambaliya
    from ambaliya import core

    print(f"ambaliya {ambaliya.__version__}  (numpy {numpy.__version__})")
    if core.available():
        print(f"C++ core: yes, OpenMP {core.openmp_version()}, {core.max_threads()} threads")
    else:
        print(f"C++ core: not built ({core.import_error()})")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ambaliya", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("info", help="versions and whether the C++ core is available").set_defaults(
        func=_info
    )
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
