"""Command-line entry point: ``ambaliya info`` and ``ambaliya demo``."""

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


def _demo(args) -> int:
    from ambaliya import demo

    size = {"nx": 120, "ny": 60, "dx": 10.0} if args.quick else {}
    r = demo.run(use_core=False if args.python else None, **size)
    demo.figure(r, args.out)
    print(
        f"{r['solver']}: {r['steps']} steps in {r['seconds']:.2f} s; relative volume change "
        f"{r['relative_volume_change']:.1e} (closed walls, so it should be ~0); wrote {args.out}"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ambaliya", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("info", help="versions and whether the C++ core is available").set_defaults(
        func=_info
    )
    d = sub.add_parser("demo", help="a dam break into a dry valley: seconds, no data needed")
    d.add_argument("--out", default="ambaliya_demo.png", help="figure to write")
    d.add_argument("--python", action="store_true", help="use the Python reference solver")
    d.add_argument("--quick", action="store_true", help="a coarser grid (10 m), for tests")
    d.set_defaults(func=_demo)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
