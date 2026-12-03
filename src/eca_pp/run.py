"""eca-pp run IN -o OUT: standardize, then identify-columns, in one command (0.6.1).

    OUT/standardize/        standardized.h5ad, merged_genes.csv.gz, result.json
    OUT/identify_columns/   result.json and the trial folders

The steps and their options are those of ``eca-pp standardize`` and
``eca-pp identify-columns``; this command runs one after the other and adds
nothing of its own. identify-columns runs when standardize exits 0 (ok or
needs_review); otherwise the command ends there with standardize's exit code
(2 rejected, 3 blocked, 1 error). IN and OUT are absolute paths.
"""

from __future__ import annotations

import argparse
import os

from eca_pp.core.result import EXIT_OK
from eca_pp.identify_columns import cli as identify_columns
from eca_pp.standardize import cli as standardize
from eca_pp.standardize.build import H5AD_FILENAME


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="eca-pp run",
        description="Standardize one single-cell h5ad, then identify its batch and "
                    "cell-type columns: OUT/standardize/ and OUT/identify_columns/.")
    p.add_argument("src", metavar="IN", help="source .h5ad (absolute path)")
    p.add_argument("-o", "--outdir", metavar="OUT", required=True,
                   help="output directory (absolute path)")
    standardize.add_options(p.add_argument_group("standardize"))
    identify_columns.add_options(p.add_argument_group("identify-columns"))
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    for name, path in (("IN", args.src), ("OUT", args.outdir)):
        if not os.path.isabs(path):
            parser.error(f"{name} must be an absolute path, got: {path}")
    out = args.outdir
    args.outdir = os.path.join(out, "standardize")
    code = standardize.run(args)
    if code != EXIT_OK:
        return code
    args.src = os.path.join(args.outdir, H5AD_FILENAME)
    args.outdir = os.path.join(out, "identify_columns")
    return identify_columns.run(args)


def cli() -> None:
    raise SystemExit(main())


if __name__ == "__main__":
    cli()
