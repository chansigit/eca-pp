"""eca-pp COMMAND ...: one command for every step (0.6.1).

    eca-pp run IN -o OUT              standardize, then identify-columns
    eca-pp standardize | subset | identify-columns | integration-probe ...

The console script ``eca-pp`` and ``python -m eca_pp``; on Sherlock, ``run.sh``
takes the same commands inside the container.
"""

import importlib
import sys

COMMANDS = {
    "run": "eca_pp.run",
    "standardize": "eca_pp.standardize.cli",
    "subset": "eca_pp.subset.cli",
    "identify-columns": "eca_pp.identify_columns.cli",
    "integration-probe": "eca_pp.probe.cli",
}


def cli() -> None:
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        print(f"usage: eca-pp {{{'|'.join(COMMANDS)}}} [args...]", file=sys.stderr)
        raise SystemExit(64)
    command = sys.argv.pop(1)   # the step then reads its own arguments
    importlib.import_module(COMMANDS[command]).cli()


if __name__ == "__main__":
    cli()
