"""
Entry point for `python -m photonring`.

WHY THIS FILE EXISTS

Every subcommand lives in cli.py, and cli.py is runnable on its own as
`python -m photonring.cli table`. That form requires the module path, which is a
detail of how the package is laid out rather than something a user should have
to know. With this file present, the layout is invisible:

    python -m photonring table
    python -m photonring check
    python -m photonring shadow --mass 6.5e9 --distance 16.8 --unit Mpc

and the installed console script `photonring` does the same thing. All three
routes call cli.main() and therefore have identical behaviour and exit codes,
which is the property worth having: one implementation, three ways to reach it.

The `if __name__ == "__main__"` guard is not optional here. Without it the
module would exit when imported, and `import photonring.__main__` -- which is
what `python -m` does before running anything -- would never reach the call.
"""

from __future__ import annotations

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
