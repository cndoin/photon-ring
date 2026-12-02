"""
Small file-writing helper that works on Python 3.8.

`pathlib.Path.write_text(newline=...)` was added in 3.10. On 3.8 and 3.9 it
raises

    TypeError: write_text() got an unexpected keyword argument 'newline'

This package declares 3.8 support, so it cannot use it. CI caught this on the
ubuntu-24.04 / py3.8 job, which is exactly the job that exists for it.

The helper is one function rather than a try/except at each call site, because
the failure mode is a crash at the moment of writing -- the least convenient
place to discover a compatibility problem, and the easiest to reintroduce.
"""

from __future__ import annotations

import io
import pathlib


def write_text(path, text: str, newline: str = "\n") -> None:
    """Write UTF-8 text with an explicit newline, on any supported Python.

    `newline=""` would mean "no translation"; passing the literal newline
    character and disabling translation gives the same bytes as
    Path.write_text(text, encoding="utf-8", newline=newline) does on 3.10+.
    """
    p = pathlib.Path(path)
    with io.open(p, "w", encoding="utf-8", newline="") as handle:
        handle.write(text.replace("\n", newline) if newline != "\n" else text)
