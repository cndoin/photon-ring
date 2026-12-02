"""
Check that the web pages are genuinely self-contained and offline-safe.

The promise on the README is that you can open these from file:// with no server
and no network. That is easy to break by pasting in a CDN link, and nothing else
in CI would notice -- the page would still work on the author's machine with
cached content. So it is checked mechanically.

Rules enforced here:
  * no <script src=...> or <link href=...> pointing at another origin
  * no fetch/XHR/WebSocket/sendBeacon calls
  * no external font, no @import in CSS
  * no analytics or pixel URLs
  * the file declares a charset (a UTF-8 page without one renders as mojibake
    when opened from the filesystem on some systems)
"""

from __future__ import annotations

import pathlib
import re
import sys

WEB = pathlib.Path("web")

# An external reference is any LOADED resource pointing at another origin: a
# script, a stylesheet, an image, a font, a form action. A plain <a href> to the
# project page is not a dependency -- clicking it is the reader's choice, and the
# page still works offline. So the check is on the attributes that cause a fetch,
# not on href as a whole. Getting this distinction wrong made the first version of
# this checker reject its own README link.
LOADING_ATTRS = re.compile(
    r"""\b(?:src|poster|action)\s*=\s*["']([^"']+)["']""",
    re.IGNORECASE,
)
LINK_STYLESHEET = re.compile(
    r"""<link\b[^>]*\brel\s*=\s*["']stylesheet["'][^>]*>""",
    re.IGNORECASE,
)
HREF_IN = re.compile(r"""\bhref\s*=\s*["']([^"']+)["']""", re.IGNORECASE)
CSS_URL = re.compile(r"""url\(\s*["']?([^"')]+)["']?\s*\)""", re.IGNORECASE)

NETWORK_CALLS = re.compile(
    r"""\b(?:fetch\s*\(|XMLHttpRequest|WebSocket\s*\(|navigator\.sendBeacon|"""
    r"""import\s*\(\s*["']https?:|EventSource\s*\()""",
)

CSS_IMPORT = re.compile(r"""@import\s+(?:url\()?["']?https?:""", re.IGNORECASE)

CHARSET = re.compile(r"""<meta[^>]+charset\s*=\s*["']?utf-8""", re.IGNORECASE)

SCHEME = re.compile(r"^[a-zA-Z][a-zA-Z0-9+.-]*:")


def _is_local(ref):
    ref = ref.strip()
    if not ref:
        return True
    if ref.startswith("#"):
        return True
    if ref.startswith("data:") or ref.startswith("blob:"):
        return True
    return not SCHEME.match(ref)          # a relative path


def check(path):
    """Return a list of problems; empty means the page is offline-safe."""
    problems = []
    text = path.read_text(encoding="utf-8", errors="replace")

    for m in LOADING_ATTRS.finditer(text):
        if not _is_local(m.group(1)):
            problems.append("loads from another origin: " + m.group(1)[:90])

    for m in LINK_STYLESHEET.finditer(text):
        for h in HREF_IN.finditer(m.group(0)):
            if not _is_local(h.group(1)):
                problems.append("external stylesheet: " + h.group(1)[:90])

    for m in CSS_URL.finditer(text):
        if not _is_local(m.group(1)):
            problems.append("css url() from another origin: " + m.group(1)[:80])

    for m in NETWORK_CALLS.finditer(text):
        problems.append("network call: " + m.group(0)[:60])

    for m in CSS_IMPORT.finditer(text):
        problems.append("css @import from the network")

    if not CHARSET.search(text):
        problems.append("no <meta charset=utf-8>")

    if "<script" not in text.lower():
        problems.append("no script at all -- is this really an interactive page?")

    return problems


def main() -> int:
    if not WEB.is_dir():
        print("web/ directory not found")
        return 1

    pages = sorted(WEB.glob("*.html"))
    if not pages:
        print("no html pages in web/")
        return 1

    failed = False
    for page in pages:
        problems = check(page)
        size = page.stat().st_size
        if problems:
            failed = True
            print(f"{page.name} ({size} bytes): {len(problems)} problem(s)")
            for p in problems:
                print("  -", p)
        else:
            print(f"{page.name} ({size} bytes): self-contained, no network calls")

    total = sum(p.stat().st_size for p in pages)
    print()
    print(f"{len(pages)} page(s), {total} bytes total")

    if failed:
        print("FAILED: a page depends on something outside this repository")
        return 1
    print("all pages are offline-safe")
    return 0


if __name__ == "__main__":
    sys.exit(main())
