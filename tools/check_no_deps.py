"""
Fail the build if the package stops being stdlib-only.

The whole promise of this package is that its numbers can be checked without
installing anything. A dependency added for convenience would quietly break that,
and nothing else in CI would notice -- so this check exists and is run first.
"""

from __future__ import annotations

import ast
import pathlib
import sys

# Everything the standard library provides at 3.8 that this package may use.
ALLOWED = {
    "__future__", "argparse", "ast", "io", "json", "math", "os", "pathlib",
    "subprocess", "sys", "tempfile", "typing", "unittest", "dataclasses",
}


def main() -> int:
    package = pathlib.Path("photonring")
    if not package.is_dir():
        print(f"package directory not found: {package}")
        return 1

    offenders = []
    for path in sorted(package.glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root = alias.name.split(".")[0]
                    if alias.name.startswith("photonring"):
                        continue
                    if root not in ALLOWED:
                        offenders.append((path.name, alias.name))
            elif isinstance(node, ast.ImportFrom):
                if node.level and node.level > 0:
                    continue           # relative import inside the package
                if not node.module:
                    continue
                root = node.module.split(".")[0]
                if root.startswith("photonring"):
                    continue
                if root not in ALLOWED:
                    offenders.append((path.name, node.module))

    # the tests and tools may import more, but the shipped package may not
    if offenders:
        print("non-stdlib imports found in the package:")
        for name, mod in offenders:
            print(f"  {name}: {mod}")
        return 1

    pyproject = pathlib.Path("pyproject.toml")
    if pyproject.exists():
        text = pyproject.read_text(encoding="utf-8")
        # a [project] table with a non-empty dependencies list would be the other
        # way to sneak one in
        for line in text.splitlines():
            stripped = line.strip()
            if stripped.startswith("dependencies") and "[" in stripped:
                tail = stripped.split("[", 1)[1]
                if tail.strip() not in ("]", "],", "[]"):
                    print(f"pyproject declares dependencies: {stripped}")
                    return 1

    print(f"stdlib only: checked {len(list(package.glob('*.py')))} modules")
    return 0


if __name__ == "__main__":
    sys.exit(main())
