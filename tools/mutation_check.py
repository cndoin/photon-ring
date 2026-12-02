"""
Mutation check: break the physics on purpose and confirm the tests notice.

A green suite proves nothing unless it can go red. Each mutation below is a
single, plausible mistake -- the kind that would survive a casual reading -- and
the entry records which test caught it. A mutation that no test catches is a hole
in the suite, and it is reported as a failure of this script.
"""

from __future__ import annotations

import os
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

MUTATIONS = [
    (
        "photonring/geodesic.py",
        "return 3.0 * mass * u * u - u",
        "return 3.0 * mass * u * u - 2.0 * u",
        "wrong coefficient in the orbit equation (2u instead of u)",
    ),
    (
        "photonring/geodesic.py",
        "return 3.0 * math.sqrt(3.0) * mass",
        "return 3.0 * math.sqrt(2.0) * mass",
        "wrong critical impact parameter (sqrt2 instead of sqrt3)",
    ),
    (
        "photonring/geodesic.py",
        "    fp = -2.0 * u_t + 6.0 * mass * u_t * u_t",
        "    fp = -2.0 * u_t + 3.0 * mass * u_t * u_t",
        "wrong derivative at the turning point",
    ),
    (
        "photonring/geodesic.py",
        "    return 2.0 * (total * h / 3.0) - math.pi",
        "    return 2.0 * (total * h / 3.0)",
        "deflection missing the -pi (wrong zero point)",
    ),
    (
        "photonring/inverse.py",
        "_STRONG_C = math.log(216.0 * (7.0 - 4.0 * _SQRT3)) - math.pi",
        "_STRONG_C = math.log(16.0 * (7.0 - 4.0 * _SQRT3)) - math.pi",
        "wrong Bozza constant prefactor (16 instead of 216)",
    ),
    (
        "photonring/inverse.py",
        "        target = theta_source + k * math.pi",
        "        target = theta_source + (k - 1) * math.pi",
        "off-by-one in the winding order",
    ),
    (
        "photonring/inverse.py",
        "        x = math.exp(_STRONG_C - target)",
        "        x = math.exp(_STRONG_C + target)",
        "sign error in the closed-form inverse",
    ),
]

# Mutations that were tried and are NOT used, with the reason. Recording them is
# part of the point: a surviving mutant that turns out to be equivalent is a
# finding about the code, and deleting the entry without a note would hide it.
# Currently empty, and the reason is worth recording.
#
#   fp = -2u_t + 6M u_t^2  ->  ... + 3M u_t^2
#
# This one was assumed equivalent on the reasoning that fp enters only through one
# quadrature node, so a 5x change there "cannot matter". Measured, it matters:
#
#     b = 5.3    deflection moves by 7.4e-04
#     b = 5.5                    by 4.4e-04
#     b = 8.0                    by 9.9e-05
#     b = 100                    by 3.7e-06
#
# which is far above the 2e-07 agreement the suite already demanded between the
# quadrature and the ODE path. So the reasoning was wrong before the measurement
# existed, and the mutant was a genuine coverage gap rather than an equivalence.
# It now has a test (TestQuadratureEndpointWeight). The note stays so the next
# person does not repeat the same plausible-sounding mistake.


def run_suite(timeout: float = 90.0):
    """Run the suite in a subprocess so a hanging mutant cannot hang this script.

    This matters more than it looks: one of the plausible mutations makes the
    integrator fail to converge, so the mutant does not FAIL, it spins. In-process
    that takes the whole mutation run down with it and tells you nothing. A
    timeout is reported as "caught", because a test that never terminates is a
    detected regression too -- but it is labelled distinctly so it is not confused
    with a clean assertion failure.
    """
    import subprocess
    import tempfile

    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"

    # Redirect to files, not pipes. On Windows, capture_output=True through a
    # pipe deadlocked every run here: the child produced output, the parent
    # blocked, and the timeout fired at 120 s for a suite that takes 8 s from a
    # shell. A file handle has no such back-pressure.
    with tempfile.TemporaryFile(mode="w+", encoding="utf-8",
                                errors="replace") as out:
        try:
            cp = subprocess.run(
                [sys.executable, "-m", "unittest", "discover", "-s", "tests",
                 "-q"],
                cwd=str(ROOT), env=env, stdout=out, stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL, timeout=timeout,
            )
            rc = cp.returncode
            out.seek(0)
            text = out.read()
        except subprocess.TimeoutExpired:
            return {"timeout": True, "failed": True, "count": -1,
                    "first": "timed out"}

    failed = rc != 0
    count = 0
    first = ""
    for line in text.splitlines():
        s = line.strip()
        if s.startswith(("FAIL:", "ERROR:")):
            count += 1
            if not first:
                first = s
    tail = text.strip().splitlines()
    return {"timeout": False, "failed": failed, "count": count,
            "first": first or (tail[-1] if tail else "")}


def main() -> int:
    # A previous run of this script left a mutation in the source tree: the
    # process was killed while a mutant was applied, so the `finally` that
    # restores the file never ran, and the next "baseline" was measured on
    # corrupted physics. Writes are journalled to disk now, and any journal left
    # behind at startup is replayed before anything else happens.
    journal = ROOT / ".mutation_journal.json"
    restore_pending(journal)

    print("baseline")
    for mod in [m for m in list(sys.modules) if m.startswith("photonring")]:
        del sys.modules[mod]
    base = run_suite()
    print(f"  failed={base['failed']} failures={base['count']}")
    if base["failed"]:
        print("  baseline is not green; mutations cannot be judged")
        return 2

    survived = []
    for path, old, new, description in MUTATIONS:
        target = ROOT / path
        original = target.read_text(encoding="utf-8")
        if old not in original:
            print(f"\n[{description}]")
            print("  SKIPPED: anchor text not found (the source moved)")
            survived.append(description + " (anchor missing)")
            continue

        mutant = original.replace(old, new)
        if mutant == original:
            print(f"\n[{description}]")
            print("  SKIPPED: replacement was a no-op")
            survived.append(description + " (no-op)")
            continue

        write_journal(journal, path, original)
        try:
            target.write_text(mutant, encoding="utf-8", newline="\n")
            res = run_suite()
        finally:
            target.write_text(original, encoding="utf-8", newline="\n")
            journal.unlink(missing_ok=True)

        print(f"\n[{description}]")
        if res["timeout"]:
            print("  caught by TIMEOUT (the mutant does not converge)")
        elif res["failed"]:
            print(f"  caught by {res['count']} test(s), first: {res['first']}")
        else:
            print("  SURVIVED -- the suite does not cover this mistake")
            survived.append(description)

    # prove the tree is back to its original state
    print("\nverifying the working tree was restored")
    post = run_suite()
    if post["failed"]:
        print("  RESTORE FAILED: the suite does not pass after mutations")
        return 3
    print("  ok")

    print("\n" + "=" * 60)
    if survived:
        print(f"{len(survived)} mutation(s) survived:")
        for s in survived:
            print("  -", s)
        return 1
    print(f"all {len(MUTATIONS)} mutations caught")
    return 0


def write_journal(journal, path: str, original: str) -> None:
    import json
    journal.write_text(json.dumps({"path": path, "content": original}),
                       encoding="utf-8")


def restore_pending(journal) -> None:
    import json
    if not journal.exists():
        return
    try:
        data = json.loads(journal.read_text(encoding="utf-8"))
        target = ROOT / data["path"]
        target.write_text(data["content"], encoding="utf-8", newline="\n")
        print(f"recovered {data['path']} from a previous interrupted run")
    except (ValueError, KeyError, OSError) as exc:
        print(f"could not recover from the journal: {exc}")
    finally:
        journal.unlink(missing_ok=True)


if __name__ == "__main__":
    sys.exit(main())
