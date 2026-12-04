#!/usr/bin/env python3
"""Keep the two coeffData emitters' prose blocks byte-identical.

WHY THIS EXISTS
    ``coeffData.m`` is emitted twice: by ``coeff_reference.py``, which writes
    the committed file because a Tier-B session has no MATLAB, and by
    ``gjToolbox.coeffGenerate``, which must reproduce it BYTE FOR BYTE as the
    L1 acceptance gate.  The numbers in it are derived, so they cannot drift.
    The PROSE was written twice by hand, and it drifted immediately: the very
    first execution of the byte-for-byte gate found the two headers 49 lines
    apart.

    That is the two-sources-of-truth pattern, in the one place nobody thought
    to look for it, inside the tool built to catch it.  DOCUMENTATION_GUIDE
    Part 4: where a second statement is unavoidable, something mechanical must
    compare the two.  Here it can do better than compare - it can GENERATE.

WHAT IT DOES
    Rewrites the ``iHeader`` and ``iOtherwiseBlock`` functions inside
    ``coeffGenerate.m`` from the constants in ``coeff_reference.py``, as MATLAB
    string-array literals.  The Python side stays the authority because it is
    the side a Tier-B session can run.

    ``--check`` verifies the two are in step without writing, which is what CI
    runs: a drift then fails in the static job in milliseconds rather than in
    the MATLAB job minutes later.

USAGE
    python3 tools/python/sync_header.py            # regenerate
    python3 tools/python/sync_header.py --check    # verify only

Generated 2026-08-24 by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import sys
from pathlib import Path

import coeff_reference as cr

TARGET = cr.REPO_ROOT / "toolbox" / "+gjToolbox" / "coeffGenerate.m"

OTHERWISE = """    otherwise
        error('gjToolbox:coeff:order', ...
            ['No coefficient table for order %g. Supported: 2 to 14, even ' ...
             'and odd. The ceiling is exact-arithmetic capacity: the widest ' ...
             'exact coefficient is 59 bits at order 14 and 65 at order 15, ' ...
             'against the 63 an int64 holds.'], order);
end
end
"""


def as_matlab(name: str, why: str, text: str) -> str:
    """A MATLAB function returning TEXT verbatim, as a string-array literal."""
    out = [f"function s = {name}()",
           f"%{name.upper()} {why}",
           "%   GENERATED FROM tools/python/coeff_reference by",
           "%   tools/python/sync_header.py. Do not edit by hand: two",
           "%   hand-written copies of one prose block is what produced a",
           "%   49-line disagreement the first time the byte-for-byte gate ran.",
           "lines = ["]
    for line in text.split("\n"):
        out.append('"' + line.replace('"', '""') + '"')
    out += ["];", "s = strjoin(lines, newline);", "end"]
    return "\n".join(out)


def render(src: str) -> str:
    """SRC with both generated functions replaced."""
    blocks = [
        ("iHeader", "The help block and dispatch opening of the generated file.",
         cr.HEADER, "% " + "=" * 73 + "\nfunction s = iOtherwiseBlock()"),
        ("iOtherwiseBlock", "The unsupported-order branch of the generated file.",
         OTHERWISE, "% " + "=" * 73 + "\nfunction s = iEmitOrder(T)"),
    ]
    for name, why, text, stop in blocks:
        start = src.index(f"function s = {name}()")
        end = src.index(stop)
        src = src[:start] + as_matlab(name, why, text) + "\n\n" + src[end:]
    return src


def main(argv: list[str]) -> int:
    src = TARGET.read_text(encoding="utf-8")
    want = render(src)
    if "--check" in argv:
        if src != want:
            print("SYNC: coeffGenerate's prose blocks are out of step with "
                  "coeff_reference; run tools/python/sync_header.py")
            return 1
        print("header sync: OK")
        return 0
    TARGET.write_text(want, encoding="utf-8", newline="\n")   # LF everywhere
    print(f"synchronised iHeader and iOtherwiseBlock in "
          f"{TARGET.relative_to(cr.REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
