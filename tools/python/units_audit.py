"""Audit every INPUTS/OUTPUTS entry in the shipped help for a unit.

L10.1 requires that every INPUTS/OUTPUTS entry state type, dimension,
description AND UNIT. This is the instrument that measures it, shipped so
the audit can be repeated rather than believed (the same reasoning as
tests/coverageReport.m).

IT REPORTS; IT DOES NOT GATE. A unit is a claim about a quantity, and
whether an entry needs one is a judgement: "order", "stages", "MaxIter"
and a ratio are dimensionless, and saying "dimensionless" for each would
be noise. So the classification is done by hand and recorded in the
handover (decision D-231); this script produces the list to classify.

TWO WAYS IT WAS WRONG BEFORE, both of which inflated the count:
  - a regex with an unescaped "(" inside a character class silently broke
    the group and reported 75% of entries as unit-less;
  - reading only an entry's FIRST line reported mu, omega, Windows and
    Targets as unit-less when every one of them names its unit on the
    continuation line.
A THIRD way it was wrong: the type exemptions were substring tests, so
"any" in "How many previous values" excused coreSmoothness's Window from
naming a unit. They are token matches now.

Measured after all three fixes: 257 entries, 26 without a unit token, of
which five were genuine and are now fixed; the other 21 are dimensionless
by hand-classification - an order, a stage count, an iteration cap, a
ratio, an index, a count.

    python3 tools/python/units_audit.py
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "toolbox" / "+gjToolbox"

UNIT_WORDS = [
    r"\bm\b", r"\bm/s\b", r"\bm/s\^?2\b", r"\bs\b", r"seconds", r"metres",
    r"meters", r"\bkg\b", r"\brad\b", r"radians", r"\bdeg\b", r"degrees",
    r"\bHz\b", r"m\^3", r"per second", r"dimensionless", r"unitless",
    r"\bbytes\b", r"\bJ/kg\b", r"m\^2", r"\bSTEPS\b",
]
NO_UNIT_TYPES = [
    "function_handle", "string", "logical", "struct", "cell", "char",
    "datetime", "duration", "table", "gjToolbox.", "matlab.",
    "MException", "any", "(none)", "name-value",
]

ENTRY = re.compile(r"^%\s{5}(\w+)\s+(\S.*)$")
HEADING = re.compile(r"^%\s{3}[A-Z][A-Z ]+\s*$")
IO = re.compile(r"^%\s{3}(INPUTS|OUTPUTS)\s*$")
CONT = re.compile(r"^%\s{8,}\S")


def has_unit(text):
    return any(re.search(u, text) for u in UNIT_WORDS)


def is_typeless(text):
    """Does the entry name a type that carries no unit by nature?

    A SUBSTRING TEST EXEMPTS THE WRONG ENTRIES. "any" in "How many
    previous values" matched, so coreSmoothness's Window was quietly
    excused from naming a unit; "cell" hides in "excellent", "char" in
    "character", "table" in "suitable". The type is a TOKEN at a word
    boundary, so match it as one - and anchor the dotted namespace
    prefixes, which are legitimately prefixes rather than whole words.
    """
    for t in NO_UNIT_TYPES:
        if t.endswith("."):
            if t in text:
                return True
        elif re.search(r"(?<![A-Za-z])" + re.escape(t) + r"(?![A-Za-z])",
                       text):
            return True
    return False


def audit():
    total, missing = 0, []
    for f in sorted(SRC.rglob("*.m")):  # +internal too (D-257)
        section = None
        for line in f.read_text(encoding="utf-8",
                                errors="replace").split("\n"):
            s = line.rstrip()
            if IO.match(s):
                section = "io"
                continue
            if HEADING.match(s):
                section = None
                continue
            if section != "io":
                continue
            m = ENTRY.match(s)
            if not m:
                if missing and CONT.match(s) and missing[-1][0] == f.name:
                    fn, nm, prev = missing[-1]
                    joined = prev + " " + s.strip("% ").strip()
                    if has_unit(joined):
                        missing.pop()
                    else:
                        missing[-1] = (fn, nm, joined)
                continue
            total += 1
            rest = m.group(2)
            if is_typeless(rest) or has_unit(rest):
                continue
            missing.append((f.name, m.group(1), rest))
    return total, missing


def main():
    total, missing = audit()
    print(f"INPUTS/OUTPUTS entries scanned : {total}")
    print(f"entries naming no unit         : {len(missing)} "
          f"({100 * len(missing) / max(total, 1):.0f}%)")
    print()
    for fn, name, rest in missing:
        print(f"  {fn:30} {name:16} {rest[:52]}")
    print()
    print("Each line above is a JUDGEMENT, not a defect: an order, a stage")
    print("count, an iteration cap and a ratio are dimensionless. See the")
    print("handover, decision D-231, for the classification.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
