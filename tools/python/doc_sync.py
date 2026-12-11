#!/usr/bin/env python3
"""The documentation gates: page-versus-source sync, and retired names.

WHY THIS EXISTS
    ``toolbox/doc/html`` is GENERATED from the help blocks, and until now
    nothing checked that the shipped pages still matched the blocks they came
    from.  DOCUMENTATION_GUIDE Part 3 names the expensive case precisely: a
    stamp gate is not a content gate, and the failure that costs is content rot
    behind a correct footer -- twenty-one revisions of it, in the project that
    guide is drawn from.

    It matters more here than in a project with a live toolchain.  The
    authoring sessions are Tier B: no MATLAB, so they CANNOT run the
    generator.  The pages are committed from the CI artefact (decision D-25),
    and the only thing standing between that and a reference silently missing
    a function is somebody remembering to fetch the artefact.  This turns the
    reminder into a mechanism.

TWO GATES, AND THEY READ DIFFERENT THINGS
    ``check_sync``    every public source has a page, every page has a source,
                      and the page's TEXT still contains the source's help.
    ``check_retired`` no source mentions a name the namespace migration
                      retired.  CODING_GUIDE Part 10: a rename pass in one
                      case form is not a rename pass.  The migration of
                      2026-08-01 rewrote the lowercase dotted names and left
                      ``GJ.UTIL.MUSTBEORDER`` in ten uppercase See-also lines,
                      where it renders as a cross-reference to nothing.  The
                      sync gate would not have caught one of them: it compares
                      the page to the source, and the source was wrong.

THIS IS A CHECKER, NOT A GENERATOR, AND THE DISTINCTION IS THE POINT
    It reads the committed HTML and extracts text from it.  It never RENDERS
    any.  A second renderer here is exactly what D-25 deleted, and re-adding
    one to "compare" would recreate the two-sources-of-truth pattern in the
    name of preventing it.  ``tools/+gjToolboxBuild/exportHelpHtml.m`` is the
    only thing in this repository that writes a page.

WHERE IT RUNS, AND THE GAP THAT LEAVES
    In the ``static`` CI job, which every branch must pass before the MATLAB
    job starts, so a stale reference already blocks a green CI run.  It is NOT
    inside ``runTest_odeSuite``: the check is pure text over files, so a MATLAB
    implementation would buy no capability and would be a second reader of one
    rule.  The consequence is stated rather than hidden: a purely local
    ``runTest_odeSuite()`` does not judge documentation sync, and its log says so.

USAGE
    python3 tools/python/doc_sync.py             # both gates
    python3 tools/python/doc_sync.py --self-test # prove they fire
    echo $?                                      # 0 = clean, 1 = findings

Generated 2026-08-23 21:00 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import html
import re
import sys
from pathlib import Path

import repo_checks as rc

HTML_DIR = rc.REPO_ROOT / "toolbox" / "doc" / "html"
NON_PAGE = {"index.html"}

# Names the 2026-08-01 namespace migration retired (handover section 10), and
# the two the setup convention of 2026-12-11 retired (D-329).
# Matched CASE-INSENSITIVELY, which is the whole point: the migration was run
# on the lowercase forms and the uppercase See-also headers survived it.
RETIRED = [
    r"gj\.util\.", r"gj\.coeff\.", r"gj\.core\.", r"gj\.model\.",
    r"gj\.alt\.", r"gj\.reference\.",
    r"\bgjVersion\b", r"\bgjPropagate\b", r"\bgjPropagateBatch\b",
    r"\bgjOptions\b", r"\bgjDynamics\b", r"\bgjSelectStep\b",
    r"\bgjCompare\b", r"\bgjInvariants\b", r"\bgjConserved\b",
    r"\brun_gjt\b", r"\bgjt_setup\b", r"\bgjbuild\b",
    # The two entry points D-329 (2026-12-11) renamed after the repository:
    # setup_odeSuite and runTest_odeSuite. No alias was kept, so a source that
    # still names the old ones points at nothing.
    r"\brun_gjToolbox\b", r"\bgjToolboxSetup\b",
]
_RETIRED_RE = re.compile("|".join(RETIRED), re.IGNORECASE)


def public_sources() -> list[Path]:
    """Every shipped source that gets a reference page."""
    return [f for f in rc.list_source_files(["toolbox"])
            if "/doc/" not in f.as_posix()]


def page_text(path: Path) -> str:
    """The visible text of a generated page, tags stripped and entities undone.

    Deliberately crude: this must not become an HTML parser, because a parser
    is one refactor away from being a renderer.
    """
    raw = path.read_text(encoding="utf-8")
    raw = re.sub(r"<[^>]+>", "\n", raw)
    return html.unescape(raw)


def _norm(s: str) -> str:
    return " ".join(s.split())


def check_sync() -> list[str]:
    """Pages exist, correspond to sources, and still carry the help text."""
    findings: list[str] = []
    if not HTML_DIR.is_dir():
        return [f"{HTML_DIR.relative_to(rc.REPO_ROOT)} does not exist"]

    expected = {}
    for f in public_sources():
        expected[rc.qualified_name(f)] = f

    on_disk = {p.stem: p for p in HTML_DIR.glob("*.html")
               if p.name not in NON_PAGE}

    for name in sorted(set(expected) - set(on_disk)):
        findings.append(
            f"{name}: no reference page. A Tier-B session cannot generate "
            f"one; take toolbox/doc/html from the CI doc-html artefact.")
    for name in sorted(set(on_disk) - set(expected)):
        findings.append(
            f"{name}.html: a page with no source. Left behind by a rename?")

    # CONTENT, not the stamp. The rot this catches sits behind a correct
    # footer, which is why a footer comparison would report the tree clean.
    for name in sorted(set(expected) & set(on_disk)):
        block = rc.help_block(expected[name]).block
        text = _norm(page_text(on_disk[name]))
        for line in block:
            body = re.sub(r"^\s*%\s?", "", line).rstrip()
            if not body.strip():
                continue
            if _norm(body) not in text:
                findings.append(
                    f"{name}.html is stale: the help block contains "
                    f"{_norm(body)[:60]!r} and the page does not")
                break

    # The index and the table of contents are the two places a NEW function
    # goes missing without any page being wrong.
    index = HTML_DIR / "index.html"
    toc = HTML_DIR / "helptoc.xml"
    if index.is_file():
        body = index.read_text(encoding="utf-8")
        for name in sorted(expected):
            if f'"{name}.html"' not in body:
                findings.append(f"{name}: absent from index.html")
    else:
        findings.append("index.html is missing")
    if toc.is_file():
        body = toc.read_text(encoding="utf-8")
        for name in sorted(expected):
            if f'"{name}.html"' not in body:
                findings.append(f"{name}: absent from helptoc.xml")
    else:
        findings.append("helptoc.xml is missing")

    return findings


def check_retired(roots=("toolbox", "tests", "tools", "buildfile.m",
                         "setup_odeSuite.m", "runTest_odeSuite.m")) -> list[str]:
    """No source mentions a name the namespace migration retired.

    Only sources are scanned. The handover's section 10 IS the old-to-new map
    and has to name both sides; a check that flagged it would be reporting the
    documentation of the fix as the defect.
    """
    findings: list[str] = []
    for f in rc.list_source_files(list(roots)):
        rel = f.relative_to(rc.REPO_ROOT).as_posix()
        for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            # The opt-out marker, same idiom as the version scan's
            # "version-literal-ok". It exists for ONE case: a comment whose
            # subject IS the migration, where naming the retired name is the
            # point. A marker anywhere else is a defect wearing a hat.
            if "retired-name-ok" in line:
                continue
            m = _RETIRED_RE.search(line)
            if m:
                findings.append(
                    f"{rel}:{n}: retired name {m.group(0)!r} - "
                    f"{_norm(line)[:70]}")
    return findings


def self_test() -> list[str]:
    """Prove both gates fire on a planted defect, and restore the tree.

    VALIDATION_GUIDE Part 3: a check without a fixture proving it fires is not
    a check, and no coverage claim may come from an instrument written in the
    same session as the change it checks unless it has been shown to fail on a
    known defect. The defects planted here are the two ACTUALLY found when
    this file was written: a help block that moved on without its page, and an
    uppercase retired name the migration missed.

    IT MEASURES THE INCREMENT, NOT THE ABSENCE. An earlier version demanded a
    clean baseline and reported "the tree was not clean to begin with" as a
    self-test failure - which conflates "the gate found something" with "the
    gate is broken", and is guaranteed to fire on exactly the branch where the
    gate has just done its job. Comparing against the baseline findings is
    also the stronger statement: THIS defect produces a NEW finding.
    """
    problems: list[str] = []
    sources = public_sources()
    if not sources:
        return ["self-test: no sources to plant a defect in"]

    # A FUNCTION OR CLASS, NOT AN INDEX. A Contents.m is help text with no
    # code, and since D-257 the first source in sorted order is
    # +internal/Contents.m; drift planted there must not be what the gate is
    # judged on.
    victim = next((f for f in sources if f.stem != "Contents"), sources[0])
    name = rc.qualified_name(victim)
    page = HTML_DIR / f"{name}.html"
    original_src = victim.read_text(encoding="utf-8")
    base_sync = set(check_sync())
    base_retired = set(check_retired())

    # 1. a help block that has moved on without its page
    try:
        lines = original_src.splitlines(keepends=True)
        planted = False
        for i, ln in enumerate(lines):
            if ln.startswith("%") and len(ln.strip()) > 30:
                lines[i] = ln.rstrip("\n") + " PLANTED-DRIFT\n"
                planted = True
                break
        if not planted:
            problems.append("self-test: no help line to plant drift in")
        victim.write_text("".join(lines), encoding="utf-8")
        if not (set(check_sync()) - base_sync):
            problems.append("check_sync missed a help block that had changed")
    finally:
        victim.write_text(original_src, encoding="utf-8")

    # 2. a page that is not there at all
    if page.is_file():
        original_page = page.read_text(encoding="utf-8")
        try:
            page.unlink()
            if not (set(check_sync()) - base_sync):
                problems.append("check_sync missed a deleted page")
        finally:
            page.write_text(original_page, encoding="utf-8")
    else:
        problems.append(f"self-test: {page.name} absent, cannot plant its loss")

    # 3. an uppercase retired name - the case the migration actually left
    try:
        victim.write_text(original_src + "\n% See also GJ.UTIL.SOMETHING.\n",
                          encoding="utf-8")
        if not (set(check_retired()) - base_retired):
            problems.append("check_retired missed an uppercase retired name")
    finally:
        victim.write_text(original_src, encoding="utf-8")

    # 4. the marker must suppress, or the escape hatch is not real
    try:
        victim.write_text(
            original_src + "\n% See also GJ.UTIL.SOMETHING.  % retired-name-ok\n",
            encoding="utf-8")
        if set(check_retired()) - base_retired:
            problems.append("the retired-name-ok marker did not suppress")
    finally:
        victim.write_text(original_src, encoding="utf-8")

    if set(check_sync()) != base_sync or set(check_retired()) != base_retired:
        problems.append("self-test: the tree was not restored")
    return problems


def main(argv: list[str]) -> int:
    if "--self-test" in argv:
        problems = self_test()
        for p in problems:
            print(f"SELF-TEST: {p}")
        print("doc_sync self-test:", "OK" if not problems else "FAILED")
        return 1 if problems else 0

    findings = check_sync() + check_retired()
    for f in findings:
        print(f"DOC: {f}")
    print(f"doc_sync: {'OK' if not findings else f'{len(findings)} finding(s)'}")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
