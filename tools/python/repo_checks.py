"""Repository checks for Gauss-Jackson Toolbox level L0, in Python.

This module mirrors ``tools/+gjToolboxBuild`` so that ``buildtool check`` can be
exercised without MATLAB, and adds a structural lint that MATLAB itself would
otherwise be the only way to run (bracket balance, block/END balance, encoding,
provenance footers).  The scanners are deliberately written from the same
specification as the MATLAB versions rather than translated line by line, so
agreement between them is evidence, not tautology.

Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import re
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

VERSION_PATTERN = re.compile(r"\d+\.\d+\.\d+")
OPT_OUT_MARKER = "version-literal-ok"
ALLOWED_VERSION_FILE = REPO_ROOT / "+gjToolbox" / "versionInfo.m"

REQUIRED_FUNCTION_SECTIONS = ("SYNTAX", "INPUTS", "OUTPUTS", "ERRORS")
REQUIRED_CLASS_SECTIONS = ("SYNTAX", "PROPERTIES", "METHODS", "ERRORS")
RECOMMENDED_SECTIONS = ("ALGORITHM", "EXAMPLE")

BLOCK_OPENERS = {"function", "classdef", "if", "for", "parfor", "while",
                 "switch", "try", "arguments", "properties", "methods",
                 "events", "enumeration", "spmd"}


# ---------------------------------------------------------------------------
# discovery
# ---------------------------------------------------------------------------


# THE CARRIED FILES OF THE OPTIONS STANDARD (D-332): copied word for word from ci-admin
# options/ and pinned there, so they follow the organisation's text and not this
# toolbox's help, lint and version rules. Every scanner skips them; tOptionsConformance
# checks that they are the pinned ones.
CARRIED = {"optionsEngine.m", "optionsEntry.m", "tOptionsEngine.m",
           "tOptionsConformance.m", "logbook.m", "tLogbook.m"}


def list_source_files(roots) -> list[Path]:
    """Mirror of gjToolboxBuild.listSourceFiles."""
    out: list[Path] = []
    for r in roots:
        p = Path(r)
        if not p.is_absolute():
            p = REPO_ROOT / p
        if p.is_file():
            out.append(p)
        elif p.is_dir():
            out.extend(sorted(p.rglob("*.m")))
        else:
            raise FileNotFoundError(f"Scan root is neither file nor folder: {r}")
    return sorted(p for p in set(out) if p.name not in CARRIED)


def qualified_name(path: Path) -> str:
    """Mirror of gjToolboxBuild.qualifiedName."""
    rel = path.relative_to(REPO_ROOT).with_suffix("")
    parts = [p[1:] if p.startswith("+") else p for p in rel.parts]
    return ".".join(parts)


# ---------------------------------------------------------------------------
# help block parsing
# ---------------------------------------------------------------------------


@dataclass
class HelpInfo:
    kind: str
    h1: str
    block: list[str]


def help_block(path: Path) -> HelpInfo:
    """Mirror of gjToolboxBuild.helpBlock."""
    lines = path.read_text(encoding="utf-8").splitlines()
    kind, decl = "script", None
    for k, line in enumerate(lines):
        s = line.strip()
        if s == "" or s.startswith("%"):
            continue
        if s.startswith("classdef"):
            kind, decl = "classdef", k
        elif s.startswith("function"):
            kind, decl = "function", k
        break
    if decl is None:
        return HelpInfo("script", "", [])

    block: list[str] = []
    for line in lines[decl + 1:]:
        if line.strip().startswith("%"):
            block.append(line)
        else:
            break
    return HelpInfo(kind, block[0] if block else "", block)


def _has_section(block: list[str], name: str) -> bool:
    pat = re.compile(r"^\s*%\s+" + name + r"\s*$")
    return any(pat.match(line) for line in block)


# ---------------------------------------------------------------------------
# scanners
# ---------------------------------------------------------------------------


def scan_hardcoded_versions(
        roots=("+gjToolbox", "tests", "tools", "buildfile.m", "setup_odeSuite.m",
               "runTest_odeSuite.m")):
    """Mirror of gjToolboxBuild.scanHardcodedVersions."""
    findings = []
    for f in list_source_files(roots):
        if f == ALLOWED_VERSION_FILE:
            continue
        for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            if OPT_OUT_MARKER in line:
                continue
            hit = VERSION_PATTERN.search(line)
            if hit:
                findings.append((str(f.relative_to(REPO_ROOT)), i, hit.group(0),
                                 line.strip()))
    return findings


def scan_help_conformance(roots=("+gjToolbox",)):
    """Mirror of gjToolboxBuild.scanHelpConformance."""
    findings = []
    for f in list_source_files(roots):
        info = help_block(f)
        if info.kind == "script":
            continue
        missing, warns = [], []
        if not info.h1.strip().startswith("%" + f.stem.upper() + " "):
            missing.append("H1")
        required = (REQUIRED_CLASS_SECTIONS if info.kind == "classdef"
                    else REQUIRED_FUNCTION_SECTIONS)
        missing += [s for s in required if not _has_section(info.block, s)]
        warns += [s for s in RECOMMENDED_SECTIONS
                  if not _has_section(info.block, s)]
        if not any("See also" in line for line in info.block):
            warns.append("See also")
        if missing or warns:
            findings.append((str(f.relative_to(REPO_ROOT)), info.kind,
                             ", ".join(missing), ", ".join(warns)))
    return findings


# ---------------------------------------------------------------------------
# structural lint - the part MATLAB would normally do for us
# ---------------------------------------------------------------------------


def strip_code(line: str, in_block_comment: bool) -> tuple[str, bool]:
    """Remove comments and string literals from one MATLAB line.

    Handles the transpose-vs-string ambiguity of the apostrophe: a quote is a
    transpose when the previous non-blank character can end an expression.
    """
    s = line.strip()
    if in_block_comment:
        return ("", not s.startswith("%}"))
    if s.startswith("%{"):
        return ("", True)

    out = []
    i, n = 0, len(line)
    prev = ""
    while i < n:
        c = line[i]
        if c == "%":
            break
        if c == "." and line[i:i + 3] == "...":
            break
        if c == '"':
            i += 1
            while i < n:
                if line[i] == '"':
                    if i + 1 < n and line[i + 1] == '"':
                        i += 2
                        continue
                    break
                i += 1
            i += 1
            out.append("S")
            prev = "S"
            continue
        if c == "'":
            # Transpose only when the quote is GLUED to something that can end
            # an expression.  A quote preceded by whitespace opens a char
            # literal - this is what MATLAB does inside [ ] and it is the case
            # that broke the first version of this lint on  [a(1) '...']  .
            glued = i > 0 and not line[i - 1].isspace()
            if glued and prev and (prev.isalnum() or prev in ")]}._'"):
                out.append("'")          # transpose
                i += 1
                prev = "'"
                continue
            i += 1
            while i < n:
                if line[i] == "'":
                    if i + 1 < n and line[i + 1] == "'":
                        i += 2
                        continue
                    break
                i += 1
            i += 1
            out.append("S")
            prev = "S"
            continue
        out.append(c)
        if not c.isspace():
            prev = c
        i += 1
    return ("".join(out), False)


def structural_lint(
        roots=("+gjToolbox", "tests", "tools", "buildfile.m", "setup_odeSuite.m",
               "runTest_odeSuite.m")):
    """Bracket balance, block/END balance, encoding and provenance footer."""
    problems = []
    for f in list_source_files(roots):
        raw = f.read_text(encoding="utf-8")
        lines = raw.splitlines()

        # encoding and whitespace
        try:
            raw.encode("ascii")
        except UnicodeEncodeError as exc:
            problems.append((str(f.relative_to(REPO_ROOT)), 0,
                             f"non-ASCII character: {exc}"))
        for i, line in enumerate(lines, 1):
            if "\t" in line:
                problems.append((str(f.relative_to(REPO_ROOT)), i, "tab character"))
            if len(line) > 88:
                problems.append((str(f.relative_to(REPO_ROOT)), i,
                                 f"line length {len(line)} > 88"))

        # provenance footer: date and model, per the coding standard
        if not re.search(r"Generated \d{4}-\d{2}-\d{2} \d{2}:\d{2} UTC by Claude",
                         raw):
            problems.append((str(f.relative_to(REPO_ROOT)), 0,
                             "missing provenance footer with date and model"))

        # bracket and block balance
        depth = {"(": 0, "[": 0, "{": 0}
        opens = closes = 0
        in_block_comment = False
        for i, line in enumerate(lines, 1):
            code, in_block_comment = strip_code(line, in_block_comment)
            if not code.strip():
                continue
            first = re.match(r"\s*([A-Za-z_]\w*)", code)
            at_top = all(v == 0 for v in depth.values())
            if first and at_top:
                word = first.group(1)
                if word in BLOCK_OPENERS:
                    opens += 1
                elif word == "end" and re.fullmatch(r"\s*end\s*;?\s*", code):
                    closes += 1
            for c in code:
                if c in "([{":
                    depth[c] += 1
                elif c in ")]}":
                    depth["([{"[")]}".index(c)]] -= 1
        for br, d in depth.items():
            if d != 0:
                problems.append((str(f.relative_to(REPO_ROOT)), 0,
                                 f"unbalanced '{br}': net {d:+d}"))
        if opens != closes:
            problems.append((str(f.relative_to(REPO_ROOT)), 0,
                             f"block/END mismatch: {opens} openers, {closes} ends"))
    return problems


# ---------------------------------------------------------------------------
# THE DOCUMENTATION GENERATOR USED TO LIVE HERE, AND IT WAS DELETED.
#
# html had TWO generators: gjToolboxBuild.exportHelpHtml, which is
# what "buildtool doc" runs and what ships, and a Python re-implementation
# here, which is what actually produced the committed pages every round
# because the authoring sandbox has no MATLAB. Nothing compared them.
#
# DOCUMENTATION_GUIDE Part 3 names this exactly: one generator is the
# authority, and a careful transcription that survives becomes a second
# generator with no tests. The first CI run measured the cost - fifteen
# content pages byte-identical, gjToolbox.css differing on four lines,
# because the MATLAB writer wraps its rules at a narrower column. Cosmetic on
# the day it was found, and the copy nobody reads is the one that rots.
#
# The pages are now produced by the MATLAB generator ALONE, and committed by
# whoever can run it. In a Tier-B session that is nobody, so CI runs the
# generator after the gate and uploads the output as an artefact
# (WORKFLOW_GUIDE Part 6); a session downloads it and commits the files its
# change touched. CI never commits.
#
# DO NOT RE-ADD A PYTHON RENDERER HERE. If a future session cannot regenerate
# the pages, that is the artefact route's job, not a second implementation's.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Path-literal lint.
#
# TWO BUGS OF THE SAME SHAPE GOT THROUGH BEFORE THIS EXISTED, and both were
# invisible to every other check. A MATLAB source builds a path from SEPARATE
# quoted arguments -- fullfile(root, 'gjVersion.m') -- so a bulk
# rename that rewrites dotted NAMES rewrites those arguments too, and produces
# a path that is syntactically fine and points at nothing. The version scanner
# then stopped excluding the one file that is allowed to carry a version
# literal, and the buildstamp reader looked for its stamp inside a folder that
# no longer existed.
#
# The rule this enforces: if a quoted literal names a FILE THAT EXISTS in this
# repository, the literals around it must spell that file's real location.
# Literals naming files that do not exist yet -- every L1 to L10 deliverable --
# are ignored, because a path to something unwritten is not yet a mistake.
# ---------------------------------------------------------------------------

_FULLFILE = re.compile(r"fullfile\s*\(([^;]*?)\)\s*[;,)]", re.S)
_LITERAL = re.compile(r"""['"]([^'"]+)['"]""")


def path_literal_lint(roots=("+gjToolbox", "tests", "tools", "buildfile.m",
                             "setup_odeSuite.m", "runTest_odeSuite.m")):
    """Report fullfile() literal chains that misspell an existing file.

    Returns a list of (relative_file, line_number, message).
    """
    by_name = {}
    for p in REPO_ROOT.rglob("*"):
        if p.is_file():
            by_name.setdefault(p.name, []).append(
                p.relative_to(REPO_ROOT).as_posix())

    findings = []
    for f in list_source_files(roots):
        rel = f.relative_to(REPO_ROOT).as_posix()
        in_block = False
        for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            # STRIP_CODE replaces every string literal with a placeholder,
            # which is exactly what this lint needs to read. So it is used
            # only to decide whether the line is code at all, and the literals
            # are taken from the raw line. Getting this backwards is why the
            # first version of this lint reported nothing on a planted bug.
            stripped, in_block = strip_code(line, in_block)
            if not stripped.strip() or "fullfile" not in line:
                continue
            code = line.split("%")[0] if "'" not in line.split("%")[0] else line
            for m in _FULLFILE.finditer(code + ")"):
                parts = _LITERAL.findall(m.group(1))
                if not parts:
                    continue
                last = parts[-1]
                if "." not in last or last.startswith("."):
                    continue
                targets = by_name.get(last)
                if not targets:
                    continue          # a file that does not exist yet
                chain = "/".join(parts).replace("\\", "/")
                if not any(t == chain or t.endswith("/" + chain)
                           for t in targets):
                    findings.append((rel, n, (
                        f"fullfile literals spell {chain!r}, but {last!r} "
                        f"lives at {targets[0]!r}")))
    return findings


# ---------------------------------------------------------------------------
# .gitignore - a pattern that matches nothing (D-150)
# ---------------------------------------------------------------------------
# A DEAD PATTERN IS SILENT. git has no trailing-comment syntax, so in
# "release/   # packaged .mltbx files" the spaces and the note are part of the
# pattern, which then names a folder nobody will ever create. git reports
# nothing, and the file the line was meant to hide shows as untracked, which
# reads as intended. Six patterns sat in that state from L0 until D-148.
#
# TWO CHECKS, AND THEY INSPECT DIFFERENT THINGS ON PURPOSE. The first reads
# the text and names the defect that shipped. The second asks git itself,
# which is the authority on what a pattern means, and so catches a line that
# is dead for any reason - not only for the one already seen once.
# ---------------------------------------------------------------------------

_GITIGNORE_PROBEABLE = re.compile(r"^[A-Za-z0-9_.+~*?/-]+$")


def gitignore_trailing_comments(text: str) -> list[tuple[int, str]]:
    """Return (line_number, line) for every pattern line that carries a note.

    A line is a comment only when '#' is its FIRST character; whitespace
    followed by '#' anywhere else is part of the pattern. A file name that
    genuinely contains " #" can be written "[ ]#", which is not flagged.
    """
    return [(n, line) for n, line in enumerate(text.splitlines(), 1)
            if line.strip() and not line.startswith("#")
            and re.search(r"\s#", line)]


def gitignore_probe(line: str, leaf: str = "probe") -> str | None:
    """The path a .gitignore pattern line was written for, or None.

    Its first word, the leading "/" dropped, "*" and "?" read as "x", and LEAF
    placed inside a folder pattern. None when the line cannot be turned into a
    path - a negation, an escape, a bracket class.
    """
    word = line.split()[0]
    if not _GITIGNORE_PROBEABLE.match(word):
        return None
    path = word.lstrip("/").replace("*", "x").replace("?", "x")
    return path + leaf if path.endswith("/") else path


def gitignore_dead_patterns(text: str,
                            git: str = "git") -> list[tuple[int, str, str]]:
    """Return (line_number, line, reason) for every line git does not honour.

    Each pattern line is written ALONE into the .gitignore of a scratch
    repository, and "git check-ignore -v --no-index" must report it, as line 1
    of .gitignore, for the path the line was written for: its first word, the
    leading "/" dropped, "*" and "?" read as "x", and a file "probe" placed
    inside a folder pattern. Alone, because git names only the LAST matching
    line, so a dead pattern could hide behind a live one that overlaps it; and
    from .gitignore, because a global excludes file that happens to match the
    probe says nothing about this line.

    A line this cannot turn into a path - a negation, an escape, a bracket
    class - is REPORTED rather than skipped, so a new kind of pattern shows
    that this check has not been taught it.
    """
    findings = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        subprocess.run([git, "init", "-q", tmp], check=True,
                       capture_output=True)
        for n, line in enumerate(text.splitlines(), 1):
            if not line.strip() or line.startswith("#"):
                continue
            path = gitignore_probe(line)
            if path is None:
                findings.append((n, line, (
                    f"{line.split()[0]!r} is not a pattern this check can turn "
                    f"into a path; teach gitignore_probe before using it")))
                continue
            (Path(tmp) / ".gitignore").write_text(line + "\n",
                                                  encoding="utf-8")
            done = subprocess.run(
                [git, "-C", tmp, "check-ignore", "-v", "--no-index", "--",
                 path], capture_output=True, text=True)
            if not done.stdout.startswith(".gitignore:1:"):
                findings.append((n, line, (
                    f"git does not ignore {path!r} by this line - it "
                    f"matches nothing it was written for")))
    return findings


# ---------------------------------------------------------------------------
# the speed tier holds wall clock only (D-328, ci-admin CI_GUIDE D-27)
# ---------------------------------------------------------------------------

# An assertion that compares against an exact or logical answer, not against a
# time budget. A speed test that makes one is making a correctness claim, and a
# correctness claim that runs only when someone starts the speed tier by hand
# is the defect D-206 and D-328 found twice.
EXACT_ASSERTION = re.compile(
    r"\.(verify|assert)(Equal|True|False|Error|Empty|NotEmpty|That|Size|"
    r"Class|Warning|Length|NumElements)\s*\(")
REPRESENTATIVE = re.compile(r"%\s*Representative:\s*(.*)")
TEST_NAME = re.compile(r"\b(t\w+)/(t\w+)\b")


def read_test_methods(folder: Path) -> dict:
    """{(class, method): (tags, body lines)} for every test of ``folder``."""
    methods = {}
    for path in sorted(folder.glob("t*.m")):
        tags = None
        current = None
        for line in path.read_text(encoding="utf-8").splitlines():
            block = re.match(r"\s*methods\s*\((.*)\)", line)
            if block:
                current = None
                inside = block.group(1)
                tags = (set(re.findall(r"'(\w+)'", inside))
                        if re.match(r"\s*Test\b", inside) else None)
                continue
            fn = re.match(r"(\s+)function\s+(?:[^=\n]*=\s*)?(\w+)\s*\(", line)
            if fn:
                current = None
                if tags is not None and len(fn.group(1)) >= 4:
                    current = (path.stem, fn.group(2))
                    methods[current] = (tags, [])
                continue
            if current is not None:
                methods[current][1].append(line)
    return methods


def speed_tier_findings(folder: Path | None = None) -> list[str]:
    """A speed test that asserts an exact answer must name a fast twin.

    Every test tagged 'speed' whose body makes an EXACT_ASSERTION carries a
    comment "% Representative: tClass/tMethod ..." naming at least one test
    of this suite outside the speed tag. Everything else in the speed tier
    asserts only against a time, which is what the tag is for (D-328).
    """
    folder = folder or REPO_ROOT / "tests"
    methods = read_test_methods(folder)
    findings = []
    for (cls, name), (tags, body) in sorted(methods.items()):
        if "speed" not in tags:
            continue
        code = [b for b in body if not b.lstrip().startswith("%")]
        if not any(EXACT_ASSERTION.search(b) for b in code):
            continue
        named = []
        for i, b in enumerate(body):
            m = REPRESENTATIVE.search(b)
            if m:
                named = TEST_NAME.findall(m.group(1))
                for more in body[i + 1:]:
                    if not more.lstrip().startswith("%"):
                        break
                    named += TEST_NAME.findall(more)
                break
        key = f"{cls}/{name}"
        if not named:
            findings.append(f"{key} is tagged speed, asserts an exact answer "
                            "and names no Representative")
            continue
        for target in named:
            if target not in methods:
                findings.append(f"{key} names {'/'.join(target)}, which is "
                                "no test method")
            elif "speed" in methods[target][0]:
                findings.append(f"{key} names {'/'.join(target)}, which is "
                                "itself in the speed tier")
    return findings
