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
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

VERSION_PATTERN = re.compile(r"\d+\.\d+\.\d+")
OPT_OUT_MARKER = "version-literal-ok"
ALLOWED_VERSION_FILE = REPO_ROOT / "toolbox" / "+gjToolbox" / "versionInfo.m"

REQUIRED_FUNCTION_SECTIONS = ("SYNTAX", "INPUTS", "OUTPUTS", "ERRORS")
REQUIRED_CLASS_SECTIONS = ("SYNTAX", "PROPERTIES", "METHODS", "ERRORS")
RECOMMENDED_SECTIONS = ("ALGORITHM", "EXAMPLE")

BLOCK_OPENERS = {"function", "classdef", "if", "for", "parfor", "while",
                 "switch", "try", "arguments", "properties", "methods",
                 "events", "enumeration", "spmd"}


# ---------------------------------------------------------------------------
# discovery
# ---------------------------------------------------------------------------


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
    return sorted(set(out))


def qualified_name(path: Path) -> str:
    """Mirror of gjToolboxBuild.qualifiedName."""
    rel = path.relative_to(REPO_ROOT / "toolbox").with_suffix("")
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
        roots=("toolbox", "tests", "tools", "buildfile.m", "gjToolboxSetup.m")):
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


def scan_help_conformance(roots=("toolbox",)):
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
        roots=("toolbox", "tests", "tools", "buildfile.m", "gjToolboxSetup.m")):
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
# documentation generation - mirror of gjToolboxBuild.exportHelpHtml
# ---------------------------------------------------------------------------

CSS = """body { font-family: Helvetica, Arial, sans-serif; margin: 0; color: #1a1a1a; }
.content { max-width: 52rem; margin: 0 auto; padding: 2rem 1.5rem 4rem; }
h1 { font-size: 1.7rem; border-bottom: 2px solid #cfd8dc; padding-bottom: .3rem; }
h2 { font-size: 1.05rem; letter-spacing: .06em; color: #37474f; margin-top: 1.8rem; }
.lead { font-size: 1.05rem; color: #37474f; }
.crumb a { color: #00695c; text-decoration: none; font-size: .85rem; }
pre { background: #f5f7f8; border-left: 3px solid #b0bec5; padding: .7rem 1rem;
      overflow-x: auto; font-size: .87rem; line-height: 1.45; }
table.api { border-collapse: collapse; width: 100%; font-size: .92rem; }
table.api td { border-bottom: 1px solid #e0e0e0; padding: .35rem .5rem;
               vertical-align: top; }
table.api td:first-child { white-space: nowrap; font-family: Consolas, monospace; }
.footer { margin-top: 2.5rem; color: #78909c; font-size: .8rem; }"""


def _escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _body(block: list[str]) -> str:
    if not block:
        return "<p><em>No help text.</em></p>"
    txt = [_escape(re.sub(r"^\s*%\s?", "", line)) for line in block]
    parts, buf = [], []

    def flush():
        if buf and any(x.strip() for x in buf):
            parts.append("<pre>" + "\n".join(buf) + "</pre>")
        buf.clear()

    for line in txt:
        if re.fullmatch(r"[A-Z][A-Z ]+", line.strip()):
            flush()
            parts.append(f"<h2>{line.strip()}</h2>")
        else:
            buf.append(line)
    flush()
    return "\n".join(parts)


def export_help_html(out_dir: Path | None = None, banner: str | None = None):
    """Mirror of gjToolboxBuild.exportHelpHtml; writes the committed reference pages."""
    from gjToolbox_mirror import version_string

    out_dir = out_dir or (REPO_ROOT / "toolbox" / "doc" / "html")
    banner = banner or version_string()
    out_dir.mkdir(parents=True, exist_ok=True)

    files = [f for f in list_source_files(["toolbox"])
             if "/doc/" not in f.as_posix()]
    entries = []
    for f in files:
        info = help_block(f)
        name = qualified_name(f)
        h1 = re.sub(r"^\s*%\s*\S+\s*", "", info.h1).strip()
        entries.append((name, h1))
        page = "\n".join([
            "<!DOCTYPE html>",
            '<html lang="en">',
            "<head>",
            '<meta charset="utf-8"/>',
            f"<title>{name}</title>",
            '<link rel="stylesheet" type="text/css" href="gjToolbox.css"/>',
            "</head>",
            "<body>",
            '<div class="content">',
            '<p class="crumb"><a href="index.html">Gauss-Jackson Toolbox</a></p>',
            f"<h1>{name}</h1>",
            f'<p class="lead">{_escape(h1)}</p>',
            _body(info.block),
            f'<p class="footer">{banner}</p>',
            "</div>",
            "</body>",
            "</html>",
        ])
        (out_dir / f"{name}.html").write_text(page + "\n", encoding="utf-8")

    entries.sort()
    rows = "\n".join(
        f'<tr><td><a href="{n}.html">{n}</a></td><td>{_escape(h)}</td></tr>'
        for n, h in entries)
    index = "\n".join([
        "<!DOCTYPE html>",
        '<html lang="en">',
        "<head>",
        '<meta charset="utf-8"/>',
        "<title>Gauss-Jackson Toolbox</title>",
        '<link rel="stylesheet" type="text/css" href="gjToolbox.css"/>',
        "</head>",
        "<body>",
        '<div class="content">',
        "<h1>Gauss-Jackson Toolbox</h1>",
        '<p class="lead">Precise orbit propagation by the doubly summed '
        "Gauss-Jackson method. Reference pages are generated from the in-code "
        "help, so they cannot drift.</p>",
        "<h2>Functions and classes</h2>",
        '<table class="api">',
        rows,
        "</table>",
        f'<p class="footer">{banner}</p>',
        "</div>",
        "</body>",
        "</html>",
    ])
    (out_dir / "index.html").write_text(index + "\n", encoding="utf-8")

    toc_items = "\n".join(
        f'        <tocitem target="{n}.html">{n} - {_escape(h)}</tocitem>'
        for n, h in entries)
    toc = "\n".join([
        '<?xml version="1.0" encoding="utf-8"?>',
        '<toc version="2.0">',
        '    <tocitem target="index.html">Gauss-Jackson Toolbox',
        '        <tocitem target="index.html">Reference</tocitem>',
        toc_items,
        "    </tocitem>",
        "</toc>",
    ])
    (out_dir / "helptoc.xml").write_text(toc + "\n", encoding="utf-8")
    (out_dir / "gjToolbox.css").write_text(CSS + "\n", encoding="utf-8")
    return [e[0] for e in entries]


# ---------------------------------------------------------------------------
# Path-literal lint.
#
# TWO BUGS OF THE SAME SHAPE GOT THROUGH BEFORE THIS EXISTED, and both were
# invisible to every other check. A MATLAB source builds a path from SEPARATE
# quoted arguments -- fullfile(root, 'toolbox', 'gjVersion.m') -- so a bulk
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


def path_literal_lint(roots=("toolbox", "tests", "tools", "buildfile.m",
                             "gjToolboxSetup.m")):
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
