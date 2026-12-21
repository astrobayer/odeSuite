#!/usr/bin/env python3
"""A byte-exact Python mirror of gjToolboxBuild.exportHelpHtml.

WHY THIS EXISTS
    ``html`` is GENERATED from the help blocks, and the authoring
    sessions are Tier B: no MATLAB, so they cannot run ``buildtool doc``.  Until
    now every new public function meant a round trip - push, let CI regenerate
    the pages, recover them from the job log, commit them - and the
    documentation gate in ``doc_sync.py`` failed the whole branch in between.
    Thirty-three pages were recovered that way in one round.

    This removes the round trip.  It is not a second renderer: it reproduces
    the MATLAB one byte for byte, and ``check()`` is what says so.  On the
    forty-six pages MATLAB wrote, plus index.html and helptoc.xml, it
    reproduces every byte - which is why the pages it writes for a NEW file can
    be trusted before MATLAB has ever seen it.

WHAT IT IS NOT
    A licence to stop running the MATLAB generator.  ``buildtool doc`` stays the
    authority; this is the instrument that lets a Tier-B session keep the tree
    self-consistent between MATLAB verdicts, and the equality check is what
    would catch the generator changing under it.

Generated 2026-09-11 by Claude (Anthropic).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

from make_manifest import ignored_by_git

REPO_ROOT = Path(__file__).resolve().parents[2]
TOOLBOX = REPO_ROOT
OUT = REPO_ROOT / "html"

LEAD = ("Precise orbit propagation by the doubly summed Gauss-Jackson "
        "method. Reference pages are generated from the in-code help, so they "
        "cannot drift.")


# ---------------------------------------------------------------------------
# the same file list, the same names, the same help block
# ---------------------------------------------------------------------------


def list_sources() -> list[Path]:
    """Every shipped .m file except the generated doc folder itself."""
    # As gjToolboxBuild.exportHelpHtml: no private files, no carried files (D-332).
    carried = {"optionsEngine.m", "optionsEntry.m", "logbook.m"}
    return sorted(p for p in (TOOLBOX / "+gjToolbox").rglob("*.m")
                  if "private" not in p.parts and p.name not in carried)


def qualified(path: Path) -> str:
    """Mirror of gjToolboxBuild.qualifiedName."""
    rel = path.relative_to(TOOLBOX).with_suffix("")
    return ".".join(p[1:] if p.startswith("+") else p for p in rel.parts)


def help_block(path: Path) -> tuple[str, list[str]]:
    """Mirror of gjToolboxBuild.helpBlock: the H1 line and the whole block."""
    lines = path.read_text(encoding="utf-8").splitlines()
    decl = None
    for k, line in enumerate(lines):
        s = line.strip()
        if s == "" or s.startswith("%"):
            continue
        if s.startswith("classdef") or s.startswith("function"):
            decl = k
        break
    if decl is None:
        return "", []
    block: list[str] = []
    for line in lines[decl + 1:]:
        if line.strip().startswith("%"):
            block.append(line)
        else:
            break
    return (block[0] if block else ""), block


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------


def _h1_text(h1: str) -> str:
    return re.sub(r"^\s*%\s*\S+\s*", "", h1).strip()


def _escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _flush(buf: list[str]) -> list[str]:
    if not buf or all(b.strip() == "" for b in buf):
        return []
    return ["<pre>" + "\n".join(buf) + "</pre>"]


def _body(block: list[str]) -> str:
    """Escaped HTML with the conformance scanner's section headers promoted."""
    if not block:
        return "<p><em>No help text.</em></p>"
    txt = [_escape(re.sub(r"^\s*%\s?", "", ln)) for ln in block]
    parts: list[str] = []
    buf: list[str] = []
    for line in txt:
        stripped = line.strip()
        if stripped and re.fullmatch(r"[A-Z][A-Z ]+", stripped):
            parts += _flush(buf) + ["<h2>" + stripped + "</h2>"]
            buf = []
        else:
            buf.append(line)
    return "\n".join(parts + _flush(buf))


def _page(name: str, h1: str, body: str, banner: str) -> str:
    return "\n".join([
        "<!DOCTYPE html>", '<html lang="en">', "<head>",
        '<meta charset="utf-8"/>', f"<title>{name}</title>",
        '<link rel="stylesheet" type="text/css" href="gjToolbox.css"/>',
        "</head>", "<body>", '<div class="content">',
        '<p class="crumb"><a href="index.html">Gauss-Jackson Toolbox</a></p>',
        f"<h1>{name}</h1>", f'<p class="lead">{h1}</p>', body,
        f'<p class="footer">{banner}</p>', "</div>", "</body>",
        "</html>"]) + "\n"


def _index(names: list[str], h1s: list[str], banner: str) -> str:
    rows = [f'<tr><td><a href="{n}.html">{n}</a></td><td>{h}</td></tr>'
            for n, h in zip(names, h1s)]
    return "\n".join([
        "<!DOCTYPE html>", '<html lang="en">', "<head>",
        '<meta charset="utf-8"/>', "<title>Gauss-Jackson Toolbox</title>",
        '<link rel="stylesheet" type="text/css" href="gjToolbox.css"/>',
        "</head>", "<body>", '<div class="content">',
        "<h1>Gauss-Jackson Toolbox</h1>", f'<p class="lead">{LEAD}</p>',
        "<h2>Functions and classes</h2>", '<table class="api">', *rows,
        "</table>", f'<p class="footer">{banner}</p>', "</div>", "</body>",
        "</html>"]) + "\n"


def _helptoc(names: list[str], h1s: list[str]) -> str:
    items = [f'        <tocitem target="{n}.html">{n} - {h}</tocitem>'
             for n, h in zip(names, h1s)]
    return "\n".join([
        '<?xml version="1.0" encoding="utf-8"?>', '<toc version="2.0">',
        '    <tocitem target="index.html">Gauss-Jackson Toolbox',
        '        <tocitem target="index.html">Reference</tocitem>',
        *items, "    </tocitem>", "</toc>"]) + "\n"


# ---------------------------------------------------------------------------
# the two entry points
# ---------------------------------------------------------------------------


def banner() -> str:
    """gjToolbox.versionInfo("string"), read back from the committed index.

    ONE AUTHORITY, and it is MATLAB's. The version literal lives in
    versionInfo.m and the release date is stamped at build time, so a Python
    reimplementation of the banner would be a second authority for a string
    this file only has to preserve.
    """
    text = (OUT / "index.html").read_text(encoding="utf-8")
    found = re.search(r'<p class="footer">([^<]*)</p>', text)
    if found is None:
        raise SystemExit("html/index.html carries no version "
                         "banner; regenerate it with buildtool doc")
    return found.group(1)


def render() -> dict[str, str]:
    """Every page the generator would write, keyed by file name."""
    line = banner()
    names, h1s, pages = [], [], {}
    for f in list_sources():
        h1, block = help_block(f)
        name = qualified(f)
        names.append(name)
        h1s.append(_h1_text(h1))
        pages[name + ".html"] = _page(name, _h1_text(h1), _body(block), line)
    order = sorted(range(len(names)), key=lambda i: names[i])
    sorted_names = [names[i] for i in order]
    sorted_h1s = [h1s[i] for i in order]
    pages["index.html"] = _index(sorted_names, sorted_h1s, line)
    pages["helptoc.xml"] = _helptoc(sorted_names, sorted_h1s)
    return pages


def check() -> list[str]:
    """Findings, empty when the committed pages are what the mirror renders."""
    findings = []
    pages = render()
    for name, text in sorted(pages.items()):
        target = OUT / name
        if not target.exists():
            findings.append(f"{name} is missing from html")
        elif target.read_text(encoding="utf-8") != text:
            findings.append(f"{name} differs from its source help block")
    # WHAT GIT IGNORES IS NOT AN ORPHAN (D-157). setup_odeSuite() writes its
    # search index and custom_toolbox.json into this folder every session, and
    # this rule used to tell the user to delete them - and then fail the
    # repository checks on every tree the setup call had touched.
    entries = {p.name for p in OUT.glob("*")}
    rel = OUT.relative_to(REPO_ROOT).as_posix()
    ignored = ignored_by_git(REPO_ROOT, [f"{rel}/{n}" for n in sorted(entries)])
    orphans = ({n for n in entries if f"{rel}/{n}" not in ignored}
               - set(pages) - {"gjToolbox.css"})
    findings += [f"{name} has no source and should be deleted"
                 for name in sorted(orphans)]
    return findings


def write() -> list[str]:
    """Write every page, and report the ones that changed."""
    changed = []
    for name, text in sorted(render().items()):
        target = OUT / name
        if not target.exists() or target.read_text(encoding="utf-8") != text:
            changed.append(name)
        target.write_text(text, encoding="utf-8")
    return changed


def self_test() -> int:
    """Prove the check fires on a planted defect and is silent otherwise."""
    if check():
        print("SELF-TEST INCONCLUSIVE: the tree is already out of step")
        return 1
    victim = OUT / "index.html"
    saved = victim.read_text(encoding="utf-8")
    try:
        victim.write_text(saved.replace("</table>", "</table><!-- x -->"),
                          encoding="utf-8")
        if not check():
            print("SELF-TEST FAILED: a corrupted page was not detected")
            return 1
    finally:
        victim.write_text(saved, encoding="utf-8")
    # The orphan rule stays live now that it asks git (D-157): a page nobody
    # generates, and nothing ignores, is still reported.
    stray = OUT / "gjToolbox.selfTestOrphan.html"
    try:
        stray.write_text("<html></html>\n", encoding="utf-8")
        if not any("gjToolbox.selfTestOrphan.html" in f for f in check()):
            print("SELF-TEST FAILED: a page with no source was not detected")
            return 1
    finally:
        stray.unlink()
    if check():
        print("SELF-TEST FAILED: the check did not fall silent again")
        return 1
    print("self-test ok: the check fires on a defect and not otherwise")
    return 0


def main(argv: list[str]) -> int:
    if "--self-test" in argv:
        return self_test()
    if "--check" in argv:
        findings = check()
        for f in findings:
            print(f)
        print(f"{len(render())} page(s); {len(findings)} finding(s).")
        return 1 if findings else 0
    changed = write()
    for name in changed:
        print(f"wrote {name}")
    print(f"{len(render())} page(s); {len(changed)} rewritten.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
