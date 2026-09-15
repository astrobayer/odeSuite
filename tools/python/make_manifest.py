#!/usr/bin/env python3
"""Generate and verify ``docs_src/MANIFEST.txt`` -- the ship manifest.

WHY THIS EXISTS
    The zip is the only channel between the authoring sandbox and the MATLAB
    that is the ground truth, and transfers lose files.  A lost file does not
    announce itself: a missing test class simply drops out of a
    discovery-based runner and the total still reads green over what did
    arrive; a truncated one fails to load and the symptom appears rounds later
    as a mysterious result.  This project has already seen a whole source tree
    silently replaced mid-session, so the risk is not hypothetical.

    So the tree ships with a list of what is in it, and ``tests/run_gjToolbox.m``
    checks that list BEFORE it discovers a single suite.  A transfer loss
    becomes one plain sentence at the top of the log instead of a hunt.

    It is GENERATED, every round, and never hand-edited.

WHAT IS IN A LINE

    <sha12>  <s1>-<s2>  <lines>  <path>

    sha12   first 12 hex of the SHA-256 of the NORMALISED bytes.  The strong
            hash; only this script reads it.
    s1, s2  a cheap two-part checksum of the same bytes that BASE MATLAB can
            reproduce in two vectorised lines:
                s1 = mod(sum(b), 65521)
                s2 = mod(sum(b .* (n:-1:1)), 2147483647)
            Both are exact in double precision: the weighted sum peaks near
            255*n^2/2, which is 1.3e14 for a one-megabyte file against the
            9.0e15 where doubles stop counting integers exactly, so MATLAB and
            Python agree to the last digit rather than to a tolerance.
    lines   newline count, plus one when the file does not end in a newline.
    path    relative to the repository root, with forward slashes.

WHY TWO CHECKSUMS AND NOT ONE
    The runner may not use a toolbox and may not use Java, and base MATLAB has
    no SHA.  The weighted sum is what MATLAB can compute, and it is a
    CORRUPTION detector, not a cryptographic hash: it catches truncation,
    substitution and reordering, and it is not proof against a deliberately
    crafted collision.  Nothing here needs it to be.

LINE ENDINGS ARE NORMALISED BEFORE HASHING, AND THIS IS NOT COSMETIC
    A zip round trip through a Windows tool can rewrite LF as CRLF.  If the
    hash were taken over the raw bytes, that alone would report every file in
    the tree as altered -- a check that cries wolf, which is the one outcome
    worse than no check at all.  CRLF and lone CR both fold to LF on both
    sides before anything is counted.

WHAT IS OUT OF SCOPE, STATED RATHER THAN HIDDEN
    * BINARY files are not listed.  A line count over PNG bytes would be
      meaningless and reading them as text in MATLAB is encoding dependent, so
      the extension allow-list below is the scope.
    * ``docs_src/MANIFEST.txt`` is excluded because it cannot contain its own
      hash.
    * NOTHING GIT IGNORES IS LISTED, and ``.gitignore`` is the only place that
      says what that is (D-157).  The manifest describes what ships, and a
      build output is not shipped: ``tests/last_run.txt``, which the verifying
      run rewrites; the help search index and ``custom_toolbox.json`` that
      ``gjToolboxSetup()`` writes; the files ``buildtool bench``, ``coverage``
      and ``package`` write.  Until D-157 a list of names here kept out three
      of them and the rest walked in, so the first gate session after any of
      those commands found the manifest stale.  git never reports a TRACKED
      file as ignored, so whatever is committed is listed.

WHY IT REFUSES OUTSIDE A GIT WORK TREE
    Without git nothing can tell a build output from a source, and a fallback
    that listed every text file would be this defect again, quietly.  Only
    GENERATING and ``--check`` need a clone; ``run_gjToolbox`` verifies the
    listed entries without walking the tree, so a zip still verifies in MATLAB.

USAGE
    python3 tools/python/make_manifest.py             # write the manifest
    python3 tools/python/make_manifest.py --check     # verify, do not write
    python3 tools/python/make_manifest.py --self-test # prove it detects a change
    echo $?                   # 0 = clean, 1 = mismatch, 2 = refused (no git)

Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
MANIFEST = REPO_ROOT / "docs_src" / "MANIFEST.txt"

# Text extensions the manifest covers.  See "WHAT IS OUT OF SCOPE" above.
# .c and .h JOINED THE LIST WITH gj_native.h (issue #31 round 1), and the
# reason they were missing is worth keeping: csrc/ landed as a PROTOTYPE that
# nothing shipped and nothing but a compiler read, so the suffix list was
# never taught about it. A normative CONTRACT now lives there, and a contract
# that arrived truncated would still parse - the version regex would find a
# number in whatever survived. Rule S2 is about exactly that: a file lost in
# transfer is invisible unless something counts it.
TEXT_SUFFIXES = {".m", ".md", ".py", ".txt", ".xml", ".html", ".css", ".json",
                 ".tex", ".mlx", ".yml", ".yaml", ".c", ".h"}

# Files and folders that are never listed, for reasons of STRUCTURE only. What
# is a build output is .gitignore's to say, and ignored_by_git asks it (D-157).
EXCLUDE_NAMES = {"MANIFEST.txt", ".gitkeep"}
EXCLUDE_DIRS = {".git"}


class ManifestError(RuntimeError):
    """The manifest cannot be generated or checked for the tree at a root."""

HEADER = """\
# Gauss-Jackson Toolbox SHIP MANIFEST -- GENERATED, never hand-edited.
#
# Regenerated every round by tools/python/make_manifest.py, and verified by
# tests/run_gjToolbox.m against what actually arrived BEFORE it discovers a single
# test class.
#
# Columns: sha12  s1-s2  lines  path
#   sha12    first 12 hex of SHA-256 over the LF-normalised bytes
#   s1-s2    a cheap checksum base MATLAB can reproduce:
#              s1 = mod(sum(b), 65521)
#              s2 = mod(sum(b .* (n:-1:1)), 2147483647)
#   lines    newline count, plus one when the file does not end in a newline
#
# Line endings are normalised (CRLF and lone CR both fold to LF) before
# anything is counted, so a zip round trip through a Windows tool does not
# report the whole tree as altered.
"""


def normalise(raw: bytes) -> bytes:
    """Fold CRLF and lone CR to LF, so the digest is line-ending agnostic."""
    return raw.replace(b"\r\n", b"\n").replace(b"\r", b"\n")


def digest(path: Path) -> tuple[str, int, int, int]:
    """Return (sha12, s1, s2, lines) for one file.

    The arithmetic mirrors IFILEDIGEST in tests/run_gjToolbox.m exactly; the two are
    written from this specification rather than translated from each other, so
    that agreement between them is evidence and not a tautology.
    """
    b = normalise(path.read_bytes())
    n = len(b)
    sha12 = hashlib.sha256(b).hexdigest()[:12]
    if n == 0:
        return sha12, 0, 0, 0
    s1 = sum(b) % 65521
    # Weight DESCENDING, matching run_gjToolbox.  A plain sum is blind to
    # reordering; the weight is what makes a transposition visible.
    s2 = sum(v * (n - i) for i, v in enumerate(b)) % 2147483647
    lines = b.count(b"\n") + (0 if b.endswith(b"\n") else 1)
    return sha12, s1, s2, lines


def ignored_by_git(root: Path, rels: list[str]) -> set[str]:
    """The members of RELS (POSIX, relative to ROOT) that git ignores.

    ROOT must be the TOP of a git work tree, and anything else raises
    ManifestError: a folder outside git has no ignore rules to ask, and a
    subfolder of someone else's work tree has the wrong ones.

    The paths go to git as NUL-separated BYTES. In text mode on Windows every
    line reaches git with a CR on the end, no file pattern matches it, and only
    the folder patterns seem to work - which is how the measurement behind
    D-157 first undercounted.
    """
    try:
        top = subprocess.run(["git", "-C", str(root), "rev-parse",
                              "--show-toplevel"], capture_output=True)
    except FileNotFoundError:
        raise ManifestError(
            "git is not on PATH, and git's ignore rules are what tell a build "
            "output from a source") from None
    here = top.stdout.decode("utf-8", "replace").strip()
    if top.returncode != 0 or Path(here).resolve() != Path(root).resolve():
        raise ManifestError(
            f"{root} is not the top of a git work tree, so a build output "
            f"cannot be told from a source; run this in a clone")
    if not rels:
        return set()
    done = subprocess.run(
        ["git", "-C", str(root), "check-ignore", "--stdin", "-z"],
        input=b"".join(r.encode("utf-8") + b"\0" for r in rels),
        capture_output=True)
    # Exit 0: some path is ignored. Exit 1: none is. Anything else: git failed.
    if done.returncode not in (0, 1):
        raise ManifestError("git check-ignore failed: " + done.stderr.decode(
            "utf-8", "replace").strip())
    return {p.decode("utf-8") for p in done.stdout.split(b"\0") if p}


def listed_files(root: Path) -> list[Path]:
    """Every text file the manifest covers, sorted by relative path.

    The walk finds the text files outside the structural exclusions; git then
    removes every one its ignore rules call a build output (D-157).
    """
    found: dict[str, Path] = {}
    for p in root.rglob("*"):
        if not p.is_file():
            continue
        if p.suffix.lower() not in TEXT_SUFFIXES:
            continue
        if p.name in EXCLUDE_NAMES:
            continue
        if any(part in EXCLUDE_DIRS for part in p.relative_to(root).parts):
            continue
        found[p.relative_to(root).as_posix()] = p
    ignored = ignored_by_git(root, list(found))
    return [found[rel] for rel in sorted(found) if rel not in ignored]


def render(root: Path) -> str:
    """The manifest text for the tree at ROOT."""
    lines = [HEADER]
    for p in listed_files(root):
        sha12, s1, s2, n = digest(p)
        rel = p.relative_to(root).as_posix()
        lines.append(f"{sha12}  {s1:05d}-{s2:010d}  {n:6d}  {rel}")
    return "\n".join(lines) + "\n"


def write(root: Path = REPO_ROOT) -> int:
    """Write the manifest.  Returns the number of files listed."""
    text = render(root)
    target = root / "docs_src" / "MANIFEST.txt"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")
    return len(listed_files(root))


def check(root: Path = REPO_ROOT) -> list[str]:
    """Compare the committed manifest against the tree.  Returns findings."""
    target = root / "docs_src" / "MANIFEST.txt"
    if not target.exists():
        return ["docs_src/MANIFEST.txt is missing"]
    if target.read_text(encoding="utf-8") != render(root):
        return ["docs_src/MANIFEST.txt does not match the tree; regenerate it"]
    return []


def self_test() -> list[str]:
    """Prove the check detects a change, so a passing check means something."""
    problems: list[str] = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        root = Path(tmp)
        (root / "toolbox").mkdir()
        (root / "toolbox" / "a.m").write_text("one\ntwo\n", encoding="utf-8")

        # REFUSED OUTSIDE A WORK TREE (D-157) - asked before git init makes
        # the folder one, and again of a subfolder once it is.
        try:
            listed_files(root)
            problems.append("a folder that is not a git work tree was accepted")
        except ManifestError:
            pass
        try:
            subprocess.run(["git", "init", "-q", str(root)], check=True,
                           capture_output=True)
        except (FileNotFoundError, subprocess.CalledProcessError):
            return problems + ["git init failed, so nothing else could run"]
        try:
            listed_files(root / "toolbox")
            problems.append("a subfolder of a git work tree was accepted")
        except ManifestError:
            pass

        # WHAT GIT IGNORES IS NOT LISTED, AND WHAT IT DOES NOT IGNORE IS (D-157).
        (root / ".gitignore").write_text("toolbox/out.txt\n", encoding="utf-8")
        (root / "toolbox" / "out.txt").write_text("generated\n", encoding="utf-8")
        names = [p.relative_to(root).as_posix() for p in listed_files(root)]
        if "toolbox/out.txt" in names:
            problems.append("a file git ignores was listed")
        if "toolbox/a.m" not in names:
            problems.append("a file git does not ignore was left out")

        write(root)
        if check(root):
            problems.append("a freshly written manifest did not verify")

        (root / "toolbox" / "a.m").write_text("one\nTWO\n", encoding="utf-8")
        if not check(root):
            problems.append("an altered file was not detected")

        (root / "toolbox" / "a.m").write_text("one\r\ntwo\r\n", encoding="utf-8",
                                              newline="")
        if check(root):
            problems.append("a CRLF rewrite was wrongly reported as a change")

        (root / "toolbox" / "a.m").unlink()
        if not check(root):
            problems.append("a missing file was not detected")
    return problems


def main(argv: list[str]) -> int:
    if "--self-test" in argv:
        problems = self_test()
        for p in problems:
            print(f"SELF-TEST: {p}")
        print("self-test:", "OK" if not problems else "FAILED")
        return 1 if problems else 0
    try:
        if "--check" in argv:
            problems = check()
        else:
            n = write()
    except ManifestError as err:
        print(f"MANIFEST: {err}")
        print("manifest: REFUSED")
        return 2
    if "--check" in argv:
        for p in problems:
            print(f"MANIFEST: {p}")
        print("manifest:", "OK" if not problems else "STALE")
        return 1 if problems else 0
    print(f"manifest written: {n} file(s) -> "
          f"{MANIFEST.relative_to(REPO_ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
