# CLAUDE.md — read this first

**This file POINTS. It does not RESTATE.** Every design decision, obligation
and status statement lives in `GJT_Integrator_Handover.md`, which is the single
point of truth. Where this file and the handover disagree, **the handover is
right and this file is stale.**

## The single point of truth

| Question | Where the answer lives |
|---|---|
| What is being built, and why this way | `GJT_Integrator_Handover.md` §0–§4 |
| What each level must deliver | `GJT_Integrator_Handover.md` §5 (`L0`…`L10`) |
| What is done and what is owed | `GJT_Integrator_Handover.md` §6, and §5a for L0 |
| Decisions D-01…, with their reasoning | `GJT_Integrator_Handover.md` §5a.3 |
| Standing process rules S1–S7 | `GJT_Integrator_Handover.md` §8 |
| The old-to-new namespace map | `GJT_Integrator_Handover.md` §10 |
| The exact-rational derivation of the coefficients | `GJT_Integrator_Handover.md` §11 |

The four guides in the Claude Project — `CODING_GUIDE`, `VALIDATION_GUIDE`,
`DOCUMENTATION_GUIDE`, `WORKFLOW_GUIDE` — are HOW-TO. They carry the reasoning
in a form another project could adopt. The handover carries the binding rules
for *this* toolbox. Same precedence: handover wins.

## Commands

```matlab
setup_odeSuite(Save = false);        % path + kernel build if stale + Help index; Save = true (default) also savepaths
runTest_odeSuite();                  % THE gate, tier "fast" -> tests/last_run.txt
runTest_odeSuite("deep");            % adds the speed tag (timings)
runTest_odeSuite("Suite", "tRat");   % narrow the SAME run
buildtool                            % check + test; test delegates to runTest_odeSuite
buildtool doc                     % regenerate toolbox/doc/html from the help
```

```bash
python3 tools/python/make_manifest.py            # regenerate the ship manifest
python3 tools/python/make_manifest.py --check    # verify it against the tree
cd tools/python && python3 -m unittest test_l0_mirror -v    # the mirror
```

## Hard rules

1. **One runner, one log.** `runTest_odeSuite.m` (repository root) is the only way to run
   tests and `tests/last_run.txt` is the only artefact a review reads. CI and
   the local machine produce the same file; the header's `invoked` line says
   which. Handover §8 rule S1.
2. **Regenerate the manifest after any edit**, before building a zip. A file
   lost in transfer is otherwise invisible: it simply drops out of a
   discovery-based runner and the total still reads green. Handover §8 rule S2.
3. **Green is not the pass count.** Manifest verified, static checks clean, no
   instrumentation failure, every discovered class loaded, zero failed, zero
   incomplete, no warning identifier outside the (empty) baseline.
4. **The version number lives in exactly one place**,
   `toolbox/+gjToolbox/versionInfo.m`. A literal anywhere else fails the scan.
   Decision D-10.
5. **Declare the execution tier in the first line of every session**, and never
   report "green" without naming the tier. `VALIDATION_GUIDE` Part 8.
6. **Nothing but the handover records status.** A pull-request body, a commit
   message or this file may point at it; none may restate it.
7. **Public repository.** No measurement data, no credentials, no personal
   information. The free MATLAB on GitHub's runners exists only for public
   repositories, so this is also what keeps CI working.
8. **Matthias alone merges.**

## The loop

`WORKFLOW_GUIDE` Part 5 owns it. In one line: decide in the handover, develop
on a branch, pre-check in the container, **predict the count in writing**, push
and open a *draft* PR at once — with `on: pull_request`, a branch without a PR
gets no CI runs at all — then record both verdicts separately, CI and MCP.

## Layout

```
toolbox/+gjToolbox/     THE namespace, flat; +internal/ the kernels (D-257); private/ the MEX
toolbox/doc/html/       generated reference pages ("doc gjToolbox.Rat")
setup_odeSuite.m        THE setup (root)
runTest_odeSuite.m      the gate entry point (root): runTest_odeSuite(tier)
tools/+gjToolboxBuild/  repository scanners; not shipped in the .mltbx
tools/python/           the mirror, the derivation, the manifest generator
docs_src/MANIFEST.txt   what a zip contains; verified before anything else
```

`toolbox/` is not a namespace, it is the packaging root: everything beneath it
ships and nothing else does.

---

*Created 2026-08-23 by Matthias Weigelt with the assistance of Claude Opus 5
(Anthropic).*
