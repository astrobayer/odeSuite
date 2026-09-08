# CLAUDE.md — Gauss-Jackson Toolbox (odeSuite)

**Precedence.** `GJT_Integrator_Handover.md` is the single point of truth. Where
this file and the handover disagree, **the handover is right and this file is
stale.** Decisions are cited by D-number so the reasoning is read there, not
paraphrased here — this project has three recorded incidents of a second copy
of a fact drifting from the first (D-25, D-33, and erratum 8).

Everything below the **Status** heading goes stale by design. Re-read it against
the handover at the start of a session.

---

## Purpose

An exact orbit-determination integrator: the **doubly summed Gauss-Jackson**
method, for GRACE-class precise orbit determination. Repository
`matweigelt/odeSuite`, public, MIT, © 2026 Matthias Weigelt.

This is the **integrator only**. No gravity field, no drag, no ephemerides, no
data files (rule R9). Force models live in a separate toolbox implementing
`gjToolbox.DynamicsSource`; the only dynamics here are three analytic reference
problems used as fixtures.

## Non-negotiable rules (handover §1)

R1 doubly summed form only · R2 exact offline rational coefficients · R3
two-part time, never scale a tolerance by absolute time · R4 `n`-by-`m` state,
column-agnostic kernel · R5 fixed step in a segment · R6 every force evaluation
counted through `Budget` · R7 Neumaier summation · R8 `arguments` blocks ·
R9 no force modelling.

Time is **TAI everywhere** (Q5). Orders **2–14**, even and odd (Q6).

## Architecture

```
toolbox/+gjToolbox/     THE namespace — ONE FLAT LEVEL (D-24), private/ for internals
toolbox/doc/html/       reference pages, GENERATED from help blocks (D-25)
tests/run_gjToolbox.m   THE gate entry point; writes tests/last_run.txt
tools/+gjToolboxBuild/  repository scanners; not shipped
tools/python/           the mirror: derivation, manifest, doc/header gates
docs_src/MANIFEST.txt   ship manifest, verified before anything else (D-23)
```

`toolbox/` is **not** a namespace — it is the packaging root; everything below
it ships and nothing else does.

Layers L0–L10, calls downward only. L0 foundation · L1 coefficients · L2 time ·
L3 dynamics interface · L4 kernels · L5 planning · L6 driver · L7 diagnostics ·
L8 alternatives · L9 verification · L10 delivery.

## Key design decisions

| # | Decision |
|---|---|
| D-10 | The version literal exists in exactly one file, `versionInfo.m`. |
| D-16 | `Budget` perf gate is **derived**: 5 % of a 30 µs force model = 1.5 µs/call. Measured 0.062 µs. |
| D-24 | One flat namespace `gjToolbox`. Flattened members carry their old sub-namespace as a prefix (`coeffGenerate`, `coreStep`) because a package member is reachable by its short name from every other member — a flat `step` or `version` would shadow the built-in. `gjVersion` → `gjToolbox.versionInfo`. |
| D-25 | **One** documentation generator (MATLAB). Pages committed from the CI artefact. |
| D-26 | Documentation sync gate + retired-name scan, by content not stamp. |
| D-27 | The **classical Adams–Moulton coefficients** are the external oracle, standing in for the unreachable Berry & Healy GJ8 table. Order 2 → 5/12, 8/12, −1/12. |
| D-28 | Coefficients derived by **Lagrange evaluation**, not Gaussian elimination: identical exact results, 59 bits vs 62 at order 14. |
| D-29 | Exact rationals stored as **int64 data**, not comments — a comment cannot be tested. This is what caught D-30. |
| D-30 | Integer literals past 2^53 written `iI64('...')`. |
| D-31 | MATLAB exhaustive exactness check runs to order 10 (capability limit, 87 bits at order 14); the mirror covers all orders. **Open improvement:** test on the Lagrange basis instead. |
| D-32 | Default tag set = every **deterministic** tag (unit, property, contract, precision, regression). `Full` adds only `perf`. |
| D-33 | The two `coeffData` emitters share one **generated** copy of their prose. |
| D-34 | Dense-output tables live in `coeffData`, generated, not computed in `coeffTables`. |
| D-35 | **REOPENED — see Open tasks.** |

**The int64 ceiling is a property of the answer, not the method.** The widest
exact coefficient is 59 bits at order 14 and 65 at order 15; the peak
intermediate equals the peak final coefficient, so no better pivoting raises it.

## MATLAB conventions

- `arguments` block in every public function. Error identifiers
  `gjToolbox:<area>:<reason>`; build helpers `gjToolboxBuild:...`.
- **≤ 88 columns**, 4-space indent, ASCII only (no em dashes, no typographic
  quotes). Every file ends with
  `%   Generated <yyyy-mm-dd> <HH:MM> UTC by Claude <model> (Anthropic).`
- Help template, enforced statically: function files need SYNTAX, INPUTS,
  OUTPUTS, ERRORS; classdefs need SYNTAX, PROPERTIES, METHODS, ERRORS. Also
  expected: ALGORITHM, EXAMPLE, REFERENCES, See also.
- No printing from library code. No numeric status returns (R4: refuse, report,
  or proceed).
- Test classes `tThing.m` in `tests/`, discovered by glob — never registered.
  Every test declares its class in its own H1 comment.
- Comments say **why this and not the obvious alternative**, with measured
  numbers. Tolerances carry their derivation.

## Status (2026-08-24 — verify against the handover §6)

- **L0** complete, merged, green.
- **L1.1** (`Rat`, `coeffGenerate`, `coeffData`) merged — PR #5.
- **L1.2** (`coeffTables`, dense-output tables) merged — PR #7.
- **L1.3** (`coeffVerify`) **not started**.
- CI green at **334/334**, tags `unit property contract precision regression`.
- **MCP debt open**: no verdict from the local machine. CI is a hosted Linux
  runner on a different MATLAB update; the tiers cover different ground.

## Open tasks, highest first

1. **BLOCKING — resolve the P-06 / P-15 conflict (D-35).** P-06 says the dense
   output is `int_0^sigma` and never states the origin; **P-15 says σ is
   measured from the node the step starts at**, and requires exact reproduction
   at σ = 0 and σ = 1 with no snapping. The shipped tables use stencil node 0 as
   origin, which for order ≥ 3 is the wrong interval — the interpolant would
   miss the node it must hit exactly. Proposed: **P-15 wins**, regenerate with
   origin at `top-1`, amend P-06 to name the origin. *This is a specification
   edit and needs Matthias's confirmation.*
2. **L1.3 `coeffVerify`** — decide first whether it is the authority and the
   test classes call it (R1), or the reverse.
3. **L1 acceptance gate**, then **L2 `Grid`** (two-part time).
4. D-31's better fix; handover §12.4 findings 3–5 (records file separate from
   status; `codeAnalyzerConfiguration.json`; category coverage counting).

## Known pitfalls — all of these bit, none is hypothetical

**MATLAB semantics the Python mirror structurally cannot see:**

1. A numeric **literal is parsed as a `double` before `int64()` sees it**.
   `int64(-12798434136323813)` yields `...812`. Nine shipped coefficients were
   silently corrupted. Use `iI64` past 2^53.
2. int64 **saturates silently**; it does not wrap. Check *before* every multiply.
3. `int64/int64` **rounds to nearest**, it does not truncate. Use `idivide`.
4. **`isobject` returns true for a string** — MATLAB's fundamental types are
   objects. Name and refuse container types explicitly.
5. **Validator order in an `arguments` block matters.** NaN fails
   `mustBeNonnegative` too, so `{mustBeNonNan, mustBeNonnegative}` is the order
   that diagnoses NaN as NaN.
6. `datetime`'s `z` format needs an explicit `TimeZone`, or it errors.
7. `strncmp`'s length argument must be **scalar**.
8. In generated code, matrix rows need **`;`**, not a `...` continuation — the
   latter builds a 1×M² row vector that looks right in the file.
9. `timeit` warns on functions that are too fast; suppress it *inside the test
   that provokes it*, with an `onCleanup` restore.

**Process:**

10. **Run `git status` before any diagnosis.** The container tree has been
    silently overwritten three times; the last one cost two wrong diagnoses
    delivered as findings.
11. **Reconcile the predicted test count**, and add the cardinality of every
    `TestParameter` property or it under-counts. A miss is a finding even when
    green — that is how D-32 was found, after two rounds of treating it as
    bookkeeping.
12. **Fault-inject a check before quoting its silence as evidence.** Written in
    the same session as the thing it checks, its silence means nothing.
13. **Two hand-written copies of one prose block drift immediately** — 49 lines,
    inside the tool built to catch that pattern.
14. A test that passes at **one** order and fails at the rest is a wrong
    premise, not a numerical problem.

## The loop

Decide in the handover → branch → pre-check in the container → **predict the
count in writing** → push and open a **draft PR at once** (with
`on: pull_request`, a branch without a PR gets no runs) → record both verdicts
separately → Matthias merges. `main` is protected and requires branches to be
up to date.

Tier-B sessions cannot generate reference pages: CI runs the generator after
the gate and uploads `doc-html`; a session commits it. **CI never commits.**

```matlab
gjToolboxSetup(); run_gjToolbox();     % the gate → tests/last_run.txt
buildtool                              % check + test, same runner
```
```bash
python3 tools/python/make_manifest.py       # after ANY edit
cd tools/python && python3 -m unittest test_l0_mirror -v
```
