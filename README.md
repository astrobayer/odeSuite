# Gauss-Jackson Toolbox

Precise orbit propagation for GRACE-class precise orbit determination, by the
**doubly summed** Gauss-Jackson method.

> **Status:** see `HANDOVER.md` section 6. The handover is the
> single point of truth for what is done and what is owed; this README does not
> restate it.

## Install

```matlab
cd <the folder holding this README>
setup_odeSuite();                % path, saved; release check; kernel; help index
gjToolbox.versionInfo("string")
```

`setup_odeSuite` is the only setup. It adds the repository root (which holds the namespace
`+gjToolbox/`), `tests/`, `tools/` and `examples/` to the path, checks the MATLAB release and the
toolboxes it needs (none), saves the path with `savepath` so it is there in
every later session, builds the native stepping kernel when it is missing or
stale, and indexes the help pages. `Save = false` leaves `pathdef.m` alone and
lasts for the session. It downloads nothing and stores no setting: odeSuite
reads no data (`docs/DATA_POOL.md` section 6).
The native kernel needs a C compiler (`mex -setup C`); without one the setup
warns and continues, and every MATLAB binding still works. Pass
`Build = "never"` to skip the kernel altogether. Distribution is this repository
only; there is no `.mltbx`.

## Tests

```matlab
cd <the folder holding this README>
runTest_odeSuite();              % the fast tier -> tests/last_run.txt
```

`runTest_odeSuite` is the only test entry point. It calls
`setup_odeSuite(Save = false)` itself, so the path is set for the run, the native
kernel is compiled when it is missing or older than `mex/` (which needs a C
compiler), `pathdef.m` is not touched, and the path it found is restored when
the run ends. It runs one of two tiers:

```matlab
runTest_odeSuite("fast")        % default: every deterministic tag; every pull request
runTest_odeSuite("deep")        % adds the speed tag (timings); only when you start it
```

Then **upload `tests/last_run.txt`**. That one file is the whole verdict: it
carries the environment, the manifest check, the static checks, the totals,
which classes loaded, the per-class seconds, the warning inventory and the raw
console output with every failure diagnostic and every measured PERF number.

`runTest_odeSuite` is the **one runner**. There is deliberately no second engine that
could disagree with it about what "the suite" means:

```matlab
runTest_odeSuite("Suite", "tBudget")           % narrow the SAME run
runTest_odeSuite("Name", "*Exceeded*")         % narrow by test name
runTest_odeSuite("deep", "Strict", true)       % throw when the gate is not green
runTest_odeSuite("fast", "Exit", true)         % batch: end MATLAB with status 0 or 1
```

`buildtool test` and `buildtool testDeep` call the same runner, so they write
the same `tests/last_run.txt`. That is deliberate: one file, always the
current one. The header's `invoked` line says which of them produced it, and a
run you want to keep gets its own file with `LogFile`.

A run is **GREEN** only when all of these hold: the manifest verified, the
static checks are clean, at least one class was discovered, every discovered
class loaded, nothing failed, nothing was incomplete, and no warning
identifier appeared outside the (currently empty) baseline. **The pass count
alone is not the gate.**

## Data

None: odeSuite reads and writes no data files (`docs/DATA_POOL.md` section 6).

## Layout

The common layout of every astrobayer toolbox (ci-admin `docs/REPO_LAYOUT.md`):

```
+gjToolbox/          THE namespace - flat, plus one sub-namespace for the kernels
  versionInfo.m      the one place a version number exists
  Budget.m Phase.m   validators, force-evaluation budget
  +internal/         the core* kernels: callable, tested, no compatibility promise
  private/           file-private helpers (the native MEX, built by the setup)
setup_odeSuite.m     THE setup: path, savepath, release check, native kernel, Help index
runTest_odeSuite.m   THE test entry point: runTest_odeSuite(tier); writes tests/last_run.txt
buildfile.m          build tasks
README.md  CHANGELOG.md  HANDOVER.md  CLAUDE.md  LICENSE  info.xml
resources/           functionSignatures.json (tab completion; MATLAB reads it here)
html/                reference pages that "doc" opens, generated from the help
docs/                DATA_POOL.md; src/theory.tex (the theory document)
tests/               one test class per source file; data/ (perfBaseline.json), +fixtures/
examples/            the worked examples
tools/+gjToolboxBuild/  build helpers and repository scanners (not shipped)
tools/python/        Python mirror, the ship-manifest generator
tools/MANIFEST.txt   the ship manifest: what this tree contains
mex/                 the C sources of the native kernel and its standalone checks
```

What a user needs on the path is the root and `+gjToolbox/`; the tests, the build
scripts and the handover sit beside it and are never called by shipped code
(`tToolboxMetadata` checks that no file below `+gjToolbox/` calls into them).

## Documentation

| Layer | Where |
|---|---|
| Per-function help, with units and error identifiers | `help gjToolbox.propagate` |
| Generated reference pages | `doc gjToolbox.propagate` |
| Theory, practice, and the measured numbers | `docs/src/theory.tex`, built by `buildtool doc` |
| What is done and what is owed | `HANDOVER.md` |

## Licence

MIT - see `LICENSE`.

## What it does

One entry point:

```matlab
mu  = 3.986004418e14;
r0  = [6878e3; 0; 0];
v0  = [0; sqrt(mu / 6878e3); 0];
sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 5520], ...
    r0, v0, gjToolbox.Options(Order = 8, Step = 60));
sol.report();                 % does this run deserve to be trusted?
[r, v] = sol.eval(0:10:5520); % dense output; v is exactly dr/dt
```

The output always carries the integrated quantity **and its first and second
derivatives**, at the nodes and anywhere in between.

| You want | Call |
|---|---|
| an orbit | `gjToolbox.propagate` |
| to choose the step first | `gjToolbox.selectStep` |
| to see the cost before paying it | `gjToolbox.Plan.preview(...).summary()` |
| the state transition matrix | `Options(Variational = "stm")`, then `sol.stm(t1, t2)` |
| to continue an arc exactly | `sol.restart(dyn, tspan)` |
| to plug in your own forces | subclass `gjToolbox.DynamicsSource` |

**`Order` names the degree the coefficients are exact for, not the
convergence exponent.** The global position error falls as `h^(order+2)`;
measured slopes are 6.04, 7.90, 10.16, 12.12 and 14.05 at orders 4, 6, 8, 10
and 12. See `docs/src/theory.tex`.

## Examples

The scripts in `examples/` (on the path after the Install step), every one of
them executed on every gate run - an example that no longer runs is worse than
no example.

```matlab
gjExample01QuickStart        % the smallest complete call
gjExample04StateTransition   % Phi, composition, symplecticity
gjExample09CustomForceModel  % writing your own source
```

## Scope

This toolbox is the **integrator**. It contains no force modelling at all - no
gravity field, no drag, no solar radiation pressure, no ephemerides, no data
files (design rule R9). Real force models live in a separate toolbox that
implements the `gjToolbox.DynamicsSource` interface. The only dynamics here are three
analytic reference problems used as test fixtures.

## Build

```matlab
buildtool            % check + test
buildtool check      % code analyzer, version-literal scan, help conformance
buildtool testDeep   % the deep tier: adds the speed tests (timings)
buildtool doc        % regenerate html from the help blocks
buildtool coeff      % regenerate the coefficient tables and diff them
buildtool mex        % build the native stepping kernel
```

Nothing in the build needs an internet connection, the Symbolic Toolbox or the
Parallel Computing Toolbox.

## Design rules that are not negotiable

| Rule | Meaning |
|---|---|
| R1 | One formulation: the doubly summed form. The closed form exists only as a test oracle. |
| R2 | Coefficients are exact constants, generated offline in rational arithmetic. |
| R3 | Two-part time. No tolerance is ever scaled by the magnitude of absolute time. |
| R4 | The integrated state is an `n`-by-`m` matrix; the kernel is column-agnostic. |
| R5 | Fixed step inside a segment. Estimate the local error, never adapt silently. |
| R6 | Every force evaluation is counted through `gjToolbox.Budget`. |
| R7 | Compensated (Neumaier) summation for all running sums and time accumulation. |
| R8 | `arguments` blocks for validation, never hand-rolled parsing. |
| R9 | No force modelling in this toolbox. |

Time is **TAI everywhere** (project decision Q5): every `t` handed to a
dynamics source is an offset in SI seconds from a TAI epoch. Conversions to or
from UTC, GPS, TT or UT1 happen outside the integrator, which never applies a
leap second.

## Why there is a manifest

The zip is the only channel between the authoring sandbox and the MATLAB that
is the ground truth, and transfers lose files. A lost file does not announce
itself: a missing test class simply drops out of a discovery-based runner and
the total still reads green over what did arrive. So the tree ships with a
list of what is in it, and `runTest_odeSuite` verifies that list **before** it discovers
a single class. After any edit, regenerate it:

```bash
python3 tools/python/make_manifest.py
```

## The Python mirror

`tools/python/test_l0_mirror.py` checks, without MATLAB, the decision logic of
the validators, the budget and `gjToolbox.versionInfo`, plus the repository
scanners run against the real `.m` files: version literals, help conformance,
bracket and block balance, ASCII encoding, provenance footers and the manifest.

```bash
cd tools/python && python3 -m unittest test_l0_mirror -v
```
