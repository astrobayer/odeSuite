# Gauss-Jackson Toolbox

Precise orbit propagation for GRACE-class precise orbit determination, by the
**doubly summed** Gauss-Jackson method.

> **Status:** see `GJT_Integrator_Handover.md` section 6. The handover is the
> single point of truth for what is done and what is owed; this README does not
> restate it.

## Install

```matlab
cd <the folder holding this README>
gjToolboxSetup(Save = false);   % path (toolbox, tests, tools, examples) + kernel
gjToolbox.versionInfo("string")
```

`gjToolboxSetup` adds `toolbox/`, `tests/`, `tools/` and `examples/` to the path,
builds the native stepping kernel when it is missing or stale, and indexes the
help pages. `Save = false` leaves `pathdef.m` alone; without it the setup calls
`savepath`, which changes the path of every later MATLAB session on the machine.
The native kernel needs a C compiler (`mex -setup C`); without one the setup
warns and continues, and every MATLAB binding still works. Pass
`Build = "never"` to skip the kernel altogether. Distribution is this repository
only; there is no `.mltbx`.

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
and 12. See `doc/theory.tex`.

## Examples

The scripts in `examples/` (on the path after the Install step), every one of
them executed on every gate run - an example that no longer runs is worse than
no example.

```matlab
gjExample01QuickStart        % the smallest complete call
gjExample04StateTransition   % Phi, composition, symplecticity
gjExample09CustomForceModel  % writing your own source
```

## Documentation

| Layer | Where |
|---|---|
| Per-function help, with units and error identifiers | `help gjToolbox.propagate` |
| Generated reference pages | `doc gjToolbox.propagate` |
| Theory, practice, and the measured numbers | `doc/theory.tex`, built by `buildtool doc` |
| What is done and what is owed | `GJT_Integrator_Handover.md` |

## Scope

This toolbox is the **integrator**. It contains no force modelling at all - no
gravity field, no drag, no solar radiation pressure, no ephemerides, no data
files (design rule R9). Real force models live in a separate toolbox that
implements the `gjToolbox.DynamicsSource` interface. The only dynamics here are three
analytic reference problems used as test fixtures.

## Run the tests - this is what the round asks of you

```matlab
cd <the folder holding this README>
gjToolboxSetup(Save = false);   % as in Install; see there for Save and the compiler
run_gjToolbox();                % the whole suite -> tests/last_run.txt
```

`gjToolboxSetup()` with no arguments also calls `savepath` (it rewrites the
machine-global `pathdef.m`), and with its default `Build = "auto"` it compiles
the native kernel when that is missing or older than `csrc/`, which needs a C
compiler. Pass `Save = false` to keep `pathdef.m` unchanged.

Then **upload `tests/last_run.txt`**. That one file is the whole verdict: it
carries the environment, the manifest check, the static checks, the totals,
which classes loaded, the per-class seconds, the warning inventory and the raw
console output with every failure diagnostic and every measured PERF number.

`run_gjToolbox` is the **one runner**. There is deliberately no second engine that
could disagree with it about what "the suite" means:

```matlab
run_gjToolbox("Full", true)              % adds the speed tag (timings)
run_gjToolbox("Suite", "tBudget")        % narrow the SAME run
run_gjToolbox("Name", "*Exceeded*")      % narrow by test name
run_gjToolbox("Strict", true)            % throw when the gate is not green
```

`buildtool test` and `buildtool testFull` call the same runner, so they write
the same `tests/last_run.txt`. That is deliberate: one file, always the
current one. The header's `invoked` line says which of them produced it, and a
run you want to keep gets its own file with `LogFile`.

A run is **GREEN** only when all of these hold: the manifest verified, the
static checks are clean, at least one class was discovered, every discovered
class loaded, nothing failed, nothing was incomplete, and no warning
identifier appeared outside the (currently empty) baseline. **The pass count
alone is not the gate.**

## Build

```matlab
buildtool            % check + test
buildtool check      % code analyzer, version-literal scan, help conformance
buildtool testFull   % adds the speed tests (timings)
buildtool doc        % regenerate toolbox/doc/html from the help blocks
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
list of what is in it, and `run_gjToolbox` verifies that list **before** it discovers
a single class. After any edit, regenerate it:

```bash
python3 tools/python/make_manifest.py
```

## Layout

```
buildfile.m          build tasks
gjToolboxSetup.m     the installation: path, savepath, native kernel, Help-browser index
GJT_Integrator_Handover.md   the contract this toolbox is built from
toolbox/             everything that ships (all a user strictly needs on the path)
  +gjToolbox/        THE namespace - flat, plus one sub-namespace for the kernels
    versionInfo.m    the one place a version number exists
    Budget.m Phase.m validators, force-evaluation budget
    +internal/       the core* kernels: callable, tested, no compatibility promise
    private/         file-private helpers (the native MEX)
  doc/html/          reference pages that "doc" opens, generated from the help
  info.xml           declares doc/html to the Help browser
tests/               one test class per source file
  run_gjToolbox.m    THE test driver; writes tests/last_run.txt
tools/+gjToolboxBuild/  build helpers and repository scanners (not shipped)
tools/python/        Python mirror, and the ship-manifest generator
docs_src/            MANIFEST.txt - what this zip contains
examples/            Live Script topic pages              (L10)
doc/                 theory document, coverage, benchmarks
resources/           frozen regression fixtures
```

`toolbox/` is not a namespace, it is the **shipping root**: everything beneath it
is what a user needs on the path, and nothing else is. That is what keeps the
test suite, the build scripts and the handover out of a user's path.


## The Python mirror

`tools/python/test_l0_mirror.py` checks, without MATLAB, the decision logic of
the validators, the budget and `gjToolbox.versionInfo`, plus the repository
scanners run against the real `.m` files: version literals, help conformance,
bracket and block balance, ASCII encoding, provenance footers and the manifest.

```bash
cd tools/python && python3 -m unittest test_l0_mirror -v
```

## Licence

MIT - see `LICENSE`.
