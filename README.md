# Gauss-Jackson Toolbox

Precise orbit propagation for GRACE-class precise orbit determination, by the
**doubly summed** Gauss-Jackson method.

> **Status: level L0 (Foundation) delivered, MATLAB verification pending.**
> Version metadata, argument validators, the force-evaluation budget, the
> build system, the test driver and the documentation pipeline are in place.
> Coefficients (L1), the time grid (L2), the dynamics interface (L3) and the
> numerical kernels (L4) follow.

## Scope

This toolbox is the **integrator**. It contains no force modelling at all - no
gravity field, no drag, no solar radiation pressure, no ephemerides, no data
files (design rule R9). Real force models live in a separate toolbox that
implements the `gjToolbox.DynamicsSource` interface. The only dynamics here are three
analytic reference problems used as test fixtures.

## Run the tests - this is what the round asks of you

```matlab
cd <the folder holding this README>
gjToolboxSetup();      % path + Help-browser index; no savepath, nothing global
run_gjToolbox();        % the whole suite -> tests/last_run.txt
```

Then **upload `tests/last_run.txt`**. That one file is the whole verdict: it
carries the environment, the manifest check, the static checks, the totals,
which classes loaded, the per-class seconds, the warning inventory and the raw
console output with every failure diagnostic and every measured PERF number.

`run_gjToolbox` is the **one runner**. There is deliberately no second engine that
could disagree with it about what "the suite" means:

```matlab
run_gjToolbox("Full", true)              % adds precision, perf and regression tags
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

## Install as a toolbox

```matlab
addpath(fullfile(pwd, "toolbox"));      % from source
% or: open the .mltbx built by "buildtool package"
gjToolbox.versionInfo("string")
```

## Build

```matlab
buildtool            % check + test
buildtool check      % code analyzer, version-literal scan, help conformance
buildtool testFull   % adds precision, perf and regression tests
buildtool doc        % regenerate toolbox/doc/html from the help blocks
buildtool package    % build the .mltbx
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
gjToolboxSetup.m     single point of access: path and Help-browser index
GJT_Integrator_Handover.md   the contract this toolbox is built from
toolbox/             everything that ships (this folder alone is on the path)
  +gjToolbox/        THE namespace - one flat level, no sub-packages
    versionInfo.m    the one place a version number exists
    Budget.m Phase.m validators, force-evaluation budget
    private/         internals: reachable only from inside the package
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

`toolbox/` is not a namespace, it is the **packaging root**: everything beneath
it goes into the `.mltbx` and nothing else does. That is what keeps the test
suite, the build scripts and this handover out of a user's installation.


## Verification status

MATLAB is not available in the authoring environment, so every claim about
MATLAB runtime behaviour is **UNVERIFIED** until a `run_gjToolbox` log comes back.
What *is* measured, by `tools/python/test_l0_mirror.py`, is the decision logic
of the validators, the budget and `gjToolbox.versionInfo`, plus the repository scanners run
against the real `.m` files: version literals, help conformance, bracket and
block balance, ASCII encoding, provenance footers and the manifest.

```bash
cd tools/python && python3 -m unittest test_l0_mirror -v
```

## Licence

MIT - see `LICENSE`.
