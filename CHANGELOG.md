# Changelog

All notable changes to the Gauss-Jackson Toolbox are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project adheres to [Semantic Versioning](https://semver.org/).

This file is the *only* narrative record of version history; the version
number itself lives exclusively in `toolbox/+gjToolbox/versionInfo.m` (design decision
D-10), and `buildtool check` fails if any source file hard-codes one.

## [0.9.1] - 2026-12-03

Corrected results found by a numerics review (decisions D-259 to D-262).

### Fixed
- `gjToolbox.Grid.utcToTai` (and so `Grid.fromUTC`) gave the whole day of a
  leap-second insertion the new offset: 37 s instead of 36 s on 2016-12-31,
  a 1 s epoch error. A leap second now counts from the end of its day.
- A backward arc through a declared restart evaluated the force model on
  the wrong side of the breakpoint at both of its ends: 0.45 m at a 60 s
  step, against 6e-8 m forward, and a false undeclared-discontinuity flag.
  The side is now taken along the step.
- `Solution.eval` and `Options.OutputTimes` were wrong by up to 0.40 m in
  the M - 1 intervals after every declared restart, where the nodes were
  right to 6e-8 m: the interpolation stencil crossed the force jump. It now
  stays on one side, and the restart node's acceleration in that stencil is
  the side it opens. Runs without a declared restart are unchanged to the
  bit.

### Added
- `Solution.Restarts`: the declared restart nodes and the acceleration on
  the side each one opens. Carried by `append`.
- Tests: a velocity-dependent force against its exact solution (`tStep`),
  TAI - UTC on insertion days (`tGrid`), a backward arc and dense output
  through a declared restart (`tGjPropagate`).

## [0.9.0] - 2026-12-02

The public/internal boundary (decisions D-257, D-258).

### Changed (breaking)
- The eleven kernels `coreEvents`, `coreInterpolant`, `coreLte`, `corePlan`,
  `corePlanGrid`, `corePlanLayout`, `coreReseed`, `coreSmoothness`,
  `coreStartup`, `coreStep` and `coreStepNative` moved from `gjToolbox.*` to
  `gjToolbox.internal.*`. They are still callable and tested, but carry no
  compatibility promise. `help gjToolbox.internal` lists them.

### Added
- `gjToolbox.Plan.preview(dyn, tspan, opts)`: the plan `propagate` would make,
  with no integration. It replaces calling `gjToolbox.corePlan` directly. The
  model is prepared and released, never evaluated.
- `gjToolbox.Plan.context(tspan, opts, n)`: the struct `prepare()` receives,
  as a run builds it. It replaces calling `gjToolbox.corePlanGrid` to prepare
  a model outside a run.

## [0.8.0] - 2026-12-02

The interface review of 2026-12-02 (decisions D-247 to D-256). This release
renames public names and changes two signatures; every change below that
breaks a caller says what to write instead.

### Changed (breaking)
- `gjToolbox.Solution`: `Y` is now `RColumns`, `Yv` is `VColumns`, `Columns`
  is `ColumnMap` (the name `gjToolbox.Plan` already used), and `Closed` is
  `ClosedWindows`. The values are unchanged. `R`/`V`/`A` stay the trajectory
  (column 1); `RColumns`/`VColumns` hold every state column (D-250).
- `gjToolbox.altIrkGauss(dyn, tspan, r0, v0, opts, Stages = s)` and
  `gjToolbox.altMcpi(dyn, tspan, r0, v0, opts, Degree = N)`: the stage count
  and the Chebyshev degree are name-value arguments, and the options come
  fifth, as for every other integrator. A number in the fifth position is
  refused with `:arguments` rather than read as a step size, so a call
  written for the old signature cannot run with the wrong settings without
  an error. The step-size shorthand is gone from these two; use
  `gjToolbox.Options(Step = h)` (D-252).
- `gjToolbox.Options` no longer has `Verbose`. Nothing that integrates one
  arc printed anything; the switch is now `gjToolbox.propagateBatch(...,
  Verbose = true)`. `Options(Verbose = ...)` is refused with a message
  that names `propagateBatch` (D-251).
- `gjToolbox.modelEncke(dyn, mu, ...)`: `mu` is required. It defaulted to
  Earth's, which is wrong for any other central body and could not be
  detected (D-253).

### Changed
- `gjToolbox.Options` matches option names without regard to case
  (`Options(order = 10)` works), as name-value arguments do everywhere else
  in MATLAB, and accepts `Startup = "centered"` (stored as `"centred"`).
  Tab completion of the option names comes from
  `toolbox/resources/functionSignatures.json`, which a test compares with
  `Options.defaults()` (D-247, D-249).
- `gjToolbox.selectStep`: `Mu` defaults to empty; omitting it uses Earth's
  value and warns `gjToolbox:selectStep:assumedMu`, as
  `gjToolbox.invariants` already does (D-253).
- `gjToolbox.propagate` refuses a `tspan` that is not two finite times with
  `gjToolbox:propagate:tspan`, and the message points to `OutputTimes`
  (an `ode113` habit; D-254).
- Help text: `Options.Order` states first that the convergence order is
  `Order+2` (D-248); `MaxCorrectorIters` says it caps `"auto"` only; the
  `Solution` property table has one line per property and a NOTES section;
  comments in the shipped code describe what the code does now, and point
  at decision numbers for its history (D-255).

## [0.7.2] - 2026-11-30

### Fixed
- `gjToolbox.coreInterpolant` no longer contracts the window with a matrix
  multiply, whose BLAS kernel - and summation order - MKL picks by CPU and
  by the number of queries. On some CPUs a batched call differed by one ulp
  from the same queries made one at a time. The contraction is now summed
  in a fixed order, so the two agree bitwise on every machine; dense-output
  values move by ulps (decision D-244).
- `tPrecision`: the boundary-interval test accepts a ratio equal to the
  interior spread. At order 10 the errors are whole and half ulps, so ties
  are ordinary.

### Changed
- `tRegression`: the frozen answers are held to roundoff bands instead of
  bitwise. Bitwise held on one machine but not across CPUs (the one-day
  final position moved by 1.35e-7 m). Each band sits between what a second
  CPU moves the answer and what the smallest deliberate change moves it
  (another `Startup` or `Order`), and each test names both numbers
  (decision D-244, amending D-220). No frozen value changed.

## [0.7.1] - 2026-11-29

### Fixed
- The speed-tier table of `tStep` no longer prints a "MEX ceiling" of
  ~1e17 for a force model that costs nothing measurable: the column reads
  `unbounded` when the force model's remainder is inside the measured timing
  resolution (decision D-243). A new default-tier unit test checks the
  arithmetic.

## [0.7.0] - 2026-11-29

### Changed
- The test tag `perf` is renamed `speed`, the name every toolbox of the suite
  uses for its timing tier (decision D-242). `run_gjToolbox("Tag", "speed")`
  selects it; `"perf"` is no longer a registered tag. The 27 test points in
  16 classes are the same tests, and they still run only with `Full`.
- CI: the dispatch input `full` is replaced by `tier` (`fast` or `speed`). A
  pull request always runs `fast`, and the MATLAB job is stopped after
  8 minutes (20 for a `speed` dispatch).
- `docs/DATA_POOL.md` sections 4 and 5: no toolbox downloads data; a setup
  prints where to get what is missing. odeSuite still reads no data.

## [0.6.0] - 2026-11-28

### Added
- `gjToolboxSetup` takes `Build` (`"auto"`, `"always"` or `"never"`, default
  `"auto"`) and builds the native kernel itself: with `"auto"` only when
  `gj_stepper` is missing or older than a file in `csrc/`. toolboxInstaller
  used to run this build after the setup; it is deprecated, and the setup is
  now the whole installation (decision D-241). Without a C compiler the setup
  warns with `gjToolbox:setup:noCompiler` and continues; a build that fails
  warns with `gjToolbox:setup:build`. The native binding then refuses with
  `gjToolbox:native:notBuilt`, as before.
- `gjToolboxSetup` returns a second output, `report`, and with `Verbose`
  prints one line per step (path, saved, build, docs, data).
- `gjToolboxBuild.mexState` (is the kernel missing or stale) and
  `gjToolboxBuild.compilerName` (the C compiler MEX would use).
- `docs/DATA_POOL.md`: the shared data-pool convention. This toolbox reads
  and writes no data.

### Changed
- `gjToolboxSetup()` with no arguments now compiles the native kernel when
  it is missing or stale. Pass `Build = "never"` to skip that.

## [0.5.0] - 2026-11-28

### Added
- `gjToolboxSetup` takes `Save` (logical, default `true`): after the path is
  set it calls `savepath`, so the path survives the next MATLAB start.
  toolboxInstaller offers it as "Save path (savepath)", as it does for the
  other packages. A `savepath` that fails warns with
  `gjToolbox:setup:savepath` and does not error (decision D-240).

### Changed
- `gjToolboxSetup()` with no arguments now writes `pathdef.m`; until 0.4.0 it
  never did. Pass `Save = false` to set the path for the current session
  only. CI passes it.

## [0.4.0] - 2026-11-18

### Added
- Native variational stepping (decision D-238): a native model may publish a
  `NativeGradient` (a `gj_native_gradient`, its own version, beside the unchanged ABI 1
  entry); `gjToolbox.VariationalSource` then forms the transition and sensitivity columns
  in C (`csrc/gj_variational.{h,c}`) and a `Variational = "stm"` or `"stm+params"` run
  steps natively. `DynamicsSource.NativeGradient`, `checkNativeGradient`,
  `declaresNativeGradient`; `gj_stepper` commands `varCreate`, `varActive`, `varFree`,
  `varCount`, `modelGradient`, `gradient`.

### Changed
- The native kernel holds blocks of up to 3 x 64 (was 3 x 16).

## [0.3.0] - 2026-11-18

### Added
- `gjToolbox.Dynamics` takes `ProbeState`, the state `[r; v]` the
  prepare-time gradient check probes. The default (empty) keeps the
  built-in probe. A force model defined only near its orbit, such as a
  drag model with a bracketed density scale, can now be checked at a state
  it serves instead of failing with `gradientMismatch` at 990 km
  (decision D-237). A wrong-sized state is refused with
  `gjToolbox:dynamics:probeState`.

## [0.2.1] - 2026-11-08

### Added
- `gjToolboxBuild.buildMex`: builds the native stepping kernel
  (`gj_stepper`), loads it and evaluates it once. toolboxInstaller calls it
  after an install or update. Before this, a git pull or an installer update
  left the kernel unbuilt, and the native binding refused with
  `gjToolbox:native:notBuilt` (decision D-236).

### Changed
- `buildtool mex` now calls `gjToolboxBuild.buildMex`, so both run the same
  build.

## [0.2.0] - 2026-11-07

The first release of the integrator itself. 0.1.0 tagged the foundation
(level L0); everything below was merged to `main` between 2026-09-07 and
2026-09-20 (pull requests #13 to #84) without a version change, so the
release channel kept installing 0.1.0. Measured on the commit released
here: `run_gjToolbox` 966 / 966 passed, 0 failed, 0 incomplete, 49 of 49
classes loaded, manifest, static checks and warning inventory clean,
`gate : GREEN` (R2026a, Windows, local tier). The per-level record, with
every decision and verdict, is `GJT_Integrator_Handover.md` section 6.

### Added
- **L1 Coefficients**: `coeffGenerate`, `coeffTables`, `coeffVerify` and the
  exact-rational derivation behind them.
- **L2 Time**: `gjToolbox.Grid`, the time axis.
- **L3 The dynamics interface**: `Dynamics`, `DynamicsSource` and its
  `FunctionHandleSource`, `VariationalSource` and `EnckeSource`, with
  `modelVariational` and `modelEncke`.
- **L4 Numerical kernels**: `compensated` summation, `coreStartup`,
  `coreStep`, `coreInterpolant`, `coreLte`, `coreEvents`, `coreReseed`.
- **L5 Planning**: `Plan`, `Options`, `corePlan*`.
- **L6 Driver and results**: `propagate`, `Solution`, `selectStep`, the
  examples.
- **L7 Diagnostics**: `invariants`, `frames`, `compare` / `Comparison`.
- **L8 Alternative integrators**: `altStormerCowell`, `altRkn1210`,
  `altIrkGauss`, `altMcpi`.
- **L9 Verification**: precision, regression, external, performance and
  contract suites; `workPrecision`.
- **L10 Delivery**: `Contents.m`, `info.xml` generated from `versionInfo`,
  the Help-browser pages, the theory document.
- **The native binding** (issue #31): the force-model ABI `csrc/gj_native.h`,
  the native stepping core (`nativeStepper`, `coreStepNative`) and its MEX
  gateway, and events over the whole arc.

### Changed
- The release workflow tags and releases on merge from `versionInfo.m`
  (#84).

## [0.1.0] - 2026-09-06

### Changed - version scheme

- **Renumbered from 3.0.0 to 0.1.0.** The repository carries no tag and
  no release, so nothing published is rewritten by moving the number.
- `0.y.z` under `astrobayer/ci-actions/VERSIONING.md` states plainly
  that the toolbox is not finished and that the documented interface
  carries no stability promise yet. 3.0.0 claimed the opposite without
  a rollout ever having happened.
- The version literal stays where design decision D-10 puts it, in
  `toolbox/+gjToolbox/versionInfo.m`, and nowhere else. Headings below
  keep the numbers they were written with: they describe what was done
  then.

## [Unreleased]

### Added - level L0, Foundation (2026-07-31)

- `gjToolbox.versionInfo` - single source of version and provenance metadata, with
  `"struct"`, `"string"` and `"check"` modes and a persistent cache.
- `gjToolbox` argument validators: `mustBeStepSize`, `mustBeOrder`,
  `mustBeStateVector`, `mustBeStateMatrix`, `mustBeMonotonicTime`,
  `mustBeDynamics`, `mustBeFiniteHandle`, plus the shared message helper
  `valueSummary` and the order-limit accessor `orderRange`.
- `gjToolbox.Budget` and `gjToolbox.Phase` - force-evaluation counter and limiter
  implementing design rule R6, backed by a fixed six-element counter vector.
- `buildfile.m` with the tasks `check`, `test`, `testFull`, `coeff`, `doc`,
  `bench` and `package`.
- `tools/+gjToolboxBuild` - repository scanners shared by the build and the contract
  tests: hard-coded version literals, help-text conformance, and generation of
  the reference HTML that `doc` opens.
- Test classes `tGjVersion`, `tValidators`, `tBudget`, `tRunner`.
- `tests/run_gjToolbox.m` - the single test driver. It verifies the ship manifest,
  runs the static checks of `buildtool check`, runs each test class in its own
  `runtests` call so that a load failure is attributable rather than silently
  omitted, harvests the warning inventory, and writes one file,
  `tests/last_run.txt`, which is the only artefact a review reads.
- `gjToolboxSetup.m` - single point of access for path setup and Help-browser
  registration. Never calls `savepath` and writes nothing outside the
  repository.
- `docs_src/MANIFEST.txt` and `tools/python/make_manifest.py` - the ship
  manifest and its generator, so that a file lost in transfer becomes one
  sentence at the top of the log instead of a hunt.
- `GJT_Integrator_Handover.md` now travels with the tree. Revision C is the
  complete document: sections 0 to 7 are the original text unchanged apart
  from the L0 row of the tracker, and three sections are new - 5a (what L0
  built, and decisions D-11 to D-23), 8 (the standing project rules: one
  runner, one log, a ship manifest) and 9 (what L1 inherits).

### Added - 2026-08-01

- The log header carries an `invoked` line. `buildtool test`, `buildtool
  testFull` and a bare `run_gjToolbox()` all write `tests/last_run.txt` by
  design - one runner, one file, so a reviewer never has to work out which of
  several files is current - but until now the header was identical whichever
  produced it. The build tasks pass their own name; a direct call is derived
  from the stack.

### Changed - namespace, 2026-08-01 (BREAKING)

- **One flat namespace, `gjToolbox`.** `+gj/+util`, `+coeff`, `+core`, `+model`
  and `+alt` are collapsed into `toolbox/+gjToolbox/`, and the loose
  `toolbox/gjXxx.m` entry points move inside it. Flattened members carry their
  former sub-namespace as a prefix (`gj.coeff.generate` becomes
  `gjToolbox.coeffGenerate`), because inside a package a member is reachable
  by its short name from every other member - a flat `step` or `data` or
  `version` would shadow the built-in of that name for the whole toolbox.
- `gjVersion` is now `gjToolbox.versionInfo`.
- Error identifiers are `gjToolbox:...`; `gjVersion:matlabTooOld` is
  `gjToolbox:version:matlabTooOld`.
- `run_gjt` is `run_gjToolbox`, `gjt_setup` is `gjToolboxSetup`, and the build
  helpers are `gjToolboxBuild`.
- New `toolbox/+gjToolbox/private/`: internals live there now, which is a real
  boundary rather than the convention the sub-namespaces were.
- See section 10 of the handover for the complete old-to-new map. The sister
  document `OFM_ForceModel_Handover.md` names `gj.DynamicsSource` and must be
  renamed in lockstep before L3.

### Fixed - after the namespace migration (2026-08-01)

- The version scanner stopped excluding the one file that is allowed to carry
  a version literal. MATLAB builds that path from separate quoted arguments,
  `fullfile(root, 'toolbox', 'gjVersion.m')`, so the bulk rename turned it
  into a single dotted file name that matches nothing - and `buildtool check`
  failed on `versionInfo.m` itself. The Python mirror held the same exemption
  as a path and had been corrected, which is why it passed while MATLAB
  failed.
- New `repo_checks.path_literal_lint`: any `fullfile` literal chain that
  misspells a file which exists in the tree is reported. New test asserting
  the MATLAB exemption and the mirror exemption resolve to the same file.
  Both are proven live by planting the defect that shipped.

### Fixed - after the first MATLAB runs (2026-08-01)

- `gjToolbox.Budget` listed its validators as `{mustBeNonnegative,
  mustBeNonNan}`. Validators fire in order and NaN fails `mustBeNonnegative`
  too, so a NaN ceiling was rejected with "Value must be nonnegative" - true,
  and useless. Order swapped, so NaN is diagnosed as NaN.
- `gjToolbox.mustBeDynamics` accepted the string `"kepler"`, because
  `isobject` returns **true** for a string: MATLAB's fundamental types are
  objects too. The degraded branch now names and refuses the container types.
- The `timeit` overhead warning in the `mustBeStateVector` perf test is
  suppressed for the duration of that test with an `onCleanup` restore, as the
  project rule requires. Left armed it turned a clean perf run red for a
  warning nobody could act on.
- The `Budget` per-call gate is now the derived 1.5 us rather than a guessed
  2 us; measured 0.062 us/call on R2026a, which also meets the component
  specification's own 100 ns.


- `run_gjToolbox` died in `iArmToolboxWarnings` before any test ran: `strncmp` was
  called with a vector of prefix lengths, which it does not accept. The
  comparison now uses `startsWith`, and the decision is split out as the pure
  `iIsProjectWarning`, reachable through the test hook and covered in both
  directions by `tRunner`.
- **Instrumentation can no longer destroy a run.** Arming warnings, reading the
  environment and running the static scans each go through `iAttempt`: a
  failure is recorded in `summary.setupErrors`, printed at the top of the log,
  and turns the gate red, but the tests still run and the log is still written.
- The log asked the help-conformance table for a `Warning` column; the column
  is `Warnings`.
- `datetime` was given a `z` format character with no time zone, which errors
  rather than dropping the offset. The environment stamp is now explicitly
  zoned.
- `codeIssues` results are read through whichever column names the installed
  release actually provides, instead of assuming `FullFilename` and
  `LineStart`.
- The one test file scanned for help conformance is addressed with `fullfile`
  rather than a literal forward slash, which is a Windows trap.
- `gjToolbox.versionInfo` calls `version`, `ver`, `license` and `mfilename` with char
  literals, and wraps its `"string"` mode in `string()` so the documented
  return class is not left to `sprintf`. `Budget` builds its dynamic field
  name with `char`.
- The log now names classes that loaded but ran no test points, so "loaded and
  green" and "loaded and empty" stop looking identical.

### Fixed - during L0 authoring

- The structural lint mis-parsed `[a(1) '...']`: a quote after `)` was treated
  as a transpose even when separated by a space, which swallowed the rest of
  the line and produced false bracket imbalances. A quote preceded by
  whitespace now opens a character literal, which is what MATLAB does inside
  brackets.
- `tGjVersion` contained a literal version number in the fixture it plants for
  the version scan, so the scan would have flagged the test that proves the
  scan works. The literal is composed at run time now, and a second test
  proves the documented opt-out marker suppresses a finding.
- `tests/run_gjToolbox.m` - the single test driver. Verifies `MANIFEST.txt` before
  discovery, runs each test class separately so a load failure is attributable,
  folds in the static scans of `buildtool check`, inventories warning
  identifiers, and writes one uploadable record to `tests/last_run.txt`.
  `buildtool test` and `buildtool testFull` delegate to it.
- `MANIFEST.txt` and `tools/python/make_manifest.py` - the transfer check. A
  file lost in a zip does not announce itself; the manifest makes it loud.
- `buildtool coverage` - coverage measurement, separated from the gate.
- `doc/GJT_Integrator_Handover_UPDATE_L0.md` - the handover delta for L0.

### Notes

- 3.0.0 is a redesign, not an increment: only the doubly summed Gauss-Jackson
  formulation survives from v1.x/v2.x (design rule R1), force modelling moves
  to a separate toolbox (rule R9), and coefficients become exact constants
  generated in int64 rational arithmetic (rule R2, decision Q7).
