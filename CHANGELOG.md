# Changelog

All notable changes to the Gauss-Jackson Toolbox are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project adheres to [Semantic Versioning](https://semver.org/).

This file is the *only* narrative record of version history; the version
number itself lives exclusively in `+gjToolbox/versionInfo.m` (design decision
D-10), and `buildtool check` fails if any source file hard-codes one.

## [0.17.0] - 2026-12-31

A knot of a piecewise-linear acceleration no longer costs the truncation of a restart (the owner,
2026-12-31: "fix the integrator restarts in odeSuite too"). Existing sources run as before, to the
bit: the new behaviour is a source's to declare.

### Added
- The breakpoint kind `"kink"`: the force is continuous and its slope is not. The difference table is
  carried and its past corrected for the change of the force's formula, instead of being rebuilt from
  a one-sided stencil. With nothing to change the orbit is that of a run without the knot, to the
  bit; a restart left 1.7e-7 m over 6 h (knots every 30 min, h = 5 s, field to degree 120).
- `DynamicsSource.kinkChange` and `declaresKinkChange`, which such a source implements; the
  variational and the Encke source pass them on.
- `tests/tKink.m` and its fixture `tests/hatDynamicsSource.m`.

### Changed
- `coreStartup`'s two sums are functions of their own, `+internal/stencilSums` and `stencilContract`.

## [0.16.1] - 2026-12-29

Speed (the owner, 2026-12-28: "Fix the issue in other toolboxes as well ... Ensure no loss of
precision"). No result changes: every stored number is bitwise the one 0.16.0 stored.

### Changed
- `propagate` keeps the history of each span as one element and joins them once at the end of the
  run. It appended every span to arrays that held the whole run, so the copying grew with the
  square of the number of spans: 128 of 365 s for one satellite pair and day of degree-60 partials.

## [0.16.0] - 2026-12-21

Messaging (ci-admin `docs/OPTIONS_STANDARD.md` R8; the owner, 2026-12-21: "Adopt for all
messaging in all repos the attached function for messaging. fileID and showOnScreen become
Options in every function that prints messages on the screen").

### Added
- `+gjToolbox/+internal/logbook.m` and `tests/tLogbook.m`, carried word for word from ci-admin
  `options/`; `tests/tOptionsConformance.m` 1.3.0 (R8). Every message goes through logbook.
- The options `FileID` (default -1, none) and `ShowOnScreen` (default true) of every function
  that prints: `coeffVerify` and `propagateBatch` (their schemas), the methods
  `Budget.summary`, `Plan.summary`, `Solution.report` and `Comparison.report` (new targets
  `Budget_summary`, `Plan_summary`, `Solution_report`, `Comparison_report`), and
  `setup_odeSuite`, `runTest_odeSuite` (their arguments blocks). `optionSet(target, "-doc")`
  prints its table through logbook.

### Changed
- Under `parfor`, `propagateBatch`'s member lines go to the screen only: the client's file
  identifier is not open on a worker.
- The `disp` methods of `gjToolbox.Options` and `gjToolbox.Rat` print themselves, exempt in
  `tests/optionsExempt.txt` (MATLAB calls them with the object alone).

Nothing changes for a caller who gives neither option.

## [0.15.1] - 2026-12-19

### Changed
- The common entry helper `optionsEntry` 1.3.0 (ci-admin #69): a call that gives only small
  name-value pairs, or only a stamped options struct, is answered from a memo of what the
  engine returned for the same input. No result changes.

## [0.15.0] - 2026-12-19

Every name-value option goes through the common options engine of the astrobayer
toolboxes (ci-admin `docs/OPTIONS_STANDARD.md`, decision D-332). Breaking: option names
are exact, and a wrong option raises the engine's identifier.

### Added

- `gjToolbox.optionSet(target, ...)`: the options of any function as one complete,
  checked, stamped struct; `"-doc"` prints them. Every converted function takes
  name-value pairs, that struct, or both (pairs win).
- The carried files `+gjToolbox/private/optionsEngine.m`,
  `+gjToolbox/+internal/optionsEntry.m`, `tests/tOptionsEngine.m`,
  `tests/tOptionsConformance.m`.

### Changed

- 18 functions and public methods take their options through the engine (list in
  HANDOVER D-332 (b)); `gjToolbox.Options` builds its option set through it and reads
  its defaults from the schema.
- Option names are matched exactly; an unknown name is
  `gjToolbox:options:unknownName` (was `gjToolbox:options:value`), naming the nearest
  option; a value of another class is `gjToolbox:options:badType`.

### Removed

- Case-insensitive option names (D-247) and the redirecting message for `Verbose`
  (D-251); `Verbose` is refused as an unknown name.

## [0.14.2] - 2026-12-12

The file layout every astrobayer toolbox shares (ci-admin `docs/REPO_LAYOUT.md`,
decision D-331). No function, option or error identifier changes; one error message
names `+gjToolbox/` instead of `toolbox/`.

### Changed

- The namespace is at the root: `toolbox/+gjToolbox/` -> `+gjToolbox/`. The setup
  and the runner put the root on the path; there is no `toolbox/` folder any more.
- `toolbox/doc/html/` -> `html/`, `toolbox/info.xml` -> `info.xml` (help location
  `html`), `toolbox/resources/functionSignatures.json` -> `resources/`.
- `GJT_Integrator_Handover.md` -> `HANDOVER.md`.
- `csrc/` -> `mex/`; `doc/theory.tex` -> `docs/src/theory.tex`;
  `docs_src/MANIFEST.txt` -> `tools/MANIFEST.txt`;
  `resources/perfBaseline.json` -> `tests/data/perfBaseline.json`.
- The README follows the common skeleton (Install, Tests, Data, Layout,
  Documentation, Licence first).

## [0.14.1] - 2026-12-11

`docs/DATA_POOL.md` sections 1 to 5 are the common text as amended the same day
(decision D-330): a function that reads a file takes its absolute path or a bare
file name that `which` finds on the MATLAB path; folders stay absolute. odeSuite
reads no data, so no function changes.

## [0.14.0] - 2026-12-11

One setup and one test entry point, named after the repository, as in every
astrobayer toolbox (decision D-329; ci-admin `docs/SETUP_TEST_DATA.md`).
Results are bit-identical; what changes is how the toolbox is set up and tested.

### Changed (breaking)
- `gjToolboxSetup` is `setup_odeSuite`. Options, outputs and identifiers are
  unchanged. No alias: the old name is gone.
- `run_gjToolbox` (in `tests/`) is `runTest_odeSuite` (in the repository root).
  The tier is its first, optional argument: `runTest_odeSuite("fast")`
  (default) or `runTest_odeSuite("deep")`. The option `Full` is removed;
  `runTest_odeSuite("deep")` replaces `run_gjToolbox("Full", true)`. An unknown
  tier raises `gjToolbox:runTests:badTier`.
- `runTest_odeSuite` calls `setup_odeSuite(Save = false)` and restores the
  path it found. It no longer leaves `toolbox/` and `tools/` on the path.
- `buildtool testFull` is `buildtool testDeep`. The CI dispatch tier `speed`
  is `deep`.

### Added
- `setup_odeSuite` checks the MATLAB release and the toolboxes it needs
  (none) before it saves the path; a missing or outdated one raises
  `gjToolbox:setup:missingDependency` and nothing is fetched. Its report has a
  `Needs` field. It puts the repository root on the path, so both entry
  points are callable from any folder.
- `runTest_odeSuite(..., "Exit", true)` ends a batch MATLAB with status 0 for
  a green gate and 1 otherwise. The summary and the log name the tier.
- `tSetup` tests the dependency check on stub rows; `tRunner` the tier, the
  exit code and that the two entry points are in the root and nowhere else.

### Documentation
- `docs/DATA_POOL.md` sections 1 to 5 are the common text of 2026-12-11;
  section 6 says what of it applies to a toolbox without data and lists what
  changed.

## [0.13.0] - 2026-12-04

The readability review of 0.12.0 (decisions D-313 to D-325). Results are
bit-identical; what changes is text, names, identifiers and refusals of
input that already failed or gave a wrong answer.

### Changed (breaking)
- `gjToolbox:altIrkGauss:denseSpan` is gone: a query outside the arc raises
  `gjToolbox:altIrkGauss:outsideArc`, no stored dense output
  `gjToolbox:altIrkGauss:noDense`, as in `altMcpi`. (D-317)
- `Solution.sensitivity` without sensitivity columns raises
  `gjToolbox:solution:noSensitivity` (was `solution:noStm`). (D-317)
- `invariants`: an incomplete beta that does not converge raises
  `gjToolbox:invariants:betaInc` (was `invariants:samples`). (D-317)
- A malformed `NativeGradient.StateSize` raises
  `gjToolbox:dynamics:nativeGradient` (was `dynamics:nativeEntry`). (D-317)
- A Picard solution's `Sums` carries `Degree` only (no `Order`); its report
  prints "degree N". `altRkn1210`'s `Coefficients.Source` is
  `"gjToolbox.coeffData"`; `altIrkGauss` reports `StartupNodes = 1`;
  `altMcpi` and `altStormerCowell` carry `Diagnostics.CondPhi`. (D-319)
- `rknData` spells its provenance field `.Source` (was `.source`). (D-320)

### Deprecated
- `modelEncke(..., Epoch = t)`: use `ConicTime`; `Epoch` warns
  `gjToolbox:modelEncke:epochDeprecated` and is removed in the next minor
  release. `EnckeSource.Epoch` is a hidden alias of `ConicTime`. (D-316)
- `FunctionHandleSource.Accel`: use `AccelFcn` (hidden alias kept).
  `EnckeSource.roundoffFloor`: use `scaleFloor` (hidden alias kept). (D-318)

### Added
- Refusals of input that already failed or gave a wrong answer:
  `Solution.export` to `.csv` of a state with more than three components
  (`solution:export`); `Dynamics(Budget = x)` that is not a Budget
  (`dynamics:budget`); an unknown Encke perturbation mode or `evaluate`
  `want` (`MATLAB:validators:mustBeMember`); `invariants` options of the
  wrong class (`invariants:input`). (D-317, D-321)
- `tHelpExamples`: every help EXAMPLE in the toolbox runs on every gate
  run; fifteen did not. (D-315)
- `gjToolbox.internal.ternary`, `earthConstants`, `stepLastNode`,
  `stepReport`: one copy of what five, eight and two files carried. (D-324)

### Fixed
- `buildtool coeff` regenerates the coefficient tables again (it passed a
  path where `coeffGenerate` expects a mode). (D-323)
- The README's quick start runs as written: Install is
  `gjToolboxSetup(Save = false)` and comes first; no `.mltbx`. (D-323)
- About 25 help blocks and comments that described earlier behaviour,
  among them `Grid`'s time zone, `Dynamics`' gradient check, the startup's
  four modes, `altIrkGauss`' variational columns, `altMcpi`'s cost. (D-313)

### Documented
- `propagate(..., Name = Value)` and the alternatives' bare step `h`. (D-322)
- The error-identifier rule, and option spellings for new options. (D-314, D-325)

## [0.12.0] - 2026-12-03

The numerics review closed out (decisions D-303 to D-310).

### Changed (breaking)
- `Solution.eval` refuses a Chebyshev-Picard (`altMcpi`) solution with
  `gjToolbox:solution:formulation`; use `Options.OutputTimes` or `altMcpi`'s
  second output. It was 1.5e5 m off on long segments. (D-303)

### Changed (numbers move)
- Encke: the conic and the deviation's central difference are evaluated in
  double-double. Over 30 days at orders 10-12 Encke is 3-100x more accurate
  and now beats Cowell; one Encke evaluation costs 2.5x. (D-308)
- `referenceKepler` finishes a closed conic in double-double: outputs move
  by up to 8e-9 m on a LEO day, toward the truth. (D-308)
- `Diagnostics.LteMax` and `LteMean` are the trajectory's error, on both
  engines; variational runs used to report parameter columns. (D-305)
- `altRkn1210` steps by the representable (t + h) - t and no longer
  refuses a step clipped to a node; at 1e8 s offsets it is as accurate as
  at 0. Adaptive runs move at rounding level. (D-306)
- `altMcpi`'s dense output admits the rounding of a time at any offset and
  refuses NaN. (D-306)

### Fixed
- `Dynamics.accelAndGradient` answers all three outputs on the segment's
  side of a declared restart; a fused source without an analytic gradient
  is not fused. (D-304)

### Documented
- Event `direction` is read in integration order, as in `ode45`. (D-307)
- `altMcpi`'s warm-start saving: 0-9 per cent by segment length. (D-309)

## [0.11.0] - 2026-12-03

The owner's rulings on 0.10.0 and its loose ends (decisions D-296 to D-302).

### Changed (numbers move)
- `referenceJ2` and `referenceJ2Secular` default to one cited constant set,
  IERS Conventions (2010) table 1.1: the reference radius is 6378136.6 m (was
  EGM2008's 6378136.3 m). J2 Re^2 moves by 9.4e-8 relative. (D-297)
- Encke's default rectification Tolerance is 0.05 (was 1e-3), chosen by
  measurement over 1, 7 and 30 days: 2-16x more accurate on long arcs and
  about 28 per cent cheaper; `EnckeSource.DefaultTolerance` holds it. (D-298)
- `mcpiTables` builds the Chebyshev table from integers: `altMcpi`'s dense
  output is now as accurate as its nodes (was 12-22x worse), and its nodes
  move by rounding. (D-300)

### Fixed
- The native engine evaluated the closing node of a declared restart at
  exactly t, so a forward arc through a restart was 14.8 m off at h = 60 s
  (O(h)); it now takes each segment's own side as the MATLAB engine does.
  (D-302)

### Added
- `gjToolbox:plan:restartInStartup`: a declared restart inside the
  startup's reach, which the driver used to drop silently. (D-299)
- `coreStepNative` refuses a LastNode past the grid. (D-301)
- `Dynamics.breakpointSides()`, read-only. (D-302)

## [0.10.0] - 2026-12-03

The rest of the numerics review of 0.9.0 (decisions D-263 to D-295). New
refusals make this a MINOR release: input that used to be answered silently
wrong now raises a documented error.

### Changed (numbers move)
- Dense output (`Solution.eval`, `Options.OutputTimes`, events, interpolating
  reseeds) evaluates each Lagrange basis integral by Gauss-Legendre
  quadrature instead of Horner in raw powers: exact on polynomials to 4 ulp at
  every order (was up to 1540 ulp at orders 11-14). Values shift at roundoff
  level at every order, by up to 6e-8 m at order 14. (D-264)
- Dense output in the first M - 1 intervals of an arc or segment starts from
  the node at or after the query: 0.6x the interior error, was 6-20x. (D-263)
- `referenceKepler`: period reduction by `round`, a cancellation-free Lagrange
  g, a bracketed Newton, a dimensionally correct hyperbolic starter, and alpha
  and the period in double-double. One LEO day is now 2e-9 m from a 35-digit
  truth (was 2.6e-7 m); no refusals up to e = 0.999 or for hyperbolas.
  Outputs move by up to 4e-13 relative, toward the truth. (D-266 to D-268,
  D-270)
- `altIrkGauss` carries its state compensated: one LEO day 6.1e-7 m, was
  2.0e-6 m. (D-273)
- `altMcpi` stops when the iteration stagnates at its rounding floor; a period
  costs 26 iterations, was 48, and 1.1 periods at N = 64 no longer fails.
  `Diagnostics.LteMax` reports the truncation of the expansion. (D-274, D-276)
- Encke rectification shifts the sums at the centred node instead of
  re-seeding from the newest. (D-278)
- `invariants` scales a vector component by the vector (|h|, mu for the
  Laplace vector); a `Scale` option for user quantities. (D-292)
- `compare` fits the along-track exponent on backward arcs. (D-293)
- `selectStep` recommends a step that divides the span. (D-287)
- A source breakpoint outside the arc is dropped, not stepped to. (D-279)
- A backward centred StencilSpan covers every evaluation. (D-280)
- Under `Variational = "stm"` the gradient probe runs once. (D-295)

### Added (refusals)
- `gjToolbox:plan:restartSpacing`: restarts that cannot fit their stencil.
  (D-281)
- `gjToolbox:solution:restartStart`: `Solution.restart` from a time other
  than the arc's end. (D-282)
- Non-finite times refused by `eval`, `stm`, `sensitivity` and the plan;
  `eval([])` returns 0-by-n. (D-283)
- `Grid.fromSpan` refuses a misfit above the span's own roundoff;
  `gjToolbox:grid:epoch` for a NaN or NaT epoch. (D-284, D-285)
- Kernel guards: `coreStep` past the grid, a corrector cap below one pass,
  empty states. (D-285)
- `Options`: CorrectorTol, MaxCorrectorIters, MaxForceEvals, Order,
  CorrectorIters and OutputTimes validated. (D-286, D-291)
- `gjToolbox:selectStep:mu`, `gjToolbox:variational:notPrepared`,
  `gjToolbox:budget:count`, `gjToolbox:reference:mu`, and CorrectorTol /
  pass-count refusals in `altIrkGauss`, `altMcpi`, `altStormerCowell`.
  (D-287 to D-290, D-269, D-277)
- `propagateBatch` reads a 1-by-n row as one member, as `propagate` does.
  (D-289)

### Fixed (text)
- Accuracy and cost claims restated to measured numbers: `workPrecision`,
  `referenceJ2Secular`, `altIrkGauss`, `altMcpi`, `mcpiTables`, `modelEncke`,
  `coreEvents` (two roots in one step are missed), `coreReseed`, `coreLte`,
  `coeffGenerate`. (D-270, D-271, D-273, D-275, D-277, D-278, D-294)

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
