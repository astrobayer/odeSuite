# Changelog

All notable changes to the Gauss-Jackson Toolbox are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project adheres to [Semantic Versioning](https://semver.org/).

This file is the *only* narrative record of version history; the version
number itself lives exclusively in `toolbox/+gjToolbox/versionInfo.m` (design decision
D-10), and `buildtool check` fails if any source file hard-codes one.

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

### Added - level L6, Driver and results (2026-09-14)

- `gjToolbox.propagate`, the single point of access (D-52, D-54, D-55):
  plan, execute stretch by stretch with the L4 kernels, events, output
  times under any storage policy, activation of sensitivity columns
  (`gjToolbox.coreColumns`), run-time restarts, exact continuation.
- `gjToolbox.Solution` (D-51): the immutable result with `eval`, `stm`,
  `sensitivity`, `invariants`, `report`, `append`, `restart`, `plot`,
  `export`, `datetime`.
- `gjToolbox.selectStep` (D-56): pre-flight step and order selection by
  Richardson probes.
- `gjToolbox.Grid.Origin` used by every segment; `VariationalSource.prepare`
  no longer re-prepares a prepared inner adapter (D-53); the adapter's
  finite-difference step is scaled by the state's norm and `modelEncke` sets
  the outer floor (D-58).
- Tests: `tGjPropagate` (with the frozen fixture
  `tests/fixtures/leoDayOrder8.txt`), `tSolution`, `tGjSelectStep`,
  `tColumns`; the measured numbers are in handover section 5f.

### Added - level L5, Planning, with L6.1 pulled forward (2026-09-14)

- `gjToolbox.Options` (L6.1, decision D-46): the immutable, validated option
  set; `Restarts` added, `Epoch` in the grid's forms.
- `gjToolbox.corePlan` (static `grid`, `layout`, `all`, `locate`,
  `startupCost`; D-45) and `gjToolbox.Plan` (the immutable record with
  `summary`): segment grids, boundaries with origin and reseed mode (D-48),
  stretches, column map, activation schedule, output policy, the D-49 budget
  and memory estimates.
- `gjToolbox.Grid` gains `Origin` (D-50): one epoch and one offset axis for
  every segment of an arc; `gjToolbox.coreStep` reads it once per run.
- Tests: `tGjOptions`, `tPlan`, one `tGrid` point, the test double
  `gjTestSupport.runPlan`; the measured numbers are in handover section 5e.

### Added - level L4, Numerical kernels (2026-09-14)

- `gjToolbox.compensated` (TwoSum, decision D-42), `gjToolbox.coeffTables`
  extended with the explicit velocity predictor and the extrapolation weights
  (D-41).
- `gjToolbox.coreStartup` (centred, one-sided and seeded startup),
  `gjToolbox.coreStep` (the summed Gauss-Jackson step: ring buffer, PECE or
  converged corrector, inline Milne estimate, restart poll),
  `gjToolbox.coreInterpolant` (dense output from the kernel state or a stored
  history), `gjToolbox.coreLte` and `gjToolbox.coreSmoothness` (D-44),
  `gjToolbox.coreEvents` (Brent on the interpolant, budgeted),
  `gjToolbox.coreReseed` (interpolate / restart / carry at a boundary).
- Tests: `tCompensated`, `tStartup`, `tStep`, `tInterpolant`, `tLte`,
  `tEvents`, `tReseed`, the test double `gjTestSupport.naiveStep`; the
  measured numbers are in handover section 5d.
- Open: the shipped error constants are the per-row defects, not the summed
  form's (D-44c); `coreLte` says so in its ACCURACY block.

### Added - level L3, The dynamics interface (2026-09-14)

- `gjToolbox.DynamicsSource` - the frozen interface (five rules, the
  three-phase lifecycle, the five-field `ParameterSpec`, `BreakpointKinds`,
  `needsRestart`, `isVectorized`, `countsColumns`; decisions D-37, D-39,
  D-40) with `context` and `parameterSpec` builders.
- `gjToolbox.FunctionHandleSource`, `gjToolbox.Dynamics` (budget counting,
  binding resolved once into `Bound` callers, shape and NaN validation, eager
  gradient validation at the probe state, finite-difference fallback,
  `swapSource`), `gjToolbox.checkSource` (the conformance harness that
  ships).
- `gjToolbox.ReferenceProblem` with `referenceOscillator`, `referenceTwoBody`
  (universal-variable Kepler truth) and `referenceJ2` (analytic gradient,
  secular rates).
- `gjToolbox.modelVariational` + `VariationalSource` (STM and time-windowed
  sensitivity columns), `gjToolbox.modelEncke` + `EnckeSource` (Encke
  formulation with rectification through `needsRestart` / `rectify`).
- Tests: `tGjDynamics`, `tReference`, `tVariational`, `tEncke`, the test
  doubles under `tests/+gjTestSupport/`; the measured numbers are in
  handover section 5c.

### Added - level L2, Time (2026-09-14)

- `gjToolbox.Grid` - the two-part time grid: an unzoned `datetime` as the
  TAI clock (decision D-36; MATLAB has no TAI zone), integer MJD plus
  seconds of day, `offset(k)` as a rounded product with its exact residual,
  `Segments` derived from node-aligned `Breakpoints`, `reverse`, `segment`,
  `indexOf`, `contains`, and `Grid.fromUTC` as the single leap-second site
  on MATLAB's `leapseconds` table.
- `tests/tGrid.m` - 19 points; the L2 acceptance numbers are in handover
  section 5b.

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
