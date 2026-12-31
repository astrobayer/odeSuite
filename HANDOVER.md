# Gauss-Jackson Toolbox v3.0 — Implementation Handover
## Document 1 of 2: the INTEGRATOR toolbox

**Companion to:** `GJT_v3_Review_and_Redesign.md` (read §5 and §6 of that document first)
**Sister document:** `OFM_ForceModel_Handover.md` — the force-model toolbox, developed separately
**Scope boundary:** this document contains **no force modelling whatsoever**. It specifies the
numerical integrator and the *interface* that force models must satisfy. The only dynamics inside
this toolbox are three analytic reference problems used as test fixtures.
**Created:** 2026-07-23 · Claude Opus 4.8 (Anthropic)
**Revised:** 2026-07-31 · Claude Opus 5 (Anthropic) — revisions C to G: level **L0 delivered**, repaired after the first real MATLAB runs, and migrated to the single flat `gjToolbox` namespace (D-24). §5a records what
L0 built and the decisions D-11 to D-23 it had to make; §8 states the standing project rules that bind
every later level (one runner, one log, a ship manifest); §9 is the handoff into L1. §0–§7 are unchanged
except for the L0 row of the §6 tracker.
**Purpose:** work through the build of v3.0 one function at a time, in separate chats, without losing
coherence between them.

---

## Table of contents

- [0. How to use this document](#0-how-to-use-this-document)
- [1. The global preamble](#1-the-global-preamble--paste-at-the-top-of-every-implementation-chat)
- [2. Coding standards](#2-coding-standards)
- [3. Documentation guidelines](#3-documentation-guidelines)
- [4. Test guidelines](#4-test-guidelines)
- [5. Level prompts](#5-level-prompts) — L0 Foundation · L1 Coefficients · L2 Time · L3 Dynamics interface ·
  L4 Kernels · L5 Planning · L6 Driver · L7 Diagnostics · L8 Alternatives · L9 Verification · L10 Delivery
- [5a. L0 delivery record](#5a-l0-delivery-record--foundation-added-2026-07-31-revised-2026-08-01) — what L0 built, and what it decided
- [6. Progress tracker](#6-progress-tracker)
- [7. Final integration checklist](#7-final-integration-checklist)
- [8. Standing project rules](#8-standing-project-rules-added-2026-07-31-these-bind-every-later-level) — how a round is run
- [9. What L1 inherits](#9-what-l1-inherits-added-2026-07-31)
- [12. Continuous integration](#12-continuous-integration-2026-08-23) — the CI, its debts, and findings raised
- [11. L1 derivation record](#11-l1-derivation-record---the-mathematics-settled-2026-08-20) — **corrects the L1.1 prompt**
- [10. Namespace migration](#10-namespace-migration---what-moved-and-the-two-things-that-could-not-2026-08-01) — the old-to-new name map

---

## 0. How to use this document

**One prompt per architectural level.** The toolbox has eleven levels; §5 has eleven prompts. Each
delivers a coherent, independently testable slice rather than a single file, so a level is one
sitting rather than four or seven.

1. Work **top to bottom**. Dependencies are strictly downward: a level never needs code from a
   higher one.
2. For each level: open a **fresh chat** and paste §1 (global preamble) + §2 (coding standards) +
   §4.1 (test template) + the level's fenced prompt. That is the complete context needed.
3. When a level is finished, tick it in §6 and paste its **finished source files** (not summaries)
   into the next chat, for the components the next level calls directly.
4. **Never** let an implementation chat invent an interface for something it depends on. If a
   signature is unclear, come back here and fix this document first — this file is the contract.
5. Every level ends with an **acceptance gate** demanding measured numbers. Do not start the next
   level until it passes. The gates are the reason grouping by level is safe: a level is only
   "done" when its components work *together*.

**If a level is too large for one sitting**, split it at the component boundaries shown in its
BUILD ORDER block — never in the middle of a component — and carry the finished files forward. The
gate still applies to the level as a whole.

**Effort estimate:** WP0–WP5 is the minimum viable v3.0 (≈ 20 prompts). WP6–WP7 are enhancements.
WP8–WP9 are not optional — they are interleaved with WP0–WP5 (see the tracker).

---

## 1. The global preamble — paste at the top of every implementation chat

```text
CONTEXT — Gauss-Jackson Toolbox v3.0 (MATLAB R2024b+, targeting R2026a)

You are implementing one function of a MATLAB toolbox for precise orbit propagation,
designed for GRACE-class precise orbit determination. I am an experienced MATLAB
programmer and a geodesist; be technical, be terse, do not explain MATLAB basics.

ARCHITECTURE (do not deviate; do not invent interfaces for other functions):

  L6 user surface : gjToolbox.propagate, gjToolbox.Options, gjToolbox.Dynamics, gjToolbox.invariants,
                    gjToolbox.selectStep, gjToolbox.compare, gjToolbox.propagateBatch, gjToolbox.versionInfo
  L5 drivers      : segment/breakpoint planning, event loop, output policy
  L4 kernels      : gjToolbox.coreStartup, gjToolbox.coreStep, gjToolbox.coreInterpolant,
                    gjToolbox.coreLte, gjToolbox.coreEvents, gjToolbox.coreReseed
  L3 dynamics     : gjToolbox.DynamicsSource (the FROZEN INTERFACE);
                    gjToolbox.Dynamics (the adapter); gjToolbox.modelVariational;
                    gjToolbox.reference* (analytic test problems only)
  L2 time         : gjToolbox.Grid (two-part epoch + integer step index)
  L1 coefficients : gjToolbox.coeffTables / data / generate / verify
  L0 foundation   : gjToolbox.versionInfo, gjToolbox.validators, gjToolbox.budget

  A layer may only call layers strictly below it.

NON-NEGOTIABLE DESIGN RULES:
  R1 One formulation only: the DOUBLY-SUMMED Gauss-Jackson form. The non-summed
     ("closed") form is 930x worse on long arcs and exists only as a test oracle.
  R2 Coefficients are EXACT CONSTANTS generated offline in rational arithmetic.
     Never solve a linear system for coefficients at run time.
  R3 Time is two-part: (epoch, offset). Node times are index*h composed carefully,
     never accumulated. No tolerance may ever be scaled by the MAGNITUDE OF
     ABSOLUTE TIME - only by the local step size h.
  R4 The integrated state is an n-by-m matrix Y. Column 1 is the trajectory;
     further columns are state-transition-matrix columns or parameter
     sensitivities or ensemble members. The kernel is column-agnostic.
  R5 Fixed step. Never adapt the step inside a segment - it would corrupt the
     running sums. Estimate the local error and report it instead.
  R6 Every force-model evaluation is counted through gjToolbox.budget.
  R7 Compensated (Neumaier) summation for all running sums and all time
     accumulation.
  R8 Use arguments blocks for validation. No hand-rolled isfield/narginchk
     parsing. No positional option overloads.
  R9 SCOPE: this toolbox contains NO force modelling. No gravity field, no
     drag, no SRP, no ephemerides, no empirical accelerations, no external
     data files. Real force models live in a SEPARATE toolbox that implements
     the gjToolbox.DynamicsSource interface. The only dynamics here are three
     analytic reference problems (harmonic oscillator, two-body, J2) that
     exist solely as test fixtures and documentation examples. If a prompt
     tempts you to add a force, it belongs in the other document.

UNITS AND FRAMES: SI throughout (m, m/s, m/s^2, s) unless a function's help says
otherwise. State vectors are COLUMN vectors. Histories are stored as
n-by-m-by-N arrays internally and returned as N-by-n for the scalar case.

PROJECT DECISIONS (settled 2026-07-24; treat as given, do not re-open):
  Q1 FORCE-MODEL BINDING: support BOTH a plain @(t,r,v) handle (the default,
     lowest-ceremony path) AND a MEX entry point taking n-by-m natively. The
     binding is resolved ONCE at gjToolbox.Dynamics construction into a bound caller;
     there is never a mode branch inside the stepping loop.
  Q2 GRADIENTS: fully analytic gradients ARE available. The analytic path is
     primary. Finite differences remain implemented, but only as (a) a
     fallback for users without gradients and (b) the ORACLE that validates
     the analytic gradient in the test suite. Because gradients are exact,
     STM tolerances are TIGHT (1e-12, not 1e-6).
  Q3 POD FLAVOUR: BOTH reduced-dynamic and purely dynamic. For THIS toolbox
     that means two things must be first-class, even though the forces that
     motivate them live elsewhere: (a) breakpoints, discontinuity handling and
     gjToolbox.coreReseed("restart") are on the CRITICAL PATH; (b) parameter
     sensitivities must use the time-windowed column scheme (P-11), driven by
     activation windows the force model declares through the interface. The
     integrator never learns WHAT a parameter is - only when it is active.
  Q4 ARC LENGTH: both short and 30-day arcs. OutputFcn streaming is built in
     from the start but is optional; OutputSelection defaults to "all".
  Q5 TIME SCALE: TAI is the internal standard, everywhere, without exception.
     gjToolbox.Grid stores its epoch as datetime with TimeZone "TAI"; every t handed
     to a dynamics source is an offset in SI seconds from that TAI epoch.
     Conversions to/from UTC, GPS, TT or UT1 are the CALLER's business and
     happen outside the integrator - it never applies a leap second. Say so in
     every help text where time enters.
  Q6 ORDER RANGE: 2 to 14, even AND odd. For odd orders the stencil carries
     the extra node on the TRAILING side. The upper limit is 14, not 16: see
     Q7 - it is set by exact-arithmetic capacity, and it is verified, not
     guessed. Order 14 is already far beyond practical need (the stability
     region shrinks with order, and POD runs at 8-12).
  Q7 NO SYMBOLIC TOOLBOX. Exact coefficient generation uses int64 rational
     arithmetic implemented in this toolbox (gjToolbox.Rat), NOT sym/vpa. This
     was verified numerically before being specified - see the measured bit
     budget in L1 component 1. Orders 2-14 fit int64 with headroom; order 16
     needs 70 bits and must ERROR, not silently overflow.
  Q8 FRAMES: the integrator is FRAME-AGNOSTIC. It never rotates anything and
     never needs to know which frame it is in. Accelerations go in and come
     out in whatever inertial frame the dynamics source works in - in practice
     ECI, with the force-model toolbox performing every required rotation
     internally. gjToolbox.frames exists ONLY for diagnostics (RTN error
     decomposition) and as a shared geometric utility; no kernel calls it.
  Q9 gjToolbox.Options IS A VALUE CLASS, not a struct. Rationale in L6.

DELIVERABLE FOR EVERY PROMPT:
  1. The function file, complete, with full help text per the standard below.
  2. Its test file, per the test guidelines below.
  3. A 3-line summary of any design decision you had to make that this
     document did not specify - flag it, do not silently choose.

If you cannot run MATLAB, say so explicitly, mark every numerical claim as
UNVERIFIED, and provide a Python mirror of the algorithm that reproduces the
key numbers so they can be checked before the MATLAB code is trusted.
```

---

## 2. Coding standards

### 2.1 File header and help text template

Every function file, without exception:

```matlab
function [out1, out2] = gjToolbox.thing(in1, in2, opts)
%THING One-line H1 summary that says what it does (D-313), ends with a period.
%   Longer description: what it does, what it assumes, and the one thing a user
%   is most likely to get wrong. Two to six sentences. State the reference
%   (author, year) for any published algorithm.
%
%   SYNTAX
%     out1 = gjToolbox.thing(in1, in2)
%     [out1, out2] = gjToolbox.thing(in1, in2, opts)
%
%   INPUTS
%     in1   double  [n x 1]      Position at the epoch, ECI, m.
%     in2   double  [1 x 1]      Step size, s. Must be nonzero and finite.
%     opts  gjToolbox.Options [1 x 1]    Validated option set. Optional; default gjToolbox.Options().
%
%   OUTPUTS
%     out1  double  [N x n]      Position history, one row per grid node, m.
%     out2  struct  [1 x 1]      Diagnostics. Fields:
%                                  .forceEvals  double [1x1]  force-model calls
%                                  .lteMax      double [1x1]  max local error, m
%
%   ERRORS
%     gjToolbox.thing:size      IN1 and IN2 are not conformable.
%     gjToolbox.thing:step      IN2 is zero, NaN, or Inf.
%
%   ALGORITHM
%     Two to ten lines. The equation numbers from doc/theory.pdf, or the
%     reference equation. Enough that a reader can check the code against it.
%
%   EXAMPLE
%     r0 = [6878e3; 0; 0];
%     out = gjToolbox.thing(r0, 60);
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJPROPAGATE, GJOPTIONS.

%   Gauss-Jackson Toolbox — see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-23 by Claude Opus 4.8 (Anthropic).   <- model when known (D-313)
```

**Rules that follow from this template**
- The `INPUTS`/`OUTPUTS` blocks always show **type, dimension, description, and unit**. Dimensions use
  the symbols `n` (state length), `m` (columns), `N` (grid nodes), `p` (parameters) consistently.
- Every documented error identifier must exist in the code, and every `error()` in the code must be
  documented. A contract test enforces this (P-32).
- The provenance footer carries **date and model**, but *not* the version number — the version lives
  only in `gjToolbox.versionInfo` (design decision D-10). `buildfile.m` verifies that no file hard-codes a version.

### 2.2 Style

| Rule | Rationale |
|---|---|
| `arguments` blocks for all validation; custom validators in `gjToolbox.validators` | R8; puts the contract next to the signature |
| Error identifiers `namespace:shortReason`, message states **what** was wrong and **what to do** | Users act on messages, not on stack traces |
| No `%#ok<AGROW>` — preallocate. `N` is always known before stepping. | v1.8 grew four arrays per segment |
| No `eval`, no `assignin`, no dynamic field names in hot paths | Blocks JIT |
| Hot loops: no `cellfun`, no anonymous-function calls per step, no `struct` field access per step — hoist to locals before the loop | Interpreter overhead is the second cost after the force model |
| One function = one job. If the help text needs the word "and" twice in the H1 line, split it. | v1.8's `odegj2.m` did seven jobs in 682 lines |
| Public functions live in `toolbox/`; everything else in `toolbox/+gjToolbox/...` | Namespace hygiene; `localSummedAnchors` was public by accident |
| Numeric literals in the algorithm get a comment naming their origin | Traceability of the 1e-8, 1e-10, 1e-14 magic numbers in v1.8 |

---

## 3. Documentation guidelines

Three documentation layers, each with a different audience. **All three are toolbox deliverables.**

### 3.1 Layer 1 — in-code help (`help gjToolbox.thing`)
Per the template in §2.1. Enforced by contract tests.

### 3.2 Layer 2 — doc-browser HTML (`doc gjToolbox.thing`)
- Authored as MATLAB Live Scripts (`.mlx`) in `examples/`, one per topic — **not** hand-written HTML.
- Exported by `buildfile.m` via `export(mlxFile, htmlFile)` into `toolbox/doc/html/`.
- `toolbox/info.xml` declares `<help_location>doc/html</help_location>`; `helptoc.xml` gives the tree.
- Required topic pages:

| Page | Content |
|---|---|
| `GettingStarted` | Install, first propagation, reading a `gjToolbox.Solution` |
| `DynamicsLifecycle` | **The construct → prepare → evaluate model, for users new to it — see §4a below for the full teaching text this page must deliver** |
| `ChoosingOrderAndStep` | Work-precision guidance, `gjToolbox.selectStep`, the stability ceiling |
| `VariationalEquations` | STM and sensitivity propagation for POD — the flagship page |
| `Breakpoints` | Empirical accelerations, manoeuvres, data gaps, why the table must restart |
| `DenseOutput` | The native interpolant, consistency of (r,v), observation epochs |
| `Diagnostics` | `report()`, invariants, LTE, contraction factor, force budget |
| `Performance` | Force-eval budgeting, PECE vs PECEC, `gjToolbox.propagateBatch`, when `parfor` pays |
| `Alternatives` | RKN12(10), Encke, MCPI — decision table |
| `Validation` | Cross-validation against Koblick GJ8, analytic Kepler, published tables |

- Every page ends with a runnable block whose output is regenerated at build time, so documentation
  cannot drift from behaviour.

### 3.3 Layer 3 — theory document (`doc/theory.tex` → `.pdf`)
Split v1.8's single document into three:

| Document | Contains | Explicitly excludes |
|---|---|---|
| `doc/theory.tex` | Derivation of the summed form, coefficient definitions and their exactness/shift-invariance conditions, error analysis, dense-output derivation, stability | Changelog, benchmarks, install instructions |
| `CHANGELOG.md` | Version history, Keep-a-Changelog format | Everything else |
| `doc/benchmarks.md` | Generated by `gjToolbox.workPrecision` at build time: work-precision curves, force budgets, MEX cost-benefit | Prose that could go stale silently |

Theory document must state, for every coefficient table, the **exact rational values** for order 8 so
an independent reader can check the generator.

---

### 4a. The dynamics lifecycle — canonical teaching text

> This is a **new concept for anyone arriving from MATLAB's `odeXX` family**, and it is the single
> most likely thing for a first-time user to trip over. The text and examples below are the source
> of truth for three deliverables: the `DynamicsLifecycle` documentation page (P-37), the lifecycle
> paragraphs of `GettingStarted` (P-37), and the EXTENDING page in the force-model toolbox (OFM
> F-14). Those deliverables should adapt this material, not reinvent it, so the explanation a user
> reads is the same one a term-author reads.

**The one-sentence version.** A force model is *built once*, *prepared once per run*, and *evaluated
many times per step* — three phases instead of the ODE convention's one, because in orbit
determination the setup is expensive, depends on the arc, and must be timed separately.

**Why it differs from `ode113`.** With `ode113(@f, tspan, y0)` the right-hand side `@f` is assumed
stateless and cheap. Any setup the user needs, they do themselves before the call and close over in
the handle:

```matlab
A   = build_matrix();                    % implicit "prepare", done by hand
sol = ode113(@(t,y) A*y, tspan, y0);     % the handle closes over A
```

That works when the setup (a) needs nothing the solver knows, (b) doesn't change the problem's size,
and (c) needn't be measured. In precise orbit determination all three fail: the accelerometer spline
must span nodes *before* `t0` (whose extent only the planner knows), the empirical-parameter count is
a *function of the arc length*, and setup cost must be excluded from the force-evaluation budget the
whole toolbox exists to minimise. So the toolbox makes preparation **explicit** rather than hiding it
in a closure. This is the same construct/init/solve shape used by SPICE (`furnsh` then query),
Sundials (`CVodeCreate`/`CVodeInit`/`CVode`), Orekit and GODOT — MATLAB's built-in solvers are the
outlier, not this toolbox.

**What the user actually does — the lifecycle is invisible for ordinary use.** A user *composing* a
model from existing forces never writes or calls `prepare`. They meet exactly three lines:

```matlab
fm  = ofmForceModel(term1, term2, ...);          % WHAT forces (the physics)
opt = gjToolbox.Options(Order = 8, Step = 5, ...);        % HOW to integrate (numerics)
sol = gjToolbox.propagate(gjToolbox.Dynamics(fm), tspan, r0, v0, opt);
```

`prepare` runs automatically inside that third line. The teaching page must open by reassuring the
reader of exactly this: **for using the toolbox, the lifecycle costs you nothing to know; for
extending it, here is what to implement.**

**The minimal case still works with zero ceremony.** Because the base class supplies a no-op
`prepare`, the two-body one-liner is unchanged from the ODE convention:

```matlab
sol = gjToolbox.propagate(@(t,r,v) -mu*r/norm(r)^3, [0 86400], r0, v0, 60);
```

The user who writes this never encounters the lifecycle at all. The page should show this *first*, so
the concept is introduced only once the reader has seen that the simple path is still simple.

**Where the user's problem enters.** Everything problem-specific lives in exactly two objects plus
three arguments — and nowhere else:

| Problem changes | You change |
|---|---|
| different physics (which forces, spacecraft area/mass, estimated parameters, data products) | the `ofmForceModel` |
| different numerics (order, step, epoch, variational mode, events, output) | the `gjToolbox.Options` |
| different arc or initial state | `tspan`, `r0`, `v0` |

Coefficients, kernels, the interpolant, the planner and `prepare` itself are problem-*independent*
and never touched.

**The worked example the page must contain** — a term that genuinely needs each phase, annotated so
the reader sees which work belongs where:

```matlab
classdef DragTerm < ofm.force.Term
    properties (SetAccess = protected)
        ParameterNames = "Cd_scale";  ParameterUnits = "-";  DefaultValues = 1;
    end
    properties (Access = private)
        AoverM                    % CONSTRUCT: cheap, run-independent
        atmosphereModel           % CONSTRUCT: parsed once, shareable
        densityInterpolant = []   % PREPARE:  built per run, over this span
        workspace          = []   % PREPARE:  n-by-m scratch, allocated once
    end
    methods
        function obj = DragTerm(AoverM, atmosphereModel)
            % ---- CONSTRUCT: once per model, expensive, shareable across
            %      runs and across parfor workers. NO arc knowledge here.
            obj.AoverM = AoverM;
            obj.atmosphereModel = atmosphereModel;   % e.g. parse NRLMSISE tables
        end

        function obj = prepare(obj, context)
            % ---- PREPARE: once per run, before any accel(). Everything that
            %      depends on THIS arc but not on the state.
            if context.Span(2) > obj.atmosphereModel.validUntil
                error('drag:spanUnavailable', ...
                      'Atmosphere data ends at %g s; arc needs %g s.', ...
                      obj.atmosphereModel.validUntil, context.Span(2));
            end
            % build a C2 density interpolant over the STENCIL span (which
            % reaches before t0 for a centred startup) - the planner told us
            % how far, because only it knows the order and startup mode
            obj.densityInterpolant = ...
                buildC2Density(obj.atmosphereModel, context.StencilSpan);
            obj.workspace = zeros(3, context.MaxColumns);   % no per-step alloc
        end

        function a = accel(obj, t, R, V, p)
            % ---- EVALUATE: 2-3x per step. Allocation-free. Physics only.
            rho  = obj.densityInterpolant(t);            % prepared; no rebuild
            Vrel = V - crossOmega(R);
            a    = -0.5 * p(1) * obj.AoverM .* rho .* vecnorm(Vrel) .* Vrel;
        end
    end
end
```

**The three mistakes the page must name explicitly**, because each is the natural instinct of someone
carrying ODE habits:

1. *Building the interpolant inside `accel`* ("lazy init on first call"). It poisons the
   force-evaluation budget, makes the first step mysteriously slow, and breaks under `parfor`. The
   page shows this as the wrong version next to the right one.
2. *Splining over `[t0, tEnd]` instead of `context.StencilSpan`*, then hitting `NaN` during the
   centred startup because the model has no data before `t0`. The page shows the error message the
   correct version produces instead.
3. *Assuming `accel` is called in time order.* It is not — predictor and corrector both hit
   `t_{n+1}`, and event bisection runs backward and forward within a step. A term that advances a
   data cursor breaks silently during event location. The page states this as a rule, with the
   reason.

**The parallel-computing payoff** the page should close on: because construction is shareable and
preparation is per-run, `gjToolbox.propagateBatch` parses the expensive model *once* and prepares a cheap
per-worker copy — something the ODE closure convention cannot express, since it would serialise the
whole parsed model to every worker.

---

## 4. Test guidelines

### 4.1 Test file template — paste into every implementation chat

```matlab
classdef tGjThing < matlab.unittest.TestCase
%TGJTOOLBOX.THING Tests for gjToolbox.thing.
%   Class map (every test must declare which class it belongs to in its
%   own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%                   in a declared set (exactness, symmetry, invariance)
%     [CONTRACT]    the documented interface: shapes, identifiers, call
%                   counts, immutability, and the corrector contraction bound
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance,
%                   long-arc drift
%     [PERF]        cost, measured in FORCE EVALUATIONS first and seconds second
%     [REGRESSION]  frozen fixture comparison

    properties (TestParameter)
        order = num2cell(4:2:14);
        stepSize = {60, 30, 5};
    end

    methods (Test, TestTags = {'unit'})
        function tDoesTheThing(tc)
            % [UNIT] One sentence: what behaviour is pinned here.
            ...
            tc.verifyEqual(actual, expected, 'RelTol', 1e-12);
        end
    end
end
```

### 4.2 The five test classes and what each must cover

**[UNIT]** — the ordinary ones. One behaviour per test. Analytic truth wherever it exists
(harmonic oscillator, two-body Kepler with `keplerUniversal`, polynomial accelerations).

**[PROPERTY]** — mathematical identities, ideally over `TestParameter` sweeps:

| Property | Test |
|---|---|
| Polynomial exactness | An acceleration `a(t) = t^q`, `q ≤ order-1`, must be integrated **exactly** (to roundoff, RelTol ~1e-14). This is the definitive coefficient check — it catches a wrong table that an accuracy test with generous tolerances misses. |
| Symmetry | Velocity coefficient rows are antisymmetric, position rows symmetric, about the centre node. |
| Shift invariance | The row for node `n` computed from window `W` equals the row for `n+1` computed from `W` shifted — this is the condition the "anchor" enforces; getting it wrong **diverges**. |
| Time reversibility | Forward then backward over the same grid returns the initial state to the roundoff floor. |
| Order of convergence | Halving `h` reduces global error by `2^order` (measure the slope of a log-log error/step curve; verify within ±0.3 of nominal). **This is the strongest single test in the suite.** |
| Scale invariance | Same problem in SI and in canonical units agrees to `eps`-level *relative* error. |
| Interpolant consistency | `d/dt` of the interpolated position equals the interpolated velocity to `~1e-12` relative. |
| STM identities | `Φ(t,t) = I`; `Φ(t₂,t₀) = Φ(t₂,t₁)Φ(t₁,t₀)`; `Φ(t₀,t₁) = Φ(t₁,t₀)⁻¹`; and for a conservative field `Φ` is symplectic: `ΦᵀJΦ = J` to integration accuracy. |
| Variational vs finite difference | Columns of `Φ` match a central finite difference of the trajectory w.r.t. perturbed initial conditions to ~5 significant digits. |

**[CONTRACT]** — two distinct meanings, both required:

*(a) Interface contract*
- Every documented error identifier fires for the documented bad input.
- Every `error()` in the source appears in the help text (parse the file; fail otherwise).
- Output shapes match the help text for `m = 1` and `m > 1`.
- A **mock dynamics** that records every call verifies: the kernel calls the force model exactly the
  documented number of times per step; never outside `[tstart, tend]` unless a centred startup was
  requested; always with the documented argument shapes; never with `NaN`.
- Option objects are immutable after construction; `gjToolbox.Solution` is immutable.
- Alternative propagators (`rkn1210`, `mcpi`) accept the same inputs and return the same
  `gjToolbox.Solution` type, so they are drop-in substitutable.

*(b) Contraction contract (the numerical one)*
- The corrector iteration must be a **contraction**. Measure
  `θ = ‖y^{(m+1)} − y^{(m)}‖ / ‖y^{(m)} − y^{(m−1)}‖` during a run and verify `θ < 0.5` for the
  advertised step sizes.
- Verify the theoretical scaling: `θ ∝ h²·‖∂a/∂r‖`. Halving `h` must reduce `θ` by ≈ 4.
  This is the test that tells you whether `PECE` is safe for a given force model — it is the
  quantitative replacement for v1.8's "verify on YOUR force model" hand-wave.
- Verify that the startup iteration converges within its budget for every supported order, and that
  a deliberately non-contracting case (`h` beyond the stability limit) **errors** rather than
  returning silently wrong numbers.

**[PRECISION]** — everything v1.8's suite structurally could not see:

| Test | Why |
|---|---|
| **Epoch invariance.** Run the same arc with `t0 = 0` and with `t0 = 7.5e8 s`; results must agree to the roundoff floor. | Catches defect F-01 (375 m error) and F-03 |
| **Time-tag exactness.** `grid.time(k)` at `k = 1e6`, `h = 5 s`, epoch 2026 must be exact to < 1 ns. | Two-part time works |
| **Compensated vs naive summation.** Over `N = 1e5` steps, the uncompensated error grows as `√N·eps`; the compensated one must not. Assert the ratio > 10. | Pins R7 |
| **Dense-output conditioning at arc boundaries.** Interpolation error in the *first* and *last* intervals must be within 2× of the interior. | Catches defect F-02 (Λ = 374) |
| **Long-arc energy drift.** 5-day Kepler arc: relative energy drift < 1e-13, and the drift must be non-secular (fit a line; slope must be statistically insignificant). | The reason the summed form exists |
| **Non-smooth acceleration.** Inject a step discontinuity mid-arc; verify the LTE monitor flags it and that a declared breakpoint restores full order. | Limitation 1 — the POD blocker |
| **Denormal and extreme inputs.** `h = 1e-6`, `n = 3000`, states of 1e-3 and 1e11. | Scale robustness |

**[PERF]** — use `matlab.perftest.TestCase`, but gate on the deterministic metric:

- **Primary metric: force evaluations.** Machine-independent, reproducible, and it is the real cost.
  Assert exact counts: startup ≤ budget, `PECE` = `2N + startup`, `PECEC` = `3N + startup`.
- **Secondary metric: wall clock**, reported but only gated with a wide margin (e.g. 3× a stored
  baseline) so CI does not fail on a busy machine.
- **Interpreter-overhead metric:** run with a zero-cost force model (`@(t,Y) zeros(size(Y))`) to
  isolate the integrator's own cost per step. Regressions here are what MEX work targets.
- **Scaling:** verify cost is `O(N)` in steps and `O(m)` in columns, and that `m = 7` (state + STM)
  costs < 2× `m = 1` when the force model is vectorised.
- `gjToolbox.propagateBatch` on 8 members must beat serial by > 3× with a 4-worker pool and a
  100 µs force model — and must be *documented as slower* below a stated force-model cost.

**[REGRESSION]** — frozen fixtures in `resources/`:
- Order-8 coefficient tables as exact rationals, checked bit-for-bit.
- A 1-day LEO arc state history, `AbsTol = 1e-9 m`, regenerated only with an explicit changelog entry.
- The Koblick GJ8 cross-validation, skipped with a clear message if the external files are absent.

### 4.3 Test suite mechanics

- One test class per source file, named `tGjThing.m`, in `tests/` mirroring the source tree.
- `matlab.unittest.TestSuite.fromFolder` + selectors by tag: `runtests(... ,'Tag','unit')`.
- Tags: `unit`, `property`, `contract`, `precision`, `perf`, `regression`, `external`.
- Default `buildfile` test task runs `unit + property + contract`; `precision` and `perf` on demand;
  `external` only when the Koblick files are on the path.
- **Tolerance discipline:** every tolerance in a test carries a comment giving its *origin*
  (theoretical error bound, measured value × 10, or roundoff floor). No bare magic numbers.
- Target coverage: 100 % of public functions, ≥ 90 % statements overall, measured by
  `matlab.unittest.plugins.CodeCoveragePlugin`.

---

## 5. Level prompts

Each level below is **one prompt**. Copy the whole fenced block into a fresh chat, together with
§1 (global preamble), §2 (coding standards) and §4.1 (test template). Each level prompt carries its
own file manifest, internal build order, and acceptance gate.

Component IDs in brackets (`P-nn`) are retained for traceability against the review document and
earlier revisions; they are not separate work items. **No specification text was shortened in the
regrouping** — the components are reproduced verbatim under their level.

| Level | Name | Components | Depends on |
|---|---|---|---|
| **L0** | Foundation | 4 | — |
| **L1** | Coefficients | 3 | L0 |
| **L2** | Time | 1 | L0 |
| **L3** | The dynamics interface | 4 | L0, L2 |
| **L4** | Numerical kernels | 7 | L1, L2, L3 |
| **L5** | Planning | 1 | L2, L3 |
| **L6** | Driver and results | 4 | L4, L5 |
| **L7** | Diagnostics | 3 | L6 |
| **L8** | Alternative integrators | 5 | L3, L4, L6 |
| **L9** | Verification | 6 | L0-L8 |
| **L10** | Delivery | 5 | L0-L9 |
| **L11** | Deferred extensions *(added 2026-09-15, D-181)* | 5 | L0-L10 |

---

### L0 — Foundation

**Prompt ID:** `GJT-L0` · **Depends on:** — · **Components:** 4

Version metadata, argument validators, the force-evaluation budget, and the build system. Nothing numerical.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/versionInfo.m`
- `tests/tVersionInfo.m`
- `toolbox/+gjToolbox/` validator functions
- `tests/tValidators.m`
- `toolbox/+gjToolbox/Budget.m`
- `tests/tBudget.m`
- `buildfile.m`
- folder tree
- `.gitignore`
- `LICENSE`
- `CHANGELOG.md`


```text
=========================================================================
LEVEL L0 - FOUNDATION
=========================================================================
Implement ALL 4 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L0.1  gjToolbox.versionInfo   [P-01]
  L0.2  gjToolbox.validators   [P-02]
  L0.3  gjToolbox.budget   [P-03]
  L0.4  buildfile.m and the repository skeleton   [P-04]

-------------------------------------------------------------------------
COMPONENT L0.1 - gjToolbox.versionInfo    [P-01]
FILES: toolbox/+gjToolbox/versionInfo.m, tests/tVersionInfo.m
-------------------------------------------------------------------------
Implement gjToolbox.versionInfo.m - the SOLE source of version and provenance metadata for the
toolbox. Nothing else in the toolbox may hard-code a version string.

  v = gjToolbox.versionInfo()          -> struct
  s = gjToolbox.versionInfo("string")  -> "Gauss-Jackson Toolbox 3.0.0 (2026-07-23)"

Struct fields (all [1x1] unless noted):
  .Name          string   "Gauss-Jackson Toolbox"
  .Version       string   semantic version, e.g. "3.0.0"
  .ReleaseDate   datetime the release date, TimeZone "UTC"
  .BuildDate     datetime when the .mltbx was packaged, or NaT in a dev tree
  .GeneratedBy   string   the model/author provenance line
  .MatlabMin     string   minimum supported MATLAB release, e.g. "R2024b"
  .Uuid          string   the stable toolbox UUID used for .mltbx upgrades
  .Dependencies  struct   .ParallelToolbox (logical) — the ONLY optional
                          dependency. Do NOT add a Symbolic Toolbox field:
                          it is not available in this project (decision Q7)
                          and nothing may branch on it.
                          - populated by license/ver checks at call time, cached

Requirements:
  - Cache the struct in a persistent variable; the licence checks are slow.
  - The version literal appears exactly ONCE in the whole repository, here.
  - Provide gjToolbox.versionInfo("check") which errors if the running MATLAB is older
    than .MatlabMin, with identifier gjToolbox:version:matlabTooOld.

Tests: [UNIT] fields present and correctly typed; "string" form matches the
struct; [CONTRACT] a test that greps the entire toolbox tree for a hard-coded
version-like literal (\d+\.\d+\.\d+) outside gjToolbox.versionInfo.m and FAILS if any is
found - this is the mechanism that prevents the v1.8 provenance drift.

-------------------------------------------------------------------------
COMPONENT L0.2 - gjToolbox.validators    [P-02]
FILES: toolbox/+gjToolbox/ validator functions, tests/tValidators.m
-------------------------------------------------------------------------
Implement the custom argument validators used by every arguments block in the
toolbox. One function per file in +gjToolbox/.

  mustBeStepSize(h)          finite, nonzero, real, scalar double
  mustBeOrder(k)             integer, 2 <= k <= 14 (see decision Q6/Q7;
                             the ceiling is exact-arithmetic capacity, and the
                             error message must say so and name the limit)
  mustBeStateVector(x)       real, finite, nonempty, column (or row - reshape
                             is the caller's job; this only validates)
  mustBeStateMatrix(Y)       real, finite, n-by-m, n >= 1, m >= 1
  mustBeMonotonicTime(t)     real, finite, strictly monotonic vector
  mustBeDynamics(d)          is a gjToolbox.Dynamics object (forward-declared; use a
                             class check that degrades gracefully if the class
                             does not exist yet)
  mustBeFiniteHandle(f)      function_handle with the right nargin/nargout

Requirements:
  - Error identifiers of the form gjToolbox:validator:<name>.
  - Messages state the offending value and the requirement, e.g.
    "Step size must be finite and nonzero; got Inf."
  - Zero allocation; these run inside arguments blocks on every call.

Tests: [UNIT] each validator accepts a valid case and rejects at least three
invalid ones with the documented identifier. [PERF] validating a 6-element
vector must cost < 5 microseconds (they are on the hot path of nothing, but
gjToolbox.Dynamics calls them per construction, not per step - confirm that).

-------------------------------------------------------------------------
COMPONENT L0.3 - gjToolbox.budget    [P-03]
FILES: toolbox/+gjToolbox/Budget.m, tests/tBudget.m
-------------------------------------------------------------------------
Implement gjToolbox.Budget - a handle class that counts and limits force-model
evaluations. Design rule R6: every force evaluation in the toolbox passes
through this.

  b = gjToolbox.Budget(maxEvals)      maxEvals = Inf by default
  b.count(phase)                    increment; phase is a string:
                                    "startup" | "predictor" | "corrector" |
                                    "event" | "interpolant" | "user"
  b.total                           dependent property, total count
  b.byPhase                         dependent, struct of per-phase counts
  b.reset()
  b.summary()                       formatted table for reports

Requirements:
  - handle class, but the counting method must be CHEAP: a plain property
    increment, no dynamic fields, no containers.Map in the hot path. Use a
    fixed-size double vector indexed by an enumeration.
  - Exceeding maxEvals throws gjToolbox:budget:exceeded with the phase breakdown in
    the message. This is the guard against v1.8's unbounded 50-iteration
    startup loop.
  - Thread-safety is NOT required (each parfor worker gets its own Budget).

Tests: [UNIT] counting, reset, summary; [CONTRACT] exceeding the limit throws
the documented identifier and the message contains the phase breakdown;
[PERF] 1e7 count() calls must cost < 1 s (i.e. the counter is not the
bottleneck next to a 30 microsecond force model).

-------------------------------------------------------------------------
COMPONENT L0.4 - buildfile.m and the repository skeleton    [P-04]
FILES: buildfile.m, folder tree, .gitignore, LICENSE, CHANGELOG.md
-------------------------------------------------------------------------
Create the repository skeleton and buildfile.m using MATLAB's build tool
(buildtool, R2022b+).

Folder tree (create with .gitkeep placeholders):
  buildfile.m  README.md  CHANGELOG.md  LICENSE
  toolbox/  toolbox/+gjToolbox/{+coeff,+core,+model,+alt,+util}/
  tests/  examples/  doc/  resources/

Build tasks:
  check      : code analyzer (codeIssues) over toolbox/ and tests/, fail on
               any error-severity issue; plus the "no hard-coded version"
               grep from P-01; plus a help-text conformance check (every
               public function has SYNTAX/INPUTS/OUTPUTS/ERRORS sections).
  test       : runtests with tags unit+property+contract, code coverage
               report to doc/coverage/.
  testFull   : adds precision+perf+regression.
  coeff      : regenerate the coefficient data file and diff it against the
               committed one; fail if they differ (guards R2). Requires NO
               toolbox beyond base MATLAB - exact generation uses gjToolbox.Rat
               (decision Q7), so this task always runs.
  doc        : export examples/*.mlx to toolbox/doc/html/, regenerate
               helptoc.xml, build doc/theory.pdf if pdflatex is available.
  bench      : run gjToolbox.workPrecision, write doc/benchmarks.md.
  package    : depends on check+test+doc; build the .mltbx with
               matlab.addons.toolbox.ToolboxOptions, stamping Version and
               Uuid from gjToolbox.versionInfo, ToolboxMatlabPath = toolbox/ only.

Requirements:
  - Tasks declare dependencies; `buildtool package` must run the full chain.
  - No task may depend on an internet connection, on the Symbolic Toolbox, or
    on the Parallel Computing Toolbox. The Symbolic Toolbox is NOT AVAILABLE
    in this project (decision Q7) and must appear nowhere - not even behind a
    licence check.
  - Print a one-line PASS/FAIL summary per task.

Tests: not a test file - but `buildtool check` on an empty tree must pass, and
a deliberately malformed help text must make it fail.

=========================================================================
LEVEL L0 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
buildtool check and buildtool test pass on the skeleton; the no-hard-coded-version grep is live.
```

---

### L1 — Coefficients

**Prompt ID:** `GJT-L1` · **Depends on:** L0 · **Components:** 3

Exact, constant Gauss-Jackson coefficient tables and their verifier. The highest-value level in the project: everything downstream inherits its correctness.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/Rat.m`
- `toolbox/+gjToolbox/coeffGenerate.m`
- `toolbox/+gjToolbox/coeffData.m`
- `tests/tRat.m`
- `tests/tCoeffGenerate.m`
- `toolbox/+gjToolbox/coeffTables.m`
- `tests/tCoeffTables.m`
- `toolbox/+gjToolbox/coeffVerify.m`
- `tests/tCoeffVerify.m`


```text
=========================================================================
LEVEL L1 - COEFFICIENTS
=========================================================================
Implement ALL 3 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L1.1  gjToolbox.coeffGenerate and the generated data file   [P-05]
  L1.2  gjToolbox.coeffTables   [P-06]
  L1.3  gjToolbox.coeffVerify   [P-07]

-------------------------------------------------------------------------
COMPONENT L1.1 - gjToolbox.coeffGenerate and the generated data file    [P-05]
FILES: toolbox/+gjToolbox/Rat.m, toolbox/+gjToolbox/coeffGenerate.m, toolbox/+gjToolbox/coeffData.m, tests/tRat.m, tests/tCoeffGenerate.m
-------------------------------------------------------------------------
Implement gjToolbox.coeffGenerate - the OFFLINE, EXACT generator of all Gauss-Jackson
coefficient tables, and use it to produce the committed constant file
gjToolbox.coeffData.

BACKGROUND. The summed Gauss-Jackson form (Berry & Healy 2004) maintains
  s_n = s_{n-1} + (a_{n-1} + a_n)/2                 (first sum)
  S_n = S_{n-1} + s_{n-1} + a_{n-1}/2               (second sum)
and reconstructs
  v_n = h  * ( s_n + sum_k b(n,k) a_k )
  r_n = h^2* ( S_n + sum_k A(n,k) a_k )
where k runs over the stencil -half..+half (half = order/2) and n over the same
range for the corrector rows, plus n = half+1 for the one-sided predictor rows.

The rows are determined by requiring EXACTNESS: for a(t) equal to each monomial
in the local index up to degree order, the reconstructed v_n and r_n must equal
the exact integrals. Differencing consecutive rows eliminates the unknown
summation constants and gives a well-posed system; the remaining degrees of
freedom (the "anchor" rows) are fixed by SHIFT INVARIANCE - the requirement
that a node's correction term not depend on which window it sits in, because
s and S are global sequences - plus one gauge condition absorbed by the S_0
seed.

CRITICAL - what went wrong in v1.8 and must not be repeated: the previous
implementation solved these systems AT RUN TIME in double precision in the
MONOMIAL basis. Measured condition numbers: 2.0e5 (order 8), 7.0e9 (order 12),
2.2e12 (order 14), giving relative errors in the coefficients of 1.5e-13,
7.4e-11 and 5.1e-9 respectively. The workaround was to restrict the summed form
to even orders 4-10 and hard-code "anchor" rows. Both the restriction and the
hard-coded rows must disappear.

REQUIREMENTS
 1. Derive EXACTLY, WITHOUT THE SYMBOLIC TOOLBOX (project decision Q7). It is
    not available and must not be a dependency. Implement gjToolbox.Rat: an
    exact rational on a pair of int64, reduced by gcd after EVERY operation,
    with MANDATORY overflow detection before every multiply (check
    |a| > intmax('int64')/|b| and error gjToolbox:rat:overflow naming the operation
    and the order being generated). Never silently wrap.

    THE BIT BUDGET IS MEASURED, NOT ASSUMED. Exact rational Gaussian
    elimination on the monomial system, over ALL corrector and predictor rows
    and both quantities, needs the following worst-case intermediate width:

        order  |  worst intermediate  |  headroom to 63 bits
          4    |        11 bits       |        52
          6    |        20            |        43
          8    |        28            |        35
         10    |        36            |        27
         12    |        51            |        12
         14    |        56            |         7
         16    |        70            |        -7   OVERFLOWS

    Hence the supported range is 2..14 (decision Q6). Order 16 must ERROR with
    a message stating that exact generation exceeds int64 and that a multiword
    integer path would be required - it must never fall back to double.
    Re-derive this table as part of the generator's own test suite so the
    limit is defended by measurement rather than by this comment.

    A NOTE ON WHAT DOES NOT WORK, so nobody re-treads it: the classical
    difference-basis recursions (Adams-Bashforth gamma_j, Stormer sigma_j) are
    the textbook route and are WORSE here - their lcm denominators reach 66
    and 85 bits respectively by j = 18, overflowing int64 sooner than the
    monomial elimination does. Use the monomial system with per-operation gcd
    reduction.

 2. CONDITIONING IS NOT AN ISSUE IN EXACT ARITHMETIC - that is the entire
    point of generating offline. The monomial Vandermonde's ill-conditioning
    (cond ~ 2.2e12 at order 14) is what made v1.8's RUN-TIME double-precision
    solve unusable; in exact rationals the condition number is irrelevant and
    the result is the true coefficient. Still cross-check by deriving a second
    time in the Newton backward-difference basis and asserting EXACT rational
    equality of the converted results - two independent algebraic paths
    agreeing exactly is the strongest available correctness evidence.

 3. Support orders 2..14, EVEN AND ODD (decision Q6). For odd orders the
    stencil is asymmetric and the extra node goes on the TRAILING side; state
    this convention explicitly in the help text and in the theory document,
    and test an odd order end to end so the convention is exercised, not just
    documented.
 4. Emit for each order:
      .bSummed   [M x M]   velocity rows,  n = -half..+half
      .aSummed   [M x M]   position rows
      .bPredict  [1 x M]   one-sided velocity predictor row
      .aPredict  [1 x M]   one-sided position predictor row
      .bCorrect  [1 x M]   velocity corrector row (n = +half)
      .aCorrect  [1 x M]   position corrector row
      .errorConst struct   leading error constants for the predictor and
                           corrector, for BOTH v and r - needed by gjToolbox.coreLte
    where M = order+1. Store each as (a) exact numerator/denominator int64
    pairs and (b) the correctly rounded double.
 5. data.m is GENERATED. Write it with a header stating it is generated, by
    what, when, and that it must not be hand-edited. Include the exact
    rationals as comments next to the doubles for auditability.
 6. Validate before writing: order 8 velocity rows must reproduce the published
    Berry & Healy / Koblick GJ8 tables EXACTLY. Refuse to write the file
    otherwise, with a clear diff.
 7. gjToolbox.Rat is a DELIVERABLE of this component, with its own tests:
    construction, reduction, the four operations, comparison, conversion to
    the correctly-rounded double, and - most importantly - that every
    overflow is DETECTED rather than wrapped. Test the detection by
    deliberately multiplying near intmax. It is ~150 lines and it is the
    foundation the whole toolbox's correctness rests on, so give it the same
    care as the kernels.

Tests (tCoeffGenerate, tags property+regression):
  [PROPERTY] exactness on every monomial degree 0..order, exact rational check
  [PROPERTY] antisymmetry of bSummed rows, symmetry of aSummed rows
  [PROPERTY] shift invariance of the anchor rows
  [PROPERTY] row sums match the analytic integral of the constant function
  [REGRESSION] order 8 matches the frozen Berry & Healy table bit-for-bit
  [PROPERTY] the two derivation bases agree to EXACT rational equality
  [CONTRACT] generating with an unsupported order errors gjToolbox:coeff:order
  [CONTRACT] order 16 errors gjToolbox:rat:overflow (or gjToolbox:coeff:order) with a
             message naming the bit limit - and NEVER returns a double
             approximation
  [PROPERTY] the measured bit-budget table above is reproduced by the
             generator's own instrumentation, for orders 4..14
  [UNIT] an ODD order (e.g. 9) generates, verifies, and integrates correctly -
         the trailing-node convention must be exercised
  [CONTRACT] gjToolbox.Rat detects overflow on multiply, add and conversion,
             in every case, and never wraps silently

-------------------------------------------------------------------------
COMPONENT L1.2 - gjToolbox.coeffTables    [P-06]
FILES: toolbox/+gjToolbox/coeffTables.m, tests/tCoeffTables.m
-------------------------------------------------------------------------
Implement gjToolbox.coeffTables(order) - the cached, hot-path accessor to the constant
coefficient data. This is what the kernels call.

  C = gjToolbox.coeffTables(order)

Returns a struct of doubles, ready for use, with the fields listed in P-05 plus:
  .order, .half, .M
  .bPredictT, .aPredictT, .bCorrectT, .aCorrectT   pre-transposed column
                                                   vectors, so the stepper
                                                   never transposes per step
  .interp     struct with the polynomial coefficients (in the fractional step
              variable sigma in [0,1]) of the two dense-output quadratures
              described in P-15 - i.e. the coefficients of
                 int_0^sigma P(u) du    and   int_0^sigma int_0^u P(w) dw du
              expressed in the ordinate basis. Precomputed here so the
              interpolant is a matrix multiply.

Requirements:
  - persistent cache keyed by order; a repeat call must be < 1 microsecond.
  - The cache must be invalidated if `clear functions` is called - standard
    persistent behaviour, just document it.
  - NEVER solve anything here. Pure table lookup and reshaping.
  - Unsupported order -> gjToolbox:coeff:order, message listing the supported range.

Tests: [UNIT] fields and dimensions for orders 2..14; [PERF] cached call under
1 microsecond, first call under 1 ms; [CONTRACT] returned struct is a value
copy (mutating it must not corrupt the cache - verify explicitly).

-------------------------------------------------------------------------
COMPONENT L1.3 - gjToolbox.coeffVerify    [P-07]
FILES: toolbox/+gjToolbox/coeffVerify.m, tests/tCoeffVerify.m
-------------------------------------------------------------------------
Implement gjToolbox.coeffVerify(order) - a self-check that the SHIPPED tables satisfy
their defining properties. Runs in the build's check task and is available to
users who need to certify the toolbox for a project.

  report = gjToolbox.coeffVerify(order)      one order
  report = gjToolbox.coeffVerify("all")      every supported order
  gjToolbox.coeffVerify(...)                 with no output, prints a table and
                                       errors on any failure

report is a table with one row per property, columns:
  Order | Property | Residual | Tolerance | Passed

Properties checked (all in DOUBLE, against the shipped doubles - this verifies
the data file, not the generator):
  1. monomial exactness, degrees 0..order, both v and r rows
  2. antisymmetry / symmetry
  3. shift invariance
  4. consistency of the predictor rows with the corrector rows advanced one step
  5. the error constants reproduce the measured order of convergence on an
     analytic problem (a light integration, order+2 steps only)

Tolerances must be derived from the conditioning of each check and stated in
the help text, not chosen by eye.

Tests: [PROPERTY] verify("all") passes for the shipped data; [CONTRACT] a
deliberately corrupted table (perturb one entry by 1e-12) must be DETECTED -
this is the test that proves the verifier has teeth.

=========================================================================
LEVEL L1 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
gjToolbox.coeffVerify("all") passes for orders 2-14, and order 16 fails with the documented overflow error rather than silently; order 8 matches Berry & Healy bit-for-bit; buildtool coeff regenerates a byte-identical data.m.
```

---

### L2 — Time

**Prompt ID:** `GJT-L2` · **Depends on:** L0 · **Components:** 1

The two-part time grid. One class, but it is where two of v1.8's four silent-wrong-number defects are eliminated.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/Grid.m`
- `tests/tGrid.m`


```text
=========================================================================
LEVEL L2 - TIME
=========================================================================
Implement ALL 1 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L2.1  gjToolbox.Grid   [P-08]

-------------------------------------------------------------------------
COMPONENT L2.1 - gjToolbox.Grid    [P-08]
FILES: toolbox/+gjToolbox/Grid.m, tests/tGrid.m
-------------------------------------------------------------------------
Implement gjToolbox.Grid - the two-part time grid. Design rule R3.

MOTIVATION. v1.8 computed node times as t0 + k*h in one double. At a real epoch
(t0 ~ 7.5e8 s past J2000) eps(t0) = 1.2e-7 s, which at 7.6 km/s is 0.9 mm of
along-track quantisation in the time tags alone. Worse, a dense-output routine
scaled a tolerance by abs(t0) and silently snapped queries within 75 ms of a
node to that node - up to 375 m of error. Both defects vanish if absolute time
never appears in an arithmetic expression with a small increment.

  g = gjToolbox.Grid(epoch, h, N)
  g = gjToolbox.Grid(epoch, h, N, Breakpoints = bp, Segments = segTable)

Properties (immutable value class):
  .Epoch        datetime [1x1]  TimeZone "TAI" - NOT a choice, see decision
                                Q5. The reference instant of index 0. All
                                offsets are SI seconds from it. The grid never
                                applies a leap second and never converts time
                                scales; a caller working in UTC or GPS
                                converts BEFORE constructing the grid, and the
                                help text must say so explicitly.
  .EpochMjd     double   [1x1]  the same instant as MJD, for interop
  .Step         double   [1x1]  h, seconds, may be negative for backward arcs
  .N            double   [1x1]  number of steps; nodes are 0..N
  .Breakpoints  double   [1xB]  offsets (s) where the difference table must
                                restart; snapped to nodes on construction
  .Segments     table            one row per constant-h segment

Methods:
  t   = g.offset(k)        [1xK] exact offset in seconds from Epoch for integer
                                 or fractional index k. MUST be exact for
                                 integer k to < 1 ns at k = 1e7. Use a
                                 two-product/compensated scheme, not k*h.
  dt  = g.datetime(k)      datetime of node k, full precision
  k   = g.indexOf(t)       index (possibly fractional) of an offset
  sub = g.segment(i)       a gjToolbox.Grid restricted to segment i
  g2  = g.reverse()        the same grid traversed backwards
  tf  = g.span()           [t0 tEnd] offsets
  ok  = g.contains(t)      logical, with a tolerance of eps-level in h, NOT in t

Requirements:
  - Construction from datetime (TimeZone must be TAI - reject anything else
    with gjToolbox:grid:timeScale, naming the required scale, rather than silently
    reinterpreting), from MJD (double or two-part [mjdInt mjdFrac], understood
    as TAI), or from plain seconds with epoch = 0 for unit-test use.
  - Provide gjToolbox.Grid.fromUTC(...) as an EXPLICIT, clearly-named convenience that
    performs the UTC->TAI conversion and states in its help that it is the
    only place in the toolbox where a leap second is applied. Everything else
    stays pure TAI.
  - N is derived from a requested span ONLY through an explicit, documented rule:
    N = round(span/h) if within 1e-9 relative, otherwise ERROR with
    gjToolbox:grid:incommensurate and a message giving the two nearest valid h values.
    Do NOT silently truncate the span the way v1.8 did - that produced a
    solution over an interval the caller did not ask for, and then made
    dense output at tspan(end) throw.
  - Breakpoints not on a node are snapped to the nearest node and a warning
    gjToolbox:grid:breakpointSnapped is issued with the shift in seconds.

Tests:
  [UNIT] construction from all three time forms; segment splitting; reverse
  [PRECISION] offset(k) exact to < 1 ns for k = 1e7, h = 5 s, epoch 2026
  [PRECISION] round-trip indexOf(offset(k)) == k for 1e6 random k
  [PROPERTY] reverse().reverse() == original
  [CONTRACT] incommensurate span errors with the documented identifier and the
             message names two valid step sizes

=========================================================================
LEVEL L2 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
offset(k) exact to < 1 ns at k = 1e7 with a real epoch; incommensurate spans error, naming two valid step sizes.
```

---

### L3 — The dynamics interface

**Prompt ID:** `GJT-L3` · **Depends on:** L0, L2 · **Components:** 4

The boundary with force modelling: the frozen interface, its adapter, the analytic test problems, the variational wrapper, and the Encke formulation. **This level is a public contract** — the force-model toolbox is written against it, so freeze it deliberately.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/DynamicsSource.m`
- `toolbox/+gjToolbox/Dynamics.m`
- `tests/tGjDynamics.m`
- `toolbox/+gjToolbox/+reference/{oscillator
- twoBody
- j2}.m`
- `tests/tReference.m`
- `toolbox/+gjToolbox/modelVariational.m`
- `tests/tVariational.m`
- `toolbox/+gjToolbox/modelEncke.m`
- `tests/tEncke.m`


```text
=========================================================================
LEVEL L3 - THE DYNAMICS INTERFACE
=========================================================================
Implement ALL 4 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L3.1  gjToolbox.DynamicsSource (the frozen interface) + gjToolbox.Dynamics (the adapter)   [P-09]
  L3.2  gjToolbox.reference*   [P-10]
  L3.3  gjToolbox.modelVariational   [P-11]
  L3.4  gjToolbox.modelEncke   [P-24]

-------------------------------------------------------------------------
COMPONENT L3.1 - gjToolbox.DynamicsSource (the frozen interface) + gjToolbox.Dynamics (the adapter)    [P-09]
FILES: toolbox/+gjToolbox/DynamicsSource.m, toolbox/+gjToolbox/Dynamics.m, tests/tGjDynamics.m
-------------------------------------------------------------------------
Implement the boundary between the integrator and force modelling. This is the
most important interface in the project: it is what allows force models to be
developed, extended and replaced in a SEPARATE toolbox without ever touching
the integrator.

Two deliverables, one coherent unit.

=========================================================================
PART A - gjToolbox.DynamicsSource : THE FROZEN INTERFACE
=========================================================================
An abstract class. Any object a force-model toolbox wants to hand to the
integrator inherits from it. THIS DEFINITION IS NORMATIVE - it is reproduced
verbatim in the force-model handover document, and changing it is a breaking
change to both toolboxes.

  classdef (Abstract) DynamicsSource
      % ---- declared at CONSTRUCTION: run-independent ----
      properties (Abstract, SetAccess = protected)
          StateSize      % n, scalar double
          ParameterRule  % how parameters are GENERATED, not how many. A
                         % fixed count, or a rule such as "3 per 900 s
                         % bucket" whose concrete count depends on the arc.
      end
      % ---- materialised by PREPARE: run-dependent ----
      properties (SetAccess = protected)
          ParameterSpec = []   % struct, see below
          Breakpoints   = []   % 1-by-B, ALREADY node-aligned
          IsPrepared (1,1) logical = false
      end
      methods (Abstract)
          obj = prepare(obj, context)   % ONCE per run, before any accel
          A   = accel(obj, t, R, V)     % n-by-m -> n-by-m
          tf  = hasGradient(obj)
      end
      methods   % optional; base class supplies working defaults
          [Gr, Gv, Gp] = gradient(obj, t, r, v)
          [A,Gr,Gv,Gp] = evaluate(obj, t, R, V, want)   % fused form
          tf           = isFused(obj)
          obj          = release(obj)   % teardown, called under onCleanup
      end
  end

ParameterSpec is a plain struct with EXACTLY four fields, MATERIALISED BY
prepare() because its size can depend on the arc (a 15-minute-bucket
empirical model is 288 parameters over a day and 8640 over 30 days):
      .Count      double   number of estimated parameters, p
      .ActiveFrom 1-by-p   time from which each parameter influences the
                           trajectory; -Inf for always-active
      .ActiveTo   1-by-p   time after which it no longer does; +Inf likewise
      .Id         string   a hash of the full parameter definition

=========================================================================
THE THREE-PHASE LIFECYCLE - the part most easily got wrong
=========================================================================
  CONSTRUCT   once per model. Expensive and SHAREABLE across runs and across
              parfor workers. Parse coefficient files, resolve data products,
              validate the analytic gradient. Nothing here may depend on the
              arc, the grid, or the column count, because none of them exist
              yet.
  PREPARE     once per RUN (and once per parfor worker). Moderate cost, NOT
              shareable. Everything that depends on the run but not on the
              state: build interpolants over THIS span, allocate n-by-m
              workspace, materialise the parameter schedule against THIS
              grid, decide whether to build second-derivative recursion
              tables. Returns a prepared copy; IsPrepared becomes true.
  EVALUATE    2-3 times per step. Must be ALLOCATION-FREE. Physics only.

  accel() on an unprepared source errors gjToolbox:dynamics:notPrepared.

context (a plain struct) carries everything prepare needs:
      .Grid              gjToolbox.Grid - the authoritative, node-exact time base
      .Epoch             absolute epoch; t is thereafter an OFFSET from it
      .Span              [t0 tEnd] offsets
      .StencilSpan       the times force evaluations may ACTUALLY occur
      .MaxColumns        m, for workspace allocation
      .WantGradient      false lets a term skip second-derivative tables
      .WantParamPartials
      .CorrectorIters    expected evaluations per step, for budgeting

  StencilSpan MATTERS. A centred startup evaluates at t0 - (order/2)*h,
  BEFORE the arc begins - exactly where accelerometer and attitude data do
  not exist in real processing. Handing the model the stencil span lets it
  fail loudly at preparation time (gjToolbox:dynamics:spanUnavailable, with a
  message pointing at Startup = "onesided") instead of returning NaN on the
  first step.

  Giving the model the GRID also removes breakpoint snapping entirely: the
  model declares boundaries that are already node-aligned, because it can
  see the nodes. No snap, no warning, no ambiguity.

  FORBIDDEN: lazy initialisation on first accel ("if isempty(obj.spline),
  build it"). It is the obvious shortcut and it poisons the force-evaluation
  budget, makes the first step mysteriously slow, corrupts the timing
  measurements this toolbox exists to produce, and puts mutable state where
  parfor will find it.

=========================================================================
WHAT THE INTEGRATOR PROMISES IN RETURN - the reverse contract
=========================================================================
  - prepare() is called exactly once per run, after the grid is built and
    before any accel().
  - Column 1 of R and V is always the trajectory.
  - t always lies within context.StencilSpan.
  - release() is called under onCleanup, so a failed run does not leak.

  AND THE ONE THING A MODEL MUST NOT ASSUME: accel() is called
  NON-MONOTONICALLY AND REPEATEDLY AT THE SAME t. Predictor and corrector
  both evaluate at t_{n+1}; event bisection evaluates backwards and forwards
  within a step; the interpolant may re-evaluate anywhere. A model that
  advances an internal data cursor, or caches "last t" assuming forward
  progress, will produce silently wrong values during event location. State
  this in the class help text - it must be read, not discovered.

THE FIVE RULES OF THE INTERFACE - state them in the class help text:

  1. PARAMETER VALUES NEVER CROSS IT. accel and gradient take no parameter
     argument. Values are bound inside the source object. The integrator
     cannot see them, cannot marshal them, and cannot get them wrong.

  2. THE INTEGRATOR NEVER INTERPRETS PARAMETER IDENTITY. It uses .Count to
     size the sensitivity columns, .ActiveFrom/.ActiveTo to drive the
     time-windowed scheme in P-11, and .Id for the mismatch check in
     gjToolbox.Solution. Names, units, owning terms and physical meaning are opaque
     force-side metadata, carried through untouched and handed back in the
     Solution.

  3. GRADIENTS ARE OPTIONAL BUT DECLARED. hasGradient() must be honest.
     A source that returns zeros from gradient() instead of declaring their
     absence is a defect, because zeros are indistinguishable from a
     forgotten implementation.

  4. BREAKPOINTS ARE THE SOURCE'S RESPONSIBILITY. The force model knows where
     its own discontinuities are; the integrator cannot infer them. They flow
     automatically into gjToolbox.propagate's planner with no user action.

  5. SOURCES MUST BE PARFOR-SAFE. Either value semantics throughout, or a
     reset() that returns an independent copy. No shared mutable handle state
     crossing a worker boundary.

Ship ONE concrete implementation with the interface, in the integrator:
gjToolbox.FunctionHandleSource, wrapping a plain @(t,r,v) handle. It is what makes
the minimal call work with zero ceremony and it is the reference example for
force-model authors.

=========================================================================
PART B - gjToolbox.Dynamics : THE ADAPTER
=========================================================================
  dyn = gjToolbox.Dynamics(@(t,r,v) -mu*r/norm(r)^3)     % handle, auto-wrapped
  dyn = gjToolbox.Dynamics(source)                       % any gjToolbox.DynamicsSource
  dyn = gjToolbox.Dynamics(source, Binding = "mex", Budget = b)

gjToolbox.Dynamics is NOT a force model and must contain no physics. It adds exactly
four things the interface deliberately leaves out:

  1. BUDGET COUNTING (R6) - every call through gjToolbox.Budget.
  2. BINDING RESOLUTION (decision Q1) - resolve "scalar" | "vectorized" |
     "mex", and fused vs unfused, ONCE at construction into a stored function
     handle. No mode branch in the stepping loop. Build two bound callers,
     accel-only and accel+gradient, so the stepper picks between two handles.
     Do NOT use matlab.mixin.Heterogeneous dispatch anywhere near the hot
     path - it can cost tens of microseconds per call.
  3. VALIDATION - shape checked on the FIRST call then trusted (cache n);
     gjToolbox.Dynamics:shapeChanged if it later differs. NaN/Inf checked EVERY call
     (cheap against any real force model, and it turns a silent divergence
     into a diagnosable one) -> gjToolbox.Dynamics:nonFinite with t and the offending
     column. EAGER GRADIENT VALIDATION at construction: compare the supplied
     gradient against central differences of the supplied accel at one probe
     state, erroring gjToolbox.Dynamics:gradientMismatch beyond 1e-6 relative. A sign
     error or transpose in Gr yields a plausible STM, a slowly converging
     least-squares and a biased answer - catch it here, not in month three.
  4. THE FINITE-DIFFERENCE FALLBACK - for sources with hasGradient() == false,
     with a documented step rule (cbrt(eps)*scale), a one-time
     gjToolbox.Dynamics:fdGradient warning, and its accuracy cost stated (~1e-8
     relative, which caps STM accuracy correspondingly). Fallback only:
     analytic gradients are the primary path (decision Q2).

NOTE ON WHERE m > 1 ACTUALLY MATTERS: with analytic gradients the variational
columns are advanced by Gr and Gv, NOT by the force model. So the n-by-m accel
call serves ensembles, batch members and multi-satellite arcs - not the STM.
Say this in the help; it is routinely misunderstood.

Tests:
  [CONTRACT] a minimal in-test DynamicsSource subclass satisfies the interface
             and propagates correctly - this is the conformance harness the
             force-model toolbox will reuse, so write it to be exportable
  [CONTRACT] LIFECYCLE: prepare() is called exactly once, before any accel();
             accel() on an unprepared source errors; release() runs even when
             the propagation throws (assert via onCleanup with an injected
             failure)
  [CONTRACT] NON-MONOTONIC CALLS: a mock source that records its call
             sequence proves the integrator does call accel() repeatedly at
             the same t and out of order during event refinement - so the
             prohibition is documented against observed behaviour, not
             against a guess
  [CONTRACT] a source whose ParameterRule yields a span-dependent count
             materialises 288 parameters over a 1-day arc and 8640 over 30
             days, from the SAME object
  [CONTRACT] a source that cannot serve context.StencilSpan errors at
             preparation time, not on the first step
  [UNIT] all binding modes and the fused/unfused paths agree BIT-FOR-BIT
  [CONTRACT] shape validation happens exactly once; nonFinite fires; budget
             counts match; a dishonest hasGradient() is detected
  [CONTRACT] eager validation catches an injected sign error and an injected
             transpose in Gr
  [CONTRACT] ParameterSpec with a mismatched .Id is rejected downstream
  [CONTRACT] a source with shared handle state fails the parfor-safety check
  [PROPERTY] finite-difference fallback matches an analytic gradient to 6
             significant digits
  [PERF] dispatch overhead over a raw handle call < 5 % for a 30 us model, in
         every binding mode

-------------------------------------------------------------------------
COMPONENT L3.2 - gjToolbox.reference* — analytic test problems (NOT a force library)    [P-10]
FILES: toolbox/+gjToolbox/+reference/{oscillator,twoBody,j2}.m, tests/tReference.m
-------------------------------------------------------------------------
Implement exactly three analytic reference problems. They are the backbone of
the entire test suite and of the documentation examples.

SCOPE DISCIPLINE (rule R9). These are TEST FIXTURES, not the beginning of a
force library. Each is a few dozen lines, self-contained, with no external
data, no file I/O, no ephemerides and no configuration. Real gravity fields,
drag, radiation pressure, tides and empirical accelerations belong in the
force-model toolbox and must NEVER appear here. If one of these files grows
past ~150 lines, something has been added that does not belong.

Each returns a gjToolbox.DynamicsSource with an ANALYTIC gradient, plus a companion
truth function.

  gjToolbox.referenceOscillator(omega)        r'' = -omega.^2 .* r
      truth: exact, closed form.
      Use for: coefficient exactness, order-of-convergence, cheap unit tests.

  gjToolbox.referenceTwoBody(mu)              r'' = -mu*r/|r|^3
      truth: universal-variable Kepler propagation. Implement the Stumpff
      functions with proper series/argument reduction, not a naive Newton
      iteration; accuracy must reach ~1e-13 relative.
      Use for: long-arc energy drift, POD-realistic scales, benchmarks,
      external cross-validation against Koblick GJ8.

  gjToolbox.referenceJ2(mu, Re, J2)           two-body + J2 only
      no closed-form truth; supply the analytic secular rates of Omega, omega
      and M as a WEAK truth for long-arc property tests.
      Use for: gradient tests, STM and symplecticity tests (J2 gives a
      non-trivial, exactly differentiable Gr), and the P-45 capstone.

Requirements:
  - Analytic gradients for all three, verified against central differences to
    8 digits in the tests.
  - Fully vectorized over n-by-m columns - they are the reference for what
    Binding = "vectorized" means, and the force-model toolbox will pattern
    -match them.
  - Value semantics, parfor-safe, no handle state.
  - Constants from a single documented source (mu = 3.986004418e14 m^3/s^2,
    Re = 6378136.3 m, J2 = 1.0826359e-3); cite it.
  - Provide twoBody.energy and .angularMomentum for the invariant tests.

Tests: [PROPERTY] each analytic gradient matches central differences to 8
digits; Kepler truth conserves energy and angular momentum to 1e-14; the
universal-variable solver handles e = 0, e = 0.9 and hyperbolic e = 1.5;
[CONTRACT] all three satisfy the DynamicsSource conformance harness from P-09.

-------------------------------------------------------------------------
COMPONENT L3.3 - gjToolbox.modelVariational    [P-11]
FILES: toolbox/+gjToolbox/modelVariational.m, tests/tVariational.m
-------------------------------------------------------------------------
Implement gjToolbox.modelVariational - the wrapper that turns a dynamics with a
gradient into the EXTENDED second-order system whose columns are the state
transition matrix and the parameter sensitivities. This is the single most
important capability missing from v1.8, and the reason for design rule R4.

THEORY. With a = a(t, r, v, p), write Phi = d[r;v]/d[r0;v0] and S = d[r;v]/dp.
The position-block partitions Phi_rr, Phi_rv obey the SECOND-ORDER variational
equations
    Phi_r'' = Gr * Phi_r + Gv * Phi_r'
    S_r''   = Gr * S_r   + Gv * S_r'   + Gp
with Gr = da/dr, Gv = da/dv, Gp = da/dp, and initial conditions
    Phi_r(t0) = [I_n, 0],  Phi_r'(t0) = [0, I_n],  S_r(t0) = 0, S_r'(t0) = 0.
Because they are SECOND ORDER IN THE SAME FORM as the trajectory, they are
integrated by the same Gauss-Jackson kernel on the same grid, as extra columns
of the n-by-m state matrix. No separate integrator, no first-order stacking.

  vdyn = gjToolbox.modelVariational(dyn, mode)
      mode = "stm" | "params" | "stm+params" | "none"

Returns a gjToolbox.Dynamics whose accel(t, R, V) with R, V of size n-by-m computes:
  column 1        : a(t, R(:,1), V(:,1), p)                the trajectory
  columns 2..n+1  : Gr*R(:,j) + Gv*V(:,j)                  d/dr0 block
  columns n+2..2n+1 : same                                 d/dv0 block
  columns 2n+2..  : Gr*R(:,j) + Gv*V(:,j) + Gp(:,j-2n-1)   sensitivities

and which reports .ColumnMap, a struct describing what each column is, so
gjToolbox.Solution can slice Phi out again.

TIME-WINDOWED SENSITIVITY COLUMNS - MANDATORY (project decision Q3).
A reduced-dynamic arc estimates piecewise empirical accelerations: for a 1-day
arc with 15-minute buckets and 3 components that is 96*3 = 288 parameters, i.e.
m = 1 + 6 + 288 = 295 columns. DO NOT carry them. Exploit the block-triangular
structure in time:

  - dr/dp_j is IDENTICALLY ZERO before bucket j opens. Do not propagate it.
  - While bucket j is OPEN, propagate dr/dp_j from zero initial conditions
    under the INHOMOGENEOUS variational equation, forcing Gp = the unit
    direction of that component (rotated to the integration frame). This is
    3 (or 6) active columns, never more.
  - When bucket j CLOSES at t_j, Gp becomes zero, so from then on dr/dp_j
    obeys the HOMOGENEOUS equation and is simply transported by the state
    transition matrix. STORE the 2n-vector at t_j and STORE Phi(t_j, t0);
    reconstruct any later value as
        d[r;v]/dp_j (t) = Phi(t,t0) * Phi(t_j,t0)^{-1} * d[r;v]/dp_j (t_j)
    Store the boundary Phi rather than inverting a long-arc Phi wherever you
    can, and report cond(Phi) in the diagnostics - over a 30-day arc the
    inverse is the numerically delicate step, and the user must be able to
    see when it is degrading.

Net effect: carried columns are 1 + 2n + (3 or 6) ~= 10, not 295. Stored
closed-bucket data is B*2n + B*(2n)^2 doubles - trivial. State this in the
help text with the arithmetic, because it is the difference between a usable
and an unusable reduced-dynamic run.

Because this scheme needs Phi, mode "params" REQUIRES "stm". Either force it
on with a one-time notice, or error gjToolbox:variational:paramsNeedStm - choose and
document.

Requirements:
  - Gr, Gv, Gp are evaluated ONCE per call at the trajectory column, then
    applied to all other columns with a single matrix multiply. Do not call
    the gradient per column.
  - Gradients are ANALYTIC in this project (decision Q2), so the STM is limited
    only by integration error, not by ~1e-8 finite-difference noise. Tolerances
    below are set accordingly.
  - m = 1 + 2n (stm) + active params; for n = 3 that is m = 10 typically.
    State the memory implication in the help.
  - The variational columns are LINEAR in the state, so the corrector never
    needs to iterate on them past the trajectory column. Exploit this - with
    PECE it saves nothing, but with "auto" corrector iterations it prevents
    the linear columns from driving extra sweeps. Document if you do not.
  - Error gjToolbox:variational:noGradient if dyn has no gradient and mode ~= "none",
    with a message pointing at the finite-difference option.

Tests:
  [PROPERTY] Phi(t,t) = I; Phi(t2,t0) = Phi(t2,t1)*Phi(t1,t0) to 1e-12
  [PROPERTY] Phi(t0,t1) = inv(Phi(t1,t0)) to 1e-12
  [PROPERTY] for the two-body model, Phi is SYMPLECTIC: Phi'*J*Phi = J to
             1e-12 - with analytic gradients this is a TIGHT test, and it is
             the strongest single check available
  [PROPERTY] columns of Phi match central finite differences of the propagated
             trajectory to 8 digits (not 5 - the gradients are exact, so a
             loose tolerance here would hide a real sign error)
  [PROPERTY] time-windowed reconstruction of a closed bucket's sensitivity
             matches the same quantity obtained by naively carrying that
             column for the whole arc, to 1e-10. THE test for this scheme.
  [PROPERTY] a sensitivity is exactly zero before its bucket opens
  [PRECISION] cond(Phi) is reported and grows as expected (~t^2 in-track) over
              a 1-day arc
  [PERF] m = 10 costs < 2x m = 1

-------------------------------------------------------------------------
COMPONENT L3.4 - gjToolbox.modelEncke    [P-24]
FILES: toolbox/+gjToolbox/modelEncke.m, tests/tEncke.m
-------------------------------------------------------------------------
Implement gjToolbox.modelEncke - the Encke formulation as a dynamics wrapper. Best
accuracy-per-line-of-code item in the whole redesign: same force-eval count,
1-3 digits better on near-Keplerian arcs.

  edyn = gjToolbox.modelEncke(dyn, mu, opts)

Integrate the DEVIATION dr = r - r_ref from an osculating reference conic
r_ref(t) propagated analytically:
    dr'' = a_pert(t, r_ref + dr, ...) + f(q) * (mu/|r_ref|^3) * ...
using the standard f(q) series to avoid the catastrophic cancellation in
  -mu*(r/|r|^3 - r_ref/|r_ref|^3).
Use the well-conditioned form with q = (dr . (dr - 2r))/|r|^2 and
f(q) = q(3 + 3q + q^2)/(1 + (1+q)^(3/2)).

RECTIFICATION: when |dr|/|r_ref| exceeds a threshold (default 1e-3), the
reference conic must be re-osculated. This creates a DISCONTINUITY in the
integrated variable, so rectification must be reported to the driver as a
BREAKPOINT requiring gjToolbox.coreReseed("restart"). Do not hide this - it is the
one real cost of the method and it interacts with WP4.

Requirements:
  - The wrapper must be transparent: gjToolbox.propagate sees a normal gjToolbox.Dynamics; the
    Solution must return TOTAL r, v (reference + deviation), not deviations.
  - Analytic gradient of the Encke system in terms of the underlying gradient.
  - Document the accuracy gain with measured numbers on a J2 LEO arc
    (gjToolbox.referenceJ2 — no external force model is needed to show the gain).

Tests: [PROPERTY] Encke and Cowell agree to within their respective accuracies;
[PRECISION] Encke error is at least 10x smaller than Cowell at the same h on a
1-day LEO arc with gjToolbox.referenceJ2 - assert the gain, do not just claim it; [UNIT]
rectification triggers, is reported, and does not corrupt the solution;
[PROPERTY] f(q) series is accurate for q down to 1e-16 (no cancellation).

AS BUILT, 2026-09-11, and this paragraph is the authority where the prose above
disagrees with it. Two of the asks did not survive measurement and both are
recorded with their numbers in 5a.3c:
  - RECTIFICATION IS NOT A BREAKPOINT (D-63). The table is rebuilt in closed
    form, the node does not move, and the force-evaluation counts with and
    without it are EQUAL - 1482 against 1482 over a day at order 4. The
    coreReseed("restart") the prose asks for would have cost more than the
    Cowell run the method is meant to beat.
  - THE 10x GAIN HOLDS AT A NAMED OPERATING POINT, not everywhere (D-64).
    Order 4, h = 120 s, one day, referenceJ2: Cowell 257.1 m against Encke
    13.9 m, a factor of 18.5. At order 7 with h = 90 s it is 0.09, because the
    answer returned is r_ref + d and the analytic conic's own 3.2e-6 m per day
    is a floor Encke cannot go below.
Delivered: toolbox/+gjToolbox/modelEncke.m, toolbox/+gjToolbox/EnckeSource.m,
tests/tEncke.m (14 tests), tools/python/gj_encke_mirror.py and three mirror
tests in test_l0_mirror.TestEncke. The transparency requirement is met inside
gjToolbox.propagate, which converts the initial state to a deviation on entry
and restores the total at every reported node, event and stored sum, so
Solution, eval, events and restart never see a deviation. The analytic gradient
is the IDENTITY on the underlying one, evaluated at the total state, because
r_ref(t) does not depend on the state.

=========================================================================
LEVEL L3 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
Symplecticity and composition identities on the STM pass to 1e-12 for two-body and J2; analytic gradients match finite differences to 8 digits; a third-party gjToolbox.DynamicsSource subclass written from the interface alone passes the conformance harness.
```

---

### L4 — Numerical kernels

**Prompt ID:** `GJT-L4` · **Depends on:** L1, L2, L3 · **Components:** 7

The integrator proper: compensated summation, startup, the stepping loop, the native interpolant, the error estimator, event location, table reseeding. The only level where per-step cost matters.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/compensated.m` (or a small class)
- `tests/tCompensated.m`
- `toolbox/+gjToolbox/coreStartup.m`
- `tests/tStartup.m`
- `toolbox/+gjToolbox/coreStep.m`
- `tests/tStep.m`
- `toolbox/+gjToolbox/coreInterpolant.m`
- `tests/tInterpolant.m`
- `toolbox/+gjToolbox/coreLte.m`
- `tests/tLte.m`
- `toolbox/+gjToolbox/coreEvents.m`
- `tests/tEvents.m`
- `toolbox/+gjToolbox/coreReseed.m`
- `tests/tReseed.m`


```text
=========================================================================
LEVEL L4 - NUMERICAL KERNELS
=========================================================================
Implement ALL 7 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L4.1  gjToolbox.compensated   [P-12]
  L4.2  gjToolbox.coreStartup   [P-13]
  L4.3  gjToolbox.coreStep   [P-14]
  L4.4  gjToolbox.coreInterpolant   [P-15]
  L4.5  gjToolbox.coreLte   [P-16]
  L4.6  gjToolbox.coreEvents   [P-17]
  L4.7  gjToolbox.coreReseed   [P-18]

-------------------------------------------------------------------------
COMPONENT L4.1 - gjToolbox.compensated    [P-12]
FILES: toolbox/+gjToolbox/compensated.m (or a small class), tests/tCompensated.m
-------------------------------------------------------------------------
Implement Neumaier-compensated summation primitives for the running sums
(design rule R7).

  acc = gjToolbox.compensated.init(x)         acc.sum, acc.comp (both n-by-m)
  acc = gjToolbox.compensated.add(acc, dx)    Neumaier compensated accumulate
  y   = gjToolbox.compensated.value(acc)      acc.sum + acc.comp

Requirements:
  - Neumaier (not plain Kahan): handle the case |dx| > |sum| correctly.
  - Vectorized over n-by-m arrays with no loops.
  - Must be inlinable into the stepping loop without a function-call overhead
    per step; if MATLAB's call overhead is measurable, provide the three-line
    inline form as a documented code snippet in the help text and use THAT in
    gjToolbox.coreStep, with this function as the tested reference.

Tests:
  [PRECISION] sum 1e6 terms of alternating magnitude 1 and 1e-16; compensated
              result must be exact, naive must not be
  [PRECISION] random-walk growth: over N = 1e5 accumulations the naive error
              grows as sqrt(N)*eps, the compensated one stays O(eps). Assert
              a ratio > 10.
  [PERF] compensated add costs < 4x a naive add on an n-by-m array

-------------------------------------------------------------------------
COMPONENT L4.2 - gjToolbox.coreStartup    [P-13]
FILES: toolbox/+gjToolbox/coreStartup.m, tests/tStartup.m
-------------------------------------------------------------------------
Implement gjToolbox.coreStartup - the self-consistent seeding of the Gauss-Jackson
difference table and running sums. Gauss-Jackson is not self-starting; this is
where accuracy is won or lost, because the startup error is a hard floor on the
whole arc.

  [state, budget] = gjToolbox.coreStartup(dyn, grid, R0, V0, C, opts)

Inputs: dyn (gjToolbox.Dynamics), grid (gjToolbox.Grid), R0/V0 (n-by-m), C (coefficient
tables from gjToolbox.coeffTables), opts with fields .Mode, .MaxIter, .Tol.

Returns `state`, the kernel's working state: the acceleration ring buffer, the
compensated running sums s and S, the node index, and the diagnostics.

MODES
  "centred"   (default) nodes -half..+half about t0, iterated to
              self-consistency against the coefficient tables. This is what
              Berry & Healy prescribe and what Koblick's GJ8 does. It requires
              force evaluations BEFORE t0.
  "onesided"  nodes 0..order, iterated. REQUIRED when the force model is
              undefined before t0 - which is the normal case in real GRACE
              processing, where accelerometer and attitude data start at the
              beginning of the data span. Document the accuracy cost (expect
              roughly one digit versus centred).
  "seeded"    the caller supplies the first order+1 nodes (e.g. from a previous
              arc, or from gjToolbox.altRkn1210); only the sums are seeded.

ALGORITHM (centred/onesided)
  1. Produce an initial guess for the stencil nodes. Use gjToolbox.altRkn1210 at a
     tight tolerance if available (WP6), otherwise a fixed-step RK4 refined by
     the iteration below - do NOT call ode113: a foreign adaptive solver's
     error is not compatible with the GJ interpolant and its cost is
     unbounded and uncounted.
  2. Seed s and S from the exact relations
         s_0 = v_0/h   - sum_k b(0,k) a_k
         S_0 = r_0/h^2 - sum_k A(0,k) a_k
     and propagate s, S to the other stencil nodes with the trapezoidal
     recurrences, using compensated summation.
  3. Reconstruct r_n, v_n at every stencil node from the tables, re-evaluate
     the accelerations, and repeat until the change in the acceleration
     stencil satisfies the convergence test.
  4. Return the converged state.

CONVERGENCE TEST - fix v1.8's defects here:
  - The test must be RELATIVE and dimensionless:
        max|a_new - a_old| <= Tol * max(|a|,  atol_floor)
    with Tol defaulting to 8*eps and an explicit, documented floor. v1.8 used
    an absolute 1e-14*max(1,max|a|), which is scale-dependent.
  - MaxIter defaults to 12, not 50, and NOT converging is an ERROR
    (gjToolbox:startup:noConvergence) reporting the achieved residual, the iteration
    count and the force-eval cost - v1.8 exited a 50-iteration loop silently.
  - Every force evaluation goes through dyn/budget.

Requirements:
  - Fully n-by-m aware: the variational columns are seeded identically.
  - Must report, in the diagnostics: iterations used, final residual, force
    evaluations, and the mode actually used.
  - If grid.Step is negative, the stencil mirrors correctly.

Tests:
  [UNIT] harmonic oscillator: after startup, the reconstructed stencil matches
         the analytic solution to 1e-14 relative
  [PROPERTY] centred and onesided startups agree to within the documented
             accuracy cost on a smooth problem
  [CONTRACT] a non-converging case (h beyond stability) ERRORS with the
             documented identifier; the budget is respected; the force model
             is never called outside [t0 - half*h, t0 + half*h] in centred
             mode and never before t0 in onesided mode (mock dynamics)
  [PERF] force-eval count for order 8 centred startup is <= a stated budget
         (state the number you achieve; it must be a small multiple of the
         stencil size, not hundreds as in v1.8)

-------------------------------------------------------------------------
COMPONENT L4.3 - gjToolbox.coreStep — **the hot path**    [P-14]
FILES: toolbox/+gjToolbox/coreStep.m, tests/tStep.m
-------------------------------------------------------------------------
Implement gjToolbox.coreStep - the summed Gauss-Jackson stepping loop. This is the
only place in the toolbox where per-step cost matters.

  [state, out] = gjToolbox.coreStep(dyn, grid, state, C, opts)

Advances `state` from its current node to the end of the grid (or to the next
breakpoint), writing history through the output policy in `opts`.

PER-STEP ALGORITHM (predictor-corrector, PECE or PEC(EC)^k)
  S_{n+1} = S_n + s_n + a_n/2                                (compensated)
  v_pred  = h  * ( s_n + a_n/2 + A_win * bPredict )
  r_pred  = h^2* ( S_{n+1}     + A_win * aPredict )
  a_{n+1} = dyn.accel(t_{n+1}, r_pred, v_pred)               [E]
  repeat k times:                                            [C][E]
      s_{n+1} = s_n + (a_n + a_{n+1})/2                      (compensated)
      v_corr  = h  * ( s_{n+1} + A_win2 * bCorrect )
      r_corr  = h^2* ( S_{n+1} + A_win2 * aCorrect )
      a_{n+1} = dyn.accel(t_{n+1}, r_corr, v_corr)
  accept.

REQUIREMENTS - performance
  - A_win is n-by-m-by-M; express the two contractions as ONE matrix multiply
    against a pre-transposed [M x 2] coefficient block, exactly as v1.8's
    fused operator did, but without rebuilding the operator cache each
    segment and without building the (order-1) unused ramp-up caches that
    v1.8 allocated and never read.
  - The acceleration history is a RING BUFFER of M columns per state column.
    Never shift or reallocate. Index arithmetic only. (Two ring-buffer bugs
    are the classic failure here - test the wrap explicitly.)
  - Hoist everything out of the loop: coefficient vectors, h, h^2, n, m, the
    function handle. No struct field access, no property access, no anonymous
    functions inside the loop.
  - Preallocate all output. N is known.
  - Target: with a zero-cost force model, interpreter overhead per step must be
    under 10 microseconds for n = 6, m = 1 on a current desktop. Measure and
    report; this is the number that decides whether a MEX kernel is worth it.

REQUIREMENTS - correctness
  - Compensated summation for s and S (R7).
  - Corrector iteration count: opts.CorrectorIters may be a fixed integer
    (1 = PECE, 2 = PECEC) or "auto", in which case iterate until the
    correction falls below opts.CorrectorTol, capped at opts.MaxCorrectorIters
    (default 4), and RECORD the achieved contraction factor
    theta = |dy_k| / |dy_{k-1}| in the diagnostics. Warn once per run
    (gjToolbox:step:weakContraction) if theta > 0.5.
  - Call gjToolbox.coreLte once per step if opts.EstimateError is true and store the
    estimate.
  - Never modify the grid. Never adapt h (R5).
  - Return, in `out`: force-eval counts by phase, max/mean LTE, max theta, and
    the final ring-buffer state so the caller can chain segments.

Tests:
  [PROPERTY] polynomial exactness: for a(t) a polynomial of degree <= order-1,
             the step is exact to 1e-14 relative. THE definitive kernel test.
  [PROPERTY] order of convergence: halving h reduces global error by 2^order,
             verified as a fitted slope within +-0.3, for orders 4,6,8,10,12
  [PROPERTY] time reversibility to the roundoff floor
  [UNIT] ring-buffer wrap: run exactly M, M+1 and 3M+1 steps and compare
         against a naive non-ring reference implementation, bit-for-bit
  [CONTRACT] force-eval count is EXACTLY 2N (PECE) or 3N (PECEC) plus startup;
             mock dynamics verifies the argument shapes and times
  [CONTRACT] contraction: measured theta < 0.5 at the advertised step sizes,
             and theta scales as h^2 (halving h quarters theta) - this is the
             quantitative justification for using PECE
  [PRECISION] 5-day Kepler arc, h = 60 s, order 8: relative energy drift
             < 1e-13 and NON-SECULAR (fit a line to the drift; the slope must
             be insignificant against its own scatter)
  [PRECISION] compensated vs uncompensated over 1e5 steps: ratio > 10
   [PERF] interpreter overhead per step with a zero-cost model; O(N) scaling in
          steps and O(m) in columns; m = 13 under 2x m = 1

-------------------------------------------------------------------------
COMPONENT L4.4 - gjToolbox.coreInterpolant    [P-15]
FILES: toolbox/+gjToolbox/coreInterpolant.m, tests/tInterpolant.m
-------------------------------------------------------------------------
Implement gjToolbox.coreInterpolant - dense output from the integrator's OWN
interpolating polynomial. Design decision D-08.

MOTIVATION. v1.8 fitted a separate 16-point barycentric Lagrange polynomial
through the stored r, v and a histories INDEPENDENTLY. Three consequences:
(i) the interpolated velocity is not the derivative of the interpolated
position, so any observable built from both (range-rate, KBR) is inconsistent;
(ii) the fit discards the Hermite information already available; (iii) at the
first and last intervals the 16-node window is clipped one-sided and its
Lebesgue constant reaches 374 versus 1.72 in the interior - a 200x accuracy
loss exactly at the arc boundaries where POD stitches arcs.

CORRECT CONSTRUCTION. Within a step from node n, let P(u) be the Newton
backward-difference polynomial through the last order+1 accelerations. Then for
sigma in [0,1]:
    v(n + sigma) = v_n + h   * int_0^sigma P(u) du
    r(n + sigma) = r_n + h*sigma*v_n + h^2 * int_0^sigma int_0^u P(w) dw du
Both integrals are polynomials in sigma whose ordinate-basis coefficients are
precomputed in gjToolbox.coeffTables (.interp). Evaluation is then one polynomial
evaluation in sigma plus one matrix multiply against the acceleration window.
The result is CONSISTENT (v is exactly dr/dt), the SAME order as the
integration, O(1) per query, and uniformly conditioned across the arc.

  [R, V, A] = gjToolbox.coreInterpolant(state, C, sigma)
  [R, V, A] = gjToolbox.coreInterpolant(sol, tq)          (driver-level convenience)

Requirements:
  - Vectorized over query times: group queries by their bracketing node, one
    matrix multiply per group, as v1.8 did - that part was right.
  - Exact reproduction at sigma = 0 and sigma = 1 (to roundoff), WITHOUT any
    snapping heuristic. If you need a tolerance anywhere, scale it by h,
    NEVER by absolute time (this is defect F-01).
  - Outputs V and A only computed when requested.
  - Extrapolation (sigma outside [0,1]) is allowed up to |sigma| <= 1 for
    event refinement, but must warn beyond that.

Tests:
  [PROPERTY] consistency: numerical d/dt of R equals V to 1e-12 relative
  [PROPERTY] reproduces nodes exactly at sigma = 0, 1
  [PROPERTY] exact for polynomial accelerations of degree <= order-1
  [PRECISION] interpolation error in the FIRST and LAST intervals is within 2x
              of the interior error - the direct regression test for F-02
  [PRECISION] epoch invariance: same arc at t0 = 0 and t0 = 7.5e8 s gives
              identical interpolated values - the direct regression test for
              F-01. This test MUST fail against the v1.8 algorithm.
  [PERF] 2e5 query points in under 50 ms

-------------------------------------------------------------------------
COMPONENT L4.5 - gjToolbox.coreLte    [P-16]
FILES: toolbox/+gjToolbox/coreLte.m, tests/tLte.m
-------------------------------------------------------------------------
Implement gjToolbox.coreLte - the local truncation error estimator and smoothness
monitor (design decision D-07). Fixed step is preserved; we estimate, we do not
adapt.

  est = gjToolbox.coreLte(rPred, rCorr, vPred, vCorr, C, h)

Milne device: for a predictor-corrector pair whose leading error constants are
c_p and c_c (shipped in C.errorConst from P-05), the local truncation error of
the corrected value is
    lte ~= c_c/(c_p - c_c) * (y_corr - y_pred)
Return a struct with .position, .velocity (n-by-m, absolute, in m and m/s) and
.relative.

SECOND FUNCTION - the smoothness monitor. The highest-order backward difference
of the acceleration history is proportional to h^order * a^(order)(t). For a
smooth force model it varies slowly; at a DISCONTINUITY (thruster firing,
empirical-acceleration bucket boundary, accelerometer gap, eclipse entry) it
JUMPS by orders of magnitude. Provide

  flag = gjToolbox.coreLte.smoothness(Awin, C)

returning a struct with the current highest difference, its running median, and
a logical .suspectDiscontinuity when the ratio exceeds a documented threshold
(propose 10, justify it). This is the toolbox's guard against the single most
under-appreciated limitation of multistep methods (see the review, Limitation 1).

Requirements:
  - Cost must be negligible: no extra force evaluations, no allocation.
  - The error constants must come from the coefficient tables, not be
    hard-coded here.

Tests:
  [PROPERTY] on a problem with known analytic solution, the estimated LTE
             agrees with the measured per-step error to within a factor of 2
             over three decades of h
  [PROPERTY] the estimate scales as h^(order+2) for the position
  [UNIT] the smoothness monitor fires on an injected step discontinuity and
         does not fire on a smooth J2 arc over 1 day
  [PERF] zero force evaluations; < 2 % of step cost

-------------------------------------------------------------------------
COMPONENT L4.6 - gjToolbox.coreEvents    [P-17]
FILES: toolbox/+gjToolbox/coreEvents.m, tests/tEvents.m
-------------------------------------------------------------------------
Implement gjToolbox.coreEvents - event location on the native interpolant.

  [te, ye, ie, stop] = gjToolbox.coreEvents(eventFcn, state, C, tPrev, tCurr)

eventFcn follows MATLAB's ODE convention:
  [value, isterminal, direction] = eventFcn(t, r, v)

ALGORITHM
  1. Evaluate the event function at both bracketing nodes; detect sign changes
     respecting `direction`.
  2. Refine using the interpolant from P-15. Use Brent's method (or safeguarded
     secant + bisection) on sigma in [0,1], NOT plain bisection - bisection
     needs ~50 iterations for machine precision, Brent needs ~8. Each iteration
     costs one interpolant evaluation plus one eventFcn call (counted as
     phase "event" in the budget).
  3. Tolerance on sigma, not on absolute time (F-01 again): converge to
     |dsigma| < 4*eps.

Requirements:
  - Multiple simultaneous events, terminal events, and directional events.
  - The interpolant call must be the P-15 one, so the located state is
    consistent (r and v from the same polynomial).
  - Return `stop` so the driver can halt cleanly and truncate the history.

Tests:
  [UNIT] locate the apogee/perigee of an eccentric Kepler orbit; compare to the
         analytic time to 1e-9 s
  [UNIT] ascending-node crossings over 10 orbits: count and spacing correct
  [PROPERTY] the located state satisfies the event function to 1e-12
  [CONTRACT] terminal events stop the integration at the event, not at the
             next node; direction filtering works; identifiers as documented
  [PERF] < 12 eventFcn evaluations per located event

-------------------------------------------------------------------------
COMPONENT L4.7 - gjToolbox.coreReseed    [P-18]
FILES: toolbox/+gjToolbox/coreReseed.m, tests/tReseed.m
-------------------------------------------------------------------------
Implement gjToolbox.coreReseed - seamless restart of the difference table at a segment
boundary, a breakpoint, or a step-size change. Replaces v1.8's full ode113
startup at every segment (which cost ~400 uncounted force evaluations per
boundary and injected foreign error).

  state2 = gjToolbox.coreReseed(state1, gridNew, dyn, C, mode)

MODES
  "interpolate"  (default, for a STEP-SIZE CHANGE with a continuous force
                 model) Rebuild the stencil for the new h by evaluating the
                 OLD solution's interpolant at the new stencil nodes, then
                 re-evaluating the accelerations there and re-seeding s and S.
                 Cost: order+1 force evaluations, versus a full startup.
                 Accuracy: limited by the interpolant, which is the same order
                 as the integration - so this is essentially free accuracy.
  "restart"      (REQUIRED at a genuine discontinuity - a manoeuvre, an
                 accelerometer gap, an empirical-acceleration bucket boundary)
                 The old accelerations are on the WRONG SIDE of the
                 discontinuity and must not enter the new table. Perform a
                 one-sided startup (P-13, "onesided") from the boundary state
                 forward. This is the correct and only safe handling.
  "carry"        continue with the same h across a segment label change; no
                 work at all.

CRITICAL PATH (project decision Q3). Reduced-dynamic POD re-estimates empirical
accelerations every 6-15 minutes. Each bucket boundary is a genuine
discontinuity in the acceleration, so "restart" is not an occasional special
case - it is the WORKHORSE, executed ~100-250 times per day-long arc. Budget it
explicitly:

  h = 5 s, 15-min buckets -> 180 steps/bucket, 96 buckets/day
  base cost   : 2 * 17280 = 34 560 force evaluations (PECE)
  restart cost: ~(order+1) * ~4 iterations ~= 36 per boundary
  overhead    : 96 * 36 / 34 560 ~= 10 %
  at 6-min buckets (240/day) the overhead is ~25 %

Report the measured overhead in the diagnostics. If your implementation exceeds
15 % at 15-minute buckets, the one-sided startup in P-13 is too expensive and
must be revisited - that is the acceptance criterion.

Requirements:
  - The mode must be CHOSEN BY THE DRIVER from the grid's breakpoint metadata,
    not guessed here. Error gjToolbox:reseed:modeRequired if ambiguous.
  - Preserve compensated-sum state where mathematically valid; recompute it
    where not, and say which in the diagnostics.
  - n-by-m aware. At a restart the VARIATIONAL columns restart too: Phi does
    NOT reset to the identity (it is continuous across a force discontinuity),
    but the difference table backing it does. Getting this wrong silently
    corrupts every subsequent partial derivative - test it explicitly.
  - A closing empirical-acceleration bucket must trigger the P-11 hand-off:
    store the sensitivity 2n-vector and the boundary Phi before reseeding.

Tests:
  [PROPERTY] "interpolate" across a step-size change on a smooth problem loses
             no accuracy versus integrating the whole arc at the finer step
             (within a factor of 2)
  [PROPERTY] "restart" at an injected discontinuity recovers full order, while
             "interpolate" across the same discontinuity demonstrably does not
             - assert BOTH, so the test documents why the distinction exists
  [PERF] "interpolate" costs exactly order+1 force evaluations

=========================================================================
LEVEL L4 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
Polynomial exactness, order of convergence, reversibility, epoch invariance and non-secular energy drift all pass for orders 4-12. Force-eval counts are exact.
```

---

### L5 — Planning

**Prompt ID:** `GJT-L5` · **Depends on:** L2, L3 · **Components:** 1

Everything decided before the first force evaluation: grid, breakpoints, reseed modes, column layout, output policy, budget. Pure — zero force evaluations. **New in this revision**; extracted from the driver, which previously carried eight responsibilities against a 250-line budget it could not have met.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/corePlan.m`
- `toolbox/+gjToolbox/Plan.m`
- `tests/tPlan.m`


```text
=========================================================================
LEVEL L5 - PLANNING
=========================================================================
Implement ALL 1 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L5.1  gjToolbox.corePlan + gjToolbox.Plan   [P-46]

-------------------------------------------------------------------------
COMPONENT L5.1 - gjToolbox.corePlan + gjToolbox.Plan    [P-46]
FILES: toolbox/+gjToolbox/corePlan.m, toolbox/+gjToolbox/Plan.m, tests/tPlan.m
-------------------------------------------------------------------------
Implement the PLANNING layer. Everything that must be decided BEFORE the first
force evaluation lives here, and nothing else does.

This level exists because the responsibilities below were originally specified
inside gjToolbox.propagate, which also had to run the integration - eight jobs in one
function, and a stated 250-line budget that could not have been met. Separating
them makes the planning logic directly testable instead of reachable only
through an end-to-end propagation, and it gives the user something to inspect
before committing to a 30-day run.

TWO STAGES, WITH THE FORCE MODEL'S prepare() BETWEEN THEM. This is not a
stylistic split - it resolves a genuine circularity:

      the layout needs ParameterSpec        (to size columns and the schedule)
      ParameterSpec needs the grid/span     (a 15-min-bucket empirical model is
                                             288 parameters over a day, 8640
                                             over 30 days)
      the grid needs only tspan and opts    (no model involved)

  so:
      grid   = gjToolbox.corePlan.grid(tspan, opts)        % model not involved
      dyn    = dyn.prepare(context)                  % L3; count now concrete,
                                                     % breakpoints node-aligned
      plan   = gjToolbox.corePlan.layout(dyn, grid, opts)  % columns, schedule, budget

  gjToolbox.corePlan(dyn, tspan, opts) remains as a convenience wrapper running all
  three, and is what gjToolbox.propagate calls. Both stages must also be callable
  separately, because gjToolbox.propagateBatch prepares once per worker against a
  shared grid.

  Stage 1 builds the context struct that prepare() receives, including
  StencilSpan - which requires knowing the startup mode and order, so it is
  computed here and not guessed by the model.

RESPONSIBILITIES
  1. GRID (stage 1). Build the gjToolbox.Grid from opts.Epoch, opts.Step and tspan. An
     incommensurate span ERRORS here (gjToolbox:grid:incommensurate), before any force
     evaluation - v1.8 silently truncated the arc and then threw from the
     dense-output routine after the whole integration had been paid for.
  2. BREAKPOINTS (stage 2). Merge three sources - segment boundaries from
     opts.Step, dyn.Breakpoints from the PREPARED force model, and
     event-driven restarts - then sort, de-duplicate and record the ORIGIN of
     each so diagnostics can attribute a restart. No snapping is required:
     a prepared source was given the grid and returns node-aligned
     breakpoints. If one is nevertheless off-node, that is a defect in the
     source - error gjToolbox:plan:breakpointOffNode rather than silently snapping.
  3. RESEED MODE per boundary: "carry" (same h, no discontinuity),
     "interpolate" (step-size change, continuous model) or "restart" (genuine
     discontinuity). Chosen HERE from breakpoint metadata - gjToolbox.coreReseed must
     never guess.
  4. COLUMN LAYOUT (stage 2). From the PREPARED dyn.ParameterSpec and
     opts.Variational, compute m, the
     ColumnMap, and the ACTIVATION SCHEDULE that drives the time-windowed
     sensitivity scheme: which parameter columns are active over which node
     ranges, when each closes, and where the boundary Phi must be stored.
     This is where 288 declared parameters become ~3 carried columns.
  5. OUTPUT POLICY. Resolve opts.OutputSelection / OutputTimes / OutputFcn into
     a concrete node-storage plan and an interpolation request list. Compute
     the resulting memory footprint.
  6. BUDGET ESTIMATE. Predict force evaluations by phase (startup, predictor,
     corrector, restarts, events) and check against opts.MaxForceEvals, failing
     early with the breakdown rather than after 40 minutes of integration.
  7. COMBINATION VALIDATION. Variational ~= "none" requires dyn.hasGradient();
     Events requires the documented signature; OutputTimes must lie in the
     span; "params" requires "stm" (see P-11).

gjToolbox.Plan properties (all read-only): Grid, Segments, Breakpoints (table: time,
origin, reseedMode), ColumnMap, ActivationSchedule, OutputPolicy, BudgetEstimate,
MemoryEstimate.

Methods: summary(t) prints the whole plan as a readable report - node count,
step, order, breakpoints by origin, columns carried vs parameters declared,
predicted force evaluations, predicted peak memory. This is the call a user
makes before starting a long run, and it is worth designing to be read.

THREE HARD RULES
  - PURE. Neither stage performs any force EVALUATION. prepare() sits between
    them and may do arbitrary setup work, but it too must not evaluate the
    force model - assert this with the mock.
  - ORDER. Stage 2 must refuse an unprepared source
    (gjToolbox:plan:sourceNotPrepared). That single check makes the lifecycle
    unskippable rather than merely documented. That is what makes
    "errors before any force evaluation" a testable property rather than an
    aspiration, and it is asserted with a mock that counts calls.
  - IMMUTABLE. A Plan cannot be edited after construction; re-plan instead.
    gjToolbox.Solution stores the Plan it was built from, so every result carries a
    complete, inspectable record of how it was produced.

Tests:
  [CONTRACT] planning an incommensurate span errors with ZERO force
             evaluations (mock asserts the count)
  [CONTRACT] stage 2 refuses an unprepared source with the documented
             identifier
  [CONTRACT] the context handed to prepare() carries a StencilSpan that
             actually covers every subsequent force evaluation - verify by
             recording all evaluation times in a mock and comparing
  [PROPERTY] the same source object planned over a 1-day and a 30-day arc
             yields 288 and 8640 parameters respectively, and ~10 carried
             columns in both cases
  [CONTRACT] Variational without a gradient errors at plan time
  [UNIT] breakpoints from segments, force model and events merge, sort,
         de-duplicate and snap correctly, retaining their origin
  [UNIT] reseed mode selection is correct for each boundary kind
  [PROPERTY] the activation schedule matches the parameter windows exactly: a
             column is active iff its parameter is, and closed-bucket storage
             points are correct
  [PROPERTY] carried columns equal 1 + 2n + max simultaneous active parameters,
             NOT 1 + 2n + total parameters - assert on a 288-parameter case
  [PROPERTY] the budget estimate is within 5 % of the measured force-eval count
             for a representative run
  [UNIT] summary() reports every field and is stable under an empty plan

=========================================================================
LEVEL L5 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
Planning an invalid run errors with a mock-verified count of ZERO force evaluations; a 288-parameter case yields ~10 carried columns; the budget estimate is within 5 % of measured.
```

---

### L6 — Driver and results

**Prompt ID:** `GJT-L6` · **Depends on:** L4, L5 · **Components:** 4

The single point of access, its option set, its result object, and the pre-flight step selector.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/Options.m`
- `tests/tGjOptions.m`
- `toolbox/+gjToolbox/Solution.m`
- `tests/tSolution.m`
- `toolbox/+gjToolbox/propagate.m`
- `tests/tGjPropagate.m`
- `toolbox/+gjToolbox/selectStep.m`
- `tests/tGjSelectStep.m`


```text
=========================================================================
LEVEL L6 - DRIVER AND RESULTS
=========================================================================
Implement ALL 4 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L6.1  gjToolbox.Options   [P-19]
  L6.2  gjToolbox.Solution   [P-20]
  L6.3  gjToolbox.propagate   [P-21]
  L6.4  gjToolbox.selectStep   [P-22]

-------------------------------------------------------------------------
COMPONENT L6.1 - gjToolbox.Options    [P-19]
FILES: toolbox/+gjToolbox/Options.m, tests/tGjOptions.m
-------------------------------------------------------------------------
Implement gjToolbox.Options - the validated, immutable option set. odeset analogue, but
arguments-based and typed. Design rule R8.

  opt = gjToolbox.Options()
  opt = gjToolbox.Options(Order = 10, Step = 5, ...)
  opt = gjToolbox.Options(existingOpt, Order = 12)     copy-with-modification

Options, with defaults and the rationale for each default in the help text:

  Order              (8)          integer 2..14  (decision Q6)
  Step               (required)   scalar h, or an [m x 2] table of
                                  [h, segmentEndTime] - keep v1.8's segment
                                  syntax, it was good
  Epoch              (0)          datetime | MJD | seconds
  Startup            ("centred")  "centred" | "onesided" | "seeded"
  CorrectorIters     ("auto")     1 | 2 | ... | "auto"
                                  NOTE: with analytic Gr available (decision
                                  Q2) the contraction factor can be PREDICTED
                                  rather than measured:
                                     theta ~= h^2 * |gamma*| * rho(Gr)
                                  For LEO, rho(Gr) = 2*mu/r^3 = 2.45e-6 s^-2 at
                                  r = 6878 km, so theta ~= 6e-6 at h = 5 s and
                                  ~1e-3 at h = 60 s - three orders of magnitude
                                  inside the contraction bound. PECE is
                                  therefore safe with enormous margin for LEO,
                                  and "auto" will settle on 1 iteration,
                                  costing 2 force evaluations per step instead
                                  of v1.8's default 3. Verify with the real Gr
                                  via the P-32 contraction tests before
                                  relying on it.
  MaxCorrectorIters  (4)
  CorrectorTol       (8*eps)      relative
  Variational        ("none")     "none" | "stm" | "params" | "stm+params"
  EstimateError      (true)       run the Milne device
  SmoothnessMonitor  (true)
  Events             ([])         function handle
  OutputTimes        ([])         evaluate the solution at these times
  OutputSelection    ("all")      "all" | "final" | "nodes" | index vector -
                                  the memory policy; a 30-day 5 s arc with
                                  m = 13 is 174 MB if you keep everything
  OutputFcn          ([])         streaming callback, called per step; return
                                  true to stop. Lets a POD run accumulate
                                  normal equations without materialising the
                                  trajectory.
  MaxForceEvals      (Inf)
  Parallel           ("off")      "off" | "batch" - NEVER inside a single arc
  Verbose            (false)

Requirements:
  - IMMUTABLE VALUE CLASS - this is decided (project decision Q9), not left
    open. Use a classdef value class with an arguments-block constructor.
    The reasons, in order of weight:
      1. TYPED VALIDATION AT THE BOUNDARY. arguments blocks give per-property
         validators and error identifiers for free; a struct needs 50 lines of
         isfield/error, which is exactly the v1.8 pattern being removed.
      2. TAB COMPLETION AND doc INTEGRATION. gjToolbox.Options( then Tab lists the
         options with their types. A struct offers nothing.
      3. ENFORCEABLE IMMUTABILITY. SetAccess = immutable makes "an option set
         cannot change under a running propagation" a language guarantee
         rather than a convention, which matters because gjToolbox.Solution stores
         the options that produced it.
      4. A REAL display() METHOD showing only non-defaults.
      5. TYPE DISPATCH: other functions can declare `opts (1,1) gjToolbox.Options` in
         their own arguments blocks and get validation with no code.
    The cost - a classdef file instead of a struct - is paid once per run, not
    per step, so it is invisible in the force-evaluation budget. Do NOT use a
    handle class: options must copy by value so that
    opts2 = gjToolbox.Options(opts, Order = 12) cannot mutate opts.
  - Cross-validation of combinations: e.g. Variational ~= "none" requires the
    dynamics to have a gradient - but that check belongs in gjToolbox.propagate, not
    here; here only validate what is self-contained. Document the split.
  - display() method printing a compact table of non-default values.

Tests: [UNIT] defaults; copy-with-modification; [CONTRACT] every documented
invalid value raises the documented identifier; immutability is enforced;
[UNIT] display shows only non-defaults.

-------------------------------------------------------------------------
COMPONENT L6.2 - gjToolbox.Solution    [P-20]
FILES: toolbox/+gjToolbox/Solution.m, tests/tSolution.m
-------------------------------------------------------------------------
Implement gjToolbox.Solution - the immutable result object returned by every
propagator in the toolbox (design decision: alternatives are drop-in
substitutable, so they return this type too).

Properties (all read-only):
  .Grid          gjToolbox.Grid
  .T             [N x 1]      node offsets, s (convenience view)
  .R, .V, .A     [N x n]      trajectory history (column 1 of the state)
  .Columns       struct       the ColumnMap from gjToolbox.modelVariational
  .Y             [n x m x N]  the full state matrix history, or empty if
                              OutputSelection reduced it
  .Sums          struct       final s, S and their compensation terms, so the
                              solution can be CONTINUED exactly
  .Coefficients  struct       the tables used (order, provenance)
  .Options       gjToolbox.Options
  .Dynamics      gjToolbox.Dynamics   (without the budget handle - a value snapshot)
  .Diagnostics   struct       .forceEvals (by phase), .lteMax, .lteMean,
                              .contraction, .startupIters, .wallTime,
                              .discontinuitiesFlagged, .warnings

Methods:
  [r,v,a] = eval(sol, tq)      native interpolant (P-15). Consistent (r,v).
  Phi = stm(sol, t1, t2)       [2n x 2n]; composed from stored columns;
                               errors gjToolbox:solution:noStm if not propagated
  S   = sensitivity(sol, t)    [2n x p]
  c   = invariants(sol, fcn)   delegates to gjToolbox.invariants
  rep = report(sol)            a formatted numerical health report:
                               order, h, N, force evals, LTE, contraction
                               factor, invariant drift, epoch, warnings.
                               ONE call that tells a user whether to trust
                               the run.
  sol2 = append(sol, sol3)     concatenate contiguous arcs, validating
                               continuity of time and state
  sol2 = restart(sol, tspan)   continue from the stored sums - EXACT
                               continuation, no new startup
  plot(sol)                    ground track / components / drift, tiled
  export(sol, filename)        write to a documented format; support at least
                               .mat and a plain CSV of T,R,V

Requirements:
  - Immutable: construct once, in gjToolbox.propagate. No setters.
  - Memory-aware: .Y may be empty by policy; every method must degrade with a
    clear error rather than an index failure.
  - restart() must reproduce, bit-for-bit, the result of a single long
    propagation over the joined span. Test that explicitly - it is the
    strongest possible statement about the correctness of the stored sums.

Tests:
  [PROPERTY] restart-then-continue equals one long run BIT-FOR-BIT
  [PROPERTY] append preserves monotonic time and continuity
  [UNIT] stm composition and error when absent; report contains every field
  [CONTRACT] immutability; graceful errors when .Y was reduced by policy

-------------------------------------------------------------------------
COMPONENT L6.3 - gjToolbox.propagate — **the single point of access**    [P-21]
FILES: toolbox/+gjToolbox/propagate.m, tests/tGjPropagate.m
-------------------------------------------------------------------------
Implement gjToolbox.propagate - THE entry point of the toolbox. Everything else is
either something it calls or something it returns.

  sol = gjToolbox.propagate(dyn, tspan, r0, v0)                       % h from defaults
  sol = gjToolbox.propagate(dyn, tspan, r0, v0, h)
  sol = gjToolbox.propagate(dyn, tspan, r0, v0, opts)
  sol = gjToolbox.propagate(accelFcn, ...)                            % handle is wrapped

RESPONSIBILITIES - now only FIVE, because planning moved to Level 5:
  1. Normalise inputs: wrap a bare handle in gjToolbox.Dynamics; build gjToolbox.Options;
     coerce r0/v0 to n-by-1 columns.
  2. Call gjToolbox.corePlan, which builds the grid, calls dyn.prepare(context) and
     returns the Plan. Every decision about grid, breakpoints, reseed modes,
     column layout, output policy and budget comes back in it. Do NOT
     recompute any of it, and do NOT second-guess it. Register
     dyn.release() with onCleanup immediately, so a throw mid-arc still
     tears the model down.
  3. Assemble the initial n-by-m state matrix from plan.ColumnMap, wrapping dyn
     in gjToolbox.modelVariational when the plan says so, with the correct Phi/S
     initial conditions. Fetch coefficients once.
  4. EXECUTE: loop over the plan's segments - startup or reseed as the plan
     dictates -> step -> events -> collect, honouring the plan's output policy.
  5. Assemble and return a gjToolbox.Solution, storing the Plan inside it.

If this file exceeds ~200 lines excluding help, something still belongs in a
kernel or in the planner.

EXPLICIT NON-RESPONSIBILITIES: no coefficient arithmetic, no summation
recurrences, no interpolation formulae, no force evaluations of its own. If
this file exceeds ~250 lines excluding help, something belongs in a kernel.

BEHAVIOURS TO GET RIGHT (each fixes a specific v1.8 defect):
  - An incommensurate span ERRORS at planning time (in gjToolbox.corePlan), before
    any force evaluation - v1.8 silently truncated the arc and then threw from
    the dense-output routine at the very end.
  - The first segment's startup mode is opts.Startup; every later segment uses
    gjToolbox.coreReseed, never a fresh startup.
  - opts.Startup is honoured for every formulation - v1.8 silently ignored it
    in the summed path.
  - Backward propagation (tspan decreasing) works throughout, including
    events, breakpoints and the interpolant.
  - Warnings are collected into Diagnostics.warnings AND issued, so a
    non-interactive run leaves a record.

Tests:
  [UNIT] the four call signatures; harmonic oscillator and Kepler accuracy
  [UNIT] segments, backward arcs, events, output times, multi-body stacked
         states
  [PROPERTY] end-to-end order of convergence for orders 4..12
  [PROPERTY] a propagation with Variational="stm" reproduces finite-difference
             sensitivities to 5 digits over a full orbit
  [PRECISION] the same arc at epoch 0 and epoch 7.5e8 s agrees to the roundoff
              floor - the end-to-end regression test for F-01/F-03
  [CONTRACT] incommensurate span errors BEFORE any force evaluation (mock
             dynamics asserts zero calls) - delegated to the planner, but
             asserted end to end here too
  [CONTRACT] force-eval totals equal startup + 2N or 3N exactly
  [REGRESSION] a frozen 1-day LEO arc reproduces to 1e-9 m

-------------------------------------------------------------------------
COMPONENT L6.4 - gjToolbox.selectStep    [P-22]
FILES: toolbox/+gjToolbox/selectStep.m, tests/tGjSelectStep.m
-------------------------------------------------------------------------
Implement gjToolbox.selectStep - pre-flight step-size and order selection. This is the
tool that replaces the guesswork in "pick H so that the drift looks acceptable".

  rec = gjToolbox.selectStep(dyn, tspan, r0, v0, targetAccuracy)
  rec = gjToolbox.selectStep(..., Orders = 4:2:14, Probe = 0.02)

ALGORITHM
  1. Probe: integrate a SHORT fraction of the arc (default 2 %, at least one
     orbital period if a period can be inferred) at a few (order, h)
     combinations.
  2. From the measured LTE (P-16) and the known error order, extrapolate the
     h required to meet targetAccuracy over the FULL arc, accounting for the
     t^2 in-track amplification of energy error - state the amplification
     model you use in the help; do not hide it.
  3. Estimate the force-eval cost of each candidate and return the cheapest
     that meets the target.
  4. Flag combinations that violate the stability bound or where the corrector
     contraction factor exceeds 0.5.

Returns a table sorted by cost:
  Order | Step | PredictedError | ForceEvals | Contraction | Stable | Recommended

Requirements:
  - Total probe cost must be bounded and reported (default: under 2 % of the
    full run's estimated cost).
  - Must work without an analytic solution - it uses the LTE estimate, not a
    reference trajectory.
  - Document clearly that this is an ESTIMATE, and that a long-arc validation
    run is still the final word.

Tests:
  [PROPERTY] on a two-body problem with known error behaviour, the recommended
             h achieves the target accuracy within a factor of 3 when actually
             run - verify by running it
  [UNIT] the returned table is sorted and complete; stability flags fire for
         deliberately excessive h
  [PERF] probe cost within the stated bound

=========================================================================
LEVEL L6 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
gjToolbox.propagate reproduces the Koblick GJ8 cross-validation, passes epoch invariance, delivers finite-difference-verified STM columns, and restart() reproduces a long run bit-for-bit. THIS IS v3.0-MINIMAL.
```

---

### L7 — Diagnostics

**Prompt ID:** `GJT-L7` · **Depends on:** L6 · **Components:** 3

Invariants, frame rotations, and solution comparison in the frame orbit people actually read.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/invariants.m`
- `tests/tInvariants.m`
- `toolbox/+gjToolbox/frames.m`
- `tests/tFrames.m`
- `toolbox/+gjToolbox/compare.m`
- `tests/tGjCompare.m`


```text
=========================================================================
LEVEL L7 - DIAGNOSTICS
=========================================================================
Implement ALL 3 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L7.1  gjToolbox.invariants   [P-27]
  L7.2  gjToolbox.frames   [P-28]
  L7.3  gjToolbox.compare   [P-29]

-------------------------------------------------------------------------
COMPONENT L7.1 - gjToolbox.invariants    [P-27]
FILES: toolbox/+gjToolbox/invariants.m, tests/tInvariants.m
-------------------------------------------------------------------------
Implement gjToolbox.invariants - conserved-quantity evaluation and drift analysis.
Generalises v1.8's gjToolbox.conserved (which was sound; keep its zero-baseline
handling, drop its per-row loop).

  [C, drift, stats] = gjToolbox.invariants(sol)                    built-ins
  [C, drift, stats] = gjToolbox.invariants(sol, fcn)               user quantity
  [...] = gjToolbox.invariants(fcn, T, R, V)                       standalone form

Built-ins, auto-selected when the dynamics is a known model:
  specific energy, angular momentum vector and magnitude, Laplace-Runge-Lenz
  vector, and (for a rotating frame) the Jacobi constant.

Outputs:
  C      [N x q]  history
  drift  [N x q]  relative drift, or ABSOLUTE where C(1,:) == 0 (keep v1.8's
                  rule; it was right)
  stats  struct   .maxDrift, .rmsDrift, .secularSlope, .secularPValue

The secular analysis is the point: fit a straight line to the drift and report
both the slope and whether it is statistically distinguishable from zero. A
BOUNDED oscillating drift is healthy; a SECULAR one means the wrong formulation
or too coarse a step. v1.8 could only show you a plot; this makes it a number.

Requirements:
  - Fully vectorized over the history: one call to the user function with
    matrix arguments if it declares itself vectorized, otherwise arrayfun.
  - Error if the user function returns an inconsistent size (keep the v1.8
    check).

Tests: [UNIT] energy of the harmonic oscillator and Kepler orbit; vector
outputs; zero-baseline absolute drift; [PROPERTY] the secular-slope test
correctly separates a summed-form run (non-secular) from a deliberately
non-summed reference run (secular) - this test encodes the central finding of
the whole review; [PERF] 1e6 nodes in under 1 s.

-------------------------------------------------------------------------
COMPONENT L7.2 - gjToolbox.frames    [P-28]
FILES: toolbox/+gjToolbox/frames.m, tests/tFrames.m
-------------------------------------------------------------------------
Implement gjToolbox.frames - the frame rotations needed for orbit DIAGNOSTICS.

SCOPE, AND WHY IT IS NARROW (project decision Q8). The integrator is
FRAME-AGNOSTIC: no kernel, no planner and no driver ever rotates anything or
asks what frame it is in. Accelerations enter and leave in whatever inertial
frame the dynamics source works in - in practice ECI, with the FORCE-MODEL
toolbox performing every rotation it needs (body-fixed gravity, instrument
-frame accelerometry, RTN empirical directions) entirely inside itself.

This module therefore exists for exactly two purposes:
  1. DIAGNOSTICS - decomposing position and velocity DIFFERENCES into radial,
     along-track and cross-track for gjToolbox.compare and for error plots, because
     that is the only decomposition an orbit analyst can interpret at a glance.
  2. A SHARED GEOMETRIC UTILITY the force-model toolbox may reuse rather than
     re-implement, since RTN construction is pure geometry with no physics in
     it.

It is a PUBLIC utility for that second reason, but nothing inside the
integrator's own call path invokes it. If you find a kernel calling this
module, that is a design error - report it rather than working around it.

  M   = gjToolbox.frames.rtn(r, v)         [3 x 3 x N] inertial -> radial /
                                         along-track (transverse) / cross-track
  drtn= gjToolbox.frames.toRtn(dr, r, v)   rotate a difference vector history
  dxyz= gjToolbox.frames.fromRtn(drtn,r,v)

Requirements:
  - Vectorized over N with pagemtimes; no loops.
  - Define the convention EXPLICITLY in the help: R = r/|r| (radial, outward),
    N = (r x v)/|r x v| (cross-track, along orbit normal), T = N x R
    (along-track, completing the right-handed triad and lying in the orbital
    plane). State that this is the RTN convention, also called RSW, and note
    the two neighbouring conventions it is NOT: velocity-normal-conormal
    (VNC), where the first axis is v/|v| rather than r/|r| - they coincide
    only for a circular orbit - and NTW/QSW orderings that permute the same
    axes. Getting this wrong silently rotates every error plot in the project,
    so the help text must be unambiguous and the test must pin the triad.
  - The rotation is expressed for a TRAJECTORY (r,v); when applied to a
    difference vector, the (r,v) used to build the triad is the REFERENCE
    solution's, not the difference's. Say so - it is the classic misuse.
  - Handle the degenerate radial-velocity-parallel case with a clear error.

Tests: [PROPERTY] orthonormality and det = +1 for random states; round-trip
toRtn/fromRtn is the identity to 1e-15; [UNIT] a purely radial offset maps to
[d 0 0].

-------------------------------------------------------------------------
COMPONENT L7.3 - gjToolbox.compare    [P-29]
FILES: toolbox/+gjToolbox/compare.m, tests/tGjCompare.m
-------------------------------------------------------------------------
```text
Implement gjToolbox.compare - compare two solutions (or a solution against a truth
function) on a common grid, in the frame that orbit people actually read.

  cmp = gjToolbox.compare(solA, solB)
  cmp = gjToolbox.compare(solA, truthFcn)
  cmp = gjToolbox.compare(..., Times = tq, Frame = "rtn")

Returns a struct/table with, per time:
  position and velocity differences in XYZ and in RTN,
  and the summary statistics: max, RMS, and the fitted growth exponent of the
  along-track error (which should be ~t^2 if energy is drifting and ~t if not
  - this diagnostic is exactly how the 930x defect in v1.8 was found).

Requirements:
  - Both solutions are resampled onto the comparison times with THEIR OWN
    native interpolants (P-15), so no foreign interpolation error is injected.
  - plot(cmp) produces the standard three-panel RTN error plot.
  - Refuse to compare solutions whose spans do not overlap, with a clear error.

Tests: [UNIT] comparing a solution to itself gives exactly zero; [PROPERTY] a
deliberately energy-drifting reference shows the t^2 along-track growth and the
fitted exponent is 2.0 +- 0.2; [UNIT] the truth-function form works with the
analytic Kepler solution.
```

---

=========================================================================
LEVEL L7 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
The secular-slope test separates a summed run from a non-summed one; RTN round-trips to 1e-15.
```

---

### L8 — Alternative integrators

**Prompt ID:** `GJT-L8` · **Depends on:** L3, L4, L6 · **Components:** 5

Four alternative propagators plus batch parallelism. **Two are needed EARLY despite their level number:** `stormerCowell` is the oracle several L4 and L7 tests compare against, and `rkn1210` is L4's startup engine. Build those two during L4 and the rest here.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/altRkn1210.m`
- `tests/tRkn.m`
- `toolbox/+gjToolbox/altStormerCowell.m`
- `tests/tStormerCowell.m`
- `toolbox/+gjToolbox/altIrkGauss.m`
- `tests/tIrkGauss.m`
- `toolbox/+gjToolbox/altMcpi.m`
- `tests/tMcpi.m`
- `toolbox/+gjToolbox/propagateBatch.m`
- `tests/tBatch.m`


```text
=========================================================================
LEVEL L8 - ALTERNATIVE INTEGRATORS
=========================================================================
Implement ALL 5 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L8.1  gjToolbox.altRkn1210   [P-23]
  L8.2  gjToolbox.altStormerCowell   [P-42]
  L8.3  gjToolbox.altIrkGauss   [P-41]
  L8.4  gjToolbox.altMcpi   [P-25]
  L8.5  gjToolbox.propagateBatch   [P-26]

-------------------------------------------------------------------------
COMPONENT L8.1 - gjToolbox.altRkn1210    [P-23]
FILES: toolbox/+gjToolbox/altRkn1210.m, tests/tRkn.m
-------------------------------------------------------------------------
Implement gjToolbox.altRkn1210 - a Runge-Kutta-Nystrom 12(10) variable-step
integrator for r'' = a(t,r,v). It earns its place three times: as the startup
engine (P-13), as an independent truth generator for the test suite, and as the
right tool for eccentric orbits where fixed-step GJ is wasteful.

  sol = gjToolbox.altRkn1210(dyn, tspan, r0, v0, opts)

Use the Dormand-El-Mikkawy-Prince RKN12(10)17M coefficients. Cite the source
precisely and include the coefficients as exact rationals where published,
doubles otherwise, in a generated data file mirroring gjToolbox.coeffData.

Requirements:
  - Same signature and same gjToolbox.Solution return type as gjToolbox.propagate: it must be
    a DROP-IN substitute (contract test in P-32 enforces this).
  - Standard PI step-size control; RelTol/AbsTol from opts.
  - Dense output via the published interpolant if available, otherwise Hermite
    on the stage values; document which.
  - n-by-m aware (so it can also propagate variational equations).
  - Every force evaluation through the budget.

Tests: [PROPERTY] order of convergence 12 on a smooth problem; [UNIT] matches
gjToolbox.propagate to 1e-10 on a 1-day Kepler arc; [CONTRACT] drop-in substitutability;
[PERF] force evals per unit accuracy vs GJ8 on circular and e = 0.7 orbits -
report the crossover, it is the guidance users need.

-------------------------------------------------------------------------
COMPONENT L8.2 - gjToolbox.altStormerCowell    [P-42]
FILES: toolbox/+gjToolbox/altStormerCowell.m, tests/tStormerCowell.m
-------------------------------------------------------------------------
Implement gjToolbox.altStormerCowell - the NON-SUMMED ordinate-form predictor-
corrector, i.e. exactly what v1.8 shipped as its default "closed" formulation:

    r_{k+1} = r_k + h*v_k + h^2 * (coefficients . acceleration window)
    v_{k+1} = v_k +         h   * (coefficients . acceleration window)

PURPOSE. This is NOT a recommended propagator and must never be reachable from
gjToolbox.propagate. It exists for exactly two reasons, both of them testing:

  1. It is the ORACLE for the central claim of the redesign. Several tests
     assert that the summed form has NO secular energy drift while the
     non-summed form does (P-27's secular-slope test, P-33 item 5, the
     Validation documentation page). Those tests need a real, running
     non-summed integrator to compare against. Without this file they are
     asserting a property against nothing.
  2. It is an INDEPENDENT check of the coefficient tables along a different
     algebraic path: the same backward-difference coefficients, used without
     the summed recurrences, must reproduce the same solution to within the
     accumulated-roundoff difference over short arcs. A coefficient error that
     both paths share is unlikely.

Requirements:
  - Be named with the alt prefix, be documented as NOT FOR PRODUCTION USE in its H1 line
    and its first paragraph, and state the measured penalty: ~930x worse
    position error and ~1000x worse energy on a 5-day, 74-orbit Kepler arc at
    h = 60 s, order 8.
  - Share gjToolbox.coeffTables and gjToolbox.coreStartup - do not duplicate them. The
    whole point is that only the STEPPING RECURSION differs.
  - Same gjToolbox.Solution return type so gjToolbox.compare works on it directly.
  - Explicitly EXCLUDED from the P-32 substitutability test: it is not a valid
    substitute, and the test suite should record that exclusion deliberately
    rather than by omission.

Tests:
  [PROPERTY] over a SHORT arc (a few orbits) it agrees with the summed form to
             within the expected roundoff difference - this validates the
             shared coefficients
  [PROPERTY] over a 5-day arc it exhibits a STATISTICALLY SIGNIFICANT secular
             energy drift while the summed form does not, and the along-track
             error grows as t^2 with a fitted exponent of 2.0 +- 0.2. This
             single test is the executable form of the review's central
             finding, and it is why this file exists.
  [UNIT] reproduces v1.8's published numbers for the 12 h and 5 day Kepler
         cases to within a factor of 2 (a sanity check on the port)

-------------------------------------------------------------------------
COMPONENT L8.3 - gjToolbox.altIrkGauss    [P-41]
FILES: toolbox/+gjToolbox/altIrkGauss.m, tests/tIrkGauss.m
-------------------------------------------------------------------------
Implement gjToolbox.altIrkGauss - an s-stage Gauss-Legendre implicit Runge-Kutta
collocation integrator. This is the method Bernese uses for orbit integration,
and it is the toolbox's SYMPLECTIC cross-check: for a conservative field it
conserves energy and the symplectic form to machine precision by construction,
which makes it the ideal independent witness for the long-arc drift claims that
motivated this whole rewrite.

  sol = gjToolbox.altIrkGauss(dyn, tspan, r0, v0, opts)     opts.Stages = 2..8

Order is 2s (s = 6 gives order 12, comparable to GJ12). Nodes and weights are
the Gauss-Legendre points on [0,1]; GENERATE THEM EXACTLY in the P-05
generator alongside the GJ tables, not at run time (design rule R2).

THE IMPLICIT SOLVE - and where decision Q2 pays off again.
Each step solves s coupled stage equations. Use SIMPLIFIED NEWTON with the
ANALYTIC Jacobian: because dyn.gradient supplies Gr and Gv exactly, the
iteration matrix is
    M = I - h*(A kron [0 I; Gr Gv])
formed and factorised ONCE per step (or held over several steps until the
convergence rate degrades - the standard Hairer-Wanner strategy). Fixed-point
iteration would need h*rho(Gr)^(1/2) small and would cost many more force
evaluations; with exact gradients there is no reason to accept that.
Report the Newton iteration count and the convergence rate in the diagnostics.

Requirements:
  - Same signature, same gjToolbox.Solution return type: a drop-in substitute
    (P-32 enforces this).
  - Dense output from the collocation polynomial itself - it is the natural,
    consistent interpolant, and it is one of this method's real advantages.
  - n-by-m aware. The variational columns are LINEAR, so their stage equations
    solve in ONE Newton step with the same factorised M - exploit this, it is
    nearly free STM propagation.
  - Fixed step by default; optional step control from the embedded estimate.
  - Honest cost accounting in the help: ~s*k force evaluations per step with
    k = 2-4 Newton iterations, i.e. 12-24 for s = 6, against 2 for GJ PECE.
    The method buys structure preservation and large stable steps, NOT
    cheapness. Say so plainly.

Tests:
  [PROPERTY] order of convergence 2s for s = 2,3,4
  [PROPERTY] SYMPLECTICITY: for the two-body problem the discrete flow
             satisfies Phi'*J*Phi = J to 1e-14 - tighter than Gauss-Jackson
             can achieve, and the reason this method is here
  [PROPERTY] energy drift over a 5-day Kepler arc is bounded and shows NO
             secular component, at a step where GJ8 already drifts - this is
             the independent confirmation of the central review finding
  [UNIT] agrees with gjToolbox.propagate to 1e-10 on a 1-day Kepler arc
  [CONTRACT] drop-in substitutability; Newton failure errors rather than
             silently returning an unconverged stage
  [PERF] force evaluations per unit accuracy vs GJ8/GJ12 and RKN12(10);
         report the crossover step size

-------------------------------------------------------------------------
COMPONENT L8.4 - gjToolbox.altMcpi    [P-25]
FILES: toolbox/+gjToolbox/altMcpi.m, tests/tMcpi.m
-------------------------------------------------------------------------
Implement gjToolbox.altMcpi - Modified Chebyshev-Picard Iteration. This is the ONLY
way to parallelise a SINGLE arc: the force evaluations at all Chebyshev nodes
within an iteration are independent.

  sol = gjToolbox.altMcpi(dyn, tspan, r0, v0, opts)

ALGORITHM
  Split the arc into segments of at most ~1/4 orbital period. Within a segment,
  sample at N Chebyshev-Gauss-Lobatto nodes, and iterate the Picard integral
  operator in the Chebyshev basis until convergence. The acceleration at all N
  nodes in a given iteration depends only on the PREVIOUS iterate, hence
  parfor.

Requirements:
  - opts.Parallel = "nodes" enables parfor over nodes; "off" is the default.
  - Report force evaluations honestly: MCPI costs 5-15x MORE force evaluations
    than Gauss-Jackson in serial. Its value is wall-clock with many workers
    and an expensive model. State the crossover you measure, and put it in the
    Alternatives documentation page. Do NOT oversell it.
  - Warm-start each segment from the previous one's endpoint expansion.
  - Same gjToolbox.Solution return type; dense output from the Chebyshev expansion
    (which is excellent - a genuine advantage).

Tests: [PROPERTY] agrees with gjToolbox.propagate to 1e-9 on a 1-day Kepler arc;
[PERF] parallel efficiency with 4, 8, 16 workers and a synthetic 100 microsecond
force model; report and assert the measured crossover against serial GJ;
[CONTRACT] drop-in substitutability.

-------------------------------------------------------------------------
COMPONENT L8.5 - gjToolbox.propagateBatch    [P-26]
FILES: toolbox/+gjToolbox/propagateBatch.m, tests/tBatch.m
-------------------------------------------------------------------------
```text
Implement gjToolbox.propagateBatch - parfor over independent arcs. This is where the
Parallel Computing Toolbox actually pays for itself (near-linear scaling),
unlike anything inside a single arc.

  sols = gjToolbox.propagateBatch(dyn, tspan, R0, V0, opts)

R0, V0 are n-by-K (K members). Returns a 1-by-K array (or cell) of gjToolbox.Solution.

Requirements:
  - parfor over K with a sliced output. Each worker gets its OWN
    gjToolbox.Budget (dyn.withBudget) - a shared handle would serialise.
  - Detect whether a pool exists; do NOT start one (the caller owns the pool).
    If none exists, run serially and say so once.
  - Support a per-member options array, or one shared options object.
  - Aggregate diagnostics: total force evals, worst LTE, any member that
    warned or failed. A single failed member must NOT abort the batch - catch,
    record, and return an error marker in that slot.
  - Progress reporting via parfor.progress or a DataQueue when Verbose.

Requirements - DOCUMENT THE ANTI-PATTERNS in the help text:
    parfor over steps (impossible - sequential dependence)
    parfor over the 3 spatial components (overhead >> work)
    gpuArray for n = 6 (kernel launch latency dominates)
    starting a pool inside the function (the caller owns the pool)

Tests: [UNIT] K = 8 members match K individual gjToolbox.propagate calls exactly;
[CONTRACT] a deliberately failing member is isolated and reported;
[PERF] > 3x speedup with 4 workers on a 100 microsecond force model, AND a
documented measurement of the force-model cost below which the batch is slower
than serial.
```

---

=========================================================================
LEVEL L8 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
All alternatives are drop-in substitutable (except stormerCowell, deliberately excluded); irkGauss is symplectic to 1e-14; work-precision crossovers measured and documented.
```

---

### L9 — Verification

**Prompt ID:** `GJT-L9` · **Depends on:** L0-L8 · **Components:** 6

The cross-cutting suites: fixtures, coefficient properties, contracts, precision, performance, regression. Per-component tests ship with their own level; these are the suites that span levels.

**File manifest — every one is a deliverable:**

- `tests/+fixtures/`
- `tests/tFixtures.m`
- `tests/tCoefficientProperties.m`
- `tests/tContracts.m`
- `tests/tPrecision.m`
- `tests/tPerformance.m`
- `resources/perfBaseline.mat`
- `tests/tRegression.m`
- `tests/tExternal.m`
- `resources/*.mat`


```text
=========================================================================
LEVEL L9 - VERIFICATION
=========================================================================
Implement ALL 6 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L9.1  Shared test fixtures   [P-30]
  L9.2  Coefficient property test suite   [P-31]
  L9.3  Contract test suite   [P-32]
  L9.4  Numerical precision test suite   [P-33]
  L9.5  Performance test suite   [P-34]
  L9.6  Regression and external validation   [P-35]

-------------------------------------------------------------------------
COMPONENT L9.1 - Shared test fixtures    [P-30]
FILES: tests/+fixtures/, tests/tFixtures.m
-------------------------------------------------------------------------
Implement the shared test fixtures every other test class uses.

  fixtures.leoState()        canonical GRACE-like state: a = 6878 km,
                             i = 89 deg, e = 0.001, epoch 2026-01-01 TAI.
                             Returns r0, v0, mu, period, and the epoch as
                             datetime - so no test hard-codes an orbit again.
  fixtures.oscillator()      the unit-scale test problem
  fixtures.eccentricState()  e = 0.7 GTO-like, for step-size stress
  fixtures.mockDynamics()    a gjToolbox.Dynamics that RECORDS every call: times,
                             argument shapes, column counts, order of phases.
                             This is the backbone of every contract test.
  fixtures.discontinuous()   a dynamics with a declared step discontinuity at
                             a known time, for breakpoint and smoothness tests
  fixtures.polynomial(deg)   a(t) = t^deg, for exactness tests
  fixtures.tolerance(name)   central registry of test tolerances, each with a
                             documented ORIGIN (theoretical bound / measured
                             value x 10 / roundoff floor). No bare magic
                             numbers anywhere in the suite.

Requirements:
  - Every fixture is deterministic; any randomness uses a fixed rng seed set
    inside the fixture and restored afterwards (use
    matlab.unittest.fixtures.PathFixture-style discipline).
  - The mock dynamics must be cheap enough to use in performance tests.

Tests: [UNIT] each fixture returns what it documents; the mock correctly
records a known call sequence.

-------------------------------------------------------------------------
COMPONENT L9.2 - Coefficient property test suite    [P-31]
FILES: tests/tCoefficientProperties.m
-------------------------------------------------------------------------
Implement the standalone property test suite for the coefficient tables. This
is separate from tCoeffGenerate because it must run against the SHIPPED data
without the generator, on every build, for every supported order.

Use TestParameter over order = 2:14. For each order verify:
  1. monomial exactness, degrees 0..order, for velocity and position rows
  2. antisymmetry of velocity rows, symmetry of position rows
  3. shift invariance of the anchor rows
  4. predictor/corrector consistency
  5. the leading error constants predict the measured order of convergence
  6. order 8 matches the frozen Berry & Healy reference bit-for-bit
  7. every entry is finite and within a plausible magnitude range (a corrupted
     table often shows up here first)

Every tolerance must cite its origin. Tests 1-4 should hold to ~1e-15
relative; if they do not, the data file is wrong and the build must fail.

-------------------------------------------------------------------------
COMPONENT L9.3 - Contract test suite    [P-32]
FILES: tests/tContracts.m
-------------------------------------------------------------------------
Implement the cross-cutting CONTRACT test suite. Two distinct meanings, both
required (see the test guidelines).

(a) INTERFACE CONTRACTS
  1. Help-text conformance: parse every public function; assert it has H1,
     SYNTAX, INPUTS, OUTPUTS, ERRORS, EXAMPLE and See also sections, and that
     the INPUTS/OUTPUTS entries list type, dimension and description.
  2. Error-identifier completeness, BOTH directions: every identifier
     documented in ERRORS fires for some input, and every error() in the
     source is documented. Parse the source; do not maintain a list by hand.
  3. Shape contracts: for m = 1 and m = 13, every function's outputs have the
     documented dimensions.
  4. Substitutability: gjToolbox.propagate, gjToolbox.altRkn1210 and gjToolbox.altMcpi accept the
     same inputs and return gjToolbox.Solution objects that respond to the same
     methods with the same shapes.
  5. Force-model call contract, via the mock: exact call counts per phase,
     argument shapes, no calls outside the declared time span, no NaN
     arguments, and no calls at all before a planning-time error.
  6. Immutability of gjToolbox.Options and gjToolbox.Solution.
  7. No hard-coded version literals outside gjToolbox.versionInfo (the P-01 grep).

(b) CONTRACTION CONTRACTS (numerical)
  8. Measure the corrector contraction factor theta on the LEO fixture at the
     advertised step sizes; assert theta < 0.5 for orders 4..12.
  9. Assert the scaling theta ~ h^2: halving h must quarter theta, within 20 %.
 10. Assert that PECE and PECEC agree to within the LTE when theta < 0.5, and
     that they DIVERGE when theta > 1 - the second half is what justifies the
     "auto" corrector policy.
 11. Assert the startup iteration converges within its budget for orders 4..14,
     and errors (not warns, not silently exits) when it cannot.

-------------------------------------------------------------------------
COMPONENT L9.4 - Numerical precision test suite    [P-33]
FILES: tests/tPrecision.m
-------------------------------------------------------------------------
Implement the PRECISION test suite - the class of tests v1.8 structurally could
not perform, because every one of its accuracy tests started at t = 0 with
unit-scale states.

  1. EPOCH INVARIANCE. The same arc propagated with Epoch = 0 and with
     Epoch = 2026-01-01 (7.5e8 s past J2000) must agree to the roundoff floor,
     in both the node values and the dense output. THIS TEST MUST FAIL against
     the v1.8 algorithm - include a comment saying so, and the measured v1.8
     failure magnitude (375 m), so nobody removes it as redundant.
  2. TIME-TAG EXACTNESS. grid.offset(k) at k = 1e7, h = 5 s, real epoch, exact
     to < 1 ns.
  3. SCALE INVARIANCE. The same physical problem in SI and in canonical units
     (DU = 6878 km, TU such that mu = 1) agrees to eps-level RELATIVE error.
  4. COMPENSATED SUMMATION. Over 1e5 steps, the uncompensated error grows as
     sqrt(N)*eps and the compensated one does not; assert a ratio > 10.
  5. LONG-ARC ENERGY. 5-day Kepler arc, h = 60 s, order 8: relative energy
     drift < 1e-13 AND non-secular (fitted slope insignificant).
  6. DENSE-OUTPUT BOUNDARY CONDITIONING. Interpolation error in the first and
     last intervals within 2x of the interior. (v1.8: Lebesgue constant 374 vs
     1.72 - cite it in the comment.)
  7. INTERPOLANT CONSISTENCY. d/dt of interpolated r equals interpolated v to
     1e-12 relative.
  8. TIME REVERSIBILITY. Forward then backward returns to the initial state at
     the roundoff floor.
  9. EXTREME SCALES. h = 1e-6 s; n = 3000; states of magnitude 1e-3 and 1e11.
 10. NON-SMOOTH ACCELERATION. With a declared breakpoint, full order is
     retained; without it, the smoothness monitor flags the discontinuity.
     Assert BOTH.

-------------------------------------------------------------------------
COMPONENT L9.5 - Performance test suite    [P-34]
FILES: tests/tPerformance.m, resources/perfBaseline.mat
-------------------------------------------------------------------------
Implement the PERFORMANCE suite using matlab.perftest.TestCase.

GATING RULE: gate on FORCE EVALUATIONS (deterministic, machine-independent);
report wall-clock but gate it only against a stored baseline with a 3x margin,
so CI does not fail on a busy machine. v1.8's single timeit test with a 2.0 s
absolute threshold is exactly what not to do.

Measurements:
  1. Force-eval counts: exact assertions for startup, PECE (2N), PECEC (3N),
     events (<= 12 per event), reseed (order+1).
  2. Interpreter overhead per step with a ZERO-COST force model, for
     n = 6, m = 1 and m = 13. This isolates the integrator's own cost and is
     the number that decides whether a MEX kernel is worth writing.
  3. Scaling: O(N) in steps, O(m) in columns; m = 13 under 2x m = 1 with a
     vectorized model.
  4. Work-precision: force evaluations required to reach 1e-3, 1e-6, 1e-9 m of
     final position error, for GJ orders 8/10/12, RKN12(10), and ode113. Store
     the curve; this is the data behind the Alternatives documentation page.
  5. Dense output: 2e5 queries under 50 ms.
  6. Batch parallel efficiency at 1/2/4/8 workers with a synthetic 100 us
     force model; assert > 3x at 4 workers and RECORD the crossover cost below
     which serial wins.
  7. Memory: peak footprint for a 30-day 5 s arc with OutputSelection "all" vs
     "final"; assert the reduced policy is under a stated bound.

Baselines are committed in resources/perfBaseline.mat and updated only with an
explicit CHANGELOG entry.

-------------------------------------------------------------------------
COMPONENT L9.6 - Regression and external validation    [P-35]
FILES: tests/tRegression.m, tests/tExternal.m, resources/*.mat
-------------------------------------------------------------------------
```text
Implement the regression and external cross-validation suites.

tRegression (tag: regression)
  - Frozen fixtures: order-8 coefficient tables (exact), a 1-day LEO arc
    (AbsTol 1e-9 m), a 5-day Kepler arc energy history, an STM at +1 orbit.
  - Any change to a fixture requires an explicit CHANGELOG entry; the test
    prints the diff and the instruction when it fails.
  - Include a fixture generated with Variational="stm+params", because that is
    the path most likely to break silently.

tExternal (tag: external, SKIPPED with a clear message when unavailable)
  - Koblick GJ8 + keplerUniversal cross-validation, ported from v1.8's
    bench/validateVsKoblickGJ8.m - this was the strongest asset in the old
    toolbox and must survive the rewrite. Assert: position agreement within
    the documented margin AND better energy behaviour, on a 12 h and a 5 day
    arc, against ANALYTIC truth (not against each other).
  - Optionally: comparison against an SP3 ephemeris if the user supplies one -
    scaffold the interface, skip if absent.
```

---

=========================================================================
LEVEL L9 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
Coverage >= 90 % statements and 100 % of public functions; every documented error identifier fires; the contraction bound and its h^2 scaling are asserted.
```

---

### L10 — Delivery

**Prompt ID:** `GJT-L10` · **Depends on:** L0-L9 · **Components:** 5

Help audit, metadata, examples, the capstone integration test, the theory document, packaging.

**File manifest — every one is a deliverable:**

- `toolbox/+gjToolbox/Contents.m`
- `toolbox/info.xml`
- `toolbox/doc/helptoc.xml`
- `examples/*.mlx`
- `examples/J2ReferenceArc.mlx`
- `tests/tJ2ReferenceArc.m`
- `doc/theory.tex`
- `CHANGELOG.md`
- `doc/benchmarks.md`
- `buildfile.m` package task (completed)
- `resources/toolboxUuid.txt`


```text
=========================================================================
LEVEL L10 - DELIVERY
=========================================================================
Implement ALL 5 component(s) below, in the order given. They form one
architectural level and share one acceptance gate. Deliver every source file
AND its test file; do not stop after the source files.

BUILD ORDER (a later component may call an earlier one; none may call
anything from a higher level):
  L10.1  Help-text audit and toolbox metadata   [P-36]
  L10.2  Example live scripts   [P-37]
  L10.3  J2 reference arc   [P-45]
  L10.4  Theory document restructure   [P-38]
  L10.5  Packaging   [P-39]

-------------------------------------------------------------------------
COMPONENT L10.1 - Help-text audit and toolbox metadata    [P-36]
FILES: toolbox/+gjToolbox/Contents.m, toolbox/info.xml, toolbox/doc/helptoc.xml
-------------------------------------------------------------------------
Audit every public function's help text against the template in the coding
standards, and produce the toolbox metadata.

  - Contents.m at the TOOLBOX ROOT (not in a subfolder - v1.8 put it in code/,
    where `help GaussJacksonToolbox` could not find it). Group by: Propagation,
    Dynamics, Diagnostics, Alternatives, Utilities. One line each.
  - info.xml with name, type toolbox, version read from gjToolbox.versionInfo at build
    time, and help_location pointing at the generated doc/html.
  - helptoc.xml mirroring the topic pages in the documentation guidelines.
  - A check function used by `buildtool check` that fails the build on any
    help-text non-conformance.

Every INPUTS/OUTPUTS entry must state type, dimension, description AND UNIT.
Every function that assumes a reference frame must say which.

-------------------------------------------------------------------------
COMPONENT L10.2 - Example live scripts    [P-37]
FILES: examples/*.mlx
-------------------------------------------------------------------------
Write the ten example live scripts listed in the documentation guidelines
(GettingStarted, DynamicsLifecycle, ChoosingOrderAndStep, VariationalEquations,
Breakpoints, DenseOutput, Diagnostics, Performance, Alternatives, Validation).

DynamicsLifecycle IS A REQUIRED, FIRST-CLASS PAGE, not an appendix. It teaches
the construct -> prepare -> evaluate model to users arriving from MATLAB's
odeXX family, for whom it is genuinely new. Its content is SPECIFIED VERBATIM
in section 4a of this handover - "The dynamics lifecycle: canonical teaching
text". Adapt that text into a runnable live script; do not invent a parallel
explanation. The page MUST, in this order:
  1. open by reassuring the reader the lifecycle is invisible for ordinary use,
     and show the two-body one-liner working with zero ceremony;
  2. show the three-line compose/configure/propagate pattern and the
     "what changes when my problem changes" table;
  3. present the fully annotated DragTerm example from 4a, running it;
  4. show each of the three classic mistakes AS RUNNABLE WRONG-VERSIONS beside
     the right one - the lazy-init budget corruption, the wrong-span NaN, and
     the non-monotonic-call cursor bug - so the reader SEES the failure, not
     just a warning about it;
  5. close on the gjToolbox.propagateBatch construct-once/prepare-per-worker payoff.

GettingStarted must include a short lifecycle paragraph that links to
DynamicsLifecycle, again drawn from 4a - a first-time user should meet the
concept gently on page one, then be pointed to the full treatment.

Requirements (all pages):
  - Each runs end to end in under 30 s on a laptop.
  - Each ends with a runnable verification block whose output is regenerated at
    build time, so the documentation cannot drift from behaviour.
  - VariationalEquations is the flagship: propagate a gjToolbox.referenceJ2 arc with
    Variational="stm", verify the STM against finite differences, map a
    covariance forward, and show the RTN error ellipse. This page is the proof
    that the toolbox is POD-capable WITHOUT any force library - keep it free of
    external dependencies (rule R9).
  - Breakpoints must show the WRONG result (no breakpoint declared, order
    silently lost) next to the right one. Teaching the limitation is more
    valuable than hiding it.
  - Performance must show the force-eval budget, not just tic/toc, and must
    make the point that preparation cost is reported SEPARATELY from
    evaluation cost - the reader should see why the lifecycle split exists in
    the numbers, not only in prose.

-------------------------------------------------------------------------
COMPONENT L10.3 - J2 reference arc — integrator capstone    [P-45]
FILES: examples/J2ReferenceArc.mlx, tests/tJ2ReferenceArc.m
-------------------------------------------------------------------------
Build the integrator toolbox's capstone worked example and integration test.

THE POINT OF THIS FILE, stated plainly: it must demonstrate that the toolbox is
POD-capable using ONLY gjToolbox.referenceJ2 - no gravity field, no ephemeris, no
accelerometer data, no external toolbox. If this runs, the integrator is
complete and correct on its own terms, and any later failure in a real
application is a force-model problem, not an integrator problem. Preserving
that separation of blame is one of the main reasons the toolboxes are split.

(The full GRACE-class demonstration - real force stack, KBR observables,
empirical accelerations - is the capstone of the SEPARATE force-model handover
document, and it depends on this one passing first.)

SCENARIO
  Single spacecraft, gjToolbox.referenceJ2, a = 6878 km, e = 0.001, i = 89 deg,
  epoch 2026-01-01T00:00:00 TAI, 1 day, h = 5 s, order 8, PECE.

WALK THE WORKFLOW
  1. TIME. Build the grid from a datetime epoch. Show node time tags exact to
     sub-nanosecond, and state what single-double accumulation would have cost
     (~0.9 mm along-track).
  2. PLAN. Call gjToolbox.corePlan and print plan.summary() BEFORE integrating -
     node count, breakpoints by origin, columns carried, predicted force
     evaluations and peak memory. Then show the prediction against the
     measured outcome at the end.
  3. PROPAGATE with Variational = "stm"; verify Phi against a finite-difference
     re-propagation to 8 digits.
  4. SYNTHETIC OBSERVATIONS at epochs that deliberately do NOT lie on the grid,
     formed from the dense output. Include a range-rate-like observable and
     show it is consistent - the interpolated v really is d/dt of the
     interpolated r. Contrast with what independent fits of r and v would give.
     This is the clearest demonstration of design decision D-08.
  5. ONE GAUSS-NEWTON ITERATION on the initial state, recovering an injected
     perturbation. Uses only Phi; no force parameters needed.
  6. INJECTED DISCONTINUITY. Add an impulsive velocity change mid-arc as a
     declared breakpoint; show full order retained. Then suppress the
     declaration and show the order loss and the smoothness-monitor flags side
     by side. Teaching the failure is the point.
  7. STREAMING. Re-run with OutputFcn accumulating normal equations without
     materialising the trajectory; assert identical results, report the memory
     difference against plan.MemoryEstimate.
  8. DIAGNOSTICS. sol.report(): force-eval budget by phase, LTE, contraction
     factor, invariant drift, cond(Phi), restart overhead. Then gjToolbox.compare
     against a gjToolbox.altIrkGauss run as an independent symplectic witness.
  9. COST TABLE. Force evaluations, wall clock and memory for m = 1 and m = 7;
     confirm m = 7 costs under 2x m = 1.

REQUIREMENTS
  - Runs in under 60 s on a laptop with NO external dependency of any kind.
  - Every plot labelled with units and frame; RTN for all error plots.
  - Ship also as tests/tJ2ReferenceArc.m, tag "integration", shortened to a
    2-hour arc, asserting recovery of the injected perturbation to within the
    noise-implied uncertainty.

Tests (tag integration):
  [PROPERTY] estimated initial state recovers the injected perturbation within
             3-sigma
  [PROPERTY] Phi columns match finite-difference re-propagation to 8 digits
  [PROPERTY] interpolated velocity equals d/dt of interpolated position to
             1e-12 relative
  [PRECISION] suppressing the breakpoint degrades the order; the smoothness
              monitor flags it
  [CONTRACT] the streaming run and the in-memory run agree exactly
  [CONTRACT] plan.BudgetEstimate is within 5 % of the measured force-eval count
  [PERF] m = 7 under 2x m = 1; restart overhead within the P-18 budget

-------------------------------------------------------------------------
COMPONENT L10.4 - Theory document restructure    [P-38]
FILES: doc/theory.tex, CHANGELOG.md, doc/benchmarks.md
-------------------------------------------------------------------------
Split v1.8's single 45 kB LaTeX document into three. The old file mixed a
derivation, a 130-line changelog and a performance essay; only the first
belongs in a theory document.

doc/theory.tex - contains, and must NOT contain a changelog or benchmarks:
  1. The second-order problem and why a doubly-summed method is the right tool
  2. Newton backward-difference interpolation and the summed recurrences
  3. Derivation of the coefficient conditions: exactness, shift invariance, the
     gauge freedom in S, and how the seed fixes it
  4. The EXACT rational coefficient values for order 8, so an independent
     reader can verify the generator
  5. Error analysis: local truncation error, the Milne estimate, the leading
     constants, and the t^2 in-track amplification of energy error
  6. Why the non-summed form drifts secularly - with the measured 930x figure
     AND the mechanism, not just the number
  7. The dense-output derivation (the native interpolant, not a Lagrange fit),
     including why independent fits of r and v are inconsistent
  8. Startup: the self-consistency condition, and why a foreign adaptive
     solver is not an adequate seed
  9. Variational equations in second-order form, and the time-windowed
     sensitivity scheme with its Phi-transport argument
 10. Stability: the region, the practical h*omega ceiling per order, and the
     analytic contraction estimate theta ~= h^2*|gamma*|*rho(Gr)
 11. The dynamics interface: what the integrator requires of a force model and
     why the boundary is drawn where it is
 12. Known limitations, as a numbered list matching the review document
 13. References

CHANGELOG.md: Keep-a-Changelog format, opening with a v3.0.0 entry that lists
every breaking change from v1.8 and links each to its rationale.

doc/benchmarks.md: GENERATED by buildtool bench. Never hand-edited.

-------------------------------------------------------------------------
COMPONENT L10.5 - Packaging    [P-39]
FILES: buildfile.m package task (completed), resources/toolboxUuid.txt
-------------------------------------------------------------------------
```text
Complete the packaging task.

  - matlab.addons.toolbox.ToolboxOptions with a STABLE UUID stored in
    resources/ and read by gjToolbox.versionInfo, so MATLAB recognises upgrades rather
    than installing side-by-side copies.
  - ToolboxMatlabPath = the toolbox/ folder ONLY. Do not add tests/, examples/
    or doc/ to the installed path.
  - Version and release date stamped from gjToolbox.versionInfo.
  - Include doc/html so `doc` integration works after install.
  - Declare required products: MATLAB (minimum from gjToolbox.versionInfo.MatlabMin) and
    OPTIONALLY Parallel Computing Toolbox - the toolbox must run without it.
  - Post-package smoke test: install the .mltbx into a clean path, run
    `runtests('tests','Tag','unit')`, uninstall. Fail the build if the smoke
    test fails.
```

---

=========================================================================
LEVEL L10 ACCEPTANCE GATE - do not proceed until this passes.
Report the MEASURED numbers, not a claim that it passed.
=========================================================================
buildtool package green from a clean tree; the .mltbx installs, doc integration works, the smoke test passes; the J2 capstone runs in under 60 s with no external dependency.
```

---

### L11 — Deferred extensions *(added 2026-09-15 by the owner's ruling, D-181)*

**Prompt ID:** `GJT-L11` · **Depends on:** L0-L10 · **Components:** 5

Functionality that was specified or promised and is NOT part of L8, L9 or L10. The
owner ruled on 2026-09-15 that the toolbox is first CONSOLIDATED - the existing
functionality and L8 to L10 finalised, made robust and sound - and that nothing
new is built until that stage is done (D-181). The spec items are KEPT, not
struck. Each component below names where it was specified or deferred, and the
specification it points at is the one that binds. No component is started
before the consolidation stage is recorded as done.

```text
=========================================================================
LEVEL L11 - DEFERRED EXTENSIONS
=========================================================================
  L11.1  Solution.plot                         L6.2 [P-20]: "plot(sol) ground
         track / components / drift, tiled". Never built; graphics are
         unexercised in the gate (D-71).
  L11.2  invariants: built-ins auto-selected   L7.1 [P-27]. Not implementable
         when the dynamics is a known model    as written: a reference source
                                               does not say what it is (D-70).
                                               Needs the L3 sources to declare
                                               themselves.
  L11.3  stm and sensitivity between stored    Refused by name since D-166;
         nodes                                 needs a stored acceleration
                                               history of the variational
                                               columns (D-167).
  L11.4  The native binding's refused cases:   D-133 and D-134: a native Encke
         Encke, variational equations,         run, native variational
         OutputFcn, CorrectorIters "auto",     columns, a native OutputFcn, a
         a finite Budget ceiling, a native     native "auto" corrector and a
         startup                               native startup are refused by
                                               name, not built.
  L11.5  Events for altStormerCowell and       Both refuse Events by name
         altIrkGauss                           (5a.3k, 5a.3m); the scan form
                                               of coreEvents is what either
                                               would use.

LEVEL L11 ACCEPTANCE GATE: each component meets the specification its source
names, with the tests that source asks for.
```

---

---

## 5a. L0 DELIVERY RECORD — Foundation *(added 2026-07-31; revised 2026-08-01)*

### 5a.1 Status

**L0 IS SIGNED OFF.** The `run_gjToolbox` log of 2026-08-01 13:56 (UTC+2) reports GATE: GREEN on
MATLAB R2026a Update 3, Linux — 101 of 101 test points, nothing failed, nothing incomplete, 2.18 s;
the ship manifest verified over 49 files; no version literal outside `versionInfo.m`; help conformance
clean; code analyzer available and reporting no error-severity issue; and an empty warning inventory.
`buildtool check` and `buildtool test` both pass.

It took three rounds and six errata to get there, and **every one of those defects was invisible to the
sandbox**: a `strncmp` arity MATLAB rejects, a `datetime` format character that needs a time zone, a
table column named in the plural, `isobject` returning true for a string, a validator order that
diagnosed NaN as "not nonnegative", and a path built from separate quoted arguments that a bulk rename
silently reassembled into nothing. None of them is a logic error, so no mirror could have caught them;
all of them are MATLAB API semantics, which only MATLAB knows. That is rule S4 stated as evidence
rather than as a caveat, and it is why the loop ends at the user's machine.

| Evidence | Status |
|---|---|
| Python mirror + repository scanners, 43 tests | **43/43 PASS, 0.19 s** — measured |
| `buildtool check` and `buildtool test` | **PASS**, reported by the user 2026-08-01 |
| Hard-coded version literals outside `gjToolbox.versionInfo.m` | **0** — measured, and the scan is proven live by a planted-violation test |
| Help conformance over `toolbox/`, `tools/+gjToolboxBuild/`, `run_gjToolbox.m`, `gjToolboxSetup.m` | **0 hard findings** — measured |
| Structural lint (bracket/END balance, ASCII, footers) over 26 `.m` files | **0 problems** — measured |
| Ship manifest against the tree, after a zip round trip | **49 files verified** — measured |
| `run_gjToolbox` in MATLAB, R2026a/Linux | run 1: 99/101 (errata 4). run 2: 100/101 (errata 6). run 3: **101/101, GATE GREEN**, 2.18 s, manifest and static checks clean, no warnings |
| `gjToolbox.Budget.count` cost | **0.062 us/call measured** on R2026a/Linux - D-16 closed |

### 5a.2 What was delivered

```
buildfile.m                      check / test / testFull / coverage / coeff / doc / bench / package
gjToolboxSetup.m                      single point of access: path + Help-browser index
GJT_Integrator_Handover.md       this document, travelling with the tree
toolbox/+gjToolbox/versionInfo.m              the one place a version number exists
toolbox/info.xml                 declares doc/html to the Help browser (no version)
toolbox/+gjToolbox/               mustBeStepSize mustBeOrder mustBeStateVector
                                 mustBeStateMatrix mustBeMonotonicTime mustBeDynamics
                                 mustBeFiniteHandle valueSummary orderRange Phase Budget
toolbox/doc/html/                12 reference pages + index + helptoc.xml + css,
                                 GENERATED from the help blocks
tests/run_gjToolbox.m                  THE test driver; writes tests/last_run.txt
tests/tVersionInfo.m tValidators.m tBudget.m tRunner.m
tools/+gjToolboxBuild/                  repoRoot listSourceFiles qualifiedName helpBlock
                                 scanHardcodedVersions scanHelpConformance exportHelpHtml
tools/python/                    gjToolbox_mirror.py repo_checks.py test_l0_mirror.py make_manifest.py
docs_src/MANIFEST.txt            the ship manifest, generated
README.md CHANGELOG.md LICENSE .gitignore
```

### 5a.3 Decisions this level had to make that §1 did not specify

`D-10` (the version literal lives only in `gjToolbox.versionInfo`) is stated in §2.1. The following continue that
numbering. **All are ruled**: the two that were open when this table was written were settled before L1 closed, and the State column is the authority for each.

| # | Decision | State |
|---|---|---|
| D-11 | `ReleaseDate` is **2026-07-31**, not the illustrative 2026-07-23 in the L0 prompt. | settled |
| D-12 | Toolbox UUID **`a851ec74-4ed0-4ea6-bd88-300465f60d2d`**, generated once. Changing it makes the add-on manager treat a new `.mltbx` as a different toolbox rather than an upgrade, so it must never be regenerated. | frozen |
| D-13 | `.BuildDate` comes from `toolbox/+gjToolbox/buildstamp.txt` (`uuuu-MM-dd HH:mm:ss`, UTC), written by the `package` task and git-ignored. **Its absence is the definition of a development tree** and yields `NaT`. | settled |
| D-14 | Three files beyond the manifest, all in `+gjToolbox`: `Phase` (the enumeration P-03 requires implicitly — "a fixed-size double vector indexed by an enumeration"), `valueSummary` (one shared error-message renderer, so seven validators do not each grow their own), `orderRange` (single point of access for the 2–14 limits). The validator keeps the limits as literals for speed; a `[PROPERTY]` test asserts parity with `orderRange`. | settled |
| D-15 | New folder **`tools/+gjToolboxBuild/`**, not in the §5 L0 tree. It holds the repository scanners, needed by *both* `buildfile.m` and the `[CONTRACT]` tests; putting them in `toolbox/` would ship build machinery to users, and duplicating them would let the build and the tests disagree about the rule they enforce. Not shipped in the `.mltbx`. | settled |
| D-16 | **The `[PERF]` gate on `Budget` is DERIVED, not chosen.** P-03 asks for 1e7 `count()` calls in < 1 s, i.e. 100 ns/call - an absolute wall-clock figure, which §4.2 itself makes the *secondary* metric. The requirement underneath is a ratio, stated in P-03's own parenthesis: counting must not be the bottleneck beside a 30 us force model. At 5 % of 30 us the bound is **1.5 us/call**, and unlike 100 ns it does not move when the machine does. **Measured on R2026a/Linux: 0.062 us/call** - 24x inside the derived bound, and the spec's own 100 ns is met with 38 % to spare, so no design change is needed. The spec figure is met but deliberately not gated: 1.6x headroom would fail on a slower machine for a reason nobody could act on. Sanity check on the longest arc: 30 days at h = 5 s is 518,400 steps, 2 evaluations per PECE step, ~1.04e6 counted evaluations - an order of magnitude BELOW the 1e7 the spec names, so 0.065 s of counting against 31 s of force model. | settled |
| D-17 | `mustBeStepSize` requires `isa(h,'double')`, so `int32(60)` and `single(60)` are refused rather than silently changing the arithmetic of the whole integration. **Negative `h` is accepted**: backward integration is a first-class case (R5 fixes the step, it does not fix the sign). | settled |
| D-18 | Layer-2 documentation is **generated from the help blocks** by `gjToolboxBuild.exportHelpHtml`, not hand-written, and that MATLAB function is the **only** generator (amended 2026-08-23: a Python re-implementation in `repo_checks` was deleted, see D-25). §3.2 specifies `.mlx` export, which stands for the ten *topic* pages at L10; the per-function *reference* pages are generated so they cannot drift from the help text, and `buildtool doc` regenerates them. `toolbox/info.xml` deliberately carries no version number. | settled |
| D-19 | `LICENSE` is **MIT**, copyright **Matthias Weigelt**, 2026. | settled |
| D-20 | Source is **ASCII only** (no em dashes, no typographic quotes) and every file carries the footer `%   Generated <date> <HH:MM> UTC by Claude <model> (Anthropic).` Encoding robustness across the zip → Windows → MATLAB path; the footer is machine-checked by the structural lint. | settled |
| D-21 | The version scan covers `toolbox/`, `tests/`, `tools/`, `buildfile.m` and `gjToolboxSetup.m`, excludes `toolbox/+gjToolbox/versionInfo.m`, and honours the line marker `% version-literal-ok` for generated fixtures. `CHANGELOG.md` is out of scope: it is *supposed* to list versions. | settled |
| D-22 | **One test driver, `tests/run_gjToolbox.m`, and one output file, `tests/last_run.txt`.** See §8 rule S1. | settled |
| D-23 | **The tree ships with `docs_src/MANIFEST.txt` and the runner verifies it before doing anything else.** See §8 rule S2. | settled |
| D-24 | **One flat namespace, `gjToolbox`.** `+gj` and the `gjt` prefix are gone; `+gj/+util`, `+coeff`, `+core`, `+model`, `+alt` are collapsed into `toolbox/+gjToolbox/`, and the loose `toolbox/gjXxx.m` entry points move inside it. Flattened members carry their former sub-namespace as a prefix (`gj.coeff.generate` -> `gjToolbox.coeffGenerate`, `gj.core.step` -> `gjToolbox.coreStep`); `+util` members keep their names, which were already unambiguous. `gjVersion` becomes **`gjToolbox.versionInfo`** - NOT `gjToolbox.version`, because a package member is reachable by its short name from every other file in the package, so a member called `version` would shadow the built-in `version` for the whole toolbox, starting with `versionInfo` itself, which calls it. Error identifiers become `gjToolbox:...`; the build helpers become `gjToolboxBuild`; `run_gjt` -> `run_gjToolbox`, `gjt_setup` -> `gjToolboxSetup`. Internals now go in `toolbox/+gjToolbox/private/`, which is a real boundary rather than the convention the sub-namespaces were. | settled |
| D-25 | **One documentation generator, and the committed pages come from CI.** `toolbox/doc/html` had two generators - `gjToolboxBuild.exportHelpHtml`, which ships and which `buildtool doc` runs, and a Python re-implementation in `repo_checks`, which is what actually produced the committed pages every round because the authoring sandbox has no MATLAB. Nothing compared them, and the first CI run measured the cost: fifteen content pages byte-identical, `gjToolbox.css` differing on four lines. The Python renderer is **deleted**; a test asserts it has not reappeared, so the rule is a mechanism rather than a comment. The pages are now committed from the CI artefact, which is the Tier-B route of `WORKFLOW_GUIDE` Part 6: CI runs the generator after the gate and uploads the output, a session commits it, **CI never commits**. | settled |
| D-26 | **The documentation sync gate, and a retired-name scan.** Nothing checked that the shipped reference pages still matched the help blocks they were generated from. That matters more here than in a project with a live toolchain: an authoring session is Tier B and CANNOT run the generator, so the only thing between a committed page and a reference silently missing a function was somebody remembering to fetch the CI artefact. `tools/python/doc_sync.py` makes it a mechanism. It decides staleness by **content**, not by the footer stamp - `DOCUMENTATION_GUIDE` Part 3's expensive case is rot behind a correct stamp - and it is a CHECKER, never a renderer, because a second renderer is what D-25 deleted. A second gate in the same file scans for names the namespace migration retired, in ANY case form: reading the tree found ten stale `GJ.UTIL.*` See-also lines, the check found **nineteen**. Both fire on planted defects in the same invocation, measured against the baseline rather than against zero. It runs in the `static` CI job, which every branch passes before the MATLAB job; `run_gjToolbox` does not judge it, and its log now says so. | settled |
| D-27 | **The Berry & Healy GJ8 table is replaced by an Adams-Moulton identity, as the external oracle.** L1.1 requirement 6 asks that order 8 reproduce the published GJ8 table bit for bit. That table is not reachable from a Tier-B session, and inventing agreement with it would be worse than not checking. What is checked instead: differencing two consecutive corrector rows and adding back the trapezoid term gives the interpolatory quadrature on the stencil, which - because the corrector's stencil ends at the corrected node - **are the classical Adams-Moulton coefficients**. Order 2 reproduces 5/12, 8/12, -1/12; order 4 reproduces 251/720, 646/720, -264/720, 106/720, -19/720; exactly, in rationals. These are textbook numbers this project did not compute, they are an external oracle of the same kind, and they cover EVERY order rather than one. Supplying the GJ8 table would close the original requirement directly - the check is written so that adding it is a table lookup. | settled, reversible |
| D-28 | **The primary derivation is Lagrange evaluation of the functional, not the prescribed Gaussian elimination.** Both give the identical exact result - asserted, at every order 2 to 16. The elimination peaks at 62 bits at order 14 against Lagrange's 59, so it leaves ONE bit of headroom instead of four, and it needs a linear solve where the Lagrange route needs none: a polynomial of degree <= order is its own Lagrange expansion, so the row simply IS the functional on that basis. The elimination is kept as the cross-check requirement 2 asks for. Motivated by the specification's own instruction to defend the limit by measurement. | settled |
| D-29 | **The exact rationals are stored as DATA, not as comments.** Requirement 5 asks for them beside the doubles "for auditability". A comment cannot be tested. Stored as `int64` numerator and denominator arrays they are auditable AND mechanically checkable, which is what lets a test assert that every shipped double is the correctly rounded conversion of its rational - the step where the whole value of exact generation would otherwise be taken on trust. | settled |
| D-30 | **Integer literals past 2^53 are written as `iI64('...')`, not as plain digits.** MATLAB parses a numeric literal as a **double** before `int64()` sees it, so `int64(-12798434136323813)` yields `...812`: the literal is 54 bits and a double holds 53. The widest coefficient is 59 bits, so nine entries were being **silently corrupted on load** - into plausible integers that reduce to plausible rationals. `coeffData` carries an `iI64` helper that parses a decimal string digit by digit inside int64; only values past 2^53 use it. | settled |
| D-31 | **The MATLAB exhaustive exactness check runs to order 10; above that the mirror carries it.** Evaluating a coefficient row against `k^d` forms intermediates that grow far faster than the coefficients: measured 59 bits at order 10 and **87 at order 14**, against the 63 an int64 holds. The answer is small - it is the products on the way that are not - so no reordering of that formulation rescues it. This is a **capability limit, not a loosened criterion**: `tools/python/coeff_reference` runs the identical check at every order in arbitrary precision and refuses to emit if it fails, `coeffGenerate("emit")` must reproduce that file byte for byte, and the Adams-Moulton oracle and the row sums run at every order in MATLAB. **The better fix is known and not taken:** testing exactness on the LAGRANGE basis collapses the row evaluation to a single coefficient, since `L_j(k)` is the Kronecker delta, which would keep all fourteen orders inside int64. It needs an exact double-integral helper that does not itself overflow. Recorded as open. | settled, with an open improvement |
| D-32 | **The default tag set is every DETERMINISTIC tag, not the three it had been.** `run_gjToolbox` defaulted to unit, property and contract, inherited from the build task without anyone asking whether it was the right gate. It was not: `regression` and `precision` are deterministic and were excluded for no reason. At L1 that silently dropped **fifteen** points from every verdict - the external Adams-Moulton oracle, the comparison of every shipped table against the generator, and the byte-for-byte regeneration test that IS that level's acceptance gate. **Three green runs reported a gate that had not executed.** The default is now unit, property, contract, precision and regression; `Full` adds `perf` alone, which stays out for a measured reason - a budget is a ratio against a baseline on the same machine and a hosted runner is a different machine every run. Found by reconciling a missed prediction: 97 against 82, and the difference was not a counting error. | settled |
| D-33 | **The two `coeffData` emitters share ONE copy of their prose, generated.** The file is emitted twice - by `coeff_reference.py`, which writes the committed file because a Tier-B session has no MATLAB, and by `coeffGenerate`, which must reproduce it byte for byte as the L1 acceptance gate. The numbers are derived and cannot drift. **The prose was written twice by hand and drifted immediately: 49 lines apart, found on the very first execution of the byte-for-byte gate** - the two-sources-of-truth pattern, inside the tool built to catch it. `tools/python/sync_header.py` now generates `iHeader` and `iOtherwiseBlock` from the Python constants; `--check` runs in the static CI job and in the mirror, so a drift fails in milliseconds rather than minutes later in MATLAB. | settled |
| D-34 | **The dense-output tables live in `coeffData`, generated, not computed in `coeffTables`.** P-06 says the accessor solves nothing and R2 says coefficients are constants, so `int_0^sigma P` and its double integral are derived exactly with everything else and frozen. The alternative - computing them on first call - would have put a derivation on the hot path's first invocation and made them the only coefficients in the toolbox never verified exactly. Cost: `coeffData.m` grows from 2868 to 4338 lines and both emitters change again, under the byte-for-byte gate. Three exact identities gate them: at sigma = 1 the single integral reproduces the independently computed interpolatory weights over [0,1]; summing over the nodes gives exactly sigma; the double integral gives exactly sigma^2/2. The last two are asserted on the COEFFICIENTS, so they hold for all sigma rather than at sampled points. Widest intermediate 45 bits - no capability limit here. | settled |
| D-35 | **The dense output spans `[0, 1]` in the local index, not the last step.** P-06 says `int_0^sigma`, so sigma runs between stencil nodes 0 and 1. The first test written against these tables compared them with the quadrature over `[top-1, top]` and passed at order 2 - where `top-1` IS 0 - and failed at every other order, which is what a wrong premise looks like when one case accidentally satisfies it. The identity now asserted is independent and holds exactly at every order: the interpolant at sigma = 1 equals `f_1 - f_0` plus the trapezoid term, taken from the SUMMED ROWS and never touching the interp tables. **Open for L4:** P-15 defines the dense output and has not been read here; if it wants the interpolant over the most recent step rather than over `[0,1]`, these tables need shifting and this decision is where to start. | settled, with an open question for L4 |

**What the byte-for-byte gate found on its first three executions**, having sat outside the default tag set since the CI was built (D-32): a 49-line prose drift between the two emitters (D-33), and an error constant wrong in **every order**, because the omega contraction was fed the row's truncated moment vector and silently dropped its leading term. Both were in the tree through three green verdicts, and neither was reachable by any instrument a Tier-B session can run. That is what a category outside the gate costs.

#### 5a.3b DECISIONS TAKEN WHILE BUILDING L1.3 TO L6 *(2026-09-10/11)*

These were not specified by §1 or by the level prompts, and several contradict
them. Each is recorded with what settled it.

**D-41 The eager gradient check runs at PREPARE, not at construction.** P-09
asks for it at construction. The check must EVALUATE the acceleration in order
to difference it, and the frozen interface forbids `accel()` before
`prepare()` - rightly, because a source that allowed it would be one doing
lazy initialisation, which the same prompt forbids. The two requirements
cannot both hold and the lifecycle is the normative one, so the check moved
into `prepare()`, which still runs once per run before any stepping. *Settled
by running*: this was most of the 43 first-run failures, a constructor raising
`gjToolbox:dynamics:notPrepared`.

**D-42 A static test-class method may not be called `run`.** `matlab.unittest`
seals a method of that name, and a class that defines one does not LOAD - which
the runner reports as "nothing in this file ran" rather than as a failure. No
static check sees it. *Settled by running.*

**D-43 A warning raised inside a constructor must be suppressed BEFORE the
constructor.** Two `gjToolbox:dynamics:fdGradient` firings turned a whole run
not-green because the suppression came after the construction that raised
them. *Settled by running.*

**D-44 `bPredictStep` is a new shipped coefficient row.** The summed relation
is `v_n = h(s_n + b(n).a)` with `s_(n+1) = s_n + (a_n + a_(n+1))/2`, so the
summed velocity at the predicted node carries `a_(n+1)/2`, which the predictor
does not have. Extrapolating it off the stencil is exact for every polynomial
the method integrates and folds into one row. Without it a stepper written
from P-14's pseudocode loses a whole order while looking plausible. The
position predictor needs no twin: `S_(n+1)` closes one node earlier. Peak
exact width is unchanged at 59 bits, so the order ceiling stands.

**D-45 The order of convergence is order+2, not order.** P-14 states 2^order
per halving. Fitted slopes on a two-body arc are 6.04, 7.90, 10.16, 12.12 and
14.05 at orders 4, 6, 8, 10 and 12. `Order` names the DEGREE THE COEFFICIENTS
ARE EXACT FOR; a stencil of order+1 points integrating a second-order equation
directly is of global order order+2 in position. The two differ by two and
always have. Corrected in the help, the tests, the README and the theory
document.

**D-46 The Milne coefficient is vCorrect/(rPredict - rCorrect).** Not the
textbook `c_c/(c_p - c_c)`. In the summed form the seed carries its own
VELOCITY defect into S through s, so the position corrector's defect is
governed by the velocity constant. Derived in closed form and verified exactly
in `gjToolbox.coeffVerify` property 5. The textbook coefficient is wrong by a
factor of six at order 8.

**D-47 Time reversibility is not to the roundoff floor, and cannot be.** P-14
asks for it. A predictor-corrector with a one-sided predictor is not
time-symmetric. The measured return errors are 3.3e-9, 3.3e-11 and 3.9e-13 at
orders 4, 6 and 8, in every case SMALLER than the one-way truncation error,
and that is what the test asserts.

**D-48 The t-statistic is the wrong instrument for "non-secular" drift.** With
7200 samples whose scatter is at roundoff, any systematic slope is
significant: the circular case drifts 1.5e-15 in total and returns t = 18719.
The criterion used instead is the secular part extrapolated over a 30-day arc,
which at order 12 and h = 60 s is 2.7e-15.

**D-49 TAI is stored as an UNZONED datetime with a TimeScale property.** L2
specifies `TimeZone "TAI"`. MATLAB has no such zone - TimeZone takes an IANA
name, "UTC", "UTCLeapSeconds", "local" or a fixed offset, and TAI is a time
SCALE. Labelling TAI as UTC is wrong by 37 s in every printout; a fixed offset
is wrong after the next leap second. A zoned datetime is refused rather than
reinterpreted, and `Grid.fromUTC` reads MATLAB's leapseconds table.

**D-50 The reference problems are flat-namespace.** The L3 file manifest
implies `+gjToolbox/+reference/`; CLAUDE.md's layout rule says one flat level
and the L3 prose uses `gjToolbox.referenceOscillator`. The rule and the prose
agree, so the manifest line is the outlier.

**D-51 `corePlan` is three functions, not one with two methods.** P-46 writes
`gjToolbox.corePlan.grid` and `.layout`. MATLAB has no such thing: a name with
static methods is a classdef, and `gjToolbox.corePlan(dyn, tspan, opts)` would
then be a constructor returning a `corePlan` rather than a `Plan`.

**D-52 `coreLte.smoothness` is `gjToolbox.coreSmoothness`.** Same reason, plus
the project's one-function-one-job rule.

**D-53 The startup's RK4 evaluations ARE counted.** Rule R6 says every force
evaluation is counted; the mirror's first version counted only the iteration
and reported 54 where the truth is 86. Measured startup cost is 8.2 to 10.7
times the stencil size.

**D-54 The restart overhead is 24 per cent at 15-minute buckets, against
P-18's 15.** Reported rather than hidden. Reducing it means a cheaper starter,
which is an L8 item (`altRkn1210`), not a tolerance to loosen.

---

## 5a.3c Decisions forced by the second MATLAB verdict, D-55 to D-61

Every one of these was found by RUNNING. None is visible to the static gates,
the Python mirror caught two of them only after being asked the right
question, and three were defects in the TESTS rather than in the toolbox —
which is the reason the level prompts insist that a measured number and an
asserted one are different things.

**D-55 The gradient-validation probe is not billed to the Budget.** Moving
validation into `prepare()` (D-41) made its `4n` central differences land on
the counter — so the toolbox's one machine-independent number moved depending
on whether validation was switched on, and `CountMode = "none"`, which
promises to charge nothing, charged twelve. The Budget reports the cost of
INTEGRATING an arc; a one-off probe at preparation time, bounded and
independent of arc length, is not that. It is reported instead as
`Dynamics.GradientProbeEvals`, because a cost excluded from a number has to be
readable somewhere or the exclusion is a silent one. Both counting sites now
go through `countCall`, so `CountMode` is honoured in one place (rule R1).

**D-56 The startup's own nodes are part of the arc.** The stepper reports what
IT produced, which begins one node past the top of the stencil, and the
solution was assembled from that alone: a user who asked for `[0 3600]` at
order 8 got an arc whose first node was 300 s, `eval()` refused everywhere
inside it, and the arc reported its own span as `[300 3600]`. The startup
CONVERGES the state at every one of its nodes. `coreStartup` returns them as a
trajectory and `propagate` prepends those at or after `t0`.
`Diagnostics.StartupNodes` distinguishes "nodes on the arc" from "steps
taken", which are now different numbers — one test had been relying on their
being the same. This also repaired the state transition matrix without being
aimed at it: `stm(0, T)` was computing `Phi(T)/Phi(240)` because node 0 was
not in the history.

**D-57 A restart hangs a FORWARD stencil from an explicit base node, and the
state advances by `M-1`.** Two separate errors, found one after the other.

The first: `coreReseed`'s "restart" asked `coreStartup` for a stencil based at
node 0 rather than at the breakpoint, so the accelerations were evaluated at
the START OF THE ARC and the state handed back came from a stencil hung
somewhere else entirely. The trajectory jumped. `coreStartup` gains a
`BaseNode` option, which is the fix, and the seeded resume needed the mirror
image of it: the stored window's NEWEST entry is the boundary node and it was
being read as the oldest.

The second was found by fixing the first the wrong way. A backward stencil at
the boundary returns the boundary state unchanged, which looks right and is
not: "restart" exists for a GENUINE DISCONTINUITY, and the table has to be
rebuilt out of accelerations from the NEW side of it, because a table spanning
the jump is a polynomial fitted through a step. Every node of a backward
stencil is on the OLD side — which is precisely what "interpolate" produces,
and measured against a 1e-6 m/s² step the two were indistinguishable, the
restart marginally the worse (1.7e-8 against 7.4e-9). Forward from the
boundary, every node is under the new forcing.

The state therefore advances by `M-1` nodes by construction, because the
newest node of a forward stencil is its last. Those are converged states, so
the reseed reports its stencil and the driver keeps them, exactly as it keeps
the initial startup's (D-56). The test that asserted `after.R == R` was
asserting the symptom of the wrong fix; what must hold, and now does, is that
on a smooth problem the restart's state at its own node equals what continuing
the old table would have reached there — the trajectory does not jump.

A resume separately uses the compensated sums it was handed and the state it
was handed, rather than re-deriving either, which is what makes "bit for bit"
a statement about the summed form instead of a statement about rounding.

**D-58 Corrector contraction is sampled only above the roundoff floor.** Once
the corrector has converged, successive deltas are differences of numbers that
agree to the last bit, and their ratio measures rounding. With three fixed
iterations on a well-resolved step the reported theta was `8.6e304` — a normal
number over a denormal. Below the floor there is no rate to report, so no
sample is taken.

**D-59 The conic is classified on a dimensionless number, and stagnation
counts as convergence.** `alpha` carries units of 1/length, so `alpha > 0` is a
comparison against a scale the problem never supplied. A parabola reaches the
solver as `alpha ~ 1e-24`, took the closed branch, and got a period of `1e30`
s and a starting guess of nothing: it round-tripped `4e5` relative out,
undetected, because `e = 1` was the one case the test's parameter list omitted.
It is in the list now. Separately, the iteration refused answers it already
had — on a hyperbolic arc run backwards the Newton step settles about three
ulp of chi above the requested `1e-14` and stops improving — so a stagnating
step below a relative floor is accepted. Measured after both changes, every
eccentricity from 0 to 3 round-trips below `5e-12` over five days.

**D-60 A duration is not a number of seconds.** MATLAB's `leapseconds()`
returns `CumulativeAdjustment` as a DURATION, and `seconds()` on a duration
returns a bare double — which a datetime then adds as DAYS. A 2026 UTC epoch
came out twenty-seven days and ten seconds late instead of thirty-seven
seconds late. The type is checked rather than assumed, because which of the two
it is belongs to MathWorks and not to this project (rule R3).

**D-62 Dense output brackets each query from ABOVE.** The interpolant is
built on the M nodes up to and including its base node, so a query must sit
at or before it — sigma in `[-(M-1), 0]`. `Solution.eval` bracketed from
below, so every time not exactly on a node came out at sigma in `(0, 1)`:
one step of FORWARD EXTRAPOLATION off the end of the stencil, which
`coreInterpolant` permits for event refinement and warns about. Dense output
was quietly extrapolating everywhere, and the only sign of it was a single
leaked warning identifier in a run whose failure digest was empty. The
warning was the symptom; the silent loss of accuracy on every interpolated
query was the defect.

**D-61 `coreStep` gains `Compensated`, so the control for the compensation
claim is a real control.** The test built its naive accumulator by flushing the
correction every hundred steps, which leaves the correction working inside
each chunk: it kept ninety-nine hundredths of what it was controlling for and
measured an advantage of 6.5, where the mirror against a sum that never
compensates measures 394. The option exists only for that measurement and is
never what a run wants.

**D-63 A rectification is not a breakpoint, because the table can be rebuilt
in closed form.** P-24 asks for rectification to be reported to the driver as a
breakpoint requiring `coreReseed("restart")`. A restart is a one-sided startup:
about ten times the stencil size in force evaluations, 86 at order 8, and it
advances the node by `M - 1`. On the acceptance arc that is 58 restarts a day,
which costs more than the whole Cowell run Encke is meant to beat - the
specification's own selling point, "same force-eval count", is destroyed by the
mechanism the same specification prescribes.

It does not have to be. The discontinuity a rectification introduces is in a
variable whose transformation is ANALYTIC and completely known, so the
difference table transforms with it:

    A_new(t_j) = A_old(t_j) + a_refOld(t_j) - a_refNew(t_j)

and the two summed accumulators are re-seeded from the exact startup relations
at the top node, where the new deviation is exactly zero:

    S = -a(top).A_new,   s = -b(top).A_new,   sHalf = s - A_new(top)/2

The node does not move, no force model is called, and the TOTAL trajectory is
continuous across it. Measured on the mirror over a day at order 4 with
h = 120 s: 1482 force evaluations with 58 rectifications and 1482 with none,
equal rather than close, and the two arcs 2.03 m apart against a truncation
error of 257 m. A rectification in the last stencil-width of an arc is
therefore not a special case either, which a restart would have made one.

**D-64 The Encke gain is regime-dependent, and the acceptance criterion names
its operating point.** P-24 asks for "at least 10x smaller than Cowell at the
same h on a 1-day LEO arc". Measured on the mirror against a converged order-12
run, on exactly that arc with `referenceJ2`:

| order | h = 90 s | h = 120 s | h = 150 s |
|---|---|---|---|
| 4 | 3.9 | **18.5** | 6.8 |
| 5 | 0.39 | 0.88 | 0.66 |
| 6 | 0.93 | 33.9 | 2.6 |
| 7 | 0.09 | 0.20 | 0.14 |
| 8 | 0.29 | 4.7 | 6.1 |

So the criterion is MET - at order 4 with h = 120 s, by a factor of 18.5, in
the same 1482 force evaluations - and it is not met at order 7 on a short step,
where Encke is three to ten times WORSE. The reason is structural and is
written into `modelEncke`'s help rather than left to be rediscovered: the
answer returned is `r_ref + d`, so the analytic conic's own evaluation error
enters the total at full magnitude. The mirror puts that error at 5.2e-9 m over
600 s and 3.2e-6 m over a day, and a Gauss-Jackson run at order 8 with
h = 60 s is already below it. Encke cannot be more accurate than the reference
it is measured from; at high order on a short step it is the reference that
binds.

`tEncke.tGainOnTheAcceptanceArc` therefore asserts the gain AT A NAMED
OPERATING POINT, order 4 with h = 120 s over a day, with a bound of 2 against a
mirror-measured 18.5 - the margin is for the kernel's compensated summation,
which the mirror does not have. Loosening the bound to 2 is not a weakened
gate: a gain of 2 still says the deviation is the small variable, and below it
something is wrong with the decomposition rather than with the regime.

**D-65 The conic's epoch is arc-relative, and `restart` carries it with a
shift.** `Grid.fromSpan` re-bases every run onto `epoch + tspan(1)`, so the `t`
the kernel hands to `accel` is seconds from the START OF THIS ARC and not from
`opts.Epoch`. An `EnckeSource` epoch stored during one arc therefore means
something else in the next, and a conic carried across a restart unshifted is
wrong by the length of the first arc. `Solution.restart` shifts it by
`obj.T(end)` and takes only the conic - not the stored source whole, which
would resume the arc against a snapshot's dead budget and report zero force
evaluations for it.

The same section carries the other half of an exact restart: the FINAL
DEVIATION now travels in `Sums`. Recovering it from the reported total costs
four digits of it, because `(d + r_ref) - r_ref` is not `d` when the total is
7e6 m and the deviation is a few hundred - and "restart reproduces one long run
bit for bit" is the strongest statement the stored sums support. Refusing a
restart that crosses formulations (`gjToolbox:encke:resume`) belongs to the
same decision: sums in deviation coordinates resumed as a trajectory would be
wrong by an orbit radius, silently.

**D-66 The Encke startup is given a roundoff floor, and it is a statement about
the arithmetic rather than a loosened tolerance.** The startup's test is
`max|a_new - a_old| <= Tol * max(|a|, Floor)`. For an Encke run `|a|` is the
PERTURBATION, 1.5e-2 m/s^2 for J2 at LEO, while the arithmetic that produced it
passed through terms of size `mu/|r|^2 = 8.4`. The residual is therefore either
at a floating-point fixed point, where it is essentially zero, or one ulp away
from one, where it is `eps*8.4 = 1.9e-15` - forty times the zero-floor
tolerance of 4.3e-17. There is nothing in between. An arc whose iteration lands
in a two-cycle rather than on a fixed point would exhaust its twelve passes and
die in the startup blaming the step size. Measured: the floor removes exactly
one startup iteration and leaves the one-day error at orders 4 and 8 unchanged
to five figures, 13.92 m and 0.01023 m either way. `coreReseed` gained a
`Floor` pass-through for the same reason, defaulting to 0 so nothing else
changes.

**D-67 SCOPE FREEZE for the L7 round, 2026-09-11.** Two deliverables, decided
before any code: L7 in full (`invariants`, `frames`, `compare`, with their three
test classes), and a MEASURED answer to "would a C/C++ port be faster", taken as
far as a C PROTOTYPE rather than a shipped MEX layer. The interface question is
already settled and needs no work: decision Q1 supports a MEX entry point taking
n-by-m natively, `gjToolbox.Dynamics` resolves `Binding = "mex"` once at
construction into a bound caller, and `DynamicsSource` carries `MexEntry`. A port
slots in behind the frozen interface with no caller change; that is a property
the toolbox already has, not something this round has to build.

**D-68 The MEX decision number did not exist, and that is why no one could
decide.** §5 has asked since the beginning for "interpreter overhead per step
with a zero-cost force model ... the number that decides whether a MEX kernel is
worth writing", target under 10 microseconds for n = 6, m = 1. Nothing measured
it. A perf harness now does, and it measures the RATIO that actually decides the
question rather than an absolute: per-step wall time with a zero-cost model
against per-step wall time with a realistic one, on ONE machine. The fraction
that is interpreter overhead is the MOST a MEX port can ever remove, and the
crossover force-model cost below which a port stops paying falls straight out of
it. A C prototype then says how much of that ceiling is actually attainable.

**D-69 `perf` may now be read from CI, because the MATLAB tier stopped being a
different machine every run.** §12.3 withdrew perf budgets on the grounds that "a
hosted runner is a different machine every run". That reason is STALE: the MATLAB
job runs on a self-hosted Windows runner, R2026a Update 5, which is a known and
stable machine. Timings are therefore read from the CI job log this round. Perf
is still NOT a blocking gate - a busy desktop would turn the build red for
reasons that are not the code - so the default tag set is unchanged and the
numbers are reported rather than asserted.

**D-70 `invariants` cannot auto-select its built-ins, because a reference source
does not say what it is.** §5 P-27 asks for built-ins "auto-selected when the
dynamics is a known model". It is not implementable as written:
`gjToolbox.referenceTwoBody(mu)` returns a `FunctionHandleSource` whose accel is
`@(t, R, V) iAccel(mu, R)`, so mu lives in a closure and nothing downstream -
not `Solution`, not `Dynamics` - can read it back. Making the sources declare
themselves would be surgery on the L3 interface in an L7 round.

So `Mu` is a name-value defaulting to EMPTY, not to Earth. Omitting it uses
3.986004418e14 AND warns once, `gjToolbox:invariants:assumedMu`, naming the
assumption. That is design rule R5: the default is empty so that omission is
distinguishable from choice, and the warning fires only on omission. A diagnostic
that silently assumed the wrong central body would report a drift that is the
assumption rather than the integration.

**D-71 Graphics are unexercised in this repository, and `plot(cmp)` does not
change that in the gate.** No file under `toolbox/` or `examples/` has ever
called `plot`, `figure` or `axes`, so no run has ever proved the graphics stack
works under `run-matlab-command -batch`. P-29 asks for `plot(cmp)` and it is
implemented - but what the GATE tests is `series()`, the data the plot draws,
because the gate forbids incompletes and an assumption-based skip produces one.
Rendering is therefore covered by the example, not by an assertion. The gap is
stated here rather than hidden behind a test that would fail for reasons that are
not the code.

**D-72 The along-track exponent band is measured, not quoted.** P-29 asks the
test to assert "2.0 +- 0.2". Measured on the Python mirror, a Gauss-Jackson arc
against the exact Kepler solution gives 1.873 at order 4 with h = 240 s, 1.702
at h = 120, 2.293 at order 6 and 2.356 at order 8 - straddling 2 but wider than
the band. `tGjCompare` therefore asserts [1.6, 2.4] at a NAMED operating point
and prints the value. That still separates the quadratic signature from the
linear one, which is the only thing the diagnostic has to do: a linear
along-track growth fits near 1.0 and is nowhere near the band.

**D-73 THE C PROTOTYPE, AND WHAT IT MEASURED.** `csrc/` holds a plain-C99 port
of the doubly-summed step - no `mex.h`, no MATLAB dependency, builds with a bare
compiler under `-Wall -Wextra -Werror`. It is a PROTOTYPE and nothing in the
toolbox calls it.

CORRECT FIRST. Against the Python mirror over 200 steps from the same startup
state it agrees to **10.2 ulp** (2.26e-15 relative) with **identical force-
evaluation counts**, 400 for 200 PECE steps. It cannot agree to the last bit and
is not asked to: the mirror contracts the window with `math.fsum`, which is
exactly rounded, the C uses a Neumaier-compensated loop and MATLAB uses a matrix
product. Three summation orders, three answers; tuning one to match another
would destroy the independence that makes the comparison evidence.

THEN FAST. Measured on this container, median of 7 repeats of 500 000 steps:

| case | ns/step |
|---|---|
| zero force model, n = 3, m = 1, order 8 | **415** |
| zero force model, n = 6, m = 1, order 8 | 698 |
| zero force model, n = 3, m = 13, order 8 | 3899 |
| zero force model, n = 3, m = 1, order 12 | 529 |
| J2, n = 3, m = 1, order 8 | 408 |

J2 COSTS NOTHING NEXT TO THE KERNEL - 408 against 415 ns is inside the noise -
which is the first real finding: at this end of the range the stepper, not the
physics, is the cost. The crossover says where that stops being true:

| synthetic force model | ns/step | kernel's share |
|---|---|---|
| 0 harmonic terms | 409 | 99.8% |
| 10 terms | 1264 | 32.3% |
| 100 terms | 7811 | 5.2% |
| 1000 terms | 69 668 | 0.6% |

**D-74 WOULD A C/C++ PORT BE FASTER? The arithmetic says yes and the
architecture says it does not matter, for two reasons that are worth separating.**

FIRST, THE CEILING. A port removes interpreter overhead and nothing else. The
MATLAB half of that ratio is measured by the new `tStep` perf tests and is OWED
until a `Full` run reports it; the C half is 0.42 microseconds per step for
n = 3, m = 1 at order 8. If MATLAB meets its own target of under 10 microseconds
per step, the kernel alone is roughly a factor of twenty - and against a
GRACE-class force model at 100 microseconds an evaluation, two evaluations a
step, that factor applies to about 5 per cent of the run.

SECOND, AND THIS IS THE ONE THAT DECIDES IT. A MEX stepping kernel driving a
MATLAB force-model HANDLE must call back through `mexCallMATLAB` once per
evaluation, and that round trip costs MORE than the interpreter overhead the
port just saved. A native stepper therefore pays only when the force model is
ALSO native - which is precisely what the `MexEntry` of decision Q1 exists for
and why Q1 was right to put it in the interface rather than in the kernel. The
port is a force-model-toolbox decision wearing an integrator costume: it is
worth writing when, and only when, the other side of
`gjToolbox.DynamicsSource` can hand over a C entry point.

SO THE RECOMMENDATION IS: do not ship a MEX kernel for its own sake. The
prototype stays in `csrc/` as the measurement that says why, and as the core a
later round would wrap if the force-model toolbox ever offers a native entry
point. Nothing about the interface has to change when it does - that is the
whole point of Q1, and it is already true.

**D-75 L7 IS GREEN, 2026-09-11: 657 / 657 passed, 0 failed, 0 incomplete,
`gate : GREEN`.** Run 34637504871 on commit `7d93e75`, both jobs. Twenty-nine
of twenty-nine classes loaded, the manifest verified over 185 files, the static
checks clean, the failure digest empty and the warning inventory empty. The
count was predicted at **657 = 626 + 31** in writing before the first run and
came back 657. Tier: CI only.

Four defects, all in this round's own code, none of them a flake:
  1. `iDrift` fell over on the case it exists for. With ONE column whose first
     sample is zero, `relative` is the logical scalar false: `drift(:, false)`
     is N-by-0 while `c0(false)` is 0-by-0, and dividing them raises
     `MATLAB:sizeDimensionsMustMatch` rather than doing nothing.
  2. `compare` assumed `Solution.eval` returns 3-by-K. It returns K-by-n and
     says so in its own help.
  3. The ragged-user-function fixture varied its width with `numel(t)`, which
     under `Vectorized = false` is always 1 - so it returned the same width
     every call and asserted nothing.
  4. `tNonOverlappingArcsAreRefused` could not fail, and why is the finding.

**D-76 EVERY SOLUTION'S T STARTS AT ZERO, and `compare` had to be taught it.**
`Grid.fromSpan` re-bases each run onto its own `tspan(1)`, so an arc over
[0 1800] and an arc over [3600 5400] BOTH report T = 0 .. 1800. Nothing in T
distinguishes them; the span check in `compare` can never fire between two real
solutions; and the function would have differenced two different hours of the
orbit and reported the result as an integration error. The epoch is the only
thing left that can tell them apart, so `compare` refuses when both arcs carry
one and they differ (`gjToolbox:compare:epoch`), and the span check is
documented as the invariant it is rather than as something a caller can reach.

THIS IS THE SAME ROOT CAUSE AS D-65, surfacing in a second place. It is a
general property of the time convention rather than a quirk of either
component, and the next thing that compares or joins two arcs will meet it too.

**ERRATUM, recorded because the record is the thing that must be right.** The
commit message for `7d93e75` states the red run was "631 of 657 with 26
failures". That number was never read from any log: it was inferred by counting
entries in the failure digest and should not have been written as an
observation. What was actually observed is fourteen distinct failures, nine in
`tGjCompare` and five in `tInvariants`. The grand total of that red run is not
known and does not matter; the green run's 657 / 657 above is read from the
verdict block and is what stands.

---

## 5a.3d DECISIONS TAKEN WHILE OPENING THE `perf` TAG AND BUILDING THE
## WORK-PRECISION STUDY, D-77 to D-81 *(2026-09-11)*

**D-77 THE `perf` NUMBERS EXISTED AND NOBODY COULD READ THEM, and a
workflow-only change fixed it.** Six test classes measure timings under the
`perf` tag; the tag is outside the default set on purpose, so until now the
only way to see a number was to have MATLAB on the machine — the one tier this
project cannot assume. `.github/workflows/ci.yml` gained a second opt-in
`workflow_dispatch` input, `full`. When set, the gate step runs
`run_gjToolbox(..., "Full", true)` and the whole of `tests/last_run.txt` is
printed into the job log afterwards.

Two details that are the decision rather than the implementation:

* **The flag is decided once**, in a job-level `GJT_FULL`, and both consumers
  compare against it. Deciding it separately in two places is how a run
  executes one tag set while the step that reports it assumes another (R1).
  The gate step prints the RAW environment value before interpreting it,
  because an empty string — the environment never arriving — reads exactly
  like `"false"` once it has become a logical.
* **The whole log is printed, not a digest of it.** The existing digest is
  shaped for a red run: verdict lines and failure tables. The `perf`
  measurements are console text that `run_gjToolbox` captures with `evalc`,
  and they match none of those patterns — so a filter narrow enough to be a
  digest would silently drop whichever line was added last. Same bytes as the
  artefact, on a path that needs no artefact host.

`pull_request` and `push` runs are bit-for-bit what they were. PR #16, merged
separately from everything else, because a round that alters the loop and
something else has no unmoved reference (`WORKFLOW_GUIDE` Part 6b).

**D-78 THE MEX QUESTION IS ANSWERED WITH BOTH HALVES MEASURED.** D-73 measured
the C kernel at **415 ns/step** and D-74 recorded the MATLAB half as owed.
Run 34640098920, the first `Full` dispatch, on the self-hosted Windows runner,
MATLAB R2026a:

| what | µs/step | kernel's share |
|---|---:|---:|
| zero-cost force model, n = 3 | 35.23 | — |
| zero-cost force model, n = 6 | 33.67 | — |
| bare kernel (second measurement, n = 3) | 32.25 | 95.5 % |
| two-body force model | 31.47 | 97.9 % |
| synthetic 100 µs force model | 203.47 | 15.1 % |

**So the MATLAB stepper costs about 32 µs where the C one costs 0.415 µs: a
factor of roughly 78 on the kernel alone.** And that factor is not the answer
to the question anybody actually asks, which is what a port would buy on a
REAL arc: at a 100 µs force model the kernel is already only 15 % of a step,
so a perfect native kernel caps the whole-step gain at **1.18×**. A GRACE-class
spherical-harmonic field costs far more than 100 µs. Together with D-74's
architectural finding — a MEX stepper driving a MATLAB force-model handle pays
`mexCallMATLAB` per evaluation, which costs more than the overhead it saved —
the conclusion stands and is now measured on both sides: **a port pays only
when the force model is native too**, which is what the `MexEntry` of decision
Q1 exists for, and the interface needs no change when it happens.

Three other numbers came out of the same run and are recorded because nothing
had ever measured them: `Budget.count` 0.186 µs/call, `mustBeStateVector`
0.036 µs/call, `invariants` over 1e6 nodes 0.049 s, `Rat.mtimes` 27.075 µs/call.

**D-79 THE FIRST RUN OF A TAG IS A FIRST RUN, and this one found three
defects.** The `perf` tag had never executed anywhere. Opening it turned up:

1. **`tStep.costlyModel` leaked `gjToolbox:dynamics:fdGradient`.** It declared
   no analytic gradient, so the source fell back to central differences and
   warned once. The warning baseline is empty, so that single leak alone is
   `gate : NOT GREEN` — a red run whose failure digest would otherwise have
   explained nothing. It is the same defect class as the zero-perturbation
   fixture in D-66, and it was invisible for exactly as long as the tag was.
   Fixed by declaring the exact point-mass Jacobian, which is this model's own
   (its harmonic sum is multiplied by zero).
2. **`tCoeffTables/tCachedCallIsCheap` asserted an absolute 1 µs and measured
   10.462 µs.** Not a flake: a namespace-qualified call through an `arguments`
   block costs about that on this machine whatever the cache does.
3. **`tCoeffTables/tFirstCallIsUnderAMillisecond` asserted 1 ms and measured
   1.880 ms.**

**(2) AND (3) ARE NOT TOLERANCES TO WIDEN.** Rule R6 calls that a finding
rather than a fix, and `VALIDATION_GUIDE` Part 4 had already withdrawn absolute
wall-clock budgets — a budget is a ratio against a baseline on the same
machine. So the INSTRUMENT changed and the number did not:

* `tTheCacheIsWorthHaving` now times the uncached and the cached call inside
  one test on one machine and asserts the RATIO exceeds 20. Measured: 1.880 ms
  against 10.5 µs, about 180×.
* `tTheFirstCallReadsRatherThanDerives` asks the question that has a
  machine-independent answer — does the first call READ a stored table or
  DERIVE one? Deriving order 13 from exact rationals is thousands of `Rat`
  operations at 27 µs each, tens of seconds. The 50 ms ceiling sits three
  orders of magnitude from a derivation and one and a half from the measured
  read.

**And the premise under the old budget was false.** It argued 1 µs was
affordable because "the stepper reaches for the tables every step". It does
not: `propagate` fetches them once, at line 149, and every kernel takes `C` as
an argument. The cost is per RUN. A budget defended by a false premise is worse
than no budget, because it reads like evidence.

**D-80 `gjToolbox.workPrecision`: WORK IS FORCE EVALUATIONS, AND NOTHING IS
EXTRAPOLATED.** The work-precision study of component L9.5 is built; the rest
of L9 waits on L8. Four decisions inside it:

* **Force evaluations, not seconds.** For a GRACE-class arc the force model is
  three to five orders of magnitude more expensive than the integrator's own
  arithmetic, so the evaluation count IS the run time to within a constant
  nobody has to measure — and it is deterministic, which is what lets it be
  asserted in a test rather than watched. Wall clock is recorded beside it and
  compared against nothing.
* **One counter for both sides.** Gauss-Jackson reports through
  `Solution.Diagnostics.ForceEvals`; the MATLAB ODE solvers are driven through
  a `gjToolbox.Dynamics` carrying a `gjToolbox.Budget`. Both count the same
  event — one call to the acceleration model for one state. A comparison whose
  two halves are counted by different code is a comparison of the counters.
* **A target the sweep never straddles has no number, and the two ways of not
  straddling it are different answers.** `met-at-coarsest` says widen the sweep
  downward; `not-reached` says widen it upward. Collapsing them into one NaN
  throws away the only actionable part. Nothing extrapolates: every
  work-precision curve bends where roundoff takes over from truncation, and an
  extrapolation across that bend is confidently wrong.
* **A method this function has never heard of is HANDED IN, never guessed at
  from a string.** `Custom` takes a name, a control sweep and a runner.
  `Methods = "rkn1210"` raises `gjToolbox:workPrecision:unknownMethod` and the
  message points at `Custom`. This is the seam L8's integrators arrive
  through, and it is deliberately not a name-to-function lookup (R3).

**D-81 1e-9 m IS BELOW WHAT A ONE-DAY DOUBLE-PRECISION LEO ARC CAN DO, for
every integrator, and the study says so rather than hiding it.** Component L9.5
asks for the work needed to reach 1e-3, 1e-6 and 1e-9 m of final position
error. Measured on the Python mirror of the kernel against the exact Kepler
solution, the best achievable final-position error on this problem is
**3.5e-07 m over one day and 2.5e-08 m over two hours** — reached at order 8
by h = 30 s and not improved by any finer step or higher order. That is
accumulated double-precision roundoff on a 7e6 m orbit (√N·eps·|r| ≈ 1.2e-7 m
at N = 5760), not truncation, and it is a fact about arithmetic rather than
about any method. The default `Targets` keep 1e-9 and every series reports
`not-reached` against it; the report explains why. A study that quietly dropped
the target would have hidden the most useful thing it knows.

The same measurement fixed the default step sweep. `[120 60 30 15]` would have
put order 12's coarsest point at 7e-6 m — already past the 1e-3 target — so the
study would have reported `met-at-coarsest` and measured nothing about it. The
default is `[240 120 60 30]`, where every series straddles 1e-3.

Measured curves, from the mirror, one day, final position error in metres:

| order | h = 240 | h = 120 | h = 60 | h = 30 | h = 15 |
|---|---:|---:|---:|---:|---:|
| 4 | 2.89e+04 | 2.48e+02 | 2.21e+00 | 2.14e-02 | 2.32e-04 |
| 8 | 4.76e+01 | 3.55e-02 | 1.91e-05 | 5.72e-07 | 3.47e-07 |
| 10 | 1.47e+00 | 4.52e-04 | 3.67e-07 | 3.21e-07 | 3.48e-07 |
| 12 | 1.24e-02 | 6.59e-06 | 5.36e-07 | 1.83e-07 | 2.77e-07 |

Order 4 is the only one of these that never reaches the floor in range, which
is why it and not order 8 is what `tWorkPrecision` measures the order of
convergence on: successive ratios 82.0, 76.7, 71.8 against the 2^6 = 64 the
order predicts, high because the leading error term is not yet alone.

**D-82 A BROKEN CONTRACT IS A REFUSAL, NOT A ROW, and the guard that forgot it
defeated itself.** `iRunCustom` checks that a handed-in runner returned the
columns it promised, because a ROW returned where a column belonged is
subtracted from the truth column by implicit expansion and `norm` then reports
that matrix's 2-norm — a plausible number, in metres, that is not the error and
that nothing downstream can distinguish from one.

But the check sat inside `iRun`'s try/catch, which exists so that a step too
coarse for an order becomes a POINT on the study rather than stopping it. So
the guard filed its own violation as a failed configuration: the row read
"could not run", the sweep carried on asking the same broken runner for every
remaining control, and the study came back looking merely incomplete.

The two are different answers and must not share an exit. A configuration that
failed is a REPORT; a runner that does not meet its stated contract is a
REFUSAL (rule R4). `gjToolbox:workPrecision:customFields` is rethrown from the
catch and everything else is still collected into the row.

**It also made a documented identifier unreachable**, which is how it was
found: swallowed there, `customFields` could not fire for ANY input once the
study was running, and the contract test measuring that is what went red —
`verifyError` saw no exception at all. A documented error that cannot be raised
is not a documented error, and this is the second time in this project that a
single contract test has been the only instrument that could see a defect.

**D-83 THE `perf` TAG IS GREEN, AND THE INSTRUMENT CHANGE OF D-79 WAS
VINDICATED BY A NUMBER NOBODY EXPECTED.** Run 34643068646, a `Full` dispatch on
`e75fef1`: **690 / 690 passed, 0 failed, 0 incomplete, `gate : GREEN`,
84.31 s**, warning inventory **none**, manifest verified over 189 files, all 30
classes loaded. MATLAB R2026a Update 5 on the self-hosted Windows runner.
690 = 677 + the 13 `perf` points, which is exactly what
`scripts/count_tests.py` declared.

`gjToolbox:dynamics:fdGradient` is gone — the inventory is empty, so D-79's
first repair holds.

**And the second repair turned out to matter more than it looked.** The two
replacement instruments measured:

* `tTheCacheIsWorthHaving`: **5.403 ms uncached against 10.541 µs cached, 513×**
  (the bound is 20×).
* `tTheFirstCallReadsRatherThanDerives`: **0.181 ms** (the ceiling is 50 ms).

Read those two together. The SAME cold first call to `coeffTables(13)` measured
**1.880 ms** on the first dispatch, **5.403 ms** in the first test here, and
**0.181 ms** in the second test here — a factor of THIRTY between the largest
and the smallest, decided entirely by what ran before it and what the operating
system still had in its file cache. The old absolute 1 ms budget would have
passed or failed essentially at random on an unchanged tree. That is not a
tolerance that was slightly too tight; it is a quantity with no stable value to
budget against, and the ratio is the only form of the question that has an
answer. R6 says a tolerance is a claim about which error dominates — here the
dominant term was the filesystem.

**D-84 THE WORK-PRECISION RESULT, MEASURED.** From the same run, the default
study: one-day LEO two-body arc, a = 6878 km circular, exact Kepler truth.
**Force evaluations required to reach a stated final position error:**

| series | 1e-3 m | 1e-6 m | 1e-9 m |
|---|---:|---:|---|
| GJ-8 | 2089 | 4982 | not-reached |
| GJ-10 | 1472 | 2673 | not-reached |
| GJ-12 | **1087** | **2370** | not-reached |
| ode113 | 2651 | not-reached | not-reached |

**Gauss-Jackson at order 12 reaches a millimetre for 1087 evaluations against
ode113's 2651 — 2.4× cheaper — and reaches a micrometre, which ode113 does not
reach at all.** ode113's tightest setting in the sweep, RelTol 1e-12, lands at
9.13e-04 m for 2666 evaluations; tightening further runs into MATLAB's own
RelTol floor of 100·eps. This is the number L9.5 exists to produce, and it is
the first quantitative statement this project has been able to make about why a
fixed-step summed multistep method is the right choice for a GRACE-class arc.

The measured curve, final position error in metres:

| series | h = 240 | h = 120 | h = 60 | h = 30 |
|---|---:|---:|---:|---:|
| GJ-8 | 4.759e+01 | 3.546e-02 | 1.896e-05 | 4.120e-07 |
| GJ-10 | 1.472e+00 | 4.527e-04 | 2.959e-07 | 5.168e-07 |
| GJ-12 | 1.237e-02 | 6.952e-06 | 3.274e-07 | 1.070e-07 |

and the evaluation counts 825/1527/2958/5829, 871/1558/2976/5845,
899/1580/2994/5861.

**THE EVALUATION COUNTS AGREE WITH THE PYTHON MIRROR EXACTLY at h = 120, 60 and
30 — every order, every step, to the integer.** They differ only at the
coarsest step and only for two orders: 825 against the mirror's 834 at order 8,
871 against 860 at order 10, and an exact match at order 12. The difference is
the startup's fixed-point iteration taking a different number of passes where
it is closest to its convergence limit, and it goes in BOTH directions, which
is what rules out a systematic off-by-one. Recorded rather than chased: the
counts are deterministic within each language and agree wherever the startup is
comfortable.

**A WARNING ABOUT THE SLOPE COLUMN, because it ranks the orders backwards.**
Measured: GJ-8 −9.66, GJ-10 −8.06, GJ-12 −5.97, ode113 −16.17 (3 points). A
reader who takes the steepest slope as the best method gets the answer exactly
wrong. The slopes flatten with increasing order because the higher orders spend
more of this sweep sitting on the roundoff floor of D-81 — order 12 is already
within a factor of 3 of the floor at h = 120 — so their fitted efficiency
exponent is measuring arithmetic, not the method. **The Targets table is the one
to read; the slope is a property of the sweep as much as of the integrator.**
The function's own help says a slope near zero means the floor was reached
inside the sweep, and this is that sentence in numbers.

**D-85 THE ORDINATE COEFFICIENTS, AND THE SHORTCUT THAT DID NOT WORK.** L8.2
`altStormerCowell` needs the NON-summed recursion on this stencil. The
component prompt says to "share gjToolbox.coeffTables and do not duplicate
them - the whole point is that only the STEPPING RECURSION differs", which
reads as though the shipped rows suffice. They do not, and finding out why is
the useful part.

**The algebraic shortcut, and its falsification.** Differencing the summed
corrector against node n and eliminating the running sums gives an exact
rearrangement that needs no new coefficients at all:

    base_v = v_n + h (a_n/2 - b_c . W_n)        ( = h * sHalf_(n+1) )
    base_r = r_n + h * base_v - h^2 a_c . W_n   ( = h^2 * S_(n+1)   )

The mirror refused it. Agreement held for ONE step (2.3e-10 m) and broke at
the second (5.1e-06 m). The cause is PECE: the corrector is evaluated against
a window ending in the PREDICTED-state acceleration, and the window is then
refreshed with the CORRECTED-state one, so the invariant the rearrangement
rests on - `v_n = h (s_n + b_c . W_n)` against the STORED window - is false by
6.1e-08 m/s and 7.9e-07 m per step. Measured, not reasoned: the identity is
exact in the mathematics and wrong in the implementation, and only running it
says so.

**So the rows are derived and shipped.** Four per order, in `coeffData`:

| row | what | interval and basis |
|---|---|---|
| `bOrdPredict` | velocity, explicit | int over [top, top+1], basis ends at top |
| `aOrdPredict` | position, explicit | double int, same |
| `bOrdCorrect` | velocity, implicit | basis ends at top+1; translation invariance makes this the same quadrature over [top-1, top] |
| `aOrdCorrect` | position, implicit | double int, same |

The position rows use Cauchy's repeated-integral identity,
`int_lo^hi int_lo^tau f = int_lo^hi (hi - u) f(u) du`, so one quadrature does
the work of two and stays an exact rational. Nesting two would have been a
second place to be wrong.

**Three independent confirmations, none of them internal.**

1. **Published oracles.** The velocity rows ARE the classical Adams-Bashforth
   and Adams-Moulton coefficients. At order 4, `bOrdPredict` reversed is
   `1901/720, -1387/360, 109/30, -637/360, 251/720` and `bOrdCorrect` reversed
   is `251/720, 323/360, -11/30, 53/360, -19/720`. Both generators check
   against the published tables and refuse to write on a mismatch.
2. **Exactness on every monomial the stencil can represent**, for all four
   rows at all thirteen orders, against the integral in closed form rather
   than against another row - so a mistake shared with the derivation cannot
   hide.
3. **The measured penalty reproduces v1.8's.** The component prompt quotes
   "~930x worse position error and ~1000x worse energy on a 5-day, 74-orbit
   Kepler arc at h = 60 s, order 8", numbers that came from v1.8. Built on
   these rows and run in the mirror: **980x position** (4.612e-01 m against
   4.705e-04 m) and **1112x energy** (1.870e-10 against 1.682e-13 relative).
   Agreement to within 5 and 11 per cent, from a derivation that never saw
   v1.8. These are v1.8's coefficients.

**The bit budget was checked before anything was written**, because §11.3
records that it is tighter than the prompt assumed. The new rows reach 55 bits
at order 14 against the 59 the existing rows already reach and the 63 a signed
int64 holds. They fit, and they do not raise the file's own ceiling - the
reported peak widths, 16/28/48/59 at orders 4/8/12/14, are unchanged.

**AND THE FIRST RUN FOUND A DEFECT IN THE CHECK, not in the coefficients.**
The MATLAB `iValidate` ran the new exactness check at every order and
overflowed: `78787040617557 * 124416 needs more than 63 bits`, from
`gjToolbox.Rat`, which refuses to fall back to double and is right to.

**The project had already measured this exact ceiling and written it down.**
`tCoeffGenerate`'s own parameter comment says evaluating a row against `k^d`
"forms intermediates reaching 59 bits at order 10 and 87 at order 14 … so the
exhaustive exactness check simply cannot run here above order 10". That is a
property of the stencil, not of which row, and the new check hits it in the
same place: measured at 53 bits at order 10 and 66 at order 11. The check is
now guarded at order 10, with the same division of labour the summed rows
already use - `coeff_reference.py` runs the identical check in arbitrary
precision at EVERY order and refuses to write on failure, and the
byte-for-byte gate binds this generator to that file, so nothing above order
10 is unchecked. The fix changes no emitted byte.

The lesson is not about int64. It is that the constraint was already
discovered, already measured, and already recorded one file away, and the new
code was written without consulting it. **A repository that records its own
measured limits only pays for that if they are read before the next thing is
built on the same ground.**

**One exclusion, deliberate and recorded rather than silent.** The ordinate
rows are NOT in `tCoeffVerify`'s `rowTable`, which drives the fault-injection
test that corrupts a row and asserts `gjToolbox.coeffVerify` notices. All
eight of that function's properties are statements about the summed
recursion, so a corrupted ordinate row would sail past it and the test would
fail for a true reason. Their guard is elsewhere and is complete: `iValidate`
checks exactness at every order and refuses to write, and the byte-for-byte
gate compares the shipped file against a freshly validated generation. **A
ninth `coeffVerify` property covering them is owed L1 work**, noted here
rather than smuggled into this round.

**D-86 THE SUMMED AND ORDINATE FORMS DO NOT AGREE TO ROUNDOFF, and L8.2's
first test must not say they do.** The component prompt asks for: "over a
SHORT arc (a few orbits) it agrees with the summed form to within the expected
roundoff difference - this validates the shared coefficients." Measured over
two orbits at h = 60 s, the difference is **3.95e+01 m at order 4, 3.16e-04 m
at order 8, 7.2e-08 m at order 12** - truncation, not roundoff, because the
two methods share an ORDER and not an error constant.

What is true, and what the test will assert instead, is that the difference
**converges at the method order**. Order 8, two orbits, |summed - ordinate|:

| h | 240 | 120 | 60 | 30 |
|---|---:|---:|---:|---:|
| difference, m | 5.330e+01 | 1.537e-01 | 3.160e-04 | 4.742e-07 |
| rate | - | 8.44 | 8.93 | 9.38 |

approaching the 10 that order 8 predicts. That validates the shared stencil
and the derivation without asserting a false equality. **This is the second
time a prompt's stated tolerance has been wrong in the same direction** - D-72
was the along-track exponent band - and the response is the same: measure
first, then write the band.

**D-87 THE FORMULATION TRAVELS WITH THE SOLUTION.** `gjToolbox.altStormerCowell`
returns the same `gjToolbox.Solution` type as `gjToolbox.propagate` - it has to,
or `gjToolbox.compare` could not read it and the whole comparison would need a
second set of tools. But the two store DIFFERENT THINGS in `.Sums`: the summed
kernel stores `sHalf`, `S` and the window; the ordinate form has no sums at all,
which is the entire content of the word "ordinate".

Without a marker, `Solution.restart` on an ordinate arc would hand that window
to a seeded startup, which would rebuild `sHalf` and `S` from it and continue
with the SUMMED recursion. The result is convergent, plausible, correct-looking,
and a continuation of a run nobody made. `Solution.append` has the same hole:
two arcs can meet smoothly in time and space and still be two integrators'
answers.

So `.Sums.Formulation` is `"summed"` or `"ordinate"`, `restart` refuses anything
but `"summed"`, `append` refuses a mismatched pair before it checks contiguity,
and `report()` reads its own header from the field rather than printing
"Gauss-Jackson solution" over an arc the Gauss-Jackson kernel did not produce
(R3). **A missing field reads as `"summed"`**, in one place, because a Solution
saved before the marker existed was produced by the only kernel there was.

**D-88 THE t^2 ALONG-TRACK GROWTH IS NOT THE DISCRIMINATOR, and the L8.2 prompt
says it is.** The component prompt asks for a test that the ordinate form's
along-track error "grows as t^2 with a fitted exponent of 2.0 +- 0.2", listed as
the executable form of the review's central finding. Measured on the mirror at
order 8, h = 60 s, against the exact Kepler solution at 0.5, 1, 2, 3, 4 and 5
days:

| T, days | 0.5 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| ordinate, m | 4.588e-03 | 1.842e-02 | 7.374e-02 | 1.660e-01 | 2.951e-01 | 4.612e-01 |
| summed, m | 4.746e-06 | 1.880e-05 | 7.512e-05 | 1.687e-04 | 2.999e-04 | 4.688e-04 |
| ratio | 967 | 980 | 982 | 984 | 984 | 984 |

Fitted exponents: **ordinate 2.002, summed 1.995.** Both. The exponent is
Kepler's along-track amplification of ANY per-step error - a property of the
orbit - and asserting it of one form only would read as a discriminator and
discriminate nothing. `tStormerCowell` therefore asserts it of BOTH and puts the
discrimination in the CONSTANT, where the measurement actually is: a factor of
about 980 in position and, at half a day, 5569 in relative energy (1.86e-11
against 3.34e-15).

**Third prompt band corrected by measurement** - D-72 was the along-track
exponent, D-86 the summed-versus-ordinate agreement, this one the exponent's
discriminating power. The rule holds: measure first, then write the band.

**D-89 `Parallel` AND `Verbose` WERE ACCEPTED AND READ BY NOTHING.** Both are
`gjToolbox.Options` fields that `Options` validated and no code ever looked at -
a live R4 violation in shipped code, and the quiet kind: a run budgeted for four
workers takes four times as long with nothing to point at. L8.5 closes both.

`gjToolbox.propagateBatch` reads them; `gjToolbox.propagate` now WARNS
(`gjToolbox:propagate:parallelIgnored`) that a single arc is sequential by
construction and cannot honour `Parallel`. The batch passes `Parallel = "off"`
to each member so that correct warning never becomes noise. Three further
decisions inside that one:

1. **The batch never starts a pool.** The caller owns its size, its profile and
   the seconds it costs to start. No pool plus `Parallel = "batch"` is a
   WARNING and a serial run, not a silent serial run and not an error.
2. **`gcp` is never called until `versionInfo` says the Parallel Computing
   Toolbox exists.** Calling it first is an error, not a `false`, and it would
   take down a serial batch that never wanted a pool. CI is exactly that
   machine.
3. **`Parallel` and `Verbose` are BATCH-LEVEL.** With a per-member options
   array they must agree across members: neither has a per-member meaning, and
   taking member 1's and ignoring the rest is the silent resolution the
   identifier refuses.

And `gjToolbox.Dynamics.withBudget` exists because `Budget` is a HANDLE.
`withPhase` deliberately shares it - one counter per run, many phase views.
A batch needs the opposite, and without it every member of a SERIAL batch would
report the running total of the members before it: correct under `parfor`, where
the workers are separate processes, and wrong only where it could be debugged.

**D-90 THE RE-BASED TIME CONVENTION SURFACED A THIRD TIME, and the first
MATLAB run of L8.2 is where.** `tStormerCowell.tRestartRefusesAnOrdinateSolution`
asserted that a continuation over `[3600 7200]` ends at `T = 7200`. It ends at
**3600**: `Grid.fromSpan` re-bases every run onto `epoch + tspan(1)`, so every
Solution's `T` starts at zero and a continuation reports seconds from the start
of ITS arc.

**This repository had already written that down twice** - D-65 for the Encke
conic's epoch and D-76 for `compare`, which says in as many words that it is "a
general property of the time convention rather than a quirk of either". The
assertion was written without consulting it. That is the same failure as the
int64 ceiling in D-85: *the constraint was already discovered, already measured
and already recorded one file away.* Two rounds running. The rule that follows
is narrow and mechanical: **before asserting anything about a `T`, an epoch or a
bit width, grep the decisions for it.**

**And it exposes a fourth surfacing, which is a real defect and is NOT fixed
here.** `Solution.append` tests contiguity with `other.T(1) - obj.T(end)`. For
the natural pairing - `first.append(first.restart(dyn, [3600 7200]))` - that is
`60 - 3600 = -3540` against a tolerance of about 3e-12, so it raises
`gjToolbox:solution:discontinuous`. **The two methods `restart` and `append` do
not compose**, and nothing tests that they do: `tGjPropagate`'s restart test
asserts only `R(end, :)` and never touches `T`.

The fix belongs to L6 with `append`, not to L8: the contiguity check has to
compare the two arcs' EPOCHS plus their offsets, exactly as `compare` was taught
to in D-76, and that is a change to a shipped method with its own tests to
write. Recorded as owed rather than smuggled into this round.

**D-91 L8.1 IS DEFERRED FOR A SOURCING REASON, NOT A TECHNICAL ONE, and the
build order is departed from deliberately.** `altRkn1210` needs the Dormand,
El-Mikkawy and Prince RKN12(10)17M coefficients, which are **not derivable**:
they are the numerical solution of a large order-condition system, published in
IMA J. Numer. Anal. (1987) 7, 423-430. Two routes exist and both were measured
before anything was written:

- the authors' own Fortran, `www.tampa.phys.ucl.ac.uk/rmat/test/rknint.f`, is
  **blocked by this environment's egress allowlist** - the proxy answers "Host
  not in allowlist", which is a policy refusal and not a dead server, and it
  was not routed around;
- `rodyo/FEX-RKN1210` carries the full tableau under **2-clause BSD**,
  (c) 2018 Rody Oldenhuis - permissive, and it would put a third-party
  copyright notice into a public repository.

Matthias chose to build L8.3 first rather than settle that now. Nothing is
blocked by the deferral: `coreStartup` guesses its stencil with a fixed-step
RK4 today and is green, so L4.2's "use `altRkn1210` for the guess" stays owed
rather than becoming urgent. **L8.1 is owed, with its two routes recorded, so
the next session does not have to rediscover them.**

**D-92 THE GAUSS-LEGENDRE TABLEAU IS NOT EXACTLY RATIONAL, and L8.3's prompt
assumes it is.** The component prompt says: "Nodes and weights are the
Gauss-Legendre points on [0,1]; GENERATE THEM EXACTLY in the P-05 generator
alongside the GJ tables, not at run time (design rule R2)."

The GJ tables are exact rationals because their stencil nodes are **integers**.
The Gauss-Legendre nodes are roots of the shifted Legendre polynomial
`P_s(2x - 1)` - algebraic IRRATIONALS. At s = 2 they are `(3 -+ sqrt(3))/6`.
`gjToolbox.Rat` carries an int64 numerator over an int64 denominator and
refuses to fall back to double; it cannot hold `sqrt(3)`, and it is right not
to.

So "exactly" must mean something else, and what it means is checkable:

1. **Derived offline in ARBITRARY precision** and stored as correctly rounded
   doubles. R2 is honoured in the part that matters - nothing is solved at run
   time - and the part that cannot be honoured is named rather than faked.
2. **No `Num`/`Den` pairs, because there are none.** `coeffVerify`'s
   rational-versus-double comparison has no analogue here, and inventing one
   would be a check that cannot fail.
3. **What replaces it is stronger than a stored rational would be**, because a
   stored rational only ever proves the CONVERSION. These identities prove the
   NUMBERS, and every target on the right-hand side is rational:

   | check | statement |
   |---|---|
   | quadrature exactness | `sum_i b_i c_i^k = 1/(k+1)`, k = 0 .. 2s-1 |
   | simplifying assumption C(s) | `sum_j A_ij c_j^(k-1) = c_i^k / k`, k = 1 .. s |
   | symmetry | `c_i + c_(s+1-i) = 1` and `b_i = b_(s+1-i)` |
   | published closed forms | s = 2 and s = 3, as EXTERNAL oracles |

**And the tableau gets its own file pair**, `gjToolbox.irkGenerate` ->
`gjToolbox.irkData`, read through a cached `gjToolbox.irkTables(stages)`. NOT
inside `coeffData`: that file is 5008 lines keyed by GJ ORDER, and a tableau
keyed by STAGES has no meaning in `coeffData(order)`. "Alongside the GJ tables"
is honoured as the same generator MECHANISM - the same generated-do-not-edit
header, the same byte-for-byte regeneration gate - and not as the same file.

**Scope frozen for this round, before implementation (rule S3).** L8.3 splits
in two, for the reason L8.2 split in two: the coefficients were a round of
their own there and they are here.

- **Round A, this round.** `tools/python/irk_reference.py` (the derivation and
  its four oracles, refusing to emit on any failure), the generated
  `gjToolbox.irkData`, the cached `gjToolbox.irkTables`, `tests/tIrkTables.m`,
  and the drift gate. **AMENDED MID-ROUND, see D-94: there is no
  `gjToolbox.irkGenerate` and there cannot be.**
- **Round B, next.** `gjToolbox.altIrkGauss` itself - simplified Newton on the
  analytic Jacobian `M = I - h (A kron [0 I; Gr Gv])` factorised once per step,
  collocation dense output, n-by-m with the linear variational columns solved
  in one Newton step, honest cost accounting - and `tests/tIrkGauss.m`.

**D-93 THREE OF THE FIVE TABLEAU CHECKS ARE TAUTOLOGIES OF THE CONSTRUCTION,
and measuring which is which is what makes the other two evidence.** D-92 lists
five families of check on the Gauss-Legendre tableau. They are not equal, and a
validator that presented them as equal would be exactly the "check that cannot
fail informatively" the discipline warns about.

The tableau is built as `b_i = int_0^1 L_i`, `A[i,j] = int_0^c_i L_j`. So the
realistic derivation failure is **a node in the wrong place with b and A derived
consistently from it** - a Newton iteration landing in the wrong basin. Measured
at s = 4 with one node moved by 1e-12 and everything downstream rebuilt from it:

| check | residual | verdict |
|---|---:|---|
| quadrature exactness, k = 0 .. s-1 | **exactly 0** | blind |
| quadrature exactness, k = s .. 2s-1 | 1.7e-14 .. 7.4e-14 | **CAUGHT** |
| simplifying assumption C(s) | **exactly 0** | blind - a tautology |
| row sums `A e = c`, `sum(b) = 1` | **exactly 0** | blind - same reason |
| node symmetry | 1.0e-12 | **CAUGHT** |

**Interpolatory quadrature is exact up to degree s-1 for ANY node set**, so those
conditions say nothing whatever about where the nodes are. C(s) and the row sums
hold identically because A *is* those integrals. What pins the nodes to the
Legendre roots is the **Gauss property - exactness at degrees s .. 2s-1** - and
nothing else in the algebra does.

So the load-bearing checks are exactness at high degree, symmetry, and the
published closed forms at s = 2 and 3. The other three are retained and
relabelled as confirmations of the construction, because they DO catch a
corrupted stored table (fault injection: perturbing `A[2,1]` by 1e-20 raises
four findings), which is the failure mode the emitted `irkData` has and the
derivation does not.

**Measured on the healthy tableau at s = 6:** worst quadrature residual
9.445e-59, worst C(s) residual exactly 0, node symmetry 1.369e-69, against a
validator band of 1e-48 set from the node precision rather than chosen. Every
check was fault-injected in the same round and every one fires, the
node-convergence guard included.

**D-94 THE IRK TABLEAU HAS ONE GENERATOR AND IT IS PYTHON, because MATLAB here
cannot derive it. The scope frozen at the start of this round said
`gjToolbox.irkGenerate`; that file cannot exist and the freeze is amended
rather than quietly dropped.**

Every other generated table in this toolbox has TWO generators bound
byte-for-byte: `gjToolbox.coeffGenerate` is the authority, `coeff_reference.py`
reproduces it, and `buildtool coeff` fails on any difference. That arrangement
is only available when both languages can do the arithmetic. Measured:

| | capacity | needed |
|---|---|---|
| `gjToolbox.Rat` | int64 over int64, ceiling 9223372036854775807 - **19 digits** | **60-digit** numerator and denominator, at every stage count from 2 to 8 |

A factor of 10^41 past capacity, and `Rat` refuses to fall back to double
rather than losing the exactness silently - which is the behaviour D-85 relied
on and is right here too. The Symbolic Toolbox would do it and **is not
available** (§ the dependency rules: no task may depend on it), so there is no
second implementation to write.

**What replaces the two-generator gate, and it is not weaker in the place that
matters.** The integrity of the emitted file is covered twice over:

1. `irk_reference.py --check` compares the committed `irkData.m` against a
   fresh derivation and fails on any difference - the same mechanism
   `coeff_reference.py --check` provides for `coeffData.m`, run from the
   mirror suite in the Python CI job which needs no MATLAB.
2. `tests/tIrkTables.m` re-checks the SHIPPED DOUBLES against the rational
   identities of D-92, in MATLAB, at run time on the values the kernel will
   actually multiply. A wrong digit in the file fails there whatever produced
   the file.

What is genuinely lost is the cross-language agreement on the DERIVATION, and
it is recorded as lost rather than papered over: nobody has re-derived these
nodes in a second language. The mitigation is that the derivation is checked
against four oracles of which two are external (the published closed forms at
s = 2 and 3) and one is the defining Gauss property (D-93), so the numbers rest
on more than one implementation's say-so even though only one implementation
exists.

**And `buildtool` gains no `irk` task**, because there is nothing MATLAB-side to
regenerate. Adding one that only re-read the committed file would be a gate
that cannot fail - the exact shape this project keeps finding and deleting.

**D-96 L8.3 ROUND B: THE SCOPE, AND THE TWO SPEC REQUIREMENTS IT DEFERS WITH
REASONS.** Frozen before implementation (rule S3).

**In scope.** `gjToolbox.altIrkGauss` - the s-stage Gauss-Legendre collocation
integrator, s = 2..8, fixed step, on the tableau round A shipped - plus
`tests/tIrkGauss.m`. Simplified Newton on the ANALYTIC Jacobian, with
`M = I - h (A kron [0 I; Gr Gv])` formed and factorised ONCE per step; the
collocation polynomial itself as the dense output, from the `interpB`/`interpA`
rows already in `irkData`; Newton non-convergence an ERROR with a documented
identifier, never an unconverged stage returned quietly (R4); the same
`gjToolbox.Solution` return type, so `gjToolbox.compare` reads it directly.

**Deferred, with the reason stated rather than the requirement dropped.**

1. **Variational columns.** The component prompt asks for n-by-m awareness with
   the linear variational columns solved in one Newton step against the same
   factorised `M` - "nearly free STM propagation", and it is a real advantage.
   It is also a second machine (the `modelVariational` wrapper, the plan's
   column map, a second solve path) on top of a first one, and L8.2 taught
   that a round carrying two machines is a round that reviews badly. Refused
   for now with a documented identifier, as `altStormerCowell` refuses it, and
   recorded as owed.
2. **Step control "from the embedded estimate".** There is no embedded
   estimate. Gauss-Legendre collocation is **not an embedded pair**: no
   lower-order formula shares its stages, which is precisely why RADAU5 uses
   Radau IIA - whose stiffly accurate structure admits one - rather than Gauss.
   The estimators that do exist for this family are step doubling and an
   s-versus-(s-1) stage comparison, and neither is free or "embedded". So the
   requirement as written cannot be met; fixed step is what ships, and a
   deliberate estimator is a later decision rather than a line item silently
   skipped.

**AND THE SYMPLECTICITY TEST IS RESTRUCTURED, because the prompt's version
needs machinery this round defers.** It asks that "for the two-body problem the
discrete flow satisfies `Phi' J Phi = J` to 1e-14". `Phi` to 1e-14 needs the
ANALYTIC state transition matrix - finite differences reach about 1e-8 - and
that is the variational support deferred above.

What replaces it is better, not weaker. **For the harmonic oscillator the
one-step map is LINEAR**, so its Jacobian IS the map: stepping `2n` unit
initial conditions assembles `Phi` EXACTLY, with no differencing and no
variational machinery. Symplecticity is a property of the map, and
`gjToolbox.referenceOscillator` is exactly solvable, so the test becomes sharper
rather than looser. The two-body version is recorded as owed alongside the
variational columns it needs.

**D-97 WHAT THE MIRROR MEASURED BEFORE MATLAB SAW ANY OF IT, and the three
prompt numbers it corrects.**

**1. Order of convergence is 2s, cleanly.** Oscillator, exact truth, fixed
interval, four halvings:

| s | order | fitted rates |
|---|---:|---|
| 2 | 4 | 3.98, 4.00, 4.00 |
| 3 | 6 | 5.99, 6.00, 6.00 |
| 4 | 8 | 7.99, 7.92, *(4.02)* |

The parenthesised rate is **floor-limited, not a defect**: the error had reached
2.78e-16 and there is nothing left to halve. The MATLAB test must stop before
that point rather than average it in.

**2. SYMPLECTICITY IS AT ROUNDOFF, two decades better than the prompt asks.**
The prompt wants `Phi' J Phi = J` to 1e-14. Measured with Phi assembled EXACTLY
by the linearity argument of D-96, over s = 2..8 and h = 0.1 and 0.5:
**2.7e-18 to 1.1e-16**, with `det(Phi) = 1` to the last bit or two. The band in
the test is set from that, not from the prompt.

**3. THE ENERGY CLAIM HOLDS, AND THE POSITION CLAIM MUST NOT BE OVERSOLD.**
Two-body, h = 60 s, relative energy error:

| arc | IRK s = 3 | GJ-8 |
|---|---:|---:|
| 0.5 d | 3.86e-15 | 3.34e-15 |
| 1 d | 3.60e-15 | 1.57e-14 |
| 2 d | 5.14e-15 | 5.40e-14 |
| 5 d | 1.03e-15 | 1.68e-13 |

**AND MY FIRST READING OF THAT TABLE WAS WRONG, which the test caught.** The
non-monotone values above are the PHASE of an oscillation, not a trend: sampled
at a quarter day the IRK error is 1.3e-16 and at half a day 3.9e-15, a factor of
30 between two points of the same bounded wobble. "No secular component at all"
is not what four samples can say.

Re-measured with the idiom this repository already uses for exactly this -
`tGjPropagate.tFiveDayEnergyDrift` fits a line through the energy error at every
node - over one day at h = 60 s:

| | max relative error | fitted slope | extrapolated to 30 d |
|---|---:|---:|---:|
| IRK s = 3 | 4.37e-15 | +4.40e-20 /s | 1.14e-13 |
| GJ-8 | 2.20e-14 | +4.37e-19 /s | 1.13e-12 |

**The symplectic method's secular slope is ten times smaller and its excursion
five times tighter.** It is not zero, and the test does not claim it is: an
oscillation of amplitude 4e-15 fitted over a non-integer number of periods
cannot distinguish a slope that small from the fit's own bias. The claim that
survives is the RATIO, asserted at 3x against a measured 9.9x. That is still the
independent confirmation L8.3 exists to provide - it is just the confirmation the
measurement supports rather than the one the prompt's wording invited.

**And in POSITION the same run is worse**: 5.59e-02 m against GJ-8's 4.69e-04 m
at five days. Symplecticity bounds the INVARIANT, not the phase error, and the
help says so rather than implying the method is better at everything.

**4. THE COST IS HIGHER THAN THE PROMPT'S ESTIMATE, and the reason is
load-bearing.** The prompt says "~s*k force evaluations per step with k = 2-4,
i.e. 12-24 for s = 6". Measured with k = 4: **11 at s = 2, 16 at s = 3, 31 at
s = 6**, against GJ PECE's 2 - so **15.5x at s = 6**, not 6-12x. The shape is
`1 + (k+1)s`: one evaluation for the initial guess, `k*s` inside Newton, and a
final sweep over the converged stages.

**The final sweep was measured rather than assumed, and it is kept.** One day
at h = 60:

| | own position error | without the sweep | verdict |
|---|---:|---:|---|
| s = 3 | 1.101e-02 m | 1.101e-02 m (differs by 3.1e-06) | the sweep is **waste** |
| s = 6 | **4.63e-07 m** | 2.13e-06 m | the sweep is **4.6x more accurate** |

At low order the sweep changes nothing that matters; at the orders this method
exists for, dropping it lets the leftover Newton correction dominate and the
method no longer delivers its own order. Kept uniformly - a stage-count-
dependent branch would make the answer depend on s in a way no caller could
predict.

**5. "AGREES WITH gjToolbox.propagate TO 1e-10" NEEDS s >= 4, and past that the
residual is GJ-8'S error, not a disagreement.** One day at h = 60, against the
summed GJ-8 kernel:

| s | 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| relative difference | 3.58e-05 | 1.60e-09 | **2.62e-12** | **2.67e-12** | **2.37e-12** |

The plateau at 2.6e-12 is GJ-8's own truncation error, 1.88e-05 m: beyond s = 4
the two stop converging toward each other and converge toward truth at
different rates. So the test asserts agreement for s >= 4 with a band set by
GJ-8's accuracy, and says which side the floor belongs to.

**D-98 L8.3 ROUND B AS BUILT: THE SIX DECISIONS THE MATLAB HALF FORCED, and
the one measurement that corrected me a second time.**

**1. THE STAGE COUNT IS AN ARGUMENT, NOT AN OPTION, AND `opts.Order` IS NOT
READ.** `gjToolbox.altIrkGauss(dyn, tspan, r0, v0, stages, opts)` - the stage
count fifth, the options sixth, which is one position later than
`gjToolbox.propagate` and `gjToolbox.altStormerCowell` put theirs.

The alternative was `stages = opts.Order / 2`, and it is wrong for the reason
D-92 already gave when it kept the two coefficient files apart: `coeffTables(8)`
is a stencil of nine equally spaced INTEGER nodes and `irkTables(4)` a tableau of
four irrational ones, and one key cannot index both families. Reading `Order`
would also have capped the integrator at `s = 7`, because `gjToolbox.orderRange`
stops at 14 and `2s` reaches 16 - so a tableau the toolbox ships and
`tIrkTables` sweeps would have had nothing able to run it.

Three consequences, each handled rather than left:
  - **The swapped call is refused by name.** An `gjToolbox.Options` in the fifth
    position raises `gjToolbox:altIrkGauss:arguments` with a sentence about the
    difference, not "Stages must be an integer in [2, 8]" about an object that is
    not a number.
  - **The unread options are PROVEN unread.** `Order`, `CorrectorIters`,
    `MaxCorrectorIters`, `SmoothnessMonitor` and `EstimateError` are not refused,
    because refusing them would stop one option set from serving both
    integrators - which is the whole point of a comparison harness. So the claim
    is mechanical instead: two runs differing only in those five fields are
    asserted BITWISE equal. A warning would have been noise on every default
    call and weaker evidence.
  - **The reported order is measured.** `sol.Coefficients.Order` is `2*stages`
    read from the tableau that ran, never `opts.Order`.

**2. ONE COUNTED EVALUATION PER NODE, SERVING THREE PURPOSES - and without it
the cost D-97 measured would have been wrong by one.** The Gauss nodes are
strictly interior, `0 < c_i < 1`, so `a(t_(n+1))` is not one of the stages;
guardrail 2 requires it in every solution; and the next step's initial guess
and its Jacobian are both taken at exactly that point. `accelAndGradient` is
called ONCE there and charged once, so the per-step cost stays the
`1 + (k+1)s` D-97 measured rather than becoming `2 + (k+1)s`. The mirror was
restructured to match before MATLAB was written, and its numbers came back
unchanged - which is what "the mirror first" is for.

The arc therefore costs `1 + N*(1 + (k+1)s)`, and `k` is RECOVERABLE from the
run rather than reported as a new diagnostics field:
`ForceEvals.byPhase.corrector` is exactly `N*(k+1)*s`. A new field would also
have been silently wrong under `Solution.append`, which starts from the first
arc's struct and overwrites only the fields it knows.

**WITH A FINITE-DIFFERENCED GRADIENT ADD 4n PER STEP**, because
`gjToolbox.Dynamics` bills the fallback's central differences - twelve more per
step for a three-vector, which nearly doubles the `s = 2` cost. The converged
answer is unaffected: the Jacobian enters only the iteration matrix, so unlike
the state transition matrix this method's accuracy does NOT inherit the
fallback's 1e-8. That is worth stating because it is the opposite of the rule
Q2 established everywhere else.

**3. THE NEWTON CAP IS A CONSTANT 12 AND NOT `opts.MaxCorrectorIters`, while
`opts.CorrectorTol` IS reused.** The tolerance is the same fact in the same
units - how hard to push an implicit solve - so R1 says share it. The CAP is
not: `MaxCorrectorIters` bounds a Picard corrector on a multistep formula and
this bounds simplified Newton on a stage system, and their counts are not
comparable. A caller who set `MaxCorrectorIters = 1` to make
`gjToolbox.propagate` run PECE would otherwise have got a Newton refusal that
had nothing to do with what they asked for.

**4. AN UNUSABLE ITERATION MATRIX IS A REFUSAL, `gjToolbox:altIrkGauss:iterationMatrix`,
AND IT DOCUMENTS A REAL HOLE.** `I - h (A kron J)` can be unusable two ways and
MATLAB's answer to either is a warning out of the solve followed by non-finite
stages - a plausible-looking trajectory solving nothing, which is precisely what
R4 forbids.
  - **Not finite**, which happens when the model's gradient is not. AND
    `gjToolbox.Dynamics` DOES NOT CHECK FOR THAT: `validateGradient` compares the
    gradient's VALUES against central differences, and `ValidateGradient = false`
    is what a caller with an expensive model sets. So the finiteness test comes
    first and before the factorisation, and the contract test injects exactly
    that case - a finite acceleration with an infinite Gr - because it is a hole
    and not a contrivance.
  - **Singular to working precision**, which is this stage count's stability
    boundary on this model and the most informative thing the run can say.
    Unreachable by construction on the fixtures here (it needs sixteen digits of
    coincidence between `h`, an eigenvalue of `A` and one of `J`), so it is
    documented and guarded but not fault-injected; the finiteness branch is what
    proves the guard is live.

**5. THE DENSE OUTPUT IS THE SECOND RETURN VALUE, AND IT IS TWO ORDERS SHORT OF
THE NODES.** `[sol, dense] = gjToolbox.altIrkGauss(...)`; asking for it makes the
run keep the `s` stage accelerations of every step, `n*s` doubles per step, and a
one-output call keeps none of it. It is the collocation polynomial itself, from
the `interpB` and `interpA` rows round A shipped, with the Lagrange basis
recovered by DIFFERENTIATING `interpB` rather than from a second table - one
authority for these coefficients and one rounding.

**Measured, against the exactly solvable oscillator, one step from exact data:**

| s | a | v | r |
|---|---:|---:|---:|
| 2 | 1.98 | 2.93 | 3.95 |
| 3 | 3.05 | 4.03 | 5.06 |
| 4 | 3.99 | 4.96 | 5.99 |

so `s`, `s+1`, `s+2` - NOT `2s`. Superconvergence is a property of the Gauss
NODES, not of the polynomial through them: `P` interpolates `s` stage
accelerations, so `a` is `O(h^s)` between them and its two integrals pick up one
order each.

**AND THE FIRST SWEEP READ ONE ORDER HIGH AT s = 3, WHICH IS THE FIXTURE AND NOT
THE METHOD.** Started at the cosine's crest the same measurement gives 2/3/4,
4/5/6, 4/5/6 - `s = 3` apparently gaining an order - because the leading
interpolation term carries `a^(s)` and every ODD derivative of a cosine vanishes
there. The sweep runs at phase 0.7 now, and the trap is recorded because it is
the second time in this component that a fixture's symmetry flattered a result
(the first was D-95's band).

**6. THE MIRROR'S ENERGY TEST WAS MEASURING HALF A DAY AND QUOTING D-97's ONE-DAY
NUMBERS.** 720 steps at h = 60 is 43200 s. The numbers in D-97 - slope 4.40e-20
against 4.37e-19, ratio 9.9 - are the 1440-step run; at 720 steps the same
comparison reads 7.88e-20 against 4.33e-19, a ratio of **5.5**. Both clear the
3x band, so nothing was ever asserted falsely, and the docstring was still
describing a run it was not making. Fixed to 1440.

**AND THE RATIO MOVING FROM 5.5 TO 9.9 WITH ARC LENGTH IS THE SAME CAVEAT SEEN
FROM THE OTHER SIDE.** A slope of 4e-20 fitted through an oscillation of
amplitude 4e-15 carries the fit's own bias; that is exactly why the assertion is
3x and not 9x. The MATLAB transcription also had to be corrected before it ran
once: my first `energyDrift` helper fitted a line through `abs(e - e0)`, and
fitting a rectified quantity measures the folding rather than the trend. The fit
is on the SIGNED relative error and the excursion on its magnitude, as the mirror
does it.

**AND `gjToolbox.Solution` LEARNED A THIRD FORMULATION, which is three small
changes and one of them was a live defect.** `Sums.Formulation` is
`"collocation"`; `restart` and `append` already refused anything but `"summed"`
generically and needed nothing. But `report` hard-coded a BINARY: its else branch
called every non-summed run a Stormer-Cowell solution, so a collocation arc would
have been reported as the ordinate harness's output - false, with no number
wrong. It is one `iHeaderFor` now, which names an unrecognised marker instead of
guessing at it. And `eval`, which interpolates any arc with the GAUSS-JACKSON
stencil on its node history, now refuses an order above `gjToolbox.orderRange`
before reaching `coeffTables` - because `s = 8` reports order 16 and the old path
would have complained about a bad order for a run whose order is perfectly good.

**TWO BANDS IN `tIrkGauss` ARE DELIBERATELY LOOSER THAN THE MIRROR'S
MEASUREMENT, AND SAY SO.** The mirror INVERTS the iteration matrix where the
MATLAB factorises it with `lu`, so the rounding sequence differs and a band
copied to the last digit would be a claim about numpy. The symplectic defect is
asserted at the 1e-14 the component prompt asked for against a measured 1.1e-16,
and the one-step roundoff at 1e-14 against a measured exact zero. **Tightening
them is owed to the first green MATLAB run**, which is the first measurement of
this arithmetic; widening either would be a finding (rule R6).

**D-99 THE `Full` TIER CAUGHT ONE BAND, AND THE FAILING NUMBER WAS THE WHOLE
DIAGNOSIS.** `tIrkGauss.tItCostsTheDocumentedMultipleOfTheSummedKernel` asserted
the force-evaluation ratio against the summed kernel is between 10 and 20, from
D-97's measured 15.5x at `s = 6`. It read **9.398989898989900** and failed.

**That number is exactly 1861 / 198, and 1861 is 1 + 60 * 31** - which is
`1 + N*(1 + (k+1)s)` with `N = 60`, `s = 6` and `k = 4`, the cost D-97 measured,
to the evaluation. **So the integrator was right and the band was wrong**, and it
was wrong for a nameable reason rather than by a hair: D-97's 15.5x is a
**PER-STEP** ratio, 31 against 2, and the test divided **ARC TOTALS**. The summed
kernel's arc total carries its startup - 78 evaluations on top of 120 of stepping
over these 60 steps - so 39% of overhead on an hour-long arc diluted 15.5 to 9.4.
Over five days the same overhead is under one per cent and the test would have
passed while measuring the wrong quantity, which is the worse outcome.

Fixed by comparing per STEPPING evaluation on both sides: the collocation side's
one arc-level node evaluation comes off the top, the summed side's startup phase
is excluded by reading `byPhase.predictor + byPhase.corrector`, and `gjPerStep`
is asserted EXACTLY 2 because PECE's two-per-step is structural - if that ever
moves, the ratio is measuring the wrong thing and not a regression. The ratio
band is 15.5 +- 3.5, which admits `k = 3` and `k = 5` because the Newton count is
a measurement and not a constant of the method.

**THE BAND WAS NOT WIDENED (rule R6).** 10-to-20 would have passed at 9.4 only by
becoming 9-to-20, and the quantity would still have been the wrong one. What
changed is WHICH NUMBER is compared, and the help's claim - per step - is now the
claim the test makes.

**AND IT IS THE SECOND TIME IN THIS COMPONENT that a band was transcribed from a
recorded claim without checking the claim's denominator.** D-95 was the first: a
tolerance set by analogy with its neighbours, below the roundoff of its own
operands. The pattern is the same and worth naming - a number copied out of a
decision is not yet a measurement of the thing the new test measures. Both were
caught by running, neither by reading.

**D-100 THE FIX FOR D-99 DID NOT COMPILE, AND THE LOAD GUARD IS WHY THAT WAS A
SENTENCE RATHER THAN A GREEN TOTAL.** The corrected perf assertion split a
`sprintf` format across two lines as two adjacent character literals with no
brackets around them. **MATLAB has no juxtaposition concatenation**, so that is a
syntax error, and a syntax error in a test file costs the whole CLASS:

    LOAD ERROR: MATLAB:m_missing_operator: tIrkGauss.m Line 687 Column 17
    NOTHING IN THIS FILE RAN. The totals EXCLUDE it, so a green total does
    not mean the class is green.

**That message is the gate condition "every discovered class loaded" earning its
place.** Without it the run would have reported a total that simply omitted
twenty-four tests, and every one of the round's claims would have rested on a
count nobody could tell was short. Fixed by bracketing the format, which is the
repository's own dominant idiom - `error('id', ['a ' ... 'b'], args)`.

**AND THE STATIC TIER CANNOT CATCH THIS CLASS OF DEFECT, which is now recorded
rather than assumed away.** `repo_checks.structural_lint` checks bracket balance,
block/`end` balance, line length, encoding and the provenance footer. It is not a
parser, no MATLAB-syntax parser is installed in the authoring container (no
`matlab`, no `octave`), and the Python mirror cannot parse MATLAB by
construction. So a syntax error in MATLAB source reaches CI.

**A LINT RULE FOR IT IS OWED, AND DELIBERATELY NOT IN THIS ROUND.** Two attempts
inside this session, both wrong, and each wrong in a way worth recording because
the failure mode is the same one this repository keeps meeting:

1. The first tested the line AFTER `strip_code` had removed the literals - that
   is, after the evidence had been deleted. It reported **zero hits on a tree
   containing the defect**, and I had already read that zero as reassurance
   before fault-injecting it. An instrument's silence is evidence only about what
   it inspects.
2. The second read the raw line and fired correctly on the defect - and also on
   the HEALTHY form and on 235 places across the green tree, because the opening
   `[` sits on the same line as the first literal and the bracket depth was read
   before that line was processed.

Two dead or crying instruments in ten minutes is the argument for giving the
check its own round with fault injection in BOTH directions, not for bolting it
onto a round whose subject is an integrator. **Owed: a structural-lint rule that
flags two adjacent character literals joined only by a line continuation outside
brackets, fault-injected both ways.**

**D-101 THE TWO KERNELS DO NOT TAKE THE SAME NUMBER OF STEPS OVER THE SAME GRID,
which is D-99's mistake one level deeper.** The corrected perf test divided both
sides by the grid's interval count and read `gjPerStep = 1.86666666666667`
against an expected 2.

**1.8667 is 112 / 60.** The summed kernel spent 112 stepping evaluations, which
is 2 x 56: a centred order-8 startup delivers nodes 0 to 4 of the arc, so it
STEPS 56 times across a 60-interval grid. Collocation is self-starting and steps
all 60. Normalising both by the same `N` compared a per-step cost on one side
against a per-interval cost on the other - the same confusion as D-99, now in the
divisor rather than in the numerator.

**Fixed by taking each side's step count from the phase counter it already
reports, so no node bookkeeping is assumed anywhere.** PECE charges exactly one
PREDICTOR evaluation per step, so `(predictor + corrector) / predictor` is 2
precisely when there is one corrector for each predictor - which IS what PECE
means, and it holds without knowing the step count at all. This integrator
charges one node evaluation per node, so `predictor - 1` is its step count, and
`tIrkGauss` already asserts `predictor == N + 1` independently.

**THREE ATTEMPTS ON ONE PERF ASSERTION, and the pattern is worth naming because
it is not carelessness in the usual sense.** Each version was wrong about WHICH
QUANTITY the recorded claim describes, never about the arithmetic: arc totals
instead of per-step (D-99), then a syntax error in the fix (D-100), then a
per-interval divisor instead of a per-step one. A ratio needs BOTH of its sides
pinned to the same denominator, and "per step" is a claim about the denominator
that this repository's diagnostics can settle - `ForceEvals.byPhase` was carrying
the answer the whole time. The rule that comes out of it: **derive a normaliser
from what the run reports, never from what the fixture was configured with.**


---

## 5a.3e DECISIONS TAKEN WHILE CLOSING THE OPEN ISSUES, D-102 to D-107
## *(2026-09-14)*

Four issues were open against the repository: #22 (nine specification gaps found
while a consumer designed a force model against L3, re-scoped by its own author
on 2026-09-14 to one feature and three documentation lines), #29 (the gradient
validator measures finite-difference roundoff rather than the gradient), #30
(the consumer's numbers for the D-74 MEX decision, "nothing blocks on it") and
#31 (build the native stepping kernel and define the C entry-point contract).
**#31 was deliberately not started; D-107 says why.** The scope was frozen in
writing with Matthias before any code was written, which is the only reason a
round that touches five components is one review.

**D-102 A TOLERANCE THAT CANNOT BE MET BY A CORRECT ANSWER IS NOT A TOLERANCE,
and `Dynamics.validateGradient` had one.** Issue #29, found by the GRACE force
model of `astrobayer/orbitintegration` P4.

The check compared the supplied `Gv = da/dv` against central differences
RELATIVE to the norm of the difference quotient. For a force model whose only
velocity dependence is relativistic that comparison cannot succeed: `|Gv|` is
2.9e-12 s^-1 against an acceleration of 8 m/s^2, and the central difference of
that acceleration over the `cbrt(eps) * |v|` step of about 0.04 m/s carries a
roundoff of `2 eps * 8 / 0.08 = 4e-14` per entry - one to two per cent of `Gv`
itself. The consumer measured **0.0102 relative against a tolerance of 1e-6**,
while the same analytic `Gv` agreed with a central difference of the
relativistic TERM ALONE to 7e-10. The gradient was right; the instrument could
not see it, and the only ways out were to switch validation off - losing the
`Gr` check, which is the one that catches the defect the validator exists for -
or to raise `GradientTolerance` to 1e-2, which disarms it everywhere.

**The criterion is now two allowances added, because two different errors bound
this difference and either one can dominate (rule R6):**

    ||G - F||_F  <=  tol * ||F||_F  +  4 * ||eps * max(|A+|,|A-|) / 2h||_F

The second term is the roundoff of the difference quotient itself. It is
**measured, not declared** (rule R3): the accelerations are the ones that were
actually differenced and `h` is the step that was actually taken, so a model at
any scale in any units gets its own floor, computed inside
`centralDifference` where those arrays already exist and returned alongside the
blocks.

Three numbers say the change is safe, all measured in the Python mirror before
MATLAB saw the code:

| block | ||F|| | floor | 4*floor as a share of the relative allowance |
|---|---:|---:|---:|
| `Gv`, relativistic | 5.0e-12 | 8.0e-14 | 64 000 x - the floor decides |
| `Gr`, two-body | 2.4e-06 | 8.0e-17 | 1.3e-04 - the tolerance decides |

So the `Gr` check keeps every tooth it had, and the `Gv` check keeps the teeth
that matter: a negated block moves the difference to `2||F||`, 5.0e-12 against
an allowance of 3.2e-13, **a factor of thirty on a block that is itself only
1.4 per cent above the noise**. Doubling it is caught too.

**THE FACTOR 4 IS A CLAIM AND IS WRITTEN AS ONE:** that the force model's own
evaluation is good to a few units in the last place. The floor assumes one
rounding per evaluation; a model that sums a long unsorted series carries more.
Such a model raises `GradientTolerance` instead - and the refusal message now
reports the floor as a relative figure, so that decision is taken on a number
rather than by doubling until it passes. Four mirror tests and four MATLAB
tests, including one that asserts the message names the floor.

**D-103 A BREAKPOINT NOW SAYS WHAT IT IS, not merely where it is.** Issue #22
item I5.

`corePlanLayout` chose the reseed mode from the breakpoint's ORIGIN: a
grid-declared boundary interpolated, a model-declared one restarted. That was
right while every model breakpoint meant the same thing, and it stopped being
right the moment a real consumer had boundaries of two kinds. An AOD1B
three-hour epoch changes the TABULATION, not the acceleration; paying a full
startup for it pays for a discontinuity that is not there. At order 8 a restart
costs `4(M-1) + M(1+5) = 86` evaluations against the interpolating reseed's
`M = 9`: **77 wasted evaluations per boundary, seven boundaries a day.**

`DynamicsSource` gains `BreakpointKinds`, a string per breakpoint, "restart" or
"interpolate". **Empty is not "restart", it is "I did not say"** (rule R5) - and
it READS as "restart", because the conservative reading is the one a silent
source must get and because that keeps every existing source's plan bit for bit.
The kinds are validated at plan time against the breakpoints they describe,
`gjToolbox:plan:breakpointKind`, and the refusal explains why a list of the
wrong length is worse than useless: the kinds are read positionally, so a
mismatch reseeds the WRONG boundary the cheap way, which produces a trajectory
rather than an error.

**The mode now travels with its breakpoint through de-duplication and sorting**
(rule R2) instead of being recomputed from the origin afterwards. `Plan.summary`
needed no change: it already grouped the modes it found under each origin rather
than assuming one mode per origin, which is an instrument that was built right
before it was needed.

**AND THE SAME RULE CAUGHT A SECOND PLACE, which is the finding.** Sweeping the
consumers of `Breakpoints` by data flow rather than by name turned up four
assignments in `VariationalSource` and `EnckeSource` that copy the inner
source's breakpoint TIMES upward. Each would have carried the times and dropped
the kinds, so asking for a state transition matrix - or for Encke - would have
silently demoted every declared "interpolate" back to a restart: 77 evaluations
a boundary, and a trajectory rather than an error. Both now carry both, and a
`tPlan` test plans a variational run over a source with a declared kind and
requires it to survive. `FunctionHandleSource` gained the constructor option
too, because a feature reachable only from a hand-written subclass is a feature
nobody uses.

**D-104 THREE PROMISES WERE TRUE AND UNWRITTEN, AND ONE WAS WRITTEN AND FALSE.**
Issue #22 items I1, I7, I9 - and a finding.

I1, I9 and the reverse contract's new paragraph state what the code already did:
`Gp` is always full width over every DECLARED parameter, because selecting the
carried ones is the integrator's job; declaring a parameter is not asking for a
column, so a source may declare 9,405 coefficients without any run costing 9,405
columns; and `accel` is called off-node in exactly two places (the startup's
Runge-Kutta half-steps, and `altIrkGauss`'s collocation nodes) and off-trajectory
in exactly two (the finite-difference gradient's `4n` perturbed columns, and the
prepare-time validation probe, which evaluates at a synthetic state on no
trajectory at all).

**The finding is the fourth sentence of that list.** The interface text - the one
the class help calls NORMATIVE, reproduced in `doc/theory.tex` - said "event
bisection evaluates backwards and forwards inside one step". It does not.
`coreEvents` locates events on the integrator's own interpolant and has no
`Dynamics` argument at all, so it CANNOT call the force model; a run that locates
fifty events pays nothing for them. A force-model author reading the normative
text would have sized a data cache for evaluations that never arrive. Corrected
in both places, and the promise is now asserted rather than merely written: a
`tEvents` test propagates one arc twice, with and without an event function, and
requires the force-evaluation totals to be equal - after first requiring that an
event was actually located, so the test cannot pass by comparing two identical
runs.

**D-105 THE THEORY PDF WAS BUILT WITH ONE LATEX PASS AND ITS OWN HEADER SAID
TWO.** Found while bringing the documentation into sync, which is the only
reason it was found at all: nothing reads a generated PDF in CI.

`buildtool doc` ran `pdflatex` once. LaTeX resolves the table of contents and
every `\ref` against the `.aux` file the PREVIOUS pass wrote, so on a clean tree
the shipped document had an empty contents page and seven cross-references
reading `??`. The task now runs two passes and names the failing pass if one
fails. The document's header also pointed at a `buildtool theory` task that does
not exist; it says `buildtool doc`.

This is the shape D-25 and D-26 are about, one step further out: a generated
artefact that no gate reads. The PDF is still not committed and should not be -
but the round that makes the help, the HTML and the PDF agree is the round that
has to build all three, and this one could build only two (Tier B has no
`pdflatex`). **The PDF is therefore OWED a build on a machine that has one**, and
the theory source's new paragraphs have never been through LaTeX.

**D-106 THE CONSUMER'S NUMBERS FOR D-74, RECORDED WHERE D-74 IS.** Issue #30,
which asks for nothing else and blocks nothing.

`astrobayer/orbitintegration` P5 put the GRACE right-hand side in C. Measured
there (its record R-015, M29-M31) and reproduced here so that the decision and
its evidence sit together:

| what | cost |
|---|---|
| MATLAB stepping loop, two-body, order 8, 5 s, one-sided | 0.11 ms/step |
| the same with the STM, J2 | 0.20 ms/step |
| GRACE force model in MATLAB, d/o 180, one evaluation | 7-12 ms |
| the same in C, measured in P5 | 1.49 ms whole-run, 5.65 ms before |
| the C kernel alone against MATLAB's | 10-13 x |

**The whole-run factor is 3.8, not 10-13, and the gap is the point:** about 1.1
ms of the 1.49 is per-node table lookup, field assembly and the stepping loop,
all still in MATLAB. D-74 and D-78 said a native stepper pays only when the force
model is native too. It now is, so the condition D-74 named has been met - which
is what #31 exists to act on, and what D-107 declines to act on this round.

**D-107 #31 IS NOT STARTED, AND THE REASON IS A TIER, NOT A PRIORITY.** Issue #31
asks for three things: the C entry-point contract a native force model must meet,
the MEX stepper wrapping `csrc/gj_step.c`, and the instrument comparing it
against `coreStep`.

This session is Tier B. There is no MATLAB and no `mex.h`, so the MEX stepper
cannot be compiled, let alone run, anywhere this session can reach; the
comparison instrument has nothing to compare. Writing the contract alone was
offered and declined: Matthias chose to keep #31 whole, in its own round, rather
than have its interface frozen by a session that cannot execute one line of what
the interface is for. **That is the right call and it is recorded as a decision
rather than as a deferral, because the alternative - a contract written blind and
then discovered to be wrong by the first real MEX - is exactly the failure D-74
avoided by measuring both halves before deciding.**

What that round will need, so it is not rediscovered: the free MATLAB on
GitHub-hosted runners licenses base MATLAB only, so the MEX build wants the
licence-free `csuites` job that `.github/workflows/ci.yml` has described in a
comment since the workflow was written - plain `gcc`, no `mex.h`, building
`csrc/` and checking it against the Python mirror - plus the self-hosted Windows
runner for anything that must actually be a MEX. `csrc/gj_step.c` builds today
with a bare compiler and is checked against the mirror by `gj_check.c`; nothing
in CI runs either.

**D-108 THE FIRST RUN WAS RED ON ONE TEST, AND THE TEST WAS ASSERTING THROUGH A
PATH THAT DOES NOT EXIST.** Run 34868926021 on commit `10ce5b7`, default tier:
`result : 756 / 757 passed, 1 failed, 1 incomplete`, `gate : NOT GREEN`,
95.93 s, 34 of 34 classes loaded, manifest OK, static OK, warning inventory
empty. **The prediction of 757 was exact**; what was wrong was one fixture.

`tBreakpointKindsSurviveTheVariationalWrapper` wrapped a dynamics with
`modelVariational`, set `opts.Variational = "stm"` as well, and handed the
WRAPPED dynamics to `corePlan`. That raised `gjToolbox:plan:gradient` -
correctly: a `VariationalSource` declares no gradient of its own, and the
refusal is D-64's.

**But the real finding is the one behind the error message. `propagate` PLANS
FIRST AND WRAPS AFTERWARDS** - `corePlan` at line 127, `modelVariational` at
line 133 - so the planner NEVER sees a `VariationalSource`. The test was
asserting an end-to-end property through a route that no run takes. Widening
the fixture to make it pass would have produced a green test measuring nothing,
which is the failure mode P-32 and D-75's fourth defect are both about.

The wrapper whose breakpoints the planner DOES read is `EnckeSource`: a caller
wraps with `modelEncke` and hands the result to `propagate`, so
`corePlanLayout` reads the Encke wrapper's `Breakpoints` - which is why that
class copies them upward at all. So the end-to-end assertion moved to the
Encke path, where it is the live one, and the variational wrapper's two copies
are asserted directly in `tVariational`, on the constructor and on `prepare`
separately. **The code change stands unaltered; only the fixtures moved.**

One detail worth keeping, because it is a trap in any test that wraps:
`modelEncke` builds its outer `Dynamics` with `FiniteDifferenceFallback =
true`, and `EnckeSource.hasGradient` is true only when the INNER gradient is
analytic. A fixture with no analytic gradient therefore leaks
`gjToolbox:dynamics:fdGradient` into the warning inventory and fails the gate
with an empty failure digest - D-62's symptom exactly. The fixture supplies an
analytic two-body gradient and says why in a comment.

**Revised prediction: 758 default (747 + 11) and 774 `Full` (763 + 11)**, the
eleventh test being the direct `tVariational` assertion the split produced.

**D-109 BOTH TIERS GREEN ON COMMIT `13b7c9c`, AND BOTH PREDICTIONS RECONCILED
EXACTLY.** Quoted from the gate log rather than inferred, which is the whole
point of quoting.

Default tier, run 34870276850, both jobs green:

    invoked  : CI
    tags     : unit property contract precision regression
    result   : 758 / 758 passed, 0 failed, 0 incomplete
    wall     : 96.32 s
    gate     : GREEN

`Full` tier, run 34870806442, workflow dispatch on the same commit:

    invoked  : CI
    tags     : unit property contract precision regression perf
    result   : 774 / 774 passed, 0 failed, 0 incomplete
    wall     : 98.83 s
    gate     : GREEN

34 of 34 classes loaded, 208 files verified against the manifest, version
literals clean, help conformance clean, `WARNING INVENTORY: none`, failure
digest empty. The static job's own gates - manifest, repository checks,
documentation sync, both fault-injection self-tests, the 139-test Python
mirror - passed ahead of it on both runs. **Three predictions were written
before their runs and all three came back exact: 757, 758, 774.** Tier: CI
only. The local MATLAB verdict stays owed, and with it the `pdflatex` build of
D-105.

**One observation from the `Full` log that is NOT this round's to fix.**
`tStep`'s perf table printed

    force model           us/step   overhead  MEX ceiling
    zero                    30.05     100.0% 135328665202856032.00x
    two-body                30.90     100.0% 139165732085375696.00x
    synthetic 100 us       190.98      18.2%        1.22x

A "MEX ceiling" of 1.4e17 is not a measurement of anything: at 100 per cent
interpreter overhead the ceiling is `1 / (1 - overhead)` with a denominator at
the noise floor, so the printed figure is roundoff scaled by 3e16. The row that
carries information is the last one, and D-78's conclusion rests on it. This is
a DIAGNOSTIC PRINT, not an assertion - nothing gates on it and no number in the
record depends on it - so it is recorded here rather than fixed inside a
pull request about three other issues. **Owed: give the ceiling a floor, or
print "unbounded" when the force model costs nothing, and say which.**


---

## 5a.3f ISSUE #31 ROUND 1 - THE NATIVE FORCE-MODEL CONTRACT, D-110 to D-114
## *(2026-09-14)*

**D-110 #31 SPLITS AT `mex.h`, AND THAT IS WHERE THIS ROUND STOPS.** The issue
asks for three things: the C entry-point contract, the MEX stepper wrapping
`csrc/gj_step.c`, and the instrument comparing it against `coreStep`. Exactly
one of them needs MATLAB headers.

Matthias chose contract-plus-harness over a paper contract, and the reason is
the one that matters: **a contract nobody has compiled is the kind that turns
out wrong**, and it turns out wrong in the consumer's repository, weeks later,
in a language whose symptom is a segmentation fault. So this round publishes
`csrc/gj_native.h` AND a force model written against it (`csrc/gj_conform.c`)
that is compiled under `-Wall -Wextra -Werror` and driven through `gj_step` by
the Python mirror. The contract is exercised in the round it is published.

The MEX stepper is round 2 and it is NOT owed blind: **the self-hosted Windows
runner has a compiler configured for `mex`**, so round 2 can be gated by CI
exactly like everything else rather than resting on one desktop. That fact is
recorded here because it is the thing that decides how round 2 is built, and
nothing in the repository would otherwise say it.

**D-111 ONE POINTER CROSSES THE BOUNDARY, NOT TWO.** The issue floated "the
pair of pointers as `uint64` scalars". What is published instead is a single
address, of a `gj_native_entry` that carries its own ABI version, its own `n`,
its own `m_max`, the function pointer and the model's context.

**A struct that carries its own version and shape can be VALIDATED; two bare
pointers can only be dereferenced and hoped about.** Everything else in the
design follows from that one choice:

* **The version is compiled in on both sides and compared at bind time.** A
  model built against version 1 loaded by a stepper expecting version 2 is the
  failure that presents as a segmentation fault three hours into an arc.
  Comparing one integer turns it into a sentence. The header's `#define` is the
  authority and `DynamicsSource.NativeAbiVersion` is compared against it BY THE
  MIRROR, mechanically - the same rule as every other cross-language literal in
  this project (rule R1).
* **One validation rule, compiled by both halves.** `gj_native_check()` in C
  and `DynamicsSource.checkNativeEntry` in MATLAB. Two implementations of "is
  this entry usable" would be two rules the day either was edited.
* **Status codes, because a model that cannot evaluate must be able to say
  so.** An acceleration it could not compute is not an acceleration of zero,
  and zeros integrate into a plausible trajectory. `GJ_NATIVE_EDOMAIN` is the
  native twin of a MATLAB source erroring out of `accel`.
* **And a finiteness sweep in `gj_native_call`, because the status is not
  enough.** A model can return OK and still write a NaN - that is what a
  division by a radius of zero does on the way past an error check. The sweep
  is the native twin of `Dynamics.checkResult` and costs one comparison per
  element against a step that has already contracted an (order+1)-wide window
  over the same elements.
* **`EntryPtr` is `uint64` and never `double`.** Above 2^53 a double drops the
  low bits of an address without saying so, and the address it then names is
  somebody else's memory. The MATLAB check refuses a double outright.

**LIFETIME AND `parfor` ARE PART OF THE CONTRACT, not a footnote.** The entry
and everything reachable from it must be alive and must not MOVE from
`prepare()` until `release()`; the stepper allocates nothing and frees nothing.
And a native entry CANNOT cross a worker boundary - a pointer means something
only in the process that made it - so it is built inside `prepare()`, on the
worker, never in the constructor whose value copy is what `parfor` ships. That
is rule 5 of the interface stated for native code, and it is the rule a
force-model author is most likely to break by putting the entry where it looks
tidiest.

**D-112 `Binding = "native"` IS ADMITTED AS A WORD AND REFUSED AS A
CAPABILITY.** Two ways of saying no were available and they are not equivalent.

Leaving `"native"` out of the `mustBeMember` list refuses it with
`MATLAB:validators:mustBeMember`, whose message tells the reader the word is
unknown. It is not unknown: it is documented, validated, and waiting on a
kernel. So it is admitted to the list and refused by
`gjToolbox:dynamics:binding`, with a message that says the contract exists,
whether THIS source's entry is well formed, and which round builds the
consumer of it.

**And `"auto"` does not pick it.** An option that silently became the default
the day a source grew a property is how a run changes its arithmetic without
anybody choosing. Accepting the binding and quietly routing through MATLAB was
the other tempting option and is the worst of the three: it hands back the
interpreter's speed under the native path's name, which is the one thing a
performance option must never do (rule R4).

**A MALFORMED ENTRY OUTRANKS THE MISSING KERNEL** in the refusal. The absent
stepper is this round's known state; a broken entry is the caller's actionable
defect, and reporting the known one first would bury it.

**D-113 THE CONTRACT ADDS AN INDIRECTION AND NO ARITHMETIC, MEASURED
BITWISE.** `gj_conform.c` computes J2 with `gj_check.c`'s expressions and
reaches `gj_step` through `gj_native_call`. The mirror requires the two
programs' output to be **identical, bit for bit** - not "agrees to a few ulp".

That distinction is the whole value of the test. The existing C-versus-mirror
comparison carries a 50-ulp bound because the MIRROR sums with `math.fsum` and
the C with a Neumaier loop; there is no such excuse between two C programs
doing the same arithmetic, so any difference at all would be the calling
convention introducing arithmetic of its own. Measured: identical.

The harness also proves the failure paths, which is half of what a contract
promises: a model that returns `EDOMAIN` at its seventh evaluation is heard at
its seventh evaluation, and a model that writes a NaN behind an OK status is
caught by the sweep. And the validation rule is fault-injected in BOTH
directions in one run - a healthy entry and every way of being wrong, with the
whole sequence asserted, so a rule that stopped firing and a rule that started
over-firing both show up.

**A FINDING FROM WRITING IT, and it is one this repository has already
recorded once in the other language.** A helper named `run` was added to the
mirror's test class; `unittest.TestCase.run(result)` IS the framework's entry
point, so every test in the class errored about a missing executable.
`tEncke.arc` carries the identical warning for `matlab.unittest`, in a comment
written after the same mistake. **It is a property of test frameworks, not of
either language**, and the Python helper now says so where the next person
will read it.

**D-114 `csrc/` JOINED THE SHIP MANIFEST, three rounds after it should have.**
`.c` and `.h` were not in `make_manifest.py`'s suffix list, so the C prototype
has sat outside rule S2 since it landed on 2026-09-11: 208 files verified, six
of them not.

It mattered less while `csrc/` was a prototype whose only reader was a
compiler - a lost file is a build failure, which is loud. It matters now: a
normative CONTRACT lives there, and a header that arrived truncated would still
parse, because the version regex would find a number in whatever survived. The
manifest covers 214 files now. The MATLAB verifier needed no change and that
is worth stating: it reads the manifest's own rows and derives no file list of
its own, so there is exactly one authority for what is covered and the two
halves cannot come to check different lists under the same name.


---

## 5a.3g ISSUE #31 ROUND 2 - THE NATIVE STEPPING CORE, D-115 to D-121
## *(2026-09-14)*

**D-115 ROUND 1 IS GREEN ON BOTH TIERS, on commit `8d9c5e8`, which is what
merged as #34.** Quoted from the verdict block, not summed from the per-class
table.

Default tier, run 34875372089: `tags : unit property contract precision
regression`, `result : 764 / 764 passed, 0 failed, 0 incomplete`, `wall :
94.16 s`, `gate : GREEN`. `Full` tier, run 34875791019, same commit: `tags :
... perf`, `result : 780 / 780 passed, 0 failed, 0 incomplete`, `wall :
98.78 s`, `gate : GREEN`. 34 of 34 classes loaded, 214 files verified,
`WARNING INVENTORY: none`, failure digest empty.

**Predicted 764 and 780; came back 764 and 780.** Five predictions in a row now
reconcile exactly. What was genuinely at risk was six MATLAB tests written
blind - a static-method function handle, a Constant property reached through
the class name, `verifyWarningFree` - and all three constructs hold.

**D-116 THE KERNEL COULD NOT KEEP THE PROMISE ROUND 1 PUBLISHED, and the gap
was one evaluation wide.** The contract says a non-zero status abandons the
step AT the evaluation that produced it. `gj_step` took a VOID callback, so a
caller learned of a refusal only after the step had finished and had already
paid the corrector. **Measured: 8 evaluations where the contract allows 7.**

`gj_accel_fn` now returns a status and `gj_step` obeys it. The kernel
deliberately does not understand what the value MEANS - the taxonomy belongs to
`gj_native.h` - it only needs to know "stop". `gj_step` returns the
evaluations charged as before and NEGATES it on an abort, so a caller whose
model never fails sees exactly the positive counts it always saw.

**AND THE STEP IS NOW ATOMIC, which the same promise needs and which was a
second, quieter defect.** The summed accumulators advanced IN PLACE before the
predictor was evaluated, so a model that refused there left the kernel neither
in the old state nor in a new one, and the node could not be retried. They now
advance in locals and commit at the end with the window, the state vector, the
ring slot and the node - together or not at all. **MATLAB has no such hazard,
because a source that errors out of `accel()` leaves the caller's value copy
untouched; this is the port matching that.** Both changes cost no arithmetic,
and the mirror says so bitwise rather than the commit message saying so.

**D-117 AN INSTRUMENT'S SILENCE IS EVIDENCE ONLY ABOUT WHAT IT INSPECTS, and
this round caught itself.** The atomicity test first compared the node and the
state vector after a failed arc against the same after clean steps. A
deliberately injected defect - committing the accumulators early, exactly the
old behaviour - **passed it.**

Those two commit at the end either way; the accumulators are the thing that
moves. The harness gained a `state` mode that prints the whole committed state
and the test compares all of it; re-injected, the defect now fails it and
nothing else. **This is the third time in this project that a check has been
found weaker than its own docstring** (D-75's fourth defect, D-95's fixture,
now this), and the pattern is the same each time: the assertion was written
from what the change was ABOUT rather than from what the output CONTAINS.

**D-118 THE ARC DRIVER IS PLAIN C SO THAT IT GATES BEFORE ANY MEX EXISTS.**
`csrc/gj_arc.{h,c}` walks nodes, copies a history and handles the refusal.

Splitting it from the gateway is not tidiness. The stepping loop is the part
that carries the cost - D-78 measured 32 us a step against the C kernel's
0.415 - and it needs no MATLAB headers, so it is built by the Python mirror
with a bare compiler on every push. **It is the difference between a port
whose arithmetic is gated on every branch and one whose first verdict comes
from a Windows runner.** What is left for the gateway is marshalling.

The driver allocates nothing, validates the entry once before the first step
rather than per evaluation, and on a refusal names the node it was ATTEMPTING
rather than the node that worked - which is the least useful number available.
Its history test compares the last row against the final state, because
**filing every row one step early is the classic defect here and is invisible
in every other number the driver reports**: the count is right, the final state
is right, and every stored row is a real state, just not the one whose node it
is filed under. Injected, it fails that test and no other.

**D-119 THE GATEWAY IS THE ONLY BLIND CODE, AND IT WAS TYPE-CHECKED ANYWAY.**
`csrc/gj_stepper_mex.c` is the one file in `csrc/` needing MATLAB headers.
This container has none, so it was compiled against a STUB `mex.h` written in
the scratchpad - never in the repository, never linked - under `-Wall
-Wextra`. That catches the arity, spelling and missing-include defects which
are most of what goes wrong in code nobody has compiled. It found one:
`uintptr_t` was used without `<stdint.h>`, which `mex.h` does not promise.

`mxGetData` rather than the typed accessors, because the untyped one compiles
under both complex-API modes and the first real compilation happens on a
machine this session cannot reach. **The real verdict is CI, and CI can now
give it: the runner has `mex.h` and MATLAB**, which is why round 2 was built
at all rather than deferred again.

The MEX lands in `toolbox/+gjToolbox/private`, so only the namespace reaches
it, and `gjToolbox.nativeStepper` is the reachable name holding no logic -
logic there would be a third implementation of the stepping loop. `buildtool
mex` compiles and then LOADS it, because **a compile is not a load**: a gateway
can build cleanly and still fail to resolve a symbol the first time MATLAB
opens it.

**D-120 WHAT THE GATE SHOULD DEMAND OF AN UNBUILT TREE IS A POLICY QUESTION,
and round 2 stops rather than guessing it.** The kernel is a MEX: it exists on
a machine that built it and not on one that did not. The obvious shape - assume
the build, skip otherwise - is the one shape this project cannot use, because
**the green gate counts an incomplete test as not green**, so a skip turns
every unbuilt tree red for something that is not a defect.

`tNative` therefore asserts in BOTH worlds: the built path where the kernel is
built, the named refusal where it is not. That is honest and it leaves
something uncovered, said here rather than discovered later: **on a machine
without the kernel, the native arithmetic is not exercised by that class at
all.** CI builds it before the gate, so CI does exercise it - and "green here"
and "green there" then mean different things.

**D-121 ROUND 2 IS GREEN ON BOTH TIERS, on commit `9e31bb0`.** Quoted from the
verdict block.

Default tier, run 34878166974: `tags : unit property contract precision
regression`, `result : 767 / 767 passed, 0 failed, 0 incomplete`, `wall :
93.98 s`, `gate : GREEN`. `Full` tier, run 34878626328, same commit: `tags :
... perf`, `result : 783 / 783 passed, 0 failed, 0 incomplete`, `wall :
99.80 s`, `gate : GREEN`. **35 of 35 classes loaded**, `tNative 3/3`, 220 files
verified, `WARNING INVENTORY: none`, failure digest empty. Predicted 767 and
783; came back 767 and 783.

**THE STEP THAT MATTERED IS THE ONE THAT IS NOT A TEST.** "Build the native
stepping kernel" passed, which means `csrc/gj_stepper_mex.c` compiled, linked
and loaded on its first attempt anywhere - the stub-header type-check of D-119
caught the one defect it had (`uintptr_t` without `<stdint.h>`) before CI ever
saw it. Blind code is not a reason to ship untested code; it is a reason to
find the cheapest instrument that is not the real one.

**AND THE `Full` LOG CORROBORATES D-109's DIAGNOSIS OF THE "MEX ceiling"
COLUMN, without anyone going looking.** The zero-cost row read
`137553443418777040.00x` on 2026-09-14 at 17:40 and `28.06x` an hour later, on
the same machine and the same code. A number that moves by sixteen orders of
magnitude between two runs of an unchanged program is not measuring the
program: it is `1 / (1 - overhead)` with the denominator at the noise floor,
exactly as D-109 said. The row that carries information is still
`synthetic 100 us`, steady at 1.21-1.22x. **The fix stays owed and is now
owed with two observations rather than one.**

**Round 3 settles it, and the options are worth writing down before anyone is
attached to one:** (a) the gate demands the kernel, so an unbuilt tree is red
and `buildtool mex` joins the documented local workflow; (b) the native tests
take a tag outside the default set, as `perf` does for the same
machine-dependence reason, and CI asks for it explicitly; (c) the gate reports
the kernel's absence in the verdict block without failing, which keeps one
meaning of green but needs the header to carry a new line. Round 3 also brings
the comparison against `coreStep` (issue #31 part 3) and the `Binding =
"native"` path that `gjToolbox.Dynamics` still refuses by name.

---

## 5a.3h ISSUE #31 ROUND 3 - THE COMPARISON INSTRUMENT, D-122 to D-131
## *(2026-09-14)*

*These were first written as D-121 to D-126 and renumbered before anyone read
them: D-121 was already round 2's verdict, and §5a.3g's own heading said
"D-115 to D-120" while carrying it, so the next number looked free. The heading
now says D-115 to D-121. The branch history was rewritten rather than corrected
by a later commit, because rule 6 makes a commit message a POINTER at this
file and a pointer at the wrong row is worse than none - and the cost was two
CI runs on a draft branch nobody had reviewed. Worth writing down because the
collision was invisible to every instrument here: nothing counts the decision
numbers.*

**D-122 THE GATE REPORTS THE KERNEL, IT DOES NOT DEMAND IT.** Round 2 left
three options written down before anyone was attached to one; Matthias chose
(c), and (c) is what the repository already does elsewhere. `run_gjToolbox`
prints `documentation sync : NOT JUDGED HERE`, which is exactly this shape:
proceed, but say in the log what this gate does not cover and where it is
covered instead. The static-check block now carries

    native kernel      : BUILT, and tNative exercised the native arithmetic.

or

    native kernel      : NOT BUILT. tNative asserted the refusals only; the
                         native arithmetic is gated by CI, which runs
                         "buildtool mex" before this runner. Build it locally
                         with "buildtool mex" to widen this run.

**The line is derived, never declared** (rule R3): it reads `exist('gj_stepper',
'file') == 3` through `gjToolbox.nativeStepper("available")`, the same question
the tests ask, so the log cannot claim a kernel the tests did not find. Option
(a) would redden a tree for something that is not a defect. Option (b) would
invent a tag where a disclosure line does the work. **(c) keeps one meaning of
green and makes the coverage readable**, and it is the cheapest of the three to
reverse.

**D-123 THE J2 TEST MODEL WAS IN C FOUR TIMES AND HAD ALREADY DRIFTED.**
`gj_check.c`, `gj_conform.c`, `gj_bench.c` and `gj_stepper_mex.c` each carried
their own `MU`, `RE`, `J2` and their own `accel_j2`. Three agreed expression
for expression; the fourth, `gj_bench.c`, had hoisted `1/(rn*r2)` and
`k/(r2*r2*rn)` into locals and unrolled the component loop - **the duplication
had already produced two different roundings, and nothing in the tree could
have noticed.**

That mattered this round and not before. Round 3's instrument claims the two
arcs evaluate the SAME force bitwise and differ only in summation order. The
claim rested on a comment in `gj_stepper_mex.c` saying "the same expressions as
gj_check.c and gj_conform.c". A comment is not an instrument. `csrc/gj_model.h`
is now the one definition, all four include it, and the mirror's existing
bitwise comparisons gate it by construction rather than by assertion.

**D-124 `gj_stepper('model')` HANDS BACK THE ENTRY STRUCT, NOT A BARE
POINTER.** Round 2 returned a `uint64`, which left `StateSize` and
`MaxColumns` - the two fields `gjToolbox.DynamicsSource.checkNativeEntry`
demands - to be supplied by whoever called it. There is only one place those
values are true, `g_model` in the gateway, and a MATLAB caller writing
`MaxColumns = 16` would have been a second authority for `GJ_MAX_M`.

The fixture now returns exactly the four fields the frozen interface names, so
**it is a worked example of what a force model publishes rather than a
lookalike**, and `checkNativeEntry` can be run on it - which `tNative` now
does. This changes a round-2 signature one round old and un-consumed; the help
and the test moved with it.

**D-125 THE COMPARISON NEEDED THE C MODEL CALLABLE FROM MATLAB, AND ROUND 4
NEEDS THE SAME CALL.** `gj_stepper('accel', entry, t, R, V)` evaluates a native
entry through `gj_native_call` and returns A.

Without it the instrument would have compared an arc driven by
`gjToolbox.referenceJ2` against one driven by the gateway's C model. Those two
are the same physics and NOT the same rounding - MATLAB writes `rn.^3` and
`rn.^5` where C writes `rn*r2` and `r2*r2*rn` - so the tolerance would have
bounded the force-model difference and the summation-order difference at once,
with no way to say which dominated. **That is precisely the failure rule R6
names.** Driving both arcs through the one C model leaves exactly one
difference to bound.

It is not scope bought for a test, either: `Binding = "native"` has to evaluate
a native entry from MATLAB whenever the STEPPER is MATLAB - a startup, an event
bisection, a gradient probe - so round 4 was going to need this call regardless.
Round 3 builds it where it can be gated.

**D-126 THE TWO KERNELS INDEX THE RING DIFFERENTLY, AND THE MAPPING NOW LIVES
IN ONE PLACE.** `gjToolbox.nativeState` packs a MATLAB kernel state into the
gateway's flat layout and unpacks the answer back.

Four conversions, each of which is a defect waiting to be written twice:
`state.Slot` is the 1-based column of the NEWEST acceleration and `st->slot` is
the 0-based index of the OLDEST, so `slotC = mod(slotM, M)`; `state.sHalf` and
`state.S` are `gjToolbox.compensated` pairs and the kernel wants the sum and the
compensation as separate vectors; `state.R` and `state.V` are n-by-m and the
kernel wants them flat; and `t0 = 0`, because `gjToolbox.Grid.offset(k)` is the
high part of `twoProduct(k, h)`, which is `fl(k*h)` - exactly what
`t0 + node*h` evaluates to when `t0` is zero.

**The last one is the one that would have been silently wrong.** A `t0` taken
from the epoch would have been a different time argument, and against a model
that ignores `t` - which every test model here does - it would have agreed
perfectly and failed on the first time-dependent force.

**D-127 WHAT THE COMPARISON IS ALLOWED TO CLAIM, stated before it was run.**
Two claims, and they carry different strengths on purpose.

*Bitwise*: the force-evaluation COUNT. PECE over `s` steps is `2s` in both
kernels and there is no tolerance on an integer. A count that drifts is the
published promise of round 1 breaking, not a rounding.

*Eps-stated*: the trajectory. `gjToolbox.coreStep` contracts the window with a
matrix product; `gj_step` contracts it with an explicitly Neumaier-compensated
loop. **Two summation orders, so bitwise agreement is not available and asking
for it would be asking the wrong question.** The bound is D-73's measurement -
10.2 ulp over 200 steps against the mirror - carried with a factor of about six
for the different pairing, and the ulp figure is REPORTED in the diagnostic on a
pass as well as a fail, so a drift is visible in the log rather than only at the
moment it crosses. *(The band was 64 when this was written. The first green run
measured 1.00 and D-130 replaced it with 8; D-73 turned out to be the wrong
anchor, for the reason recorded there.)*

**AND THE ULP IS MEASURED PER BLOCK, NOT PER ELEMENT, which the first draft of
the instrument got wrong.** A Cartesian component crosses zero twice an orbit,
and 200 steps at 60 s is a little over two orbits, so the arc contains samples
where `r_x` is near nothing. At such a sample the difference between the two
kernels is still set by the terms that CANCELLED, whose scale is the vector's,
while `eps()` of the near-zero component is ten orders of magnitude smaller: an
elementwise ulp there reads in the billions and measures the crossing rather
than the kernels. The instrument would have failed on its first CI run and the
obvious "fix" would have been to widen the band - rule R6's exact failure,
arriving with a plausible cover story. Read before it ran, not diagnosed after.

**D-128 THE FIRST RUN COUNTED 773 AND WAS STILL NOT GREEN, and the thing that
stopped it is the one this project keeps rediscovering.** `773 / 773 passed, 0
failed, 0 incomplete` and `gate : NOT GREEN`, on two
`gjToolbox:dynamics:fdGradient` warnings - one per construction, and
`tNative.bothArcs` is called by two tests.

A native entry publishes no gradient, because `csrc/gj_native.h` has no place
for one. So a `Dynamics` wrapped round it takes the finite-difference path and
says so, exactly as rule R4 requires, and the gate counts an identifier outside
the baseline as not green however loudly the pass count reads. **This is the
third round in which the warning inventory, and not a failing assertion, is
what caught a test.** Round 1 leaked the same identifier from the one test that
constructs rather than throws.

The fix is `FiniteDifferenceFallback = false`, which is rule R5 working as
designed: the arc has m = 1, no state transition matrix and no event
bisection, so it asks for no gradient AT ALL, and saying that is different from
accepting a silent 1e-8 substitute. A gradient requested anyway now raises
`gjToolbox:dynamics:noGradient` rather than costing four orders quietly.
**Turning the WARNING off would have passed the gate with the assumption still
in place** - and that option was available, which is what makes this a decision
rather than a repair.

**D-129 BOTH TIERS ARE GREEN ON COMMIT `04237c0`.** Quoted from the verdict
block, not summed from the per-class table.

Default tier, run 34885926788: `tags : unit property contract precision
regression`, `result : 773 / 773 passed, 0 failed, 0 incomplete`, `wall :
94.71 s`, `gate : GREEN`.

`Full` tier, run 34885924650, same commit: `tags : unit property contract
precision regression perf`, `result : 789 / 789 passed, 0 failed, 0
incomplete`, `wall : 98.85 s`, `gate : GREEN`.

**35 of 35 classes loaded**, `tNative 9/9 pass, 0 fail, 0 incomplete, 0.79 s`,
223 files verified against the manifest, version literals clean, help
conformance clean, `WARNING INVENTORY` empty, failure digest empty. Predicted
773 and 789 before both runs, and before the red one that preceded them; three
predictions, one count each time.

**AND THE LINE D-122 ADDED IS LIVE**, between the two it was modelled on:

    help conformance   : clean
    native kernel      : BUILT. tNative exercised the native arithmetic and
                         compared it with gjToolbox.coreStep.
    documentation sync : NOT JUDGED HERE. ...

**D-130 THE TWO KERNELS AGREE TO 1.00 ULP, AND THE BAND WAS EIGHT TIMES TOO
LOOSE BEFORE THAT WAS KNOWN - so it is tightened here rather than next
round.** `tNative: the two kernels agree to 1.00 ulp`, over 200 steps at order
8, across position, velocity and acceleration.

**One ulp is what the arithmetic predicts, which is why this is a tightening
and not a curve fitted to one observation.** The window contribution is O(1)
where `h^2 S` is O(1900), so a few eps of disagreement in a nine-term
contraction is about 5e-4 ulp of position per step and a little over 1 ulp over
200 of them. The measurement and the derivation agree; D-73's 10.2 was never
the right anchor, because that pairing is C against an exactly-rounded
`math.fsum` mirror whose Python model also forms `r2` differently. **A band 64
times the quantity it bounds is not a tolerance, it is a placeholder**: it
would have passed a sixty-fold regression without a word.

The new band is **8**, and the factor of eight is for the one thing not fixed
here: `gjToolbox.coreStep` contracts the window with a matrix product, which
goes through BLAS, whose association differs between machines and thread
counts. **The local MATLAB verdict is the second observation that would justify
going tighter still**, and until it exists eight is headroom taken deliberately
rather than out of caution about a number nobody has explained.

Tightening a tolerance costs a CI cycle and leaving it costs nothing today,
which is exactly how a placeholder becomes permanent. The cycle was spent.

**D-131 THE TIGHTENED BAND HOLDS, on commit `2f5678e`.** Default tier, run
34886974843: `result : 773 / 773 passed, 0 failed, 0 incomplete`, `wall :
95.34 s`, `gate : GREEN`, with `MANIFEST : OK`, `STATIC : OK`, `WARNINGS :
none`, `LOADED (35 of 35)`. `Full` tier, run 34886975845: `result : 789 / 789
passed, 0 failed, 0 incomplete`, `wall : 99.08 s`, `gate : GREEN`, and
`tNative: the two kernels agree to 1.00 ulp` - **the same figure as before the
band moved, now against 8 instead of 64.**

The figure not moving is the point. A measurement that changed when the
ASSERTION about it changed would have meant the instrument was reading itself;
1.00 on both runs says the number belongs to the two kernels and not to the
test.

**AND THE mex SMOKE CHECK EARNED ITS EXTENSION**: `PASS mex: the gateway
builds, loads, answers and evaluates.` A compile is not a load and a load is
not a call - the gateway could hand back a perfectly formed entry whose
evaluation function was never linked in, and now one evaluation happens before
the gate is allowed to start. MATLAB R2026a Update 5, MinGW64.

Counts predicted before every run of this round: 773 and 789, three times,
including the one that came back red on a warning identifier rather than on a
count.

**THE COUNT, PREDICTED BEFORE THE RUN.** `tNative` goes from 3 tests to 9:
three `unit` (availability, the pack/unpack round trip, the ring convention),
five `contract` (the clock, the model entry, the unknown command, the
evaluation refusal, the evaluation count) and one `precision` (the ulp band).
Every one of those tags is in the default selection and none is `perf`, so
both tiers move by the same six. **773 on the default tier and 789 on `Full`,
35 classes, 223 files in the manifest.** Round 2 closed at 767 and 783.

**AND WHAT THE TWO TIERS WILL NOT COVER EQUALLY, said before either runs.** CI
builds the kernel, so CI exercises all nine. A machine without `buildtool mex`
runs the same nine and four of them touch the native arithmetic; the gate's
new disclosure line says so in the log. The count is identical either way,
which is exactly why the line is needed - the number cannot tell the two
apart.

---

## 5a.3i ISSUE #31 ROUND 4 - THE NATIVE BINDING, D-132 to D-147
## *(2026-09-14)*

*D-133 to D-140 were written BEFORE the code, as statements of what will be
true, and the code was built to them. D-132 and D-141 record measurements
taken before anything moved; D-142 is a finding; D-143 and D-144 were written
after the code and before the gate; D-145 to D-147 are the verdicts and what
came with them.*

**D-132 THE FIRST LOCAL VERDICT SINCE `c339f50`, TAKEN ON `main` BEFORE THIS
ROUND TOUCHED IT.** Tier A: MATLAB R2026a Update 4 on the local desktop (AMD Ryzen 9
7950X), driving the very folder the branch is built from. What this tier does
NOT give: `pdflatex` is not on the Windows path. TeX Live 2025 is reachable
through WSL (Ubuntu 26.04), and the round that uses it says so.

The kernel was built first, with `buildtool mex`: MinGW64 from the MATLAB
support package, found by setting `MW_MINGW64_LOC` for that session only -
nothing was written to the MATLAB preferences. Then, on commit `ec3b112`,
quoted from the two verdict blocks:

Default tier: `tags : unit property contract precision regression`, `result :
773 / 773 passed, 0 failed, 0 incomplete`, `wall : 59.44 s`, `gate : GREEN`.
`Full` tier: `tags : ... perf`, `result : 789 / 789 passed, 0 failed, 0
incomplete`, `wall : 46.75 s`, `gate : GREEN`. Both: 223 files verified, 35 of
35 classes loaded, `native kernel : BUILT`, warning inventory empty. Predicted
773 and 789 in writing before the run.

**ONE LINE IN BOTH LOGS IS NOT THIS REPOSITORY'S, and it is reported rather
than tidied away**: `FILES SKIPPED BY DISCOVERY (1) - tOrbitintegration: not a
classdef`. An EMPTY, untracked `tests/tOrbitintegration.m` sits in this working
copy, dated 07:05 the same day. It is precisely the case S1 built the skip line
for; it does not touch the verdict; and a session does not delete a file it did
not write.

**AND TWO NUMBERS THE RECORD WAS WAITING FOR.** `tNative: the two kernels agree
to 1.00 ulp` - the second observation D-130 asked for, on a second machine
(CI's runner is `A8`, R2026a Update 5). And the `tStep` "MEX ceiling" column
read `74629149425156480.00x` on the zero-cost row and `76412574877595200.00x`
on the two-body row: the THIRD observation of D-109's diagnosis, and the first
in which a row with a real force model broke too, because at 16.97 us a step
the two-body evaluation also rounds to 100.0 per cent overhead. The fix stays
owed (D-133).

**D-133 THE SCOPE OF ROUND 4, FROZEN BEFORE THE FIRST LINE OF CODE.**

IN: (1) `Binding = "native"` made real - `gjToolbox.propagate` steps every
span of a native run through `csrc/gj_arc.c` (D-134); (2) the C step reports the
two diagnostics only a step can see (D-135); (3) the budget charged with what
the kernel spent (D-136); (4) `Plan.Engine` (D-137); (5) the refusals of D-134,
D-138 and D-139, each by name; (6) the local verdict on both tiers, before
(D-132) and after this round; (7) the ulp band, from an experiment (D-141), in
its own commit; (8) `doc/theory.pdf` through `buildtool doc` with a real
`pdflatex`, in its own commit.

OUT, each for a reason. The `tStep` MEX-ceiling column (D-109): redesigning a
perf diagnostic is a round of its own and would make this round's `Full` log
unreadable against the last. The D-100 structural-lint rule: a lint rule is
fault-injected against a planted defect, and that is a round of its own. The
event-location defect D-142 finds: a fix changes what every `propagate` call
with `Events` returns, which is not this issue. And a native Encke run, native
variational equations, a native `OutputFcn`, a native `"auto"` corrector and a
native startup: refused by name, not built.

**D-134 THE ENGINE IS CHOSEN PER RUN, NOT PER SPAN, AND THE RULE IS ONE
SENTENCE.** *A run steps in C exactly when its dynamics was built with
`Binding = "native"`; the plan then refuses, before any force evaluation and by
name, every option the C arc cannot honour.*

There is no per-span choice and no fallback. The alternative - native where
possible, MATLAB where some option needs it - is the shape in which a run's
arithmetic and cost depend on an option nobody connected to either, which is
exactly what D-112 forbade `"auto"` from doing. A native run is native in all of
its stepping or it does not start.

What stays MATLAB in a native run is what stays MATLAB in every run and needs
no call per step: the startup, every reseed at a breakpoint, event location,
the smoothness monitor, the output selection and `eval`. Each reads the state or
the history a span ended with, and `gjToolbox.nativeState` hands that back in
`coreStep`'s layout. **The force model is the entry on both sides.** Every
evaluation the MATLAB side makes goes through `gj_stepper('accel', ...)` on the
same entry the arc calls (D-125), so a native run evaluates one model and not
two.

What the C arc cannot honour, and why each is a refusal rather than a quiet
MATLAB span:

* `Variational` other than `"none"`. The transition columns are advanced by
  `Gr` and `Gv` inside `gjToolbox.modelVariational`, in MATLAB, and
  `csrc/gj_native.h` has no place for a gradient.
* A non-empty `OutputFcn`. It is one MATLAB call per step, and that round trip
  is what D-74 measured as costing more than the port saves.
* `CorrectorIters = "auto"`. It decides inside the step, iteration by
  iteration, whether to stop; the arc takes a fixed count. Fixed PECE and PECEC
  ARE served (D-135), which is what issue #31 asks for.
* A `gjToolbox.Budget` with a finite `MaxEvals`. That ceiling is enforced per
  evaluation and a native span is charged once it returns (D-136), so it would
  be checked after it had been spent. `Options.MaxForceEvals`, which the plan
  checks before anything is spent, works for both engines.
* An Encke source, refused at construction (D-138).
* And `gjToolbox.altStormerCowell` and `gjToolbox.altIrkGauss` refuse a native
  plan: they step formulations the C kernel does not implement.

The run-level refusals are `gjToolbox:plan:native`, raised by
`gjToolbox.corePlanLayout`, which is where "an invalid run errors before
anything is paid for" already lives. The new kernel function
`gjToolbox.coreStepNative` refuses its own unservable arguments as well
(`gjToolbox:step:native`), because it is public and a direct caller never passes
through a plan.

**EVENTS ARE SERVED, NOT REFUSED**, because `propagate` locates them from the
state a span ended in and that state comes back in the identical layout; a test
compares the events the two engines find. Checking that sentence is what found
D-142.

**D-135 THE C STEP NOW REPORTS THE TWO NUMBERS ONLY A STEP CAN SEE.**
`coreStep` forms two diagnostics from values that exist only inside the step:
the local error, `cP * (r_corr - r_pred)`, and the corrector contraction factor.
`gj_arc.c` returned neither, and a native `Solution` reading `LteMax = 0` would
be the silent hollowing rule R4 forbids.

So `gj_step` keeps a copy of the predictor and commits two scalars with the
step, never before it: the GAP, `max |r_corr - r_pred|` over the block, and
THETA, the worst contraction sample of that step under D-58's rule - sampled
from the second corrector iterate on, and only while the previous delta is
above `8 * eps * max |r|`. `gj_arc.c` files the gap into a per-step history and
keeps the worst theta; the gateway returns both as `Gap` and `Report.Theta`.

**THE MILNE CONSTANT DOES NOT CROSS INTO C.** The kernel reports the gap and
`gjToolbox.coreStepNative` turns it into the error through `gjToolbox.coreLte`,
the one authority for `vCorrect / (rPredict - rCorrect)`. From the same
`r_pred` and `r_corr` that is the IDENTICAL number `coreStep` forms, not a close
one: subtraction, `abs` and `max` are exact; rounding is symmetric about zero,
so `|fl(c*d)| = fl(|c|*|d|)`; and rounding is monotone, so the maximum of the
rounded products is the rounded product of the maximum.

**THE D-58 FLOOR DOES CROSS**, because theta needs it at every iteration, and
exporting every iterate so that MATLAB could apply the rule would ship
`2 * iters - 1` numbers a step to compute one. Its factor of eight is then a
cross-language literal, and the mirror compares the two mechanically, as it
already does the ABI version.

What the two engines' diagnostics can then be asked to agree to is set by their
trajectories and not by the diagnostic arithmetic, and the tests say so.

**D-136 THE BUDGET IS CHARGED WITH WHAT THE KERNEL SPENT, BY THE ONE RULE
`accel` USES.** The arc never calls `dyn.accel`, so without a charge the
`Budget` would read the startup and nothing else. `gjToolbox.Dynamics.charge`
counts evaluations made outside the adapter through the same `CountMode` rule
`accel` applies: the private counter now takes the call count as an argument,
rather than a second copy of its switch growing beside it (rule R1), and the
hot path pays one scalar multiply for that.

`coreStepNative` charges the kernel's report after every span and BEFORE it
raises anything: one predictor evaluation per step attempted, the remainder to
the corrector. A span refused at its seventh evaluation therefore reads
`predictor 4, corrector 3` on the caller's counter, not zero. D-127's integer
claim is asserted where a user reads it: the same arc through `propagate` with
both engines yields the identical `Diagnostics.ForceEvals`, phase by phase, and
two evaluations a step under PECE and three under PECEC.

**D-137 THE PLAN NAMES THE ENGINE, AND `propagate` READS IT FROM THERE.**
`gjToolbox.Plan` gains a required, immutable `Engine`, `"matlab"` or
`"native"`, set by `corePlanLayout` from the dynamics' resolved binding and
printed by `summary()`. `propagate` chooses its stepper from `plan.Engine` once,
before the loop - decision Q1's rule, no mode branch inside the stepping loop -
so what the plan says is what runs, and the `Solution` stores the plan that says
it. `Solution.report()` prints the engine, read from that stored plan (rule R3).

**D-138 ENCKE IS REFUSED WITH THE NATIVE BINDING, BY NAME, AT CONSTRUCTION.**
`gjToolbox.EnckeSource` integrates the deviation from a conic: its acceleration
is formed in MATLAB around the inner model on every evaluation, and the conic
is re-osculated through the per-step hook. A native entry evaluates the total
force and the C arc has no hook. The refusal is `gjToolbox:dynamics:binding`,
raised when `gjToolbox.Dynamics` is constructed round an `EnckeSource` with
`Binding = "native"` - checked before the kernel, because like a malformed entry
(D-112) it is the caller's actionable defect and does not depend on the build.
An Encke run whose INNER dynamics is native stays a MATLAB-stepped run
evaluating a native model, which is honest, and its plan says `"matlab"`.
`gjToolbox.VariationalSource` is refused at the same place for the same kind
of reason - it advances its extra columns with the gradient, in MATLAB - so the
two wrappers share one helper and one sentence rather than one of them being
caught later, at `prepare()`, by a message about a missing entry.

**D-139 AN UNBUILT TREE REFUSES AT CONSTRUCTION, AND `"auto"` STILL NEVER
PICKS NATIVE.** D-122 settled what the GATE does about an absent kernel. A RUN
is a different question: a run that asked for `"native"` and quietly got MATLAB
would hand back the interpreter's speed under the native path's name (D-112).
`gjToolbox.Dynamics(src, Binding = "native")` raises `gjToolbox:native:notBuilt`
on a tree without the MEX, through `gjToolbox.nativeStepper("require")`, so the
sentence saying how to build it stays in one file. D-112's refusal "until the
kernel exists" is superseded, and its two tests are rewritten to assert in both
worlds, as every native test does.

**D-140 THE ENTRY IS BOUND AT `prepare()`, BECAUSE THE CONTRACT SAYS IT DOES NOT
EXIST BEFORE THEN.** Round 1 made the lifetime rule normative: a native entry is
built inside `prepare()` and never in a constructor. So construction checks only
what can exist - the word, the kernel, the Encke refusal, and the well-formedness
of an entry published early - and `Dynamics.prepare()` is where the entry is
required, checked against the run's `n` by `checkNativeEntry`, and bound. A
prepared source that publishes none is refused there, by name. An evaluation
asked of a native dynamics before `prepare()` raises
`gjToolbox:dynamics:notPrepared` rather than following an address that does not
exist yet.

**D-141 THE BAND GOES FROM 8 TO 2, AND WHAT MOVED IT IS AN EXPERIMENT, NOT A
SECOND POINT.** D-130 held a factor of eight back for "BLAS association". Two
machines reading 1.00 would not by themselves justify moving it: both run
MATLAB's own BLAS on x86-64, and nothing here says whether they associate a
nine-term contraction differently. So the association was varied deliberately.
In a scratch copy of `coreStep`, never committed, the contraction `Aw * perm`
was replaced by five explicit sums, and tNative's 200-step comparison was run
for each against the native arc:

    BLAS  1    forward  1    backward  1    smallest first  1
    largest first  0    pairwise  1                  (ulp)

**Every association reads one ulp, and one reads none.** The figure is not set
by the association at all: over 200 steps the two kernels land on the
instrument's quantum. And it IS a quantum: a difference at the block's largest
element is a whole number of ulps of that element, so 1.00 is the smallest
nonzero value the instrument can report there.

A band of 2 admits the next quantum - which a rounding the experiment did not
vary could plausibly add, a fused multiply-add on a machine whose BLAS uses one
- and fails at the third. Eight would pass an eightfold regression in silence,
and D-130's own sentence about 64 applies to it with the numbers changed.

**D-142 A FINDING, NOT THIS ROUND'S TO FIX: `propagate` LOCATES EVENTS ONLY IN
THE LAST STEP OF EACH SEGMENT.** `gjToolbox.coreEvents` examines "the step that
may contain the event" - the newest step of the state it is handed - and
`propagate` hands it the state once per segment, after `coreStep` has run to the
boundary. On an arc with no breakpoints only the final step is ever examined.

Measured on this tier: two-body, 5 per cent above circular speed at 6878 km,
period 6676.6 s, an apogee detector as `Events`, a span of 16 200 s containing
apogees near 3338 s and 10 015 s. **`sol.Events.T` came back empty.**
`tEvents` places its apogee "inside the LAST step" and says why, so the kernel
is tested and the driver's use of it is not. That is rule R4's worst shape: a
run that asked for events and silently got none, with nothing in the result to
say so. Recorded here for a round of its own and deliberately not fixed in one
whose subject is the stepping engine, because the fix changes what every
`propagate` call with `Events` returns.

*(Fixed by D-153 and D-154, §5a.3k, 2026-09-15.)*

**D-143 EVERY NEW CHECK WAS FAULT-INJECTED, AND THE KERNEL'S UNBUILT BRANCHES
WERE RUN FOR THE FIRST TIME ANYWHERE.** Tier A can do the one thing neither CI
tier can: CI builds the kernel before the gate, so the "not built" branch of
every native test has never executed. Here the MEX was moved aside, the five
affected classes run - all 22 of `tNative`, the six native and charge tests of
`tGjDynamics`, the refusal tests of `tStormerCowell` and `tIrkGauss`, and
`tPlan`'s summary, 33 tests - and every one passed; the MEX was then put back
and `available` read true again.

The defects planted, one at a time, each against the whole of its class, and
what fired - nothing else did:

    C (the mirror, TestNativeKernel)
      gap measured before the corrector    -> the gap-against-the-mirror test
      contraction floor factor 80          -> the cross-language floor test
      prev never updated, no theta sample  -> the PECEC theta test
      gap and theta zeroed at step start   -> both atomicity tests
    MATLAB (tNative, tGjDynamics)
      propagate ignores Plan.Engine        -> the engine-is-the-kernel test,
                                              and the mid-span refusal test
      the whole report charged as predictor-> the phase-by-phase count test,
                                              and the mid-span refusal test
      raised before charged                -> the mid-span refusal test
      the gap reported without Milne's
        constant                           -> the through-propagate test
      the contraction factor dropped       -> the PECEC contraction test
      no refusal of a Budget ceiling       -> the refusals test
      release() does not rebind            -> the prepare-to-release test
      charge() bypasses CountMode          -> the charge-rule test

**ONE OF THEM EXISTS BECAUSE THE FIRST DRAFT COULD NOT SEE A DEFECT.** A
`propagate` that read `"native"` from the plan and stepped in MATLAB anyway
would pass every agreement test, because the MATLAB kernel agrees with itself.
What cannot be faked is identity: `tThePlansEngineIsTheKernelThatRanBitForBit`
requires the native run's stepped history to be `gj_arc.c`'s own output from
the same startup state, bit for bit, and the MATLAB run's to be `coreStep`'s.
It has something to tell apart because the two kernels differ on that arc - the
velocity by one ulp. Measured identities along the way: native `propagate`
equals the C kernel bitwise, MATLAB `propagate` equals `coreStep` bitwise, and
at order 4 and 120 s the C gap and theta equal the mirror's to the last bit.

**D-144 THE COUNT, PREDICTED BEFORE THE GATE RUNS**, from the declared tests,
reconciled three ways. *Individual classes were run during development - Tier A
is where the tests were written - and the prediction below is of the gate.*

By class: `tNative` 9 -> 22, +13 (unit +1, contract +9, precision +3);
`tGjDynamics` 31 -> 32, +1 (contract). Two of `tGjDynamics`' tests were
rewritten in place (D-139, D-140) and `tPlan`, `tStormerCowell` and `tIrkGauss`
gained assertions inside existing tests, so none of those moves a count. By tag:
contract +10, precision +3, unit +1, perf 0, which is +14 again. Every added tag
is in the default selection, so both tiers move by the same fourteen.

**787 on the default tier and 803 on `Full`. 35 classes loaded, 226 files in the
manifest** (223 plus `coreStepNative.m`, its reference page, and
`tests/nativeJ2Source.m`). The mirror: 152, of which the 15 in
`TestNativeKernel` are three more than round 3's.

**AND TWO FINDINGS FROM THIS TIER THAT ARE NOT THIS ROUND'S CODE.** The mirror's
`TestKeplerOracle.test_round_trip` fails on this machine - `3.11e-11` against
its `1e-11`, hyperbolic `e = 1.5` at `dt = 432000 s` - and fails identically on
untouched `main` in a scratch worktree, under Python 3.13.15 and numpy 2.5.3 on
Windows, where CI runs Python 3.12 on Linux and passes. It is a platform
difference in a tolerance that claims which error dominates, recorded and not
widened. And `doc_sync.py --self-test` plants its defects in the REAL tree and
restores the files with `write_text`, which on Windows rewrites them with CRLF:
content-identical, but `git status` lists them as modified after every
repository check, and a session that restored them from git would discard any
edit of its own they carried - which this session did once, to
`altIrkGauss.m`, and redid.

**D-145 BOTH LOCAL TIERS ARE GREEN ON COMMIT `371b0ac`, AND BOTH PREDICTIONS
WERE EXACT.** Tier A, MATLAB R2026a Update 4 on the local desktop, the kernel built by
`buildtool mex` from this commit's `csrc/`. Quoted from the verdict blocks:

Default tier: `invoked : odeSuite branch 371b0ac (PR #37), Tier A local
(...), round 4, predicted 787`, `tags : unit property contract precision
regression`, `result : 787 / 787 passed, 0 failed, 0 incomplete`, `wall :
56.82 s`, `gate : GREEN`. `Full` tier: `result : 803 / 803 passed, 0 failed, 0
incomplete`, `wall : 47.13 s`, `gate : GREEN`. Both: 226 files verified, 35 of
35 classes loaded, `native kernel : BUILT`, warning inventory empty,
`tGjDynamics 33/33` (32 declared, one of them parameterised twice), `tNative
22/22`, and no skip line - the empty file D-132 reported was moved out of the
working copy for the length of the round, because `make_manifest.py` walks the
tree and would otherwise have shipped it, and is put back afterwards.

`tNative: the two kernels agree to 1.00 ulp` and `through propagate the engines
agree to 1.00 ulp`, both now against a band of 2. **And the `tStep` "MEX ceiling"
column read `75628948542432736.00x` on the zero-cost row and `2541.00x` on the
two-body row** - the fourth observation of D-109, on the same machine and 45
minutes after D-132's `76412574877595200.00x` for the same two-body row. A column
whose value moves by thirteen orders of magnitude between two runs of the same
arithmetic is measuring its own denominator. The fix stays owed, as D-133 says.

**D-146 `doc/theory.pdf` HAS BEEN THROUGH LaTeX, THROUGH `buildtool doc`, FOR
THE FIRST TIME IN ANY SESSION.** D-105 fixed the doc task to run `pdflatex`
twice and that fix had never executed. It has now: `pdflatex` is not on this
machine's Windows path, so a two-line `pdflatex.cmd` in the session scratchpad,
forwarding to TeX Live 2025 (pdfTeX 1.40.28) in WSL Ubuntu 26.04, was put at
the front of `PATH` for that MATLAB session only. `iHasPdflatex` found it and the
task ran unmodified, from clean - every `doc/theory.*` output deleted first:

    ok    generated 65 reference page(s) into toolbox/doc/html.
    ok    built doc/theory.pdf.
    PASS  doc: documentation regenerated.

The PDF has 11 pages; the log has zero `undefined` references; the extracted text
contains no `??`; and the contents page is populated, 44 entries in
`theory.toc`. Those are exactly the two symptoms D-105 diagnosed - an empty
contents page and seven `??` - absent. **The reference pages the same task
regenerated were byte-for-byte what is committed**, apart from the line endings
the Windows writer chose, which is the content check S6 asks for. The PDF is not
committed: `doc/theory.pdf` is a build output. *(It is meant to be ignored, and
is not: see the note on `.gitignore` in D-147.)*

**D-147 BOTH CI TIERS ARE GREEN ON COMMIT `371b0ac`, SO THE TWO TIERS AGREE.**
Quoted from the verdict blocks, MATLAB R2026a Update 5 on the self-hosted runner
`A8`, after `PASS mex: the gateway builds, loads, answers and evaluates.`

Default tier, run 34895623820: `invoked : CI`, `tags : unit property contract
precision regression`, `result : 787 / 787 passed, 0 failed, 0 incomplete`,
`wall : 96.18 s`, `gate : GREEN`. `Full` tier, run 34895661530, same commit:
`tags : ... perf`, `result : 803 / 803 passed, 0 failed, 0 incomplete`, `wall :
101.17 s`, `gate : GREEN`. Both: `manifest OK, 226 file(s) verified`, `LOADED
(35 of 35)`, `WARNINGS : none`, `STATIC : OK`, `tNative 22/22`, the static job
and the mirror green on Linux with the new C built by gcc.

**Four runs, one count each, all four predicted in writing before any of them
started (D-144).** And on `A8` as on the local desktop: `tNative: the two kernels
agree to 1.00 ulp` and `through propagate the engines agree to 1.00 ulp`,
against the band of 2 D-141 set - the tightened band holds on both machines the
record has observed. CI's `tStep` table read `125254112836428240.00x` and
`80551382935148704.00x` in the MEX-ceiling column: D-109's fifth observation.

**THE LOCAL TIER AND CI DO NOT DISAGREE ON ANYTHING THIS ROUND ASSERTS.** What
the two tiers still do not cover equally is said, rather than left to be
inferred: CI builds the kernel first, so CI has never run a "not built" branch;
the local tier ran them all with the MEX moved aside (D-143). The one thing that
separates the tiers is outside the gate - the mirror's Kepler round trip fails
under Windows Python and passes on CI's Linux (D-144).

**AND A FINDING ABOUT THE REPOSITORY, NOT THE CODE.** `.gitignore` carries its
comments on the same line as the pattern - `doc/theory.pdf   # generated from
doc/theory.tex` - and git has no trailing-comment syntax, so the spaces and the
comment are part of the pattern and it matches nothing. `git check-ignore -v`
reports `*.mex*` and `doc/theory.aux`, which have no trailing comment, and is
silent on `tests/last_run.txt`, `doc/theory.pdf`, `release/`, `doc/coverage/`,
`doc/benchmarks.md` and `buildstamp.txt`. That is why `tests/last_run.txt` has
shown as untracked in every session. Recorded here for its own change - a change
to the workflow is never mixed with anything else.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**

* **Issue #31 is complete with this round.** Its three parts - the contract
  (round 1), the stepper (round 2), the comparison (round 3) and the path through
  `propagate` (this round) - are all built and green on both tiers of both kinds.
  A consumer builds a source whose `prepare()` publishes a `NativeEntry` and
  whose `release()` empties it; `tests/nativeJ2Source.m` is the worked example.
* **"native" is a run-level choice with refusals, not a speed switch.** A run
  asking for the state transition matrix, an `OutputFcn`, `"auto"` or a
  `Budget` ceiling is refused before it starts (D-134). Lifting any of those is
  a C change with its own decision, not a MATLAB fallback.
* **Three Windows traps cost this round time.** `buildtool mex` finds MinGW
  only with `MW_MINGW64_LOC` set to the support package
  (`...\SupportPackages\R2026a\3P.instrset\mingw_w64.instrset`) - set it for the
  session, do not write preferences. `doc_sync.py`'s self-test and parts of
  `test_l0_mirror.py` rewrite tracked files with CRLF, so check
  `git diff --ignore-cr-at-eol` BEFORE restoring anything from git. And
  `make_manifest.py` walks the tree, so a stray untracked file in `toolbox/` or
  `tests/` goes into the manifest and fails CI's check.
* **Owed, each for a round of its own:** the event-location defect (D-142), the
  `tStep` MEX-ceiling column (D-109), the D-100 lint rule, the `.gitignore`
  patterns (D-147).

---

## 5a.3j THE `.gitignore` PATTERNS, D-148 to D-151
## *(2026-09-15)*

*A change to the workflow, in a pull request of its own. It discharges the
`.gitignore` item D-147 left owed and touches no source and no test. D-148 was
written before the gate ran; D-149 is the verdict. D-150 and D-151 are the
check that keeps it fixed, in a second pull request stacked on the first.*

**D-148 EVERY BUILD AND RUN OUTPUT IS IGNORED, `tests/last_run.txt` INCLUDED,
AND A COMMENT IN `.gitignore` IS A LINE OF ITS OWN.**

*Whether `tests/last_run.txt` is meant to be ignored was decided first, because
the fix makes it so.* It is. S1 makes it the only artefact a review **reads**,
and nothing makes it one a commit carries: S3 step 3 has it uploaded, CI uploads
it as the `last_run` artefact and never commits, and `make_manifest.py` leaves
it out because the run that verifies the manifest rewrites it. A committed copy
would be the record of some earlier run sitting beside the tree of a later
commit - a second record, which S1 exists to prevent. It has never been
committed, on any branch (`git log --all` on the path is empty). The
`.gitignore` line always said so; the trailing comment kept it from working.

*The fix.* Each of the six comments moved onto its own line above its pattern:
`release/`, `tests/last_run.txt`, `doc/coverage/`, `doc/theory.pdf`,
`doc/benchmarks.md`, `toolbox/+gjToolbox/buildstamp.txt`. One pattern was
missing outright and is added, `doc/theory.toc`: the two-pass build of D-105
writes it beside `.aux`, `.log` and `.out`, and D-146's build left one in the
working copy it ran in. A header comment in the file now says why a comment
may not trail a pattern.

*Measured, and the check fault-injected on the broken file first.* Stand-in
files were written at all ten paths. **Before**: `git status` listed six
untracked entries and `git check-ignore -v` printed nothing, exit 1.
**After**: `check-ignore -v` names the matching line for all ten, exit 0; `git
status` shows only `.gitignore` modified, and `--ignored` shows the stand-ins.
The stand-ins were then deleted. **Nothing that is committed became ignored**:
`git ls-files -ci --exclude-standard` is empty, and `check-ignore --no-index`
is silent on `toolbox/doc/html/index.html`, a page not yet generated in that
folder, `docs_src/MANIFEST.txt`, `doc/theory.tex`, `doc/.gitkeep`, a new
`tests/t*.m` and `csrc/gj_native.h`.

*The manifest.* `.gitignore` is not in it: the suffix list covers named
extensions, and a dotfile has none. It is regenerated all the same, because
this entry changes the handover, which is. **Predicted before the gate: 226
files verified; `787 / 787` default and `803 / 803` `Full`, 35 of 35 classes**,
the D-147 counts unchanged, since no test and no toolbox file moved.

*Not built here.* Nothing checks `.gitignore` for a trailing comment, so this
defect could come back unnoticed. A check for it would be a new check with a
fault injection of its own, and belongs in a change of its own.

**D-149 COMMIT `4400c9a` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
ALL THREE AS PREDICTED IN D-148.**

Local tier A: MATLAB R2026a Update 4 on the local desktop, `matlab -batch` over
the folder the branch was built from, the kernel built first with `buildtool
mex` as CI does. Default: `tags : unit property contract precision
regression`, `result : 787 / 787 passed, 0 failed, 0 incomplete`, `wall :
54.57 s`, `gate : GREEN`. `Full`: `tags : ... perf`, `result : 803 / 803
passed, 0 failed, 0 incomplete`, `wall : 52.49 s`, `gate : GREEN`. Both: 226
files verified, 35 of 35 classes loaded, `native kernel : BUILT`, warning
inventory `none`.

CI, run 34937393104, same commit: `invoked : CI`, default tags, `result : 787 /
787 passed, 0 failed, 0 incomplete`, `wall : 103.73 s`, `gate : GREEN`;
`manifest OK, 226 file(s) verified`, `LOADED (35 of 35)`, `WARNINGS : none`,
`STATIC : OK`, `tNative 22/22`; the static job and the mirror green. The `Full`
tier was not dispatched on CI: it adds only `perf`, and nothing this change
touches can move a timing. That is the one cell of the four left empty, and it
is said here rather than inferred from its absence.

**AND THE FIX SEEN WORKING ON A REAL RUN, NOT ONLY ON STAND-INS.** The local
default run wrote `tests/last_run.txt` at its default path. Afterwards `git
status --porcelain` printed nothing, and `--ignored` listed exactly
`tests/last_run.txt`, the freshly built `gj_stepper.mexw64` and
`tools/python/__pycache__/`. Before D-148 the first of those was the untracked
file every session saw.

**D-150 A `.gitignore` PATTERN THAT MATCHES NOTHING FAILS THE REPOSITORY
CHECKS, AND GIT IS THE INSTRUMENT THAT SAYS SO.** *Written before the code, as
a statement of what will be true; the check D-148 left unbuilt, in a pull
request of its own, stacked on D-148's because on a tree without that fix it
is red by construction.*

A dead pattern is invisible: git says nothing, and the file it was meant to
hide shows as untracked, which looks deliberate. Six patterns stayed dead that
way from L0 until D-148. So `TestRepository` gains two checks, and they look at
different things on purpose.

* **The text.** No pattern line of `.gitignore` contains whitespace followed by
  `#`. A line is a comment only when `#` is its first character. This check
  names the defect that actually shipped, and says how to fix it.
* **git, not this repository's reading of gitignore syntax.** Each pattern
  line is written *alone* into the `.gitignore` of a scratch repository, and
  `git check-ignore -v --no-index` must report that line for the path the line
  was written for. That path is the first word of the line, with a leading `/`
  dropped, `*` and `?` read as `x`, and a file placed inside a folder pattern.
  *Alone*, because git reports only the last matching line, so a dead pattern
  could hide behind a live one that overlaps it. A line the check cannot turn
  into a path - a negation, an escape, a bracket class - is **reported, not
  skipped**, so a new kind of pattern shows that the check has not learned it
  yet. Without `git` on the path the check is skipped with a reason; CI's
  static job has it.

Both are fault-injected in the same change. They must fire on the `.gitignore`
from before D-148, kept verbatim as a fixture, naming exactly the six lines
D-147 listed, and they must be silent on the current file. The git check must
also fire on a line the text check cannot see. The checks live in
`tools/python`, beside the other repository checks, and not in `run_gjToolbox`:
`.gitignore` does not ship and has no line in the manifest, and what it governs
is git, not MATLAB. The MATLAB count therefore cannot move.

*Built, and written after the code and before the gate.*
`repo_checks.gitignore_trailing_comments` and `repo_checks.gitignore_dead_patterns`,
with four tests in `TestRepository`. The first two tests hold the current
`.gitignore` to the two checks. The other two plant the defect: the first
nineteen lines of the pre-D-148 file, verbatim, and for the git check also
`*.out` / ` doc/theory.out` / `!doc/keep.txt`. Its second line is dead with no
`#` in it, and the live `*.out` above it matches the same path; the third
cannot be probed.

**Fault-injected on the tree, not only on the fixture.** With the `.gitignore`
of `d2faee5` put back in the working copy, both tree tests failed, and each
check named exactly lines `[11, 12, 13, 14, 18, 19]`. With the D-148 file
restored (`git diff` on it empty), both were silent over all 22 pattern lines.
**Probing each line alone was measured, not assumed.** In a scratch
repository holding `*.out` and ` doc/theory.out` together, `git check-ignore
-v --no-index doc/theory.out` answers `.gitignore:1:*.out`. A check that only
asked whether the path is ignored would have passed the dead second line.

**Predicted before the gate:** `TestRepository` 34 -> **38**, and the Python
mirror suite on CI's Linux 152 -> **156**. On this Windows desktop the suite
also runs 156, with the Kepler round trip failing as it does on untouched
`main` (D-144). The MATLAB gate is unchanged: **226 files, `787 / 787`
default, `803 / 803` `Full`, 35 of 35 classes**.

**D-151 COMMIT `a89327d` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AND EVERY COUNT D-150 PREDICTED WAS THE COUNT.**

Local tier A: MATLAB R2026a Update 4 on the local desktop, `matlab -batch`, the
kernel built first. Default: `result : 787 / 787 passed, 0 failed, 0
incomplete`, `wall : 50.55 s`, `gate : GREEN`. `Full`: `tags : ... perf`,
`result : 803 / 803 passed, 0 failed, 0 incomplete`, `wall : 42.14 s`, `gate :
GREEN`. Both: 226 files verified, 35 of 35 classes loaded, `native kernel :
BUILT`, warning inventory `none`.

CI, run 34943345278, same commit. Static job: `TestRepository` `Ran 38 tests`,
OK; the mirror suite on Linux `Ran 156 tests`, OK. All four new tests report
`... ok` in both, none of them skipped, so CI's git was the instrument. MATLAB
gate: `invoked : CI`, default tags, `result : 787 / 787 passed, 0 failed, 0
incomplete`, `wall : 97.62 s`, `gate : GREEN`; `manifest OK, 226 file(s)
verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`. The `Full`
tier was not dispatched on CI, for D-149's reason: nothing here can move a
timing.

*(Rebased before it merged, on top of #39: `a89327d` became `26c81e8`, and the
head `e6816b7` became `40b9ceb`. Each commit's own change is identical. Only
the manifest was regenerated; the handover merged without conflict. CI run
34962148046 is green on `40b9ceb` at `792 / 792`, the count after #39, with
`TestRepository` 38 and the mirror 156. The local tiers were not rerun.
2026-09-15.)*

---

## 5a.3k EVENT LOCATION OVER THE WHOLE ARC, D-152 to D-156
## *(2026-09-15)*

*D-152 records what was measured before anything moved, and freezes the scope.
D-153 and D-154 were written BEFORE the code, as statements of what will be
true, and the code is built to them; D-155 was written after the code and
before the gate, and D-156 is the verdicts. D-148 and D-149 are held by the open
`.gitignore` pull request, which was still recording verdicts when this round
began; D-150 and D-151 are left to it, so that neither pull request has to
renumber the other's decisions. This section follows that one.*

**D-152 THE DEFECT, REPRODUCED ON THIS TIER BEFORE ANYTHING MOVED, AND THE
SCOPE, FROZEN.** Tier A: MATLAB R2026a on the local desktop, driving the
worktree the branch is built from, the kernel built by `buildtool mex` from
`d2faee5`'s `csrc/` (`PASS mex`, `native available: 1`).

D-142's arc - two-body, `r0 = [6878e3; 0; 0]`, 5 per cent above circular speed,
period 6676.557 s, `Events = @(t, r, v) deal(dot(r, v), 0, -1)`, span
`[0 16200]`, order 8, h = 60 s - returned `sol.Events.T = zeros(1,0)` against
apogees at 3338.278 s and 10014.835 s. **And the shipped example says so
itself**: `gjExample05Events`, one period from perigee, printed `events
located: 0`, and its terminal run printed `terminal run stopped after 486 nodes
of 485` - it ran to the end. `tExamples` runs the example and asserts that it
runs, which it did.

The number the fix has to reproduce was measured through the OLD path, by
ending one arc inside each apogee's step: located at 3338.278429106 s and
10014.835287323 s, **2.8e-9 s and 1.3e-8 s** from the analytic half periods.
That error is the integration's and not the locator's: the position against
`gjToolbox.referenceKepler` at the two step ends is 3.6e-5 m and 8.9e-5 m, and
8.9e-5 m over the apogee speed of 6507 m/s is 1.4e-8 s. The locator's own
tolerance, 4 eps on sigma, is 5e-14 s at h = 60 s.

IN: (1) `gjToolbox.propagate` examines every interval of the arc it reports -
the startup's nodes, every stepped node, every restart's stencil - for both
engines (D-153); (2) a terminal event ends the run at the node closing its step
(D-154); (3) the scan form of `gjToolbox.coreEvents` both of those need; (4)
tests that fail on the present code, and the three existing tests whose
comments record the defect as the design (`tEvents`, `tEncke`, `tNative`); (5)
the example, the theory text and the regenerated reference pages; (6) the
verdicts.

OUT, each for a reason. The single-step form of `coreEvents` is unchanged, its
interpolated left bracket included: D-153 says why that bracket is a reason for
the scan not to use it, and a direct caller who has only one state has no
stored node to use instead. The plan's force-evaluation prediction grows no
term for terminal events (D-154). D-109, the D-100 lint rule and D-148 are
rounds of their own.

**D-153 THE EVENT FUNCTION IS EVALUATED ONCE AT EVERY NODE THE SOLUTION
REPORTS, AND A STEP IS REFINED EXACTLY WHEN ITS TWO VALUES CROSS.** *Every
interval of the reported arc is examined once, from the node values taken in
order; a step whose two values change sign in the direction asked for is
refined by Brent's method on the interpolant of the window that closed that
step; and the sequence runs unbroken across spans, reseeds and Encke
rectifications.*

**WHERE THE WINDOW COMES FROM, AND WHY BOTH ENGINES SERVE IT.** A node the
stepper produced lies after the state its span STARTED from, and the window
that closed it is that state's window with the span's first k accelerations
pushed in - an index computation with no arithmetic in it. Both engines return
the history in one layout, and the acceleration each reports for a step is the
one committed to the ring: `coreStep` writes `A1` to `Aw(:, newSlot)` and to
the history, and `gj_arc.c` copies its history row from `Aw[newest]`. The
reconstructed window is therefore bitwise the one the kernel held, and
`gjToolbox.coreInterpolant`, which reads any window oldest-first, returns what
it would have returned if it had been called after that step. A node a startup
or a restart produced lies inside that stencil's own window, and is served by
that window with the interpolant's base moved to it - `coreInterpolant`'s
`Base`, which exists for exactly this.

**D-134's SENTENCE IS SUPERSEDED.** Events are served for the native engine
because `propagate` locates them from the state a span STARTED in and the
history the span returned - both identical in layout for the two engines - and
not "from the state a span ended in". Locating from the state a span ended in
is D-142.

**WHY AFTER THE SPAN AND NOT INSIDE THE STEPPING LOOP.** The native arc has no
per-step hook, and D-74 measured a MATLAB call per step as costing more than
the port saves. A locator inside the loop would make `Events` a MATLAB-engine
option, and the two engines' event lists could no longer be compared. After the
span, one code path serves both.

**WHY THE LEFT BRACKET IS THE STORED NODE AND NOT THE INTERPOLANT.** The
single-step form evaluates its left bracket on the interpolant at sigma = -1,
which reproduces the previous node to the interpolation error (8.7e-13 relative
in the window's last interval, D-08) and not to the bit. Applied step after
step, a crossing within that error of a node would be seen by both of its steps
or by neither, according to how two roundings fell. With one value per node,
every sign change between consecutive values is examined exactly once, by
construction. The refinement agrees with the right bracket bitwise, because
the interpolant at sigma = 0 returns its base node exactly (D-08); with the left
it agrees to the interpolation error, which can move a root by that error and
cannot lose one.

**THE COST**: one event-function call per reported node, the refinement where a
step crosses - about eight calls per event (L4.6) - and still no force
evaluation, which `tLocatingEventsCostsNoForceEvaluations` measures. The old
path paid two calls per segment and looked nowhere between them.

**THE SCAN IS A FORM OF `coreEvents` (`Span`, `Scan`), NOT A FUNCTION OF ITS
OWN**, because the refinement - Brent, the direction filter, the signature
checks - has one authority, and a second file would carry a second copy of it
(rule R1). It refuses by name, `gjToolbox:events:span`, a span that does not
continue the sequence it was handed or that reaches outside its window: a gap
there is an interval nobody examined, which is D-142 again.

**D-154 A TERMINAL EVENT ENDS THE RUN AT THE NODE THAT CLOSES ITS STEP, AND THE
STEPS FROM THE START OF ITS SPAN TO THAT NODE ARE TAKEN AGAIN.** *The run ends
at the first node at or after the terminal event at which the kernel holds a
complete state: the node that closes the event's step or - inside a startup or
restart stencil, whose nodes converge together - that stencil's top node. The
Solution is then the Solution of the same run whose span ends at that node, bit
for bit, trajectory and sums alike; the one thing that differs is the
force-evaluation count, by the steps taken twice.*

Locating after a span means the stepper has already passed a terminal event
when it is found, and the sums at the node that closes its step - which
`restart()` continues from - exist only inside the stepper. So the driver steps
again, from the state that span started in, with the plan's stepper, to that
node. A stepper is deterministic in its inputs, so the second pass reproduces
the first pass's steps to the bit, and its output replaces the first pass's in
the history and in the diagnostics, which therefore describe the arc reported
and not steps beyond it. The caller's `OutputFcn` is not handed to the second
pass, since it has already seen those steps; the Encke trigger is, and it cannot
fire before the step at which the first pass stopped.

**THE PRICE, STATED RATHER THAN DISCOVERED**: at most one span of stepping
again - with no breakpoints, one arc - charged to the `Budget`, visible in
`Diagnostics.ForceEvals` phase by phase, and identical as an integer for the
two engines. The plan's prediction does not include it. Whether an event is
terminal is known only once the event function has answered, and a prediction
that assumed every event terminal would refuse runs that need nothing of the
kind; `MaxForceEvals` stays what it is, a check on the prediction before
anything is spent. A `Budget` with a finite `MaxEvals` - MATLAB engine only,
D-134 - enforces its ceiling on the second pass as on the first.

REJECTED, each for a reason. (a) Rebuilding the sums at that node by replaying
the compensated accumulators over the history: a third copy of the recurrence
that `coreStep` and `gj_step.c` already carry, and its bitwise agreement with
the C one would be a new cross-language claim to hold. (b) Stepping in bounded
chunks whenever `Events` is set, to bound the second pass: a chunk length with
no authority to set it, a gateway round trip per chunk on the engine that exists
to avoid round trips - and it would still need the second pass. (c) Ending at
the span's end: "stops at the event" would mean up to one arc late, which is
what `gjExample05Events` printed. (d) Ending at the node but keeping the first
pass's sums: `restart()` would continue from a node the trajectory does not end
at.

A LIMITATION, said in the help: a MATLAB-engine `OutputFcn` has been called for
the steps between a terminal event and the end of its span, because they were
taken.

**D-155 WHAT WAS BUILT, WHAT THE NEW TESTS WERE SHOWN TO CATCH, AND THE COUNT,
PREDICTED BEFORE THE GATE.** *Written after the code and before the gate.
Individual classes were run during development through `run_gjToolbox`'s
`Suite`, on this tier.*

**Built.** `gjToolbox.coreEvents` gains the scan form (`Span`, `Scan`, a sixth
output `scan`, the identifier `gjToolbox:events:span`); its step form is the same
arithmetic as before, the refinement moved into a local function both forms
call. `gjToolbox.propagate` scans the startup's stencil (or, on a resume, seeds
the sequence at the node it continues from), every stepper call against the
state that call started from, and every restart's stencil against the reseeded
state, and takes the second pass of D-154. The help of `propagate`, `coreEvents`
and `Options`, three regenerated reference pages, `doc/theory.tex`, and
`gjExample05Events`, which now prints `events located: 1` and `terminal run
stopped after 244 nodes of 485`.

**The smoke measurements the tests pin**, on this tier: D-142's arc locates
both apogees, 2.83e-9 s and 1.29e-8 s from the analytic times - D-152's figures
through the old path, to the digits printed. The terminal apogee run ends at
3360 s, the node closing the step `(3300, 3360]`; its trajectory is the full
run's to the bit, its `Sums` are those of a run over `[0 3360]` to the bit, and
it cost 722 evaluations against the full run's 618: the 104 of the second pass,
two a step for 52 steps. Four time events at 90, 1000, 1830 and 2250 s - inside
the startup, a stepped span, and a restart's stencil after a breakpoint at
1800 s - are located at exactly those times, their states 1.04e-8 m from
`referenceKepler`. On the native fixture the two engines' crossings agree to
the printed digit and their terminal runs end at the same node, charged the
same integers phase by phase.

**The cost, measured**: one day at 60 s on `tNative`'s J2 fixture, 1445 nodes,
30 plane crossings, median of 15 per-repeat ratios. MATLAB engine: 255.8 ms, and
x1.03 with events. Native engine: 11.3 ms, and x1.63 with events - the one
event-function call per node is a MATLAB call, and on the native engine a node
costs little else. That is the price D-153 chose over an in-loop hook the native
arc does not have.

**The new tests, each shown to FAIL on the code this round started from**: a
scratch worktree of `main` with the new test files copied in, run through the
runner. `tEvents` 7 of 12 passed and all five new tests failed;
`tEncke/tEventsSeeTheTotalState` and `tNative/tEventsAreLocatedTheSameWayByBothEngines`,
rewritten to put their crossings mid-arc, failed. **One rewritten test passed on
the defect and was fixed before anything else**:
`tLocatingEventsCostsNoForceEvaluations` had been moved to a whole period, and
the perigee that closes one put a crossing in the last step, where the old
driver looked. It runs to three quarters of a period now, and fails on `main`.

**Every new check fault-injected, one defect at a time, on the new code, the
file restored byte for byte after each** - which tests fired, and nothing else
did:

    F1 no second pass for a terminal event   -> tATerminalEvent..., tNative events
    F2 stepped window not rebuilt            -> tEveryApogee..., tATerminalEvent...
    F3 stencil base left at the newest node  -> tEventsInsideTheStartup...
    F4 scan continuation check removed       -> tAMalformedSpan...
    F5 startup stencil not scanned           -> tTheEventFunctionIsCalledOnce...,
                                                tEventsInsideTheStartup...,
                                                tATerminalEvent...
    F6 restart stencil not scanned           -> tTheEventFunctionIsCalledOnce...,
                                                tEventsInsideTheStartup...
    F7 second pass's output discarded        -> tATerminalEvent..., tNative events
    F8 scan runs on past a terminal event    -> tATerminalEvent..., tNative events

**F3 FIRED NOTHING THE FIRST TIME, and that is recorded rather than smoothed
over.** The stencil test's events were TIME events, whose located time is exact
whatever the interpolant returns, so a base on the wrong node - kilometres of
error in the located state - passed. The test now checks each located state and
velocity against `gjToolbox.referenceKepler`, to three times the arc's own error
at the neighbouring nodes, and F3 fires. F2 is invisible to `tNative`, as it
must be: both engines' windows would be rebuilt by the same wrong index, which
is why the analytic apogee test exists beside the comparison. Not planted: the
left bracket taken from the interpolant instead of the stored node (D-153),
whose symptom needs a crossing within 1e-13 of a node and has no fixture here.
The kernel's unbuilt branches were not re-run with the MEX moved aside:
`tNative`'s "not built" branch of the one test this round rewrote is the line
D-143 ran, unchanged.

**THE COUNT, reconciled three ways.** By class: `tEvents` 7 -> 12, +5 (unit +1,
contract +4); `tEncke` and `tNative` rewrote one test each in place and keep 14
and 22. By tag: contract 232 -> 236, unit 147 -> 148, which is +5 again. Declared
530 -> 535. Every added tag is in the default selection, so both tiers move by
five. **792 on the default tier and 808 on `Full`. 35 classes loaded, 226 files
in the manifest** - no file was added or removed.

**D-156 ALL FOUR TIERS ARE GREEN ON COMMIT `ddca67c`, AND ALL FOUR PREDICTIONS
WERE EXACT.** Quoted from the verdict blocks.

Local, Tier A, MATLAB R2026a Update 4, the kernel built by `buildtool mex` from
this branch's `csrc/`. Default: `invoked : odeSuite branch ddca67c (PR #39), Tier
A local, D-142 round, predicted 792`, `tags : unit property contract precision
regression`, `result : 792 / 792 passed, 0 failed, 0 incomplete`, `wall : 51.46
s`, `gate : GREEN`. `Full`: `result : 808 / 808 passed, 0 failed, 0 incomplete`,
`wall : 42.48 s`, `gate : GREEN`.

CI, MATLAB R2026a Update 5 on the runner `A8`, after `PASS mex: the gateway
builds, loads, answers and evaluates.` Default, run 34939669030: `invoked : CI`,
`result : 792 / 792 passed, 0 failed, 0 incomplete`, `wall : 97.29 s`, `gate :
GREEN`, with the static job and the mirror green. `Full`, run 34939727368, same
commit: `tags : ... perf`, `result : 808 / 808 passed, 0 failed, 0 incomplete`,
`wall : 103.26 s`, `gate : GREEN`.

All four: `226 file(s) verified`, 35 of 35 classes loaded, `WARNINGS : none`,
`STATIC : OK`, `tEvents 12/12`, `tNative 22/22`. On both machines `tNative: the
two kernels agree to 1.00 ulp` and `through propagate the engines agree to 1.00
ulp`, against D-141's band of 2 - this round moved no stepping arithmetic, and
the figure did not move. The decision-only commit `37bc4cb` had run green on CI
at the old count, `787 / 787`, before any code, which is the baseline the five
new tests are counted from.

*(Rebased before it merged, after #38: `ddca67c` became `94733d6`, and the head
`7b35975` became `a73f1c9`. Outside the handover and the manifest the change
is byte-identical. The handover gained 5a.3j ahead of this section, and the
manifest was regenerated at each record commit. CI run 34955157848 is green on
`a73f1c9` at `792 / 792`. The local tiers and CI's `Full` tier were not rerun.
2026-09-15.)*

**`doc/theory.pdf` was built by `buildtool doc`** through the WSL route of D-146,
from the edited `theory.tex`: `ok built doc/theory.pdf`, zero `undefined` in the
log. The same task regenerated 65 reference pages, and exactly the three whose
help blocks changed differ in content from what was committed. The PDF is not
committed.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**

* **D-142 is fixed by this branch and not yet merged.** `gjToolbox.propagate`
  looks for events in every interval of the arc it reports, for both engines,
  at one event-function call per node (D-153). A terminal event now stops a run
  where it says it does, and costs up to one span of stepping again (D-154) -
  a caller comparing `ForceEvals` between a terminal and a non-terminal run will
  see it, and the plan's prediction does not.
* **The numbering has a hole on purpose.** #38 holds D-148 and D-149, D-150 and
  D-151 are left to it, and this section starts at D-152. Both pull requests
  insert their section at the same place and regenerate the manifest, so the
  one merged second needs those two files rebased: keep both sections, `5a.3j`
  before `5a.3k`, and regenerate.
* **A new Windows trap for the manifest.** `gjToolboxSetup()` - and so every gate
  session - writes `toolbox/doc/html/custom_toolbox.json` (untracked) and
  `toolbox/doc/html/helpsearch-v4_en/` (ignored), and `make_manifest.py` walks
  both into the manifest, which then lists 228 files and fails CI's check.
  Delete both before regenerating. The `.gitignore` of #38 does not cover the
  first. *(Fixed by D-157, 5a.3l: both are ignored and neither is listed, so
  nothing needs deleting.)*
* **A time event cannot test an interpolant.** Its located time is exact
  whatever the polynomial says; D-155's F3 passed the stencil test until the
  located STATE was checked. A future event test on a new formulation should
  check the state against an oracle, not only the time.
* **Still owed, each for a round of its own:** the `tStep` MEX-ceiling column
  (D-109), the D-100 lint rule; and events for `altStormerCowell` and
  `altIrkGauss`, which refuse `Events` by name - the scan form of `coreEvents`
  is what either would use, given a window per step.

---

## 5a.3l THE MANIFEST AND THE BUILD OUTPUTS, D-157 and D-158
## *(2026-09-15)*

*A change to the workflow, in a pull request of its own. D-157 records the
measurement and the rule, and was written before the code. D-158 is the
verdict.*

**D-157 THE MANIFEST LISTS WHAT SHIPS, AND GIT'S IGNORE RULES DECIDE WHAT DOES
NOT.**

*Measured first, on Tier A, on `main` at `10a4d17`.* `gjToolboxSetup(RegisterDocs
= false)` writes nothing into the tree. The default `gjToolboxSetup()` - the
first command of S3 - writes two things:
- `toolbox/doc/html/custom_toolbox.json`, which git does not ignore. It holds
  the absolute path of the folder it was built in, user name included.
- `toolbox/doc/html/helpsearch-v4_en/`, which git ignores through
  `helpsearch-v*/`.

`make_manifest.py` excluded a folder named exactly `helpsearch-v4`, so it
listed both files. Afterwards `make_manifest.py --check` reported the manifest
stale, and regenerating it would have listed 228 files where CI's tree has
226. That is the trap 5a.3k recorded.

**The defect is wider than that one command.** Stand-in files were planted at
every ignored build output with a text suffix. The generator then listed eight
files git ignores: `doc/benchmarks.md` (`buildtool bench`), `doc/coverage/`
(`buildtool coverage`), `toolbox/+gjToolbox/buildstamp.txt` (`buildtool
package`), the help search index, and `.idea/`, `.vscode/`, `codegen/` and
`slprj/`. Only `tests/last_run.txt`, `release/` and `__pycache__` were kept
out, by lists of names in the generator: a second copy of part of `.gitignore`,
with nothing comparing the two.

*The first measurement undercounted, and why is part of the rule.* The paths
were piped to `git check-ignore --stdin` in Python's text mode, which on
Windows ends every line with CR. git then tested `doc/benchmarks.md\r`, which
no pattern names, and reported only the folder patterns. Measured again with
NUL-separated bytes, the count was eight.

*The rule.*
1. **`.gitignore` gains `toolbox/doc/html/custom_toolbox.json`.** It is a build
   output, and in a public repository a file holding a local path must never
   be committed (CLAUDE.md rule 7).
2. **`make_manifest.py` lists a text file only if git does not ignore it.** One
   `git check-ignore --stdin -z` call over the candidates, paths as
   NUL-separated bytes. git never reports a tracked file as ignored, so
   anything committed ships whatever a pattern says. `.gitignore` becomes the
   one authority for what is a build output (R1), and the name lists shrink to
   what is structural: `.git`, the manifest itself and `.gitkeep`. `last_run.txt`,
   `release`, `__pycache__` and `helpsearch-v4` go, as copies of `.gitignore`.
3. **Outside the top of a git work tree the generator refuses**, for writing
   and for `--check` alike, and says why. Without git it cannot tell a build
   output from a source, and a fallback that listed everything would bring this
   defect back. S2's other half is untouched: `run_gjToolbox` verifies the
   listed entries and never walks the tree, so a zip still verifies in MATLAB.
   Only *generating* the manifest needs a clone, and every route that
   generates one today is a clone.

*How it will be shown to work.*
- `make_manifest.py --self-test` gains three cases in scratch repositories: a
  file git ignores is not listed; a folder that is not a work tree is refused;
  and a subfolder of a work tree is refused too.
- `TestRepository` gains one test. It copies the real `.gitignore` into a
  scratch repository and plants a file under every pattern (a text-suffixed
  file inside each folder pattern), the two files `gjToolboxSetup()` writes
  where it writes them, and one control source. The generator must list the
  control and nothing else. With the git filter bypassed the same tree must list
  every planted text file, which shows the test depends on git's answer and
  not on the structural names.
- On the real tree: with the files `gjToolboxSetup()` wrote still in place,
  `--check` must be OK and 226 files listed.

*Found while building, and inside this decision.* The same leak had a second
consumer. `make_doc_html.check()` reports every entry of `toolbox/doc/html`
that no help block renders as `has no source and should be deleted`. With the
two setup files present it reported both. It told the user to delete what the
next setup call writes again, and its self-test then stopped at `the tree is
already out of step`. So on any tree `gjToolboxSetup()` had touched, two
`TestRepository` tests failed: `test_reference_pages_are_what_the_help_renders`
and `test_reference_page_generator_self_test`. It went unseen because the local
gates of D-149 and D-151 called `gjToolboxSetup(RegisterDocs = false)`, which
writes neither file, and 5a.3k's advice was to delete both before regenerating
the manifest. The orphan rule now leaves out what git ignores,
asked through the same `make_manifest.ignored_by_git`: one place asks git, and
nothing keeps a second list. Its self-test gains a planted `.html` page that no
help block renders and nothing ignores, which must still be reported, so the
narrower rule is not a silent one.

*Built, and written after the code and before the gate.* `.gitignore` gains the
pattern. In `make_manifest.py`, `ignored_by_git` and `ManifestError` are new,
`listed_files` asks git, the name lists are cut to `.git`, `MANIFEST.txt` and
`.gitkeep`, and `main` exits 2 with `manifest: REFUSED`. `make_doc_html.check`
leaves out ignored entries. `repo_checks.gitignore_probe` is the probe of
D-150, factored out so that the new test plants under the same paths the
`.gitignore` check probes.

**Fault-injected.**
- *`main`'s `make_manifest.py` with the new `.gitignore`:* the new test failed,
  listing ten planted build outputs beside the control: both setup files,
  `doc/benchmarks.md`, `buildstamp.txt`, `doc/coverage/`, the search index
  folder pattern, `.idea/`, `.vscode/`, `codegen/` and `slprj/`. The three it
  kept out, `tests/last_run.txt`, `release/` and `__pycache__`, are exactly the
  old name list.
- *The new generator with `main`'s `.gitignore`:* the test failed naming only
  `toolbox/doc/html/custom_toolbox.json`, and the real tree listed 227 files.
- *`main`'s `make_doc_html.py`, setup files present:* the two failures above.
- *After the fix, setup files present:* `make_manifest.py --check` OK at 226
  files, `make_doc_html.py --check` `0 finding(s)`, both self-tests OK, and
  `TestRepository` `Ran 39 tests`, OK.
- *Refusal:* a fresh temporary folder is refused with `is not the top of a git
  work tree`.

*A measuring slip, reported rather than tidied away.* The first attempt at
the second injection ran `git show origin/main:.gitignore` in Git Bash. MSYS
rewrote that argument as a path and `git show` failed, so the redirect left
`.gitignore` empty. The failure it produced tested the wrong file. It was
rerun with `MSYS_NO_PATHCONV=1`, and the result above is from that rerun.

**Predicted before the gate:** `TestRepository` 38 -> **39**, the mirror suite
on CI's Linux 156 -> **157**. The MATLAB gate is unchanged at **226 files,
`792 / 792` default, `808 / 808` `Full`, 35 of 35 classes**. The local runs will
be preceded by the DEFAULT `gjToolboxSetup()`, as S3 prescribes. That is the
call which wrote the two files, so the local gate's manifest check covers
exactly the case this decision fixes.

**D-158 COMMIT `e731c33` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AND EVERY COUNT D-157 PREDICTED WAS THE COUNT.**

Local tier A: MATLAB R2026a Update 4 on the local desktop, `matlab -batch`. The
session began with the DEFAULT `gjToolboxSetup()`, and it printed
`custom_toolbox.json present: 1` and `helpsearch-v4_en present : 1` before the
kernel was built and the gate ran. Default: `result : 792 / 792 passed, 0
failed, 0 incomplete`, `wall : 61.19 s`, `gate : GREEN`. `Full`: `tags : ...
perf`, `result : 808 / 808 passed, 0 failed, 0 incomplete`, `wall : 48.57 s`,
`gate : GREEN`. Both: **`226 file(s) verified` with both setup files in the
tree**, 35 of 35 classes loaded, `native kernel : BUILT`, warning inventory
`none`. Afterwards `git status --porcelain` printed nothing, `--ignored` listed
both setup files, and `make_manifest.py --check` said `OK`.

CI, run 34975272857, same commit. Static job: `manifest: OK`, the manifest
self-test `OK`, `TestRepository` `Ran 39 tests`, OK, and the mirror suite on
Linux `Ran 156` -> `Ran 157 tests`, OK. The new test reports `... ok` in both
runs. MATLAB gate: `invoked : CI`, default tags, `result : 792 / 792 passed, 0
failed, 0 incomplete`, `wall : 97.86 s`, `gate : GREEN`; `manifest OK, 226
file(s) verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`. The
`Full` tier was not dispatched on CI, for D-149's reason.

---

## 5a.3m THE AUDIT OF 2026-09-15, AND ONE TIME AXIS, D-159 to D-162
## *(2026-09-15)*

*An audit of the code, the help text, the reference pages and the theory
document, on `main` at `3cc3168`, Tier A. D-159 is written before any code
and changes none. The rest of the audit's findings are listed at the end as
owed, each for a change of its own.*

**D-159 THERE IS ONE TIME AXIS: SECONDS FROM `opts.Epoch`, THE AXIS THE CALLER
WRITES `tspan` ON. EVERY TIME THE TOOLBOX TAKES OR RETURNS IS ON IT, AND NO RUN
RE-BASES IT. This supersedes the re-basing of D-65, the premise of D-76 and the
reading of D-90.**

*What is true today.* `Grid.fromSpan` builds every run's grid at `epoch +
tspan(1)`, so node 0 is the start of the arc and every offset the kernel forms
counts from there. D-65, D-76 and D-90 recorded that convention three times, and
each time the symptom was patched where it had surfaced. The conic's epoch is
shifted in `restart`. `compare` refuses arcs whose epochs differ, because their
`T` cannot. A test's expected end time was changed from 7200 to 3600. The audit
found the same convention at the root of three more defects. Two produce wrong
numbers, and none raises an error.

1. **The force-model contract is broken for every arc that does not start at
   zero.** `DynamicsSource` promises that `accel` receives `t` as an offset from
   `context.Epoch`, and that `t` always lies inside `context.StencilSpan`.
   `corePlanGrid` fills the context on the caller's axis: `Epoch` is `opts.Epoch`
   and `Span` is `tspan`. The kernel then calls `accel` on the re-based one.
   Measured with `tests/mockDynamicsSource`: prepared for `[3600 7200]`, the
   source was evaluated at `t` from -240 to 3600, and 188 of its 198 calls lay
   outside the stencil span it had been promised. A source declaring
   `AvailableFrom = 3000` accepted the run and was then evaluated at `t = -240`.
   Every `Solution.restart` starts at a non-zero `tspan(1)`. The two-body
   fixtures do not depend on time, which is why no test has seen it.
2. **`eval` on a resumed arc reads the wrong node.** `Solution` assumes that row
   `g+1` holds grid node `g`. A resumed arc reports no startup nodes (D-56), so
   its first row is node 1. Measured: `first.restart(dyn, [3600 7200])` evaluated
   at its own first three node times differs from its own stored positions by
   456 677 m, which is one 60 s step at 7.6 km/s.
3. **`append` cannot join an arc to its own continuation.** It compares
   `other.T(1)` with `obj.T(end)`. On the re-based axis a continuation starts at
   `h`, and the first arc ends at its length. Measured: `first.append(
   first.restart(dyn, [3600 7200]))` throws `gjToolbox:solution:discontinuous`,
   "starts at 60 s and the first ends at 3600 s". No test covers an append that
   succeeds.

*The ruling.* One axis, the caller's. It already exists. `tspan`, `OutputTimes`,
`restart`'s `tspan` and the `context` a source is prepared with already use it,
and the times a source declares - its `Breakpoints` and its `ParameterSpec`
windows - are computed from that context. What diverges is the grid, and so
everything the grid hands back: `Solution.T`, `Events.T`, the times `eval`, `stm`
and `sensitivity` take, and the `t` passed to `accel`. The contract is normative
for both toolboxes (theory section 6), so the implementation is brought to the
contract, and the contract text does not change.

*What that means, as statements the code will be built to.*
- `gjToolbox.Grid` gains `Origin`, the offset of node 0 from `Epoch` in seconds.
  `fromSpan(epoch, h, tspan)` keeps `Epoch = epoch` and sets `Origin = tspan(1)`.
  `offset(k)` returns `Origin + k*h` as the two-part pair `(t, tLo)`: a
  two-product for `k*h`, then a two-sum with `Origin`. The pair still represents
  the node time to twice working precision. `datetime`, `indexOf`, `span`,
  `contains`, `segment` and `reverse` all read `Origin`. R3 stands: the datetime
  `Epoch` still never meets `k*h` in a double. `Origin` is an offset the caller
  chose, and a caller who keeps `tspan` near zero keeps `eps(t)` small. At
  `Origin` = 1e6 s, `eps(t)` is 1.2e-10 s, 0.9 um along-track at 7.6 km/s.
  `fromSeconds` grids get an `Origin` too, so an arc with no epoch has an axis.
- **`accel` receives `t` on the caller's axis.** That is the contract as written,
  and it holds from the startup's Runge-Kutta guess to the last corrector.
- **`Solution.T` and `Events.T` are on the caller's axis.** An arc over
  `[3600 7200]` reports `T` from 3600 to 7200, and a continuation of it over
  `[7200 10800]` reports from 7200 on. `eval`, `stm`, `sensitivity` and `compare`
  take times on the same axis.
- **A `Solution` records the grid node of every row it stores**, and every method
  maps rows to nodes through that record. Nothing may assume that row 1 is node 0.
  This is what fixes finding 2, and it holds for every output policy and for a
  resumed arc alike.
- **`append` joins arcs on one axis and one step, at the join node.** A second arc
  that repeats the join node has that row dropped, as now. A second arc that
  begins at the next node - which is what a resumed arc reports - is kept whole.
  Which case applies is read from the second arc's recorded first node, never
  guessed from a tolerance. The position check stays, applied at the join node.
- **`restart` no longer shifts the Encke conic** (D-65's shift). The conic's
  epoch is on the caller's axis like everything else, so it means the same thing
  in the next arc.
- **`compare` keeps refusing arcs with different epochs.** It does so because
  those arcs are on different axes, no longer because their `T` look alike. Its
  overlap check becomes reachable between real solutions, as D-76 said it could
  not be.

*Rejected: keep the re-based axis and move the contract onto it.* That would mean
passing `Epoch = opts.Epoch + tspan(1)` and arc-relative spans in the context.
It would make findings 1 and 2 consistent, but it returns every result on an axis
the caller never wrote down. `append` and `restart` would still need the origin
stored to join arcs, so the toolbox would carry two axes and a conversion where
this ruling carries one. And the re-based axis is the thing that has now surfaced
six times: people reason in the caller's frame, tests included, and every
occurrence was someone doing exactly that.

*Compatibility, measured rather than assumed.* Every result of a run whose
`tspan(1)` is zero is unchanged: `Origin` is 0, `T` is unchanged, and `accel`
sees the same `t` bit for bit. Only arcs that start elsewhere change, and those
are the ones the audit found wrong. `astrobayer/orbitintegration` was read at
`454105c`. Its `Source` anchors on `context.Grid.EpochMjd` and indexes
`context.StencilSpan` by `span / h`, and every call it makes uses `tspan = [0
duration]` (`orbitintegration.m`, the P4, P6 and P8 experiments). It is
therefore unaffected. Inside this repository, what flips back is exactly what
D-65, D-76 and D-90 changed: the conic shift, the premise in `compare`'s
comment, and `tStormerCowell`'s expected end time.

*What the change that implements this owes, stated now so that the count can be
predicted then.*
- A time-dependent fixture source that fails when `t` leaves its prepared span,
  run over `[3600 7200]` and through `restart`. It must be fault-injected against
  the re-based axis first.
- `eval` on a resumed arc against the long run at the same instants, to the last
  bit at the nodes.
- A successful `append` of an arc and its `restart`, and one of an arc and a
  second run that repeats the join node.
- The existing tests that assert the re-based axis, updated to this ruling and
  each one named in the record.
- The Python grid mirror, the help text of `Grid`, `Solution`, `propagate` and
  `compare`, theory section 4.1, and the regenerated reference pages.

**D-160 A RESUMED ARC REPORTS ITS JOIN NODE AS ITS FIRST ROW, AND `append`
JOINS ONLY AT A REPEATED JOIN NODE. This replaces one bullet of D-159, and was
written before the code.** D-159 said that a second arc beginning at the next
node - what a resumed arc reports today - would be kept whole, and that the
position check would still be applied at the join node. Those two statements
cannot both hold. A resumed arc stores no state at the join node, so there is
nothing to check against there, and the only ways to supply one are to store
the seed a second time or to extrapolate, which would be the tolerance D-159
ruled out.

The join node is not scaffolding. It is the state the seeded startup was handed,
and `coreStartup` returns it verbatim (`state.R = R0`), so reporting it costs
nothing and adds no arithmetic. D-56's reason for reporting nothing on a resume
was that the seeded stencil would duplicate the previous arc's nodes. That still
holds for the stencil's other M-1 nodes. It does not hold for the one node the
two arcs genuinely share.

What becomes true:
- **Every Solution's `T` begins at `tspan(1)` and ends at `tspan(2)`**, resumed
  or not. A continuation over `[3600 7200]` reports 3600 to 7200, and `eval`
  answers at 3600.
- Its first row is the seed state. Its acceleration is the newest column of the
  stored window, so the trajectory column is bit-identical to the first arc's
  last row. `Diagnostics.StartupNodes` counts it: rows that did not come from a
  step.
- `append` has one case. The second arc's first node must be the first arc's
  last node, on one axis with one step. That row is dropped, and the position
  check compares the two states at that node, as it always has. A second arc
  that starts anywhere else is refused, and the message says where it starts.

**D-161 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- `gjToolbox.Grid` gains `Origin`. `offset` is `nodeTime(Origin, k, Step)`: a
  two-product, then a two-sum. `indexOf` takes the origin off with a two-sum
  before dividing, and breakpoints, `Segments`, `segment`, `reverse`, `span`
  and `contains` all read the axis. `fromSpan` keeps the epoch and sets
  `Origin = tspan(1)`, and `fromSeconds` takes an `Origin`. There is a new
  refusal, `gjToolbox:grid:origin`. With `Origin` 0 every formula reduces to
  the one it replaced, bit for bit.
- `corePlanLayout` and `propagate` turn breakpoint times into nodes through
  `grid.indexOf`. `propagate` reports a resumed arc's join node - the seed
  state and the newest window column - and keeps each row's node in
  `history.Nodes`. `coreStartup` puts `Origin` on the kernel state, and
  `nativeState` packs it as the C arc's `t0`.
- `gjToolbox.Solution` gains `Nodes`, recovered from `T` when a solution is
  built without it. `eval` reads rows through it and refuses a history that
  skips nodes. `append` requires one axis and one step and joins at the
  repeated node. `restart` carries the Encke conic unshifted.
- The help of `Grid`, `Solution`, `propagate`, `compare`, `EnckeSource`,
  `modelEncke`, `coreStartup` and `nativeState`, and theory section 4.1, were
  updated. The eight reference pages were regenerated by
  `gjToolboxBuild.exportHelpHtml` on Tier A, and `make_doc_html.py --check`
  agrees: 0 findings. The PDF was built through WSL: 11 pages, no undefined
  reference.
- `gj_grid_mirror` gains `two_sum`, `offset` and `index_on_axis`, with two
  mirror tests against rationals. `mockDynamicsSource` gains `EnforceSpan`,
  which makes `accel` raise the contract's own `spanUnavailable` for any `t`
  outside the stencil span it was prepared for.

*Nine new tests.*
- `tGrid`: `tOriginOffsetIsTheMirrorsBitForBit` (ten mirror rows, seven with
  a nonzero low part), `tOriginRoundTripIsExact`,
  `tFromSpanKeepsTheEpochAndSetsTheOrigin` and
  `tBreakpointsSegmentsAndReverseStayOnTheAxis`.
- `tGjPropagate`: `tASourceIsEvaluatedInsideItsPreparedSpan` and
  `tRestartOfATimeDependentModelIsBitForBit`.
- `tSolution`: `tAppendJoinsARunThatRepeatsTheJoinNode`,
  `tAResumedArcIsTheLongArcOnTheSameAxis` (rows and dense output against one
  long run, and the pair appended into it, all to the bit) and
  `tEvalReadsRowsThroughTheirNodes`.

*Four existing tests encoded the re-based axis.*
- `tStormerCowell.tRestartRefusesAnOrdinateSolution` now asserts `T` from
  3600 to 7200 and 61 rows, where it asserted 60 rows starting at zero.
- `tNative.tTheNativeClockIsTheGridsClock` gains a grid whose origin is
  1e6 + 1/3.
- `tIrkGauss` and `tGjCompare` changed comments only; their assertions still
  hold on the new axis.

**Fault-injected, both ways.**
- *The tests against the unchanged code* (the tree of `a022301`): all ten then
  written fail, each for the defect.
  - The span-checked source raised `gjToolbox:dynamics:spanUnavailable`.
  - The time-dependent continuation reported `T` from 60 to 3600, and its end
    state missed the long run by 5.11 m.
  - `append` threw `gjToolbox:solution:discontinuous`.
  - `fromSpan` put the epoch at 01:00.
  - The rest failed on `Origin` and `Nodes` not existing.
- *The finished code with one mechanism put back.* Four single injections,
  each run against the D-159 tests:
  - the re-based `fromSpan`: 6 of 10 fail;
  - `nativeState` packing `t0 = 0`: 1 of 10 (`tNative`);
  - a resumed arc without its join row: 3 of 10.
- **The fourth injection found a hole, and it is recorded rather than tidied
  away.** `eval` reading row `g+1` for node `g`, as it used to, failed **0 of
  10**. After D-160 every history `propagate` stores begins at its own grid's
  node 0, so the record-based mapping and the old one coincide on everything
  the toolbox produces. The node record D-159 requires had no test that could
  see it. `tEvalReadsRowsThroughTheirNodes` builds a history that starts at node
  12, and against the same injection it fails, 1 of 11.
- *The mirror*: an `offset` that drops the two-sum's residual fails both new
  mirror tests.

*Measured.* Near the join, a continuation's dense output and the long run's
differ by 8.6e-9 m. Their stencils are different, since the continuation has
no history before its join node, but they run through the same nodes. The
test's bound is 1e-7 m, about ten times the measurement, and far inside the
1.2e-5 m a wrong stencil would show (theory section 4.3).

*The development gate before the ninth test*, default tags, the kernel built:
`result : 800 / 800 passed, 0 failed, 0 incomplete`. It read NOT GREEN only
because the manifest had not yet been regenerated. Every existing test passed
on the new axis, apart from the four named above.

**Predicted before the gate:** `792 + 9 =` **801** default and `808 + 9 =`
**817** `Full`; 35 of 35 classes; **226 files** (no file added); `TestRepository`
**39**, unchanged; the mirror suite on CI's Linux `157 + 2 =` **159**.

**D-162 COMMIT `51548c9` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AND EVERY COUNT D-161 PREDICTED WAS THE COUNT.**

*Local tier A.* MATLAB R2026a Update 4 on the local desktop, `matlab -batch`.
The run began with the default `gjToolboxSetup()`, then the kernel was built.
- Default: `result : 801 / 801 passed, 0 failed, 0 incomplete`, `wall : 58.26
  s`, `gate : GREEN`.
- `Full`: `tags : ... perf`, `result : 817 / 817 passed, 0 failed, 0
  incomplete`, `wall : 47.48 s`, `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`.

*CI, run 34989942651, same commit.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite on Linux `Ran 159 tests`, OK.
- MATLAB gate: `invoked : CI`, default tags, `result : 801 / 801 passed, 0
  failed, 0 incomplete`, `wall : 99.85 s`, `gate : GREEN`. Also `manifest OK,
  226 file(s) verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  and `tGrid 38/38`, `tGjPropagate 22/22`, `tSolution 12/12`,
  `tStormerCowell 19/19`, `tNative 22/22`.
- The `Full` tier was not dispatched on CI. This change moves no stepping
  arithmetic, and the local `Full` run above covers `perf`.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **Times are on the caller's axis now, and results of arcs that start
  elsewhere than zero have changed.** An arc over `[3600 7200]` reports `T`
  from 3600 to 7200, and its model sees `t` on that axis. A caller who had
  compensated for the old re-basing by adding `tspan(1)` now adds it twice.
  Every arc that starts at zero is unchanged, and so is every arc
  `orbitintegration` runs. What moved in this repository is the continuations:
  their `T` and their first row, as D-160 says, and nothing in their end
  states.
- **`modelEncke`'s `Epoch` is a time on that axis.** An Encke arc starting
  elsewhere than zero passes its own `tspan(1)`, where it used to pass 0.
- **A restart's first row is its join node.** Code that indexed a
  continuation's rows by assuming the first was a step has to read `Nodes`.
- **Still owed:** the audit's other findings listed below; D-109's `tStep`
  MEX-ceiling column; the D-100 lint rule; events for `altStormerCowell` and
  `altIrkGauss`.

**THE AUDIT'S OTHER FINDINGS, OWED, EACH FOR A CHANGE OF ITS OWN.** Measured on
Tier A unless marked *read*.
- `BreakpointKinds = "interpolate"` is accepted by the planner and budgeted, but
  `propagate` calls `coreReseed` without the `NewGrid` that mode requires.
  Measured: `gjToolbox:reseed:grid` after 337 force evaluations. That branch
  would also reset `state.Node` to 0. *(Fixed by D-163 and D-164, 5a.3n.)*
- `propagate` pairs reseed modes with boundaries by position, after filtering
  and re-sorting. Measured on the plan: on a backward arc the two modes are
  swapped, and a breakpoint inside the centred startup shifts every later
  pairing by one. *(Fixed by D-163 and D-164, 5a.3n.)*
- `stm` and `sensitivity` take the nearest node without saying so, and accept
  times outside the arc. Measured: `stm(0, 1829)` is bit-identical to
  `stm(0, 1800)`, and `stm(0, 1e6)` on a `[0 3600]` arc returns `stm(0, 3600)`.
  *(Fixed by D-166 and D-167, 5a.3o: refused by name. Phi between nodes is still
  not available; it needs a stored column acceleration history.)*
- `sensitivity` returns the carried columns, `[2n x carried]`, where its help
  promises `[2n x p]`. It does not reconstruct closed buckets through Phi as
  section 5.1 describes. Measured: 12 declared parameters, `sensitivity(1800)`
  is 6 x 3.
- `Options.Step` as an `[S x 2]` schedule is validated and then ignored: only
  `firstStep()` is read. Measured: `[60 3600; 30 7200]` gives 121 nodes, all
  60 s apart, and no warning. *(Fixed by D-172 to D-177, 5a.3q. By the owner's
  ruling, D-175, `Step` is one scalar step size and anything else is refused by
  `Options`. A multi-step run is not owed.)*
- `OutputSelection` as an index vector crashes in `corePlanLayout` with MATLAB's
  own "SWITCH expression must be a scalar". Neither `"nodes"` nor an index list
  is applied when the Solution is assembled. *(Fixed by D-178 and D-179,
  5a.3r.)*
- *Read (D-178, 5a.3r):* `Plan.summary` prints `MemoryEstimate.TotalBytes` as
  "peak memory", and it counts the stored history and the stencil only. A run
  also holds the stepper's full buffer for the span it is stepping, which for an
  arc with no breakpoints is the whole arc.
- `OutputTimes` is range-checked and then never evaluated. Measured: the Solution
  is identical with and without it, and `eval`'s `noHistory` message recommends
  it.
- *Read:* `propagateBatch` gives every member `gjToolbox.Budget()`, which drops a
  finite `MaxEvals` the caller set on the dynamics. *(Measured and fixed by
  D-169 and D-170, 5a.3p.)*
- `cond(Phi)` is described as recorded and reported (`Solution` help,
  `modelVariational` help, theory section 5.1), and nothing computes it.
- Help text. `Grid` still documents an epoch with `TimeZone "TAI"` in METHODS,
  ERRORS and EXAMPLE, and the example fails on its first line. `mustBeDynamics`
  documents the pre-L3 degraded branch, and its example throws. 17 of the 62
  EXAMPLE blocks do not run. `Dynamics` raises `gjToolbox:dynamics:noGradient`
  without documenting it. L10.1's `Contents.m` does not exist.
- `CHANGELOG.md`'s `[Unreleased]` section holds only L0, and theory section 9's
  public-surface table omits more than half the public functions.

---

## 5a.3n THE "interpolate" BREAKPOINT, D-163 to D-165
## *(2026-09-15)*

*This change fixes two of the owed findings of 5a.3m, in one change on purpose:
the crash of a declared `"interpolate"` breakpoint, and the positional pairing
of reseed modes with boundaries. D-163 records the measurement and the rule, and
was written before the code.*

**D-163 AT A BOUNDARY WHERE THE STEP DOES NOT CHANGE, `"interpolate"` CARRIES
THE TABLE, AT NO COST, AND EVERY BOUNDARY IS RESEEDED THE WAY THE BREAKPOINT AT
ITS NODE SAYS.**

*Why the two findings are one change.* Today a declared `"interpolate"`
breakpoint crashes the run: `propagate` asks `coreReseed` for that mode without
the `NewGrid` it requires. The positional pairing hands a `"restart"` boundary
another breakpoint's mode - on a backward arc, or after a breakpoint the startup
already covers - and at present that mode is `"interpolate"`, which crashes too.
Fix the crash alone and the same pairing silently carries a genuine
discontinuity across without restarting. A loud defect would become a quiet
one, so the pairing is fixed in the same change.

*What `"interpolate"` can mean at an unchanged step, measured first.* It was
specified for a STEP-SIZE CHANGE (L4.7 of section 5): evaluate the old solution's
interpolant at the new stencil's nodes, evaluate the model there, seed the sums.
D-103 gave the same name to a model boundary where only the tabulation changes.
A run in this toolbox has one grid and one step, so every such boundary is one
where the step does not change. There, the new stencil's nodes are the stored
nodes, the interpolant through them returns the stored states, and the model
evaluated at those states returns the accelerations the table already holds.

Measured on Tier A at order 8, h = 60 s, boundary at 3600 s, end at 7200 s.
`coreReseed("interpolate")` was run on a same-step grid whose node 0 is the
boundary, against `carry` and `restart`, and each was compared with the same arc
integrated at h/8 with a restart at the boundary:

| model | `"interpolate"` | `carry` | `restart` |
|---|---|---|---|
| two-body | 9 evaluations; 4.2e-9 m from `carry`; 6.21e-5 m from the reference | 0 evaluations; 6.21e-5 m | 86 evaluations; 6.61e-5 m |
| two-body plus a kink at 3600 s (a ramp of 1e-7 m/s^2 per 600 s) | 9; 1.1e-8 m from `carry`; 1.53e-4 m | 0; 1.53e-4 m | 86; 6.6e-5 m |

**`"interpolate"` at an unchanged step buys nothing `carry` does not.** It lands
within 1e-8 m of `carry`, four orders inside the integration error, and spends
nine evaluations to get there. What a kink in the acceleration costs,
`"interpolate"` does not recover either: `restart` does, by a factor of 2.3 at
this amplitude. So the source's choice is between "continuous enough - carry the
table" and "restart". The name stays, because it is the interface's and the
source's word for "this boundary is continuous".

*The rule.*
1. **`propagate` executes a same-step `"interpolate"` as `carry`**: no work,
   and the sums carry across exactly. The plan still records the kind the
   source declared.
2. **The budget prices it at 0.** `corePlanLayout` charged `M` per
   `"interpolate"`, which was the cost of a reseed that is never run. A
   step-size change is the only place the interpolating reseed does work, and
   no plan has one while `Options.Step` schedules stay unread (the owed finding
   of 5a.3m).
3. **Each boundary takes the mode of the breakpoint AT ITS NODE**, looked up
   by node index, not by position. A boundary with no breakpoint - the end of
   the arc - takes `carry`.
4. **`coreReseed("interpolate")` refuses a `NewGrid` whose node 0 is not the
   boundary**, or whose epoch differs, with the `gjToolbox:reseed:grid` its help
   already documents for that case. That precondition is what makes its
   `state.Node = 0` right, and today it is not checked. `tReseed`'s step-change
   fixture builds its new grid from 0 rather than at the boundary, and is
   corrected to the axis (D-159).

*How it will be shown to work.*
- `tGjPropagate`: a run declaring an `"interpolate"` breakpoint completes,
  spends the same evaluations and ends in the same bits as the same run with no
  breakpoint.
- `tGjPropagate`: a backward arc with a restart breakpoint, an interpolate
  breakpoint and one inside the startup restarts exactly at the restart
  breakpoint's node. That is read from where the Runge-Kutta half-steps of its
  startup fell, with the mock recording every time. Against positional pairing,
  put back, it must fail.
- `tReseed`: a `NewGrid` not starting at the boundary is refused.
- `tPlan`'s budget identity is updated: an `"interpolate"` boundary is priced
  at 0, and the saving is the whole startup.
- Every new test is run against the unchanged code first.

**D-164 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- `propagate` looks each boundary's mode up by node, through `iModeAt`, which
  returns `"restart"` only where the breakpoint at that node says so and
  `"carry"` otherwise. A same-step `"interpolate"` therefore never reaches
  `coreReseed`.
- `corePlanLayout` prices an `"interpolate"` boundary at 0.
- `coreReseed("interpolate")` refuses a `NewGrid` whose node 0 is not the
  boundary on the same axis. Its step-change fixture in `tReseed` now builds
  that grid with `Origin` at the boundary, and still passes.
- Help text: `coreReseed` and `corePlanLayout`, both reference pages
  regenerated on Tier A (`make_doc_html.py --check`: 0 findings), and theory
  section 6's paragraph on what a breakpoint means. The PDF rebuilt through
  WSL: 12 pages, no undefined reference.
- `DynamicsSource`'s own text already said an `"interpolate"` boundary "costs
  nothing". The implementation now agrees with it, and the frozen interface is
  unchanged.

*Three new tests, one updated.*
- `tGjPropagate.tAnInterpolateBreakpointCostsNothingAndChangesNothing`.
- `tGjPropagate.tEachBoundaryIsReseededTheWayItsBreakpointSays`: a backward arc
  with breakpoints at -120, -1800 and -5400 s, of kinds interpolate, restart,
  interpolate. The restart is read from where its startup's Runge-Kutta
  half-steps fell.
- `tReseed.tInterpolateRefusesAGridNotStartingAtTheBoundary`.
- `tPlan.tTheCheaperReseedIsCheaperByExactlyOneStartup`, updated: the
  interpolate boundary is priced at 0, and the saving is the 86.

**Fault-injected, both ways.**
- *The tests against the unchanged code* (`39aa36d`): all four behaviour
  tests fail, each for the defect.
  - Both `propagate` tests threw `gjToolbox:reseed:grid` at the boundary.
  - `tPlan` read 9 where it wants 0.
  - `coreReseed` accepted a grid starting at 0 for a boundary at 2400 s.
  - The step-change test with its corrected grid passed.
- *The finished code with one mechanism put back.* Four single injections,
  each file restored and compared byte for byte afterwards:
  - positional pairing, in its silent form with `"interpolate"` still carried:
    1 of 5 fail (the boundary test);
  - the budget pricing `"interpolate"` at M again: 2 of 5;
  - the `NewGrid` precondition removed: 1 of 5;
  - the driver handing `"interpolate"` to `coreReseed` again: 2 of 5 (both
    `propagate` tests crash).
- No injection went unseen.

**Predicted before the gate:** `801 + 3 =` **804** default and `817 + 3 =`
**820** `Full`; 35 of 35 classes; **226 files**; `TestRepository` **39** and
the mirror suite **159**, both unchanged.

**D-165 COMMIT `4f88b3f` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT - ON CI'S SECOND ATTEMPT, AND THE FIRST IS REPORTED.**

*Local tier A.* MATLAB R2026a Update 4 on the local desktop, `matlab -batch`,
after the default `gjToolboxSetup()`, with the kernel built.
- Default: `result : 804 / 804 passed, 0 failed, 0 incomplete`, `wall : 58.79
  s`, `gate : GREEN`.
- `Full`: `result : 820 / 820 passed, 0 failed, 0 incomplete`, `wall : 46.70 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`.

*CI, run 34997322195, same commit.*
- **Attempt 1 produced no verdict.** The static job was green: `manifest:
  OK`, `TestRepository` `Ran 39 tests`, and the mirror suite on Linux `Ran 159
  tests`. The MATLAB job then failed eleven minutes in, in the gate step, with
  GitHub's annotation "The self-hosted runner lost communication with the
  server". No result line was ever written. That is a failure of the runner,
  not a test result.
- **Attempt 2 re-ran that job** on the same runner and commit: `invoked : CI`,
  default tags, `result : 804 / 804 passed, 0 failed, 0 incomplete`, `wall :
  120.56 s`, `gate : GREEN`. Also `manifest OK, 226 file(s) verified`, `LOADED
  (35 of 35)`, `WARNINGS : none`, `STATIC : OK`, and `tGjPropagate 24/24`,
  `tReseed 7/7`, `tPlan 19/19`.
- The `Full` tier was not dispatched on CI, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **A declared `"interpolate"` breakpoint now costs nothing and changes
  nothing**, at the unchanged step every run has. A source whose continuous
  boundary is really a kink - linear interpolation between tabulation epochs -
  gives up accuracy there that `"restart"` recovers (a factor of 2.3 in D-163's
  measurement). That is the source's choice to make, and now it is a real
  choice rather than a crash.
- **The interpolating reseed is still the right tool for a step-size change**,
  and nothing reaches it until `Options.Step` schedules are honoured (owed, in
  5a.3m). When they are, the driver must hand it a `NewGrid` whose node 0 is
  the boundary, which `coreReseed` now enforces.
- **A self-hosted runner can drop mid-gate**, and it looks like a red run. Read
  the step: a gate step with no `result :` line and a "lost communication"
  annotation is re-run, not debugged.

---

## 5a.3o THE TIMES `stm` AND `sensitivity` ACCEPT, D-166 to D-168
## *(2026-09-15)*

*This fixes the owed finding of 5a.3m that `stm` and `sensitivity` take the
nearest node without saying so. D-166 was written before the code.*

**D-166 `stm` AND `sensitivity` ANSWER AT THE NODES A SOLUTION STORES, AND
REFUSE EVERY OTHER TIME, BY NAME.**

*What is true today.* Both read the stored row nearest the time they are
given. They check neither whether that row is at the time, nor whether the time
lies inside the arc. Measured in the audit: `stm(0, 1829)` is bit-identical to
`stm(0, 1800)`, and `stm(0, 1e6)` on a `[0 3600]` arc returns `stm(0, 3600)`.
There is a second defect: on a run whose output policy kept no column history,
`sensitivity` fails with MATLAB's index error, where `stm` names the policy.
For a precise-orbit-determination partial evaluated at an observation epoch
between nodes, the silence is the defect. The matrix belongs to a time up to
h/2 away, and nothing says so. Rule R4 forbids exactly that.

*Why refuse rather than interpolate.* Between nodes, Phi would come from the
same interpolant `eval` uses, and that needs each column's ACCELERATION history.
A Solution stores the acceleration of the trajectory column only (`A`), and the
positions and velocities of every column (`Y`, `Yv`). Interpolating Phi
therefore needs a new stored history and a memory decision of its own. That is
a feature, not this fix. What this fix owes is that no time gets an answer that
belongs to another time.

*The rule.*
1. A time outside the arc raises `gjToolbox:solution:outside`, the identifier
   `eval` already uses, with the same tolerance: 4*eps*max(|t|, |h|) beyond
   either end.
2. A time inside the arc that is not a stored node raises a new
   **`gjToolbox:solution:offNode`**, naming the two stored nodes either side.
   "A stored node" is a row of `T` within the same tolerance - the roundoff of
   a node time, not a snap. `1800 + eps(1800)` is 1800; 1829 is not.
3. `sensitivity` on a run with no column history raises
   `gjToolbox:solution:noHistory`, as `stm` does.
4. Nothing else changes. At a stored node both return what they returned
   before, bit for bit.

*How it will be shown to work.* Two new `tSolution` tests, each run against
the unchanged code first:
- `stm`: an off-node time and an out-of-arc time are refused by name; node times
  and a node time one ulp off still answer, and the answer is bit-identical to
  the old one.
- `sensitivity`: the same, plus the `noHistory` refusal on a `"final"` run.

**D-167 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- `Solution`'s private `nearestNode` is replaced by `storedRow(t, what)`. It
  refuses a time outside the arc (`outside`) and a time more than the node-time
  tolerance from every stored row (`offNode`, naming the nodes either side),
  and returns the row otherwise.
- `stm` reads both of its times through it, and `sensitivity` its one.
  `sensitivity` gains the `noHistory` guard `stm` already had.
- The `Solution` help documents the stored-node requirement and the new
  identifier. The reference page was regenerated on Tier A
  (`make_doc_html.py --check`: 0 findings).

*Two new tests*, in `tSolution`, with the fixtures `withStm` and
`withParameters` (twelve declared parameters, three carried, Gp full width):
- `tStmAnswersAtStoredNodesAndRefusesOtherTimes`.
- `tSensitivityAnswersAtStoredNodesAndRefusesOtherTimes`.

**Fault-injected, both ways.**
- *Against the unchanged code* (`f3c878d`) both fail for the defect. `stm(0,
  1829)`, `stm(1829, 0)`, `stm(0, 1e6)` and `stm(-60, 0)` threw nothing.
  `sensitivity(1829)` and `sensitivity(1e6)` threw nothing. A `"final"` run's
  `sensitivity` threw `MATLAB:badsubscript`. Their at-node assertions passed,
  which is the rule's fourth clause holding before the change.
- *The finished code with one mechanism removed*, `Solution.m` restored and
  compared byte for byte after each:
  - the off-node check: 2 of 2 fail;
  - the outside-the-arc check: 2 of 2;
  - `sensitivity`'s history guard: 1 of 2 (its own test).

**Predicted before the gate:** `804 + 2 =` **806** default and `820 + 2 =`
**822** `Full`; 35 of 35 classes; **226 files**; `TestRepository` **39** and
the mirror suite **159**, both unchanged.

**D-168 COMMIT `319ddd5` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 806 / 806 passed, 0 failed, 0 incomplete`, `wall : 60.76
  s`, `gate : GREEN`.
- `Full`: `result : 822 / 822 passed, 0 failed, 0 incomplete`, `wall : 44.94 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`.

*CI, run 35005633014, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, default tags, `result : 806 / 806 passed, 0
  failed, 0 incomplete`, `wall : 99.83 s`, `gate : GREEN`. Also `manifest OK,
  226 file(s) verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tSolution 14/14`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.** `stm` and
`sensitivity` now REFUSE a time that is not a stored node. A caller that asked
for Phi at an observation epoch between nodes used to get the nearest node's
matrix without a word, and now gets `gjToolbox:solution:offNode`, which names the
nodes either side. Phi between nodes needs a stored column acceleration history,
and that is owed as a feature.

---

## 5a.3p A BATCH MEMBER'S BUDGET CEILING, D-169 to D-171
## *(2026-09-15)*

*This fixes the owed finding of 5a.3m that `propagateBatch` drops a finite
`MaxEvals`. The audit had only read it; it was measured before this decision
was written, and D-169 was written before the code.*

**D-169 EVERY BATCH MEMBER COUNTS INTO ITS OWN BUDGET, AND THAT BUDGET CARRIES
THE CEILING THE CALLER SET ON THE DYNAMICS.**

*Measured on Tier A.* A two-body `gjToolbox.Dynamics` built with
`Budget = gjToolbox.Budget(150)`, over a one-hour arc at order 8 and h = 60 s:
- A single `propagate` refuses with `gjToolbox:budget:exceeded`.
- `propagateBatch` over two members of the same dynamics runs both, 198
  evaluations each against the ceiling of 150. No error, no warning, and
  `summary.Failed` is empty.

The cause is one line. D-89 gave each member a counter of its own, so that a
serial batch does not report running totals, and built that counter as
`gjToolbox.Budget()`, whose `MaxEvals` is `Inf`. The counter is right; the
ceiling was lost with it. It also bypasses a planning refusal: a natively bound
dynamics with a finite ceiling, which `propagate` refuses before any evaluation
(D-134), runs in a batch.

*The rule.* A member runs on `model.withBudget(gjToolbox.Budget(
model.Budget.MaxEvals))`: a fresh counter, with the caller's ceiling.
- **The ceiling is per member**, because a member is one arc, and one arc is
  what a single `propagate` of that dynamics would be held to. A ceiling shared
  across the batch cannot be honoured in `parfor` - the workers are separate
  processes and D-89 exists because of that - and a rule that holds serially but
  not in parallel is the kind this toolbox refuses.
- A member that exceeds its ceiling is a failing member, isolated like any
  other: its slot holds the `MException`, `summary.Failed` names it, and the
  batch warns once.
- The caller's own budget is still not charged by the members, as D-89 decided.

*How it will be shown to work.* One new `tBatch` test, run against the
unchanged code first. A ceiling below one arc's cost makes every member fail with
`gjToolbox:budget:exceeded`. A ceiling above it lets every member run, with its
own count equal to the arc's cost, while the caller's budget stays at zero.

**D-170 WHAT WAS BUILT, WHAT THE TEST WAS SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.* In `propagateBatch`, `iMember` runs a member on
`model.withBudget(gjToolbox.Budget(model.Budget.MaxEvals))`. Its help (ALGORITHM,
step 3) says so, and the reference page was regenerated on Tier A
(`make_doc_html.py --check`: 0 findings).

*One new test*, `tBatch.tAMemberKeepsTheBudgetCeilingOfTheDynamics`. A ceiling
one below an arc's cost makes both members fail with `gjToolbox:budget:exceeded`,
with the batch's warning. A ceiling equal to it lets both run, each counting
exactly the arc's cost, while the caller's own counter stays at 0.

**Fault-injected, both ways.**
- *Against the unchanged code* (`62bd0b4`) it fails for the defect: no
  warning, `summary.Failed` empty, and both slots Solutions.
  `tMembersDoNotShareACounter` passed, as it should.
- *The finished code with the ceiling dropped again*: 1 of 2 fail (the new
  test), with the file restored and compared byte for byte afterwards.

**Predicted before the gate:** `806 + 1 =` **807** default and `822 + 1 =`
**823** `Full`; 35 of 35 classes; **226 files**; `TestRepository` **39** and the
mirror suite **159**, both unchanged.

**D-171 COMMIT `225b26a` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 807 / 807 passed, 0 failed, 0 incomplete`, `wall : 56.64
  s`, `gate : GREEN`.
- `Full`: `result : 823 / 823 passed, 0 failed, 0 incomplete`, `wall : 48.97 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`.

*CI, run 35006504676, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 807 / 807 passed, 0 failed, 0
  incomplete`, `wall : 100.89 s`, `gate : GREEN`. Also `manifest OK, 226 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tBatch 13/13`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.** A batch whose
dynamics carries a finite `MaxEvals` now holds EACH member to it. A caller who
relied on a batch ignoring the ceiling - it never should have - sees members fail
with `gjToolbox:budget:exceeded` and the batch's warning.

---

## 5a.3q A STEP SCHEDULE, D-172 to D-177
## *(2026-09-15)*

*This fixes the owed finding of 5a.3m that an `[S x 2]` `Options.Step` schedule
is validated and then ignored. It was measured again before this decision was
written, and D-172 was written before the code.*

**D-172 A RUN IS ONE STEP SIZE. A SCHEDULE WHOSE STEP CHANGES INSIDE THE SPAN, OR
THAT ENDS BEFORE THE SPAN DOES, IS REFUSED BY NAME AT PLANNING. A SCHEDULE THAT
DOES NEITHER IS HONOURED AS THE ONE STEP IT GIVES THE SPAN.**

*Measured on Tier A*, two-body, order 8, over `[0 7200]` unless stated:

| `Step` | what ran |
|---|---|
| `[60 3600; 30 7200]` | 121 nodes, 60 s apart, bit-identical to `Step = 60` |
| `[60 1800]`, ending inside the span | the same |
| `[60 3600; 60 7200]` | the same |
| `[60 7200; 30 14400]` | the same |
| `[-60 -3600; -30 -7200]` over `[0 -7200]` | 121 nodes, -60 s apart |

`altStormerCowell` and `propagateBatch` run the same 121 nodes, because all three
plan through `corePlanGrid`, which reads `opts.firstStep()` and nothing else. Its
help says "the remaining rows come back in the context", and they do not.
`Options` accepts a schedule with steps of mixed sign, with end times out of
order, and with a NaN end time. No warning in any case.

*Why refuse rather than honour.* Section 5 specifies a multi-step run: L5 merges
segment boundaries from `opts.Step` into the breakpoints, and L4.7's
`"interpolate"` reseed exists for the step change. That run is not one change.
Every layer below the planner holds one grid: `prepare()` is shown ONE `Grid`
and returns breakpoints and a parameter schedule on its nodes; `Solution` keeps
one `Grid` and `eval`, `stm`, `append` and `restart` read rows through it;
the native kernel steps one `t0 + node*h`. A step change inside the span touches
every one. Until that is built, the planner's honest answer to such a schedule is
a refusal before any force evaluation, not a run at a step the caller did not
ask for. The feature stays owed, in 5a.3m.

*The rule.*
1. **`Options` validates what a schedule means on its own**, with the
   `gjToolbox:options:step` it already documents for "a badly shaped segment
   table". The steps share one sign. No end time is NaN. The end times are
   strictly ordered in the direction of the step. An infinite end time may appear
   only in the last row, where it means the schedule does not end - which is what
   `segmentTable()` already returns for a scalar step, `[h, Inf]`.
2. **Row i governs the steps taken after the end time of row i-1, up to and
   including its own end time**, on the axis `tspan` is written on (D-159).
3. **`corePlanGrid` reads the rows that govern the span.** If the schedule's
   last end time falls short of `tspan(2)`, or those rows carry more than one
   step, it refuses with a new `gjToolbox:plan:stepSchedule`. The message names
   the time of the change and the two steps, or the end of the schedule and the
   end of the span, and says how to run it today: two arcs, the second started
   from the first's final state. Otherwise the grid is built with the one step
   those rows carry.
4. **The comparisons are exact.** Both sides are times the caller wrote on one
   axis, with no arithmetic between them, and a tolerance would move a boundary
   the caller placed.
5. A span that runs against the step keeps its existing refusal,
   `gjToolbox:grid:incommensurate`, from `Grid.fromSpan`.

*What changes for a caller.* A schedule that changes the step inside the span
used to run at its first step and now errors. A span starting inside a later row
- `[60 3600; 30 7200]` over `[3600 7200]` - used to run at 60 s and now runs at
the 30 s the schedule gives it. A scalar step is unchanged.

*How it will be shown to work.* Three new tests, each run against the unchanged
code first. `tPlan`: the two refusals, forward and backward, with zero force
evaluations on the counting mock; and the schedules that are honoured, including
a span starting inside a later row. `tGjOptions`: each of the shapes rule 1
refuses. `corePlanGrid`'s false sentence about the context is corrected.

**D-173 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- `Options` validates a schedule's meaning in a new local `iSchedule`, with
  rule 1's four refusals under `gjToolbox:options:step`. The `Step` property and
  the ERRORS entry say what a row governs.
- `corePlanGrid` builds the grid with `iStepOverSpan(opts.segmentTable(),
  tspan)`, which raises `gjToolbox:plan:stepSchedule` for rule 3's two cases.
  Its ALGORITHM paragraph replaces the false sentence about the context.
  `corePlan`'s ERRORS names the new identifier.
- `Grid`'s help no longer says the planner assembles a sequence of grids.
- The four reference pages were regenerated (`make_doc_html.py --check`:
  64 pages, 0 findings).

*Three new tests.*
- `tPlan.tAStepScheduleThatChangesInsideTheSpanIsRefused` (contract). Three
  schedules are refused: the step halving forward, a schedule ending first, and
  the step halving backward. The counting mock records 0 evaluations and 0
  preparations, and the message names "from 60 s to 30 s at 3600 s".
- `tPlan.tAStepScheduleIsHonouredAsTheStepItGivesTheSpan` (unit). Five
  schedules, among them `[60 3600; 30 7200]` over `[3600 7200]` at 30 s, and one
  backward at -30 s. Each builds a grid with the governing step and the
  requested span.
- `tGjOptions.tABadlyShapedStepScheduleIsRefused` (contract). The six shapes
  of rule 1 are refused, and three well-shaped schedules, forward, backward and
  open, are accepted.

**Fault-injected, both ways.**
- *Against the unchanged code* (`499fdd4`) all 3 fail for the defect. The
  planner prepared all three refused schedules. It built three of the five
  honoured ones at the first row's step, whose governing step is 30 s or -30 s,
  and `Options` accepted all six bad shapes.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - the planner reading `firstStep()` again: 2 of 3 fail (both `tPlan` tests);
  - `Options` without `iSchedule`: 1 of 3 (the `tGjOptions` test);
  - a row governing its own start time (`>=` for `>`): 1 of 3 (the honoured
    test, whose span starts at a row's end time).

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean. `TestRepository` ran 39 tests, OK. It rewrites four tracked files with
CRLF on Windows; they were checked to be CR-only and restored.

**Predicted before the gate:** `807 + 3 =` **810** default and `823 + 3 =`
**826** `Full`; 35 of 35 classes; **226 files**; `TestRepository` **39** and the
mirror suite **159**, both unchanged.

**D-174 COMMIT `d09520b` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 810 / 810 passed, 0 failed, 0 incomplete`, `wall : 54.09
  s`, `gate : GREEN`.
- `Full`: `result : 826 / 826 passed, 0 failed, 0 incomplete`, `wall : 43.89 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tPlan 21/21`, `tGjOptions 10/10`.

*CI, run 35008434485, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 810 / 810 passed, 0 failed, 0
  incomplete`, `wall : 99.77 s`, `gate : GREEN`. Also `manifest OK, 226 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tPlan 21/21`, `tGjOptions 10/10`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **A step schedule is not a multi-step run.** It chooses the one step a span
  runs at, and a schedule that changes the step inside the span is refused with
  `gjToolbox:plan:stepSchedule`. A caller who wants two step sizes runs two arcs.
  Those arcs cannot be joined: `append` refuses two steps, and `restart`
  continues at the stored step.
- **A span that starts inside a later row now runs at that row's step**, where it
  used to run at the first row's.
- **`make_doc_html.py` and `TestRepository` rewrite tracked files with CRLF on
  Windows** - all 64 pages for the first. `git diff` hides it, because the
  index normalises line endings, and `git status` does not. Compare with
  `tr -d '\r'` against `HEAD` and check the files out again.

**D-175 RULING BY THE PROJECT OWNER, 2026-09-15: ONE STEP SIZE. `Options.Step` IS
A SCALAR, AND A MULTI-ROW OR MULTI-COLUMN `Step` IS AN ERROR.** It supersedes
D-172's rules 1 to 5, and the first two notes of D-174.

*What it replaces.* D-172 kept the `[S x 2]` schedule of section 5 (L6.1) and
gave it a meaning: the rows that govern the span must carry one step, a span
starting inside a later row runs at that row's step, and `corePlanGrid` refuses
the rest with `gjToolbox:plan:stepSchedule`. The ruling removes the schedule
instead. A schedule that can only ever name one step is a second way to write a
scalar, with rules of its own and a planning refusal behind it, and a multi-step
run is not being built.

*The rule.*
1. **`Options` accepts `Step` only as one real, finite, nonzero number**, the
   step in seconds, negative for a backward arc. Anything else - a row, a column,
   an `[S x 2]` schedule, empty - raises the `gjToolbox:options:step` it already
   documents, before a plan exists.
2. **The schedule's machinery goes.** `Options.firstStep` and
   `Options.segmentTable` are removed, with D-172's `iSchedule`; `corePlanGrid`
   reads `opts.Step`; `gjToolbox:plan:stepSchedule` is no longer raised or
   documented.
3. **Section 5's `[S x 2]` form (L6.1, and L5's "segment boundaries from
   opts.Step") is superseded by this ruling.** It is not owed as a feature.
4. **The help says so**: `Options` (the `Step` property, METHODS and ERRORS),
   `corePlanGrid` (ALGORITHM and ERRORS), `corePlan` (ERRORS) and `Grid`
   ("ONE GRID IS ONE STEP SIZE").

*What changes for a caller, against D-172.* Every multi-row schedule is refused,
including one whose rows all carry the same step. A span starting inside a
later row no longer exists as a case. A scalar step is unchanged.

*How it will be shown to work.* `tPlan`'s two schedule tests from D-173 and
`tGjOptions.tSegmentTableAndFirstStep` test machinery that is gone, and are
removed. `tGjOptions.tABadlyShapedStepScheduleIsRefused` becomes
`tAStepIsOneStepSize`: a row, a column, a schedule, an open schedule and an empty
`Step` are each refused, and positive and negative scalars are accepted. It is
run against the unchanged code first.

**D-176 WHAT WAS BUILT FOR THE RULING, WHAT THE TEST WAS SHOWN TO CATCH, AND THE
COUNT, WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- `Options.validate` accepts `Step` only when it is numeric, scalar, real,
  finite and nonzero, and raises `gjToolbox:options:step` otherwise, with a
  message saying a run is one step size. `firstStep`, `segmentTable` and
  `iSchedule` are removed.
- `corePlanGrid` builds the grid with `opts.Step`. `iStepOverSpan` and the
  `gjToolbox:plan:stepSchedule` entry are removed, and its ALGORITHM paragraph
  says one grid is one step size.
- `corePlan` is byte-identical to its state before D-173, and so is its
  reference page.
- The help of `Options` and `Grid` says it too. The four reference pages were
  regenerated (`make_doc_html.py --check`: 64 pages, 0 findings).
- `tPlan` is byte-identical to its state before D-173. `tGjOptions` loses
  `tSegmentTableAndFirstStep`, and D-173's test becomes `tAStepIsOneStepSize`.

**Fault-injected, both ways**, on `tGjOptions` and `tPlan` whole (28 tests):
- *Against the unchanged code* (`c5abc38`): 1 of 28 fails, the new test. A row,
  a schedule and an open schedule were accepted.
- *On the finished code with `isscalar` replaced by "not empty"*: 1 of 28, the
  same test. `Options.m` was restored and compared byte for byte afterwards.
- *The finished code*: 0 of 28.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean.

**Predicted before the gate:** `810 - 2 - 1 =` **807** default and
`826 - 3 =` **823** `Full`. `tPlan`'s two schedule tests and
`tSegmentTableAndFirstStep` go; the renamed test replaces D-173's one for one.
35 of 35 classes; **226 files**; `TestRepository` **39** and the mirror suite
**159**, both unchanged.

**D-177 COMMIT `53cfcae` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 807 / 807 passed, 0 failed, 0 incomplete`, `wall : 54.67
  s`, `gate : GREEN`.
- `Full`: `result : 823 / 823 passed, 0 failed, 0 incomplete`, `wall : 45.79 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tPlan 19/19`, `tGjOptions 9/9`.

*CI, run 35010830068, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 807 / 807 passed, 0 failed, 0
  incomplete`, `wall : 100.62 s`, `gate : GREEN`. Also `manifest OK, 226 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tPlan 19/19`, `tGjOptions 9/9`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.** `Options.Step` is one
number. Section 5's `[h, segmentEndTime]` schedule, D-172's reading of it and
the two `Options` methods that served it are gone, by the owner's ruling
(D-175). A caller who wants two step sizes runs two arcs, and those arcs cannot
be joined: `append` refuses two steps, and `restart` continues at the stored
step. D-174's third note, on CRLF rewrites, still holds.

---

## 5a.3r WHAT AN OUTPUT SELECTION STORES, D-178 to D-180
## *(2026-09-15)*

*This fixes the owed finding of 5a.3m that `OutputSelection` as an index vector
crashes the planner, and that neither `"nodes"` nor an index list is applied. It
was measured again before this decision was written, and D-178 was written
before the code. `OutputTimes`, the neighbouring finding, is a change of its
own. D-178 was committed as D-175 (`37d1a26`) and renumbered when the owner's
ruling in 5a.3q took that number first.*

**D-178 EACH OUTPUT SELECTION STORES WHAT ITS NAME SAYS, BY ONE RULE THAT EVERY
INTEGRATOR APPLIES, AND `propagate` APPLIES IT AS THE HISTORY IS COLLECTED.**

*Measured on Tier A*, two-body with an analytic gradient, order 8, h = 60 s,
`[0 3600]`, `Variational = "stm"` (m = 7):

| `OutputSelection` | plan `HistoryBytes` | `R` | `Y` | `eval(1800)` | `stm(0, 1800)` |
|---|---|---|---|---|---|
| `"all"` | 30 744 | 61 x 3 | 3 x 7 x 61 | answers | answers |
| `"nodes"` | 30 744 | 61 x 3 | 3 x 7 x 61 | answers | answers |
| `"final"` | 504 | 1 x 3 | empty | `noHistory` | `noHistory` |
| `[0 30 60]` | - | - | - | - | - |

The index vector never reaches a run: `corePlanLayout` dies with
`MATLAB:badSwitchExpression`. `"nodes"` is stored and priced exactly as `"all"`.
`altStormerCowell` stores 61 rows for `"nodes"` too. Every integrator handles
`"final"` in its own copy of the same four lines and nothing else.

*Read, not measured:* `propagate` appends every span's full history and applies
`"final"` only when the Solution is built. So a run holds the whole arc's
history until its last line, whatever the plan's `MemoryEstimate` - which it
prints as "peak memory" - says.

*The rule.*
1. **`"all"`**: every node the run reports, with the trajectory (`R`, `V`,
   `A`) and the column history (`Y`, `Yv`). Unchanged.
2. **`"nodes"`**: every node the run reports, with the trajectory and NO column
   history, so `Y` and `Yv` are empty. This is the middle of the memory policy:
   at m = 13 it keeps one column in thirteen of the position and velocity
   history. `eval` answers. `stm` and `sensitivity` refuse with the
   `gjToolbox:solution:noHistory` they already raise for `"final"`.
3. **An index vector** names grid nodes of the arc: integers from 0 to N,
   strictly increasing. Those nodes, and only those, are stored with the
   trajectory and the column history, and `Solution.Nodes` names them. `stm`
   and `sensitivity` answer at them (D-166). `eval` answers only if they are
   contiguous and at least a stencil wide, as it already checks. A node the
   run does not reach, because a terminal event ended it, is not stored. The
   events record says where the run ended.
4. **`"final"`**: the last node the run reports. Unchanged.
5. **Refusals.** `Options` refuses an index vector that is empty, non-integer,
   negative or not strictly increasing, with `gjToolbox:options:value`, which
   it already raises for a bad `OutputSelection`. The planner refuses an index
   above N with a new `gjToolbox:plan:outputSelection`, before any force
   evaluation.
6. **One authority.** A new `Plan.stored(nodes)` answers which rows of a
   history the plan's policy keeps, and whether their column history is kept.
   `propagate`, `altStormerCowell` and `altIrkGauss` all call it; none carries
   a copy.
7. **`propagate` applies it span by span**, as `iCollect` appends. The history
   it carries between spans is then the stored one, and the Solution is built
   from it with no second selection. The stepper's buffer for the span it is
   stepping is still full: a run's peak is the stored history plus its longest
   span, not the stored history alone. Across 96 fifteen-minute buckets a day
   that span is 180 nodes at h = 5 s; for an arc with no breakpoints it is the
   whole arc. **That the plan prints its `MemoryEstimate` as a peak stays owed**
   (5a.3m).
8. **`MemoryEstimate.HistoryBytes` counts what is stored**: the stored nodes,
   times one column for `"nodes"` and m columns otherwise.

*How it will be shown to work.* New tests, each run against the unchanged code
first:
- `tSolution`: the four selections through `propagate`, and every stored row
  bit-identical to the `"all"` run's row at its node. The same index vector
  and `"nodes"` through `altStormerCowell` and `altIrkGauss`.
- `tPlan`: the index beyond the arc refused at zero evaluations, and
  `HistoryBytes` for each selection.
- `tGjOptions`: each index-vector shape rule 5 refuses.

**D-179 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`Plan.stored(nodes)`** returns the rows a history keeps and whether it keeps
  the column history. It delegates to a hidden static `Plan.storedBy(policy,
  nodes)`, which `corePlanLayout` also uses to price the history before the Plan
  exists. There is one rule and no copy of it.
- **`corePlanLayout`**
  - An index vector becomes `Selection = "index"` with its nodes, and a node
    above N raises `gjToolbox:plan:outputSelection`.
  - `"all"` and `"nodes"` both name every node.
  - `MemoryEstimate.HistoryBytes` counts one column wherever the rule keeps no
    column history. *That is `"final"` as well as `"nodes"`: D-178's rule 8 said
    m columns for `"final"`, but `"final"` has kept no column history since
    before this change, so as built it is priced at one column (504 bytes
    become 72 in the measured case).*
- **`Options`** accepts an index vector only if it is a non-empty, real vector
  of finite, non-negative integers, strictly increasing. Its help says what each
  selection keeps.
- **`propagate`**
  - `iCollect` asks `plan.stored` about the rows held so far plus the new span's.
    It copies the held rows only when the rule drops one, which only `"final"`
    does, and appends only the new rows it keeps, with one column when the
    column history is not kept.
  - The startup's (or the join node's) history is collected through the same
    function.
  - `iAssemble` selects nothing a second time.
- **`altStormerCowell`** records the node of every row and applies `plan.stored`
  when it builds the Solution. **`altIrkGauss`** applies it to rows 0..steps and
  keeps its whole history for the dense output.
- **`Solution`**
  - Its `noHistory` messages name the policy through a new `iSelectionText`:
    `%s` had turned an index vector into control characters.
  - The `Y` property says which policies leave it empty.
- **Help.** `corePlan` and `corePlanLayout` document the new identifier. The
  reference pages of the changed files were regenerated.

*Five new tests*, as D-178 said. `tSolution` also gains a selection argument on
`withStm`, whose default keeps every existing call as it was.
- `tSolution.tEachOutputSelectionStoresWhatItNames` (contract)
- `tSolution.tEveryIntegratorKeepsTheSameSelection` (contract)
- `tPlan.tAnOutputIndexBeyondTheArcIsRefused` (contract)
- `tPlan.tTheMemoryEstimateCountsWhatThePolicyStores` (unit)
- `tGjOptions.tABadlyShapedOutputIndexIsRefused` (contract)

**Fault-injected, both ways**, on the 177 tests of `tSolution`, `tPlan`,
`tGjOptions`, `tGjPropagate`, `tStormerCowell`, `tIrkGauss`, `tBatch`,
`tEvents`, `tEncke` and `tNative`:
- *Against the unchanged code* (the merged tree `14bff20`, with the tests
  added): all 5 new tests fail, and none of the other 172.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - `propagate` collecting every row and column again: 2 of 5 new fail (both
    `tSolution` tests). `tFinalOnlyDegradesWithAClearError` fails with them.
  - The rule keeping every row for an index vector: 2 of 5.
  - `altIrkGauss` ignoring the rule's rows: 1 of 5,
    `tEveryIntegratorKeepsTheSameSelection`.
  - The planner not checking the last index: 1 of 5,
    `tAnOutputIndexBeyondTheArcIsRefused`.
  - The memory estimate keeping m columns for `"nodes"` and `"final"`: 1 of 5,
    `tTheMemoryEstimateCountsWhatThePolicyStores`.
  - `Options` accepting any numeric selection: 1 of 5,
    `tABadlyShapedOutputIndexIsRefused`.
- *The finished code*: 0 of 177.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean. `TestRepository` ran 39 tests, OK.

**Predicted before the gate:** `807 + 5 =` **812** default and `823 + 5 =`
**828** `Full`. 35 of 35 classes; **226 files** (no file added); `TestRepository`
**39** and the mirror suite **159**, both unchanged.

**D-180 COMMIT `e08ffdf` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 812 / 812 passed, 0 failed, 0 incomplete`, `wall : 55.26
  s`, `gate : GREEN`.
- `Full`: `result : 828 / 828 passed, 0 failed, 0 incomplete`, `wall : 45.86 s`,
  `gate : GREEN`.
- Both: 226 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tSolution 16/16`, `tPlan 21/21`, `tGjOptions 10/10`.

*CI, run 35012011697, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 812 / 812 passed, 0 failed, 0
  incomplete`, `wall : 100.68 s`, `gate : GREEN`. Also `manifest OK, 226 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tSolution 16/16`, `tPlan 21/21`, `tGjOptions 10/10`.
- The `Full` tier was not dispatched, for D-149's reason.

*The merge order, checked before this was written.* In a detached worktree at
`main` (`e30e0c0`), the four branch heads were merged in order, each with a
merge commit: #44 (`9fde393`), #45 (`5190454`), #46 (`ebf8ac6`), #47 (`e08ffdf`).
Every merge was clean. Every result's tree was identical to the head just
merged, and `make_manifest.py --check` passed at every step.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **`"nodes"` no longer keeps the column history**, so `stm` and `sensitivity`
  on such a run refuse with `noHistory`. A caller who used `"nodes"` as a
  synonym for `"all"` - it was one - needs `"all"`.
- **An index vector lists grid nodes, not times.** Node k is at
  `tspan(1) + k*h`.
- **`"final"` is priced at one column now**, so a plan's `HistoryBytes` for it
  is m times smaller than before.
- **The collected history is the stored one**: code that reads
  `propagate`'s internal history must go through `Plan.stored`.

---

## 5a.3s THE CONSOLIDATION STAGE AND LEVEL L11, D-181 to D-186
## *(2026-09-15)*

*Four rulings by the owner, given after reviewing the state of the levels, and the
list they turn into. This section is a record: no code changes with it.*

**D-181 RULING: THE TOOLBOX IS CONSOLIDATED BEFORE IT GROWS. L8 TO L10 ARE
FINALISED; WHAT IS DEFERRED AND NOT PART OF THEM IS PLACED IN A NEW LEVEL, L11.**

*Why a ruling was needed.*
- The level path was left. The native binding (issue #31, D-110 to D-147) was
  built outside the level plan, while L8 and L9 were half done and L10 not
  started. Work-precision (L9.5) and Encke (L3.4) came ahead of L8. Levels
  marked done were repaired afterwards: events (D-152), the time axis (D-159),
  interpolate breakpoints (D-163) and the audit findings (D-166 to D-180).
- Of the levels, **only L0 has its acceptance gate recorded with measured
  numbers** (5a.1). The ☑ on L1 to L7 in section 6 mean built and green.
- Several documented behaviours were hollow, and D-185 lists them.

*The rule.*
1. **Consolidation first.** The existing functionality is finalised and made
   robust and sound. L8, L9 and L10 are completed as specified, except where a
   decision supersedes the text. Every level's acceptance gate, L1 to L10, is
   run and recorded with measured numbers.
2. **No new functionality until the stage is recorded as done.** Every piece of
   work is classed as finalising (a defect, a documented promise, a spec item of
   L0 to L10, a test, a document) or new. Only the first is done now.
3. **Deferred items that are not part of L8 to L10 form L11** (section 5,
   section 6). The spec items are KEPT, not struck. L11 holds `Solution.plot`
   (L6.2), invariant auto-selection (L7.1, D-70), stm and sensitivity between
   stored nodes (D-167), the native binding's refused cases (D-133, D-134) and
   events for the two alternatives.
4. **Dropped, not deferred:** a run with more than one step size (D-175).

**D-182 RULING: DISTRIBUTION IS GITHUB ONLY. NO `.mltbx` IS BUILT, NOW OR
LATER.** Stated by the owner when #41 was made ready, and confirmed on
2026-09-15: "mltbx will not be built. You can drop it. It is Github-only".

*What it removes, in the L10.5 round and not in this record.*
- The `buildtool package` task and its `.mltbx`, `ToolboxOptions` and install
  and uninstall smoke test.
- The stable UUID's purpose: `gjToolbox.versionInfo`'s `Uuid`, D-12, and
  `.BuildDate` "when the .mltbx was packaged".
- The `.mltbx` sentences in README and CLAUDE.md, and in section 7's
  checklist.

*What L10.5 keeps.* A clean clone, set up by `gjToolboxSetup()`, puts
`toolbox/` and only `toolbox/` on the path. It indexes the generated reference
pages for `doc` without `savepath`. It runs the `unit` tag green. The L10 gate's
".mltbx installs, doc integration works, the smoke test passes" is read as
exactly that. The section 5 text stays as written and this ruling supersedes it.

**D-183 RULING: THE TIME-WINDOWED SENSITIVITIES ARE IMPLEMENTED AS L3.3
SPECIFIES.**

*What L3.3 asks* (P-11, section 5):
- While bucket j is open, `dr/dp_j` is propagated from zero under the
  inhomogeneous variational equation, forced by that parameter's `Gp`.
- When the bucket closes at t_j, the 2n-vector and `Phi(t_j, t0)` are stored.
- Any later value is reconstructed as `Phi(t,t0) Phi(t_j,t0)^-1
  d[r;v]/dp_j(t_j)`.
- `sensitivity(sol, t)` returns `[2n x p]` for all p declared parameters.
- THE test: reconstruction of a closed bucket matches the same column carried
  naively for the whole arc, to 1e-10.

*What exists* (measured in 5a.3m, and read since):
- `sensitivity` returns the carried columns, 6 x 3 for 12 declared parameters,
  and nothing is stored at a bucket's close.
- *Read, not measured:* the column forcing does not follow the schedule.
  - `corePlanLayout` binds the carried columns to parameter ids `1..carried`.
  - `propagate` gives each column the union of the windows of every parameter
    the schedule reuses it for.
  - `VariationalSource` forces column k with `Gp(:, k)` over that union.
  - So a parameter beyond the first `carried` is never forced, and a reused
    column is forced by its first parameter's partial in its later windows.
  - `tSolution`'s fixture gives every bucket the same `Gp` columns, which is
    why no test can see it.

*The round that implements it* measures this first, builds the scheme to L3.3's
text, and ships L3.3's tests: the reconstruction against naive carrying to
1e-10, exactly zero before a bucket opens, and `cond(Phi)` growing about as t^2
over a day.

**D-184 RULING: `OutputTimes` AND `cond(Phi)` ARE IMPLEMENTED.**
- **`OutputTimes`.** L6.1 says "evaluate the solution at these times", and L5
  says the plan resolves them into "an interpolation request list". Today they
  are range-checked and dropped (5a.3m). The round decides where the evaluated
  states live on the Solution and records that before the code. It covers every
  output policy, because a policy that discards the history is exactly when
  output times matter.
- **`cond(Phi)`.** L3.3 says to "report cond(Phi) in the diagnostics"; L6.2's
  `report` and L10.3 step 8 list it; `Solution`'s help and theory section 5.1 say
  it is recorded. Nothing computes it. The round computes it where L3.3 puts
  it: at the Phi that is inverted, the boundary Phi of a closed bucket
  included. It reports it in `Diagnostics` and `report()`.

**D-185 THE CONSOLIDATION LIST.** Every item found open on 2026-09-15, by level,
with its source. It is the work of the stage, and each item is a change of its
own (one open PR at a time). *Read* marks an item found by reading and not yet
measured.

*Correctness and soundness*
- **L3.3** - the sensitivities and their reconstruction (D-183), `cond(Phi)`
  (D-184). *(Built by D-187 and D-188, 5a.3t.)*
- **L4 and L9.4 item 10** - *read:* the smoothness monitor cannot fire through
  `propagate` or `altStormerCowell`. Both call `coreSmoothness(state.Aw, C)`
  without the history it compares against, and with no history it always
  answers "no discontinuity". So `gjToolbox:propagate:discontinuity` and
  `Diagnostics.DiscontinuitiesFlagged` are dead, though `SmoothnessMonitor`
  defaults to true. *(Fixed by D-193 and D-194, 5a.3v.)*
- **L5, L6** - `OutputTimes` (D-184). *(Built by D-190 and D-191, 5a.3u.)*
- **L5 and L9.5 item 7** - the plan prints `MemoryEstimate` as "peak memory"
  without the stepper's buffer for the span in hand (5a.3m, D-178). L9.5 asks
  for the measured peak against a stated bound.
- **L4.7 and L10.3** - the restart overhead is 24 per cent at 15-minute
  buckets against P-18's 15 (D-54). The cheaper starter D-54 names is L8.1.

*The levels' own work*
- **Acceptance gates.** L1 to L10, each run and recorded with measured numbers
  against its gate text. The L6 gate's Koblick cross-validation was
  never run until 2026-09-17, when it was run once and its figures recorded
  in 5a.3an (D-220); it is L9.6's `tExternal`, which reproduces it wherever
  the archive is on the path and checks the recorded verdict where it is not.
- **L1** - D-85's ninth `coeffVerify` property for the ordinate rows. *(Done by D-196 and D-197, 5a.3w; D-31's improvement stays open.)* D-31's
  exactness check above order 10 on the Lagrange basis. Section 11.5's
  "generator not yet written" is stale.
- **L3.3** - Phi against central finite differences to 8 digits; today
  `tGjPropagate` asserts RelTol 1e-6. *(Done by D-196 and D-197, 5a.3w.)*
- **L4** - D-109's `tStep` MEX-ceiling column; D-100's structural lint rule.
- **L8.1** `altRkn1210`. *(Done by D-199, D-200 and D-201, 5a.3x to 5a.3z. The
  owner cleared the sourcing block on 2026-09-16; the tableau is verified in
  `tools/python/rkn_reference.py`, which also emits `gjToolbox.rknData`. The
  component text's "for r'' = a(t,r,v)" could not be met and is corrected by
  D-200: the published tableau is a SPECIAL Runge-Kutta-Nystrom and a
  velocity-dependent model is refused. Its other two claimed roles are NOT
  delivered and are not owed either - as the startup engine, because D-56's
  startup converged and is what the summed kernel's claims rest on, and as
  the truth generator, because `gjToolbox.referenceKepler` already is one and
  is exact. What is delivered is the third: the eccentric-orbit crossover,
  measured in both directions.)*
- **L8.3** - the variational columns, the two-body symplecticity test to
  1e-14 that needs them, the step control, and D-98's two bands. *(Decided by
  D-202, 5a.3aa: the columns reuse the factorisation and NOT the node
  Jacobian, which is a correction to D-96's sketch and not an implementation
  of it; the step control is recorded as unmeetable as written, because
  Gauss-Legendre has no embedded pair; the two bands move to what Tier A
  measures.)*
- **L8.4** `altMcpi`, including `Parallel = "nodes"`, which `Options` does not
  accept today. *(Designed by D-204, 5a.3ab: the Picard operator is built at
  run time rather than shipped, because the reason R2 ships constants - a
  condition number of 2.2e12 - does not transfer to a product of closed
  forms measured at 1e4; the segment is one grid step; the 5-15x cost claim
  is confirmed by measurement at 11.7x.)*
- **L8 gate** - drop-in substitutability and crossovers measured. *(Done by
  D-207 and D-208, 5a.3ac. Measuring substitutability BEFORE writing the gate
  found it false - `altMcpi` refused `eval` at its own default degree - and
  the crossover table corrected `altMcpi`'s headline cost from a
  fixed-setting 8.59x to an equal-accuracy 2.6x. `tests/tAlternatives.m`
  asserts all three clauses.)*
- **L9** - all six components: fixtures and the tolerance registry, coefficient
  properties, contracts (identifiers both ways, shapes at m = 1 and 13,
  substitutability, the mock's call contract, contraction), precision,
  performance with `resources/perfBaseline.mat`, and regression and external
  (a frozen LEO arc, STM and stm+params fixtures, Koblick GJ8). Plus coverage
  of at least 90 per cent, the mirror's Kepler round trip under Windows Python
  (D-144), and the `Full` tier on CI (not dispatched since D-149).
- **L10.1** - help audit:
  - `Grid`'s TimeZone "TAI" text and failing example;
  - `mustBeDynamics`'s pre-L3 text and throwing example;
  - 17 of 62 EXAMPLE blocks that do not run;
  - `gjToolbox:dynamics:noGradient` undocumented;
  - `Contents.m` missing;
  - units on every INPUTS and OUTPUTS entry.
- **L10.2** - the ten topic pages, DynamicsLifecycle first, under D-18's
  format.
- **L10.3** - `tJ2ReferenceArc` and its example.
- **L10.4** - theory section 9's public-surface table; `CHANGELOG.md`, whose
  `[Unreleased]` holds only L0; `doc/benchmarks.md`.
- **L10.5** - as D-182 leaves it.

*The record and the repository*
- Section 6's stale rows: L8's "local verdict owed" and the D-142 row's "not
  yet merged". No rows exist for #38 and #40 to #47.
- Section 7's checklist, which is unticked.
- D-36 to D-40, which are absent from this document.
- The two `## 4.` headings.
- Section 12's repository name.
- README's status block and its "Verification status" paragraph, which says
  MATLAB is unavailable. They break CLAUDE.md rule 6.

*New, and therefore L11 or dropped* - see D-181, rules 3 and 4.

**D-186 THE STACK LOST TWO PULL REQUESTS, AND NO PULL REQUEST IS STACKED AGAIN.
EVERY ONE TARGETS `main`.**

*What happened, 2026-09-15.*
- #44 targeted `main`. #45, #46 and #47 each targeted the previous one's branch.
- #44 was merged and its branch deleted. **GitHub closed #45 unmerged** rather
  than retargeting it.
- #46 was merged into its own base, `claude/batch-budget` (commit `9cd7758`), not
  into `main`. Its branch was deleted, and **#47 was closed unmerged** as well.
- So `main` held #43 and #44, while #45, #46 and #47 - green on both tiers and
  recorded - existed only on branches.
- Nothing was lost. The local `claude/output-selection` at `345e8be` holds all
  three as verified.
  - Merged into `main` at `25be796` in a detached worktree, it merged cleanly;
    the result's tree equalled the branch and `make_manifest.py --check` passed.
  - So did this branch.

*The rule.*
1. **A pull request targets `main`**, never another pull request's branch.
2. **When work depends on an unmerged pull request, its branch contains that
   pull request's commits and still targets `main`.** Merging the earlier one
   first shrinks the later one's diff and cannot close it.
3. **The three are restored as one pull request** from `claude/output-selection`
   at `345e8be`, unchanged. Their records, D-169 to D-180, stand as written.
   Each speaks of its old number, and the new pull request points back at them.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **Do not start anything in L11**, and do not add functionality that is not in
  D-185, until the consolidation stage is recorded as done.
- **No `.mltbx`.** `buildtool package` is removed in the L10.5 round. Until then
  it exists and must not be used as a gate.
- **Stack nothing.** Every pull request targets `main` (D-186).
- **The sensitivities are not trustworthy** for a parameter whose column is
  reused, and not for any parameter beyond the first `carried` (D-183, read).
  Nothing downstream should rely on them before that round.

---

## 5a.3t THE TIME-WINDOWED SENSITIVITIES AND cond(Phi), D-187 to D-189
## *(2026-09-15)*

*This implements D-183 and the `cond(Phi)` half of D-184. The defect D-183 had
only read was measured before this decision was written, and D-187 was written
before the code.*

**D-187 EACH DECLARED PARAMETER IS FORCED IN ITS OWN WINDOW, A CLOSED WINDOW IS
STORED AND RECONSTRUCTED THROUGH Phi, `sensitivity` ANSWERS FOR ALL p, AND
`cond(Phi)` IS REPORTED.**

*Measured on Tier A.*
- **The setup.** A two-body source with three empirical accelerations per 900 s
  bucket. Its `Gp` is the identity in the bucket holding t and zero elsewhere.
  Four buckets over `[0 3600]`, restarts declared at 900, 1800 and 2700 s,
  order 8, h = 60 s, one-sided startup, `Variational = "stm+params"`.
- **The windowed plan** carries 3 columns for the 12 parameters, with
  `ParameterId = [1 2 3]`. Its schedule gives parameters 1, 4, 7 and 10 the
  same column.
- **The reference** is a naive run: the same source declaring all 12 always
  active, so all 12 columns are carried.
- **Against it:**
  - The windowed column holds parameter 1's sensitivity, bit-identical to the
    reference, for the whole arc.
  - Parameters 4, 7 and 10 are never computed. At 1320 s the reference
    sensitivity to parameter 4 has norm 9.44e4, while the column returned for
    it holds parameter 1's, 8.63e5. At 3600 s: 4.62e6 against 2.13e6.
  - `sensitivity(t)` is 6 x 3.
- **A second finding, in the reference itself.** The naive run's column for
  parameter 4 is 220 at 900 s, the node where its bucket OPENS. The last
  corrector of the first segment evaluates at 900 s, and the source's `Gp`
  already answers for bucket 2 there. The sensitivity is taken from the arc's
  start, so its value at the opening should be zero. Carrying a column naively
  across a boundary cannot be done exactly with an accel that sees only t.
  That is why the reference for the tests below is one run per bucket, with
  the same forcing rule, rather than all columns carried.
- **`cond(Phi(t, t0))`**, LEO two-body, order 8, h = 60 s, one day:
  - 1.99e8 at 1 h, 1.96e9 at 4 h, 1.74e10 at 12 h and 6.54e10 at 24 h;
  - near whole orbits 2, 4, 8 and 15 it is 1.16e9, 4.64e9, 1.86e10 and 6.53e10;
  - the fitted exponent is **1.998**, so L3.3's "~t^2" holds.

*The rule.*
1. **A window edge inside the span is a restart.** When a run carries
   sensitivities, `corePlanLayout` adds every `ActiveFrom` and `ActiveTo`
   strictly inside the span as a breakpoint of origin `"parameter"` and mode
   `"restart"`.
   - A model breakpoint at the same node keeps its origin, and its mode becomes
     `"restart"`.
   - An edge that is not on a node raises `gjToolbox:plan:breakpointOffNode`:
     the source was shown the grid.
   - Why a restart: a column's forcing switches there, a discontinuity in that
     column's acceleration; and a reused column changes parameter there, which a
     carried difference table cannot express.
2. **Forcing is per segment.** Between two boundaries each carried column serves
   at most one parameter: the one whose window covers the segment.
   - `propagate` sets that assignment on the extended dynamics before each
     segment. Every evaluation in the segment forces the column with `Gp(:, j)`,
     or with nothing when no parameter is assigned. The direction of the arc
     decides which edge opens a window.
   - `modelVariational`'s `Windows` keep their meaning for an extended system
     used without the planner, which sets no assignment.
3. **At a boundary, before the reseed:**
   - where a parameter's window closes, its column's `[R; V]` and
     `Phi(t_j, t0)` are stored;
   - where a window opens, its column is set to zero, and the restart builds
     its stencil from that.
4. **`Gp` must be full width, as the interface says.** A `Gp` with fewer columns
   than the parameter it must force raises `gjToolbox:variational:gpWidth`. The
   old accel skipped such a column silently.
5. **`sensitivity(sol, t)` returns `[2n x p]`** for every declared parameter:
   - zero at and before the node where its window opens, and zero for a window
     the arc has not reached;
   - its column at node t while the window is open, the closing node included;
   - `Phi(t, t0) (Phi(t_j, t0) \ S_j(t_j))` after it closes, solving against
     the stored boundary Phi rather than inverting it.

   The Solution keeps the stored boundaries in a new `Closed` property:
   parameter, time, node, S, Phi and cond, one entry per closed window.
6. **`cond(Phi)` is reported**, as `Diagnostics.CondPhi` with `.Final` (the arc's
   last Phi), `.Closed` (each stored boundary Phi) and `.Max`; `report()` prints
   it. A run without the state transition columns reports NaN, not a number.
7. **`restart()` refuses a Solution that carried sensitivity columns**, with
   `gjToolbox:solution:restartParams`. The continuation's plan lays out its own
   windows for its own span, and the stored columns belong to the old ones.
   Continuing across that would start the new windows from the old
   parameters' values.
8. *Read, recorded for D-185 and not fixed here:* `append` accepts a fresh arc
   started from the last state, whose Phi restarts at the identity at the join.
   So `stm` across the join divides matrices taken from two different origins.

*How it will be shown to work*, each test run against the unchanged code first:
- **`tVariational`, THE test of L3.3.** Twelve parameters in four buckets,
  reused columns, against one run per bucket with the same breakpoints and no
  reuse. Every parameter's sensitivity at nodes inside and after its window
  agrees to 1e-10 relative.
- **`tVariational`:** a sensitivity is exactly zero at and before its window
  opens.
- **`tVariational`, precision:** `Diagnostics.CondPhi.Final` equals `cond` of
  the arc's last Phi, and over arcs of 2, 4, 8 and 15 orbits grows with a
  fitted exponent of 2 within 0.1.
- **`tVariational`, contract:** the `Gp` width refusal.
- **`tPlan`:** window edges become restart breakpoints of origin
  `"parameter"`.
- **`tSolution`:** the restart refusal. The existing sensitivity test changes
  from 6 x 3 to 6 x 12 and asserts all three cases of rule 5.

**D-188 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`Plan.windowNodes()`** returns every declared parameter's window as grid
  nodes `lo..hi` and the carried column that serves it. It is the one
  conversion from window times to nodes; the driver and the Solution both read
  it. Nodes rather than times, because two doubles naming one node can differ
  by an ulp.
- **`corePlanLayout`**
  - Adds every window edge strictly inside the span as a `"parameter"`
    restart, and turns a model breakpoint at the same node into a restart.
    Edges are matched by node.
  - Refuses an off-node edge with `gjToolbox:plan:breakpointOffNode`.
  - **One refusal D-187 did not name, found while building it:**
    `gjToolbox:plan:windowEdge`. The startup reports nodes up to its stencil's
    top, and a restart reports M-1 nodes past its boundary, so an edge inside
    either is stepped over and its column never switches. The planner refuses
    such an edge, and `corePlan` documents it.
- **`VariationalSource`**
  - An `Active` assignment set through `withActive`. With one set, a carried
    column is forced by its assigned parameter at every evaluation of the
    segment; without, the old `Windows` rule applies.
  - `gjToolbox:variational:gpWidth` for a `Gp` too narrow for the parameter
    being forced.
- **`propagate`**
  - Sets the first segment's assignment.
  - At every boundary, before the reseed, `iSwitchWindows` stores each closing
    window's `[R; V]` and Phi with their `cond`, clears each opening window's
    column, and sets the next assignment.
  - Adds `Diagnostics.CondPhi`, and hands the stored record to the Solution as
    `Closed`.
  - `iModeAt` now restarts when ANY breakpoint at the node says restart. It
    used to read only the first.
- **`Solution`**
  - `Closed` is optional in the constructor, and `append` carries it with its
    nodes counted on.
  - `sensitivity` answers `[2n x p]` by D-187's rule 5, solving once per
    closing node against the stored Phi.
  - `report()` prints `cond(Phi)`, and `restart()` refuses a sensitivity run
    with `gjToolbox:solution:restartParams`.
- **Help and documents.** The help of `Plan`, `Solution`, `VariationalSource`,
  `modelVariational`, `corePlan` and `corePlanLayout` says all of this, and
  their reference pages were regenerated (`make_doc_html.py --check`: 64
  pages, 0 findings). `doc/theory.tex` gains the two details that make the
  scheme exact, and the measured t^2.
- **A new fixture, `tests/bucketDynamicsSource.m`**: two-body motion with three
  empirical accelerations per bucket, whose `Only = b` declares one bucket.

*Seven tests.*
- Six are new:
  - `tVariational`: the reconstruction against one run per bucket;
    exact zero before a window opens; `cond(Phi)`; the `Gp` width refusal.
  - `tPlan`: window edges as restarts, and the spacing refusal.
  - `tSolution`: the restart refusal.
- One changed: `tSolution`'s sensitivity test answers 6 x 12.

*Measured on the finished code*, against the per-bucket reference over all 60
nodes:
- An open window's sensitivity agrees **bit for bit**.
- A reconstructed closed window agrees to **1.3e-14 relative**, four orders
  inside L3.3's 1e-10.
- The windowed run and each reference cost the same 436 force evaluations.
- `cond(Phi)` is 1.44e6, 1.67e7 and 8.11e7 at the three closings, and 1.99e8
  at the hour.

**Fault-injected, both ways**, on the 131 tests of `tVariational`, `tPlan`,
`tSolution`, `tGjPropagate`, `tReseed`, `tEncke`, `tEvents` and `tStartup`:
- *Against the unchanged code* (`957af29`, tests added): all 7 fail, and none of
  the other 124. `tAGpNarrowerThanItsParameterIsRefused` failed there for a
  fixture reason - the mock's `a = -r` stops the startup at h = 60 s before
  bucket 2 - and was corrected to zero acceleration. So its evidence against the
  old behaviour is the first injection below, which restores that behaviour
  exactly.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - a narrow `Gp` skipped in silence again: 1 of 7, the width refusal;
  - an opening window's column not cleared: 1 of 7, the reconstruction;
  - a closing window not stored: 2 of 7, the reconstruction and `tSolution`'s
    sensitivity test;
  - each column serving its first parameter throughout, the old union rule:
    2 of 7, the reconstruction and the width refusal, which is never reached;
  - no window-edge breakpoints in the planner: 3 of 7;
  - the window-edge spacing not checked: 1 of 7, `tPlan`'s test;
  - the reconstruction inverting the stored Phi: 1 of 7, `tSolution`'s exact
    comparison;
  - `cond` taken of the position half: 1 of 7, the `cond(Phi)` test.
- *The finished code*: 0 of 131.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean. `TestRepository` ran 39 tests, OK, and its CRLF rewrites were checked and
restored.

**Predicted before the gate:** `812 + 5 =` **817** default and `828 + 6 =`
**834** `Full` (the `cond(Phi)` test is tagged `precision`). 35 of 35 classes;
**227 files** (the fixture is new); `TestRepository` **39** and the mirror
suite **159**, both unchanged.

**D-189 COMMIT `f897d8c` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI.
`Full` CAME BACK AT ITS PREDICTED COUNT; THE DEFAULT TIER DID NOT, AND THE
PREDICTION WAS WRONG, NOT THE RUN.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 818 / 818 passed, 0 failed, 0 incomplete`, `wall : 61.03
  s`, `gate : GREEN`.
- `Full`: `result : 834 / 834 passed, 0 failed, 0 incomplete`, `wall : 47.87 s`,
  `gate : GREEN`.
- Both: 227 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tVariational 17/17`, `tPlan 22/22`,
  `tSolution 17/17`.

*CI, run 35017925207, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 818 / 818 passed, 0 failed, 0
  incomplete`, `wall : 103.01 s`, `gate : GREEN`. Also `manifest OK, 227 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tVariational 17/17`, `tPlan 22/22`, `tSolution 17/17`.
- The `Full` tier was not dispatched, for D-149's reason.

**THE MISSED PREDICTION.** D-188 predicted 817 default, on the reading that a
`precision` test runs only in `Full`. It does not. `run_gjToolbox`'s default tag
set is `unit`, `property`, `contract`, `precision` and `regression`; only `perf`
is added by `Full`, the one machine-dependent tag (the runner's own help says
why). So the `cond(Phi)` test runs in both tiers: `812 + 6 = 818` default and
`828 + 6 = 834` `Full`, which is what both came back as. The counting was wrong,
not the run.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **`sensitivity(t)` is `[2n x p]` now**, one column per declared parameter. A
  caller that indexed the old `[2n x carried]` result by carried column reads
  a different parameter in the same position. `Solution.Closed` holds what was
  stored at each closing.
- **A run carrying sensitivities restarts at every window edge**, which costs a
  startup per edge (86 evaluations at order 8). The plan prints the restarts
  under origin `"parameter"`.
- **`restart()` of such a run is refused.** Propagate the next arc afresh.
- **Only `perf` is outside the default tier.** Count `precision` in both.

---

## 5a.3u OUTPUT TIMES, D-190 to D-192
## *(2026-09-15)*

*This implements the `OutputTimes` half of the owner's ruling D-184. The finding
was measured in 5a.3m, and D-190 was written before the code.*

**D-190 OUTPUT TIMES ARE EVALUATED AS THE RUN PASSES THEM AND KEPT ON THE
SOLUTION, WHATEVER THE OUTPUT SELECTION KEEPS.**

*What exists.*
- `OutputTimes` is range-checked by the planner, recorded as
  `Plan.OutputPolicy.InterpolationTimes`, and read by nothing. The Solution is
  identical with and without `OutputTimes = [100 200]` (5a.3m).
- `eval`'s `noHistory` message recommends asking for `OutputTimes` at plan
  time, advice that could not work.
- `altIrkGauss`'s help says `OutputTimes` is "validated ... and then unused".
- `tGjPropagate.tOutputTimesAreInterpolated` tests `eval`, not `OutputTimes`.

*Why during the run.* A caller who keeps `"final"` for a 30-day arc keeps no
history, so an output time cannot be answered afterwards. That caller is
exactly the one who needs output times. The interpolant `eval` uses needs only
the M nodes ending at the base node of the query (D-62). So the run can answer a
time as soon as those rows exist, and carry just the last M-1 rows from one span
to the next.

*The rule.*
1. **The Solution gains `Output`**: `.T` [K x 1], the output times in the order
   the caller gave them, and `.R`, `.V`, `.A` [K x n], the trajectory there.
2. **`propagate` answers each time when its stencil's rows have been collected.**
   The stencil is the M nodes ending at the base node, by `eval`'s rule. The
   rows come from a rolling window carried between spans, before the output
   selection discards them.
3. **One computation.** The body of `eval`'s interpolation moves into one hidden
   static function, and `eval` and `propagate` both call it. So for a run that
   keeps its history, `Output` equals `eval(OutputTimes)` bit for bit, and for
   one that does not, the same numbers are produced without it.
4. **A time the run does not reach, because a terminal event ended it, is not
   output.** `Output.T` lists the times that were answered, and the events
   record says where the run ended.
5. **The alternatives honour it too.**
   - `altStormerCowell` answers from its history with the same function.
   - `altIrkGauss` answers from its collocation polynomial, the dense output
     its help promises. It keeps the stage accelerations only when output
     times or the dense output are asked for.
   - `propagateBatch` inherits it from `propagate`.
6. **`MemoryEstimate` gains `.OutputBytes`**, three arrays of n doubles per
   output time, and `.TotalBytes` includes it.

*How it will be shown to work*, each test run against the unchanged code first:
- **`tGjPropagate`.** `tOutputTimesAreInterpolated` becomes a test of
  `OutputTimes`. For `"all"`, `"final"`, `"nodes"` and an index vector, with
  times at a node, between nodes, inside the startup's nodes and in the caller's
  order, `Output` is bit-identical to the `"all"` run's `eval` at those times.
- **`tEvents`:** with a terminal event, only the times before it are output.
- **`tStormerCowell` and `tIrkGauss`:** each alternative's `Output` equals its
  own dense output at the requested times.
- **`tPlan`:** `OutputBytes`.

**D-191 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`Solution.interpolateRows`**, hidden and static, is the body of `eval`'s
  interpolation moved out.
  - It takes the rows at hand and the arc's first and last nodes, which bound
    the base node.
  - `eval` calls it with a solution's own rows, after its contiguity check;
    `propagate` calls it from a rolling window.
- **The Solution gains `Output`**: `.T`, `.R`, `.V`, `.A`, empty unless asked
  for.
  - `append` concatenates it, and `report()` counts the times answered.
  - `Solution.noOutput(n)` is the empty value.
- **`propagate`**
  - Before each span is collected - the startup's or join node's rows, each
    stepped span, each restart's stencil - `iAnswer` answers every pending
    time whose M-node stencil lies in the rows now held.
  - It carries the last M-1 rows forward, and bounds the base node by the
    arc's first node and the grid's last, as `eval` bounds it by the stored
    ones.
  - The answered times reach the Solution in the caller's order.
- **The alternatives.**
  - `altStormerCowell` answers from its whole history before its output
    selection, with the same function and `coeffTables(order)`, which is what
    `eval` rebuilds.
  - `altIrkGauss` keeps its stage accelerations when output times are asked
    for, and answers from its collocation polynomial.
- **`MemoryEstimate.OutputBytes`**, included in `.TotalBytes`.
- **Help:** `Options` (`OutputTimes`), `Plan` (`MemoryEstimate`), `Solution`
  (`Output`, ALGORITHM), and `altIrkGauss` (READ, and when stages are kept). The
  four reference pages were regenerated (`make_doc_html.py --check`: 64 pages,
  0 findings).

*Five tests, one of them rewritten:*
- `tGjPropagate.tOutputTimesAreInterpolated`: all four selections against the
  `"all"` run's `eval`, bit for bit, and `eval` against Kepler at 1e-10.
- `tEvents.tAnOutputTimeAfterATerminalEventIsNotOutput`
- `tStormerCowell.tOutputTimesAreAnsweredFromItsOwnHistory`
- `tIrkGauss.tOutputTimesComeFromTheCollocationPolynomial`
- `tPlan.tTheMemoryEstimateCountsTheOutputTimes`

**Fault-injected, both ways**, on the 151 tests of `tGjPropagate`, `tEvents`,
`tStormerCowell`, `tIrkGauss`, `tPlan`, `tSolution`, `tEncke` and `tBatch`:
- *Against the unchanged code* (`5b759f9`, tests added): all 5 fail, and none of
  the other 146.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - `propagate` answering no output time: 2 of 5;
  - the base node not bounded below by the arc's first stencil: 1 of 5, the
    time inside the startup's nodes;
  - no rows carried between spans: 2 of 5;
  - a time past the run's end output anyway: 1 of 5, `tEvents`'s test;
  - `altStormerCowell` answering nothing: 1 of 5;
  - `altIrkGauss` keeping no stages for output times: 1 of 5;
  - the memory estimate leaving the output out of the total: 1 of 5.
- *The finished code*: 0 of 151.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean; `TestRepository` ran 39 tests, OK, and its CRLF rewrites were
checked and restored.

**Predicted before the gate:** `818 + 4 =` **822** default and `834 + 4 =`
**838** `Full` - four new tests, all in default tags, and the rewritten one
already counted. 35 of 35 classes; **227 files**; `TestRepository` **39** and
the mirror suite **159**, both unchanged.

**D-192 COMMIT `1d63d3f` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 822 / 822 passed, 0 failed, 0 incomplete`, `wall : 54.54
  s`, `gate : GREEN`.
- `Full`: `result : 838 / 838 passed, 0 failed, 0 incomplete`, `wall : 45.35 s`,
  `gate : GREEN`.
- Both: 227 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tGjPropagate 24/24`, `tEvents 13/13`, `tPlan 23/23`.
  `tStormerCowell` and `tIrkGauss` are 20/20 and 24/24 by default, and one
  more each in `Full`, their `perf` rows.
- The logs were written under the D-188 file names in the scratch directory,
  because the gate script's names were copied and not all were changed. Each
  carries its own `invoked : local D-191` line, which is what identifies it.
  D-189 had already quoted the D-188 runs it overwrote.

*CI, run 35019495031, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 822 / 822 passed, 0 failed, 0
  incomplete`, `wall : 103.71 s`, `gate : GREEN`. Also `manifest OK, 227 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **`sol.Output` answers `OutputTimes`, and `eval` still works as before.** For
  a run that keeps its history the two agree to the bit; for one that does
  not, `Output` is the only place those times exist.
- **A time a terminal event cut off is absent from `Output.T`**, not NaN.
  Compare `Output.T` with `Options.OutputTimes` to see which.
- **`Solution.interpolateRows` is the one dense-output computation.** A change
  to `eval`'s interpolation is a change to `OutputTimes` too.

---

## 5a.3v THE SMOOTHNESS MONITOR, D-193 to D-195
## *(2026-09-15)*

*This fixes the item of D-185 that was only read: the smoothness monitor cannot
fire. It was measured before this decision was written, and D-193 was written
before the code.*

**D-193 THE MONITOR WATCHES EVERY NODE OF THE ARC AGAINST A TRAILING MEDIAN,
RESTARTS ITS ROWS AT EVERY DECLARED RESTART, AND COUNTS A RUN OF FLAGGED NODES AS
ONE DISCONTINUITY.**

*Measured on Tier A.* Two-body motion at order 8 with h = 60 s over one hour,
plus a step of 1e-6 m/s^2 in x at 1800 s:
- **Undeclared:** `Diagnostics.DiscontinuitiesFlagged` is 0, with no warning.
- **Declared** as a breakpoint at 1800 s: 0.
- **A smooth `referenceJ2` day:** 0.
- **What a per-node check sees.** The 8th backward difference of the stored
  accelerations, taken at each node over the M rows ending there, divided by
  the median of the 64 values before it:
  - on the undeclared step the ratio peaks at **1.18e4**, three nodes after
    the step;
  - on the smooth J2 day it never exceeds **2.25** (highest difference 1.07e-9
    to 5.73e-9);
  - the threshold of 10 lies between them, by a factor of more than four on
    the smooth side and a thousand on the other.
  - Taken across a declared restart, the stored rows show the same 1.18e4,
    which is why a monitor must not difference across one.

*Why it cannot fire today.*
- `propagate` and `altStormerCowell` call `coreSmoothness(state.Aw, C)` once per
  span, with no history. With no history `coreSmoothness` answers "a single
  sample cannot be anomalous" and flags nothing.
- `state.Aw` is also the ring buffer in its current rotation, not the
  oldest-first window the function documents.
- A span can be the whole arc, so one look at its last M accelerations would
  miss a step M nodes before its end even with a history.

*The rule.*
1. **Every node is examined.** At each node, the M trajectory accelerations
   ending there give the (M-1)-th backward difference, `coreSmoothness`'s own
   formula. The difference is flagged when it exceeds `Threshold` (10) times the
   median of the up to `Window` values before it.
2. **`Window` is 64 values.**
   - It is longer than 2M at every order (M <= 15), so the M values that one
     step contaminates cannot move the median.
   - It is short enough that the orbital variation inside it - a factor of
     2.25 over the J2 day - stays under the threshold.
   - It is an option of `coreSmoothness`, like `Threshold`, and a window that
     reaches back before a flag keeps the flagged values in its history, as a
     median can afford.
3. **A declared restart restarts the rows, not the history.** A window never
   holds accelerations from both sides of a restart, so a declared
   discontinuity is never a suspect. An `"interpolate"` or `"carry"` boundary
   claims continuity, and the rows run straight through it.
4. **A run of consecutive flagged nodes is one discontinuity.**
   - `Diagnostics.DiscontinuitiesFlagged` counts runs.
   - A new `Diagnostics.DiscontinuityTimes` gives the time of each run's first
     flagged node.
   - `propagate`'s `gjToolbox:propagate:discontinuity` warning names the first
     of those times.
5. **`coreSmoothness` gains a SEQUENCE form.**
   - An `Awin` with K >= M columns, oldest first, returns one value per window
     in `.Difference`, with `.Ratio` and `.SuspectDiscontinuity` alongside.
   - The median trails over `.History` and the sequence's own earlier values.
   - `.History` returns the last `Window` values.
   - An M-column call keeps its present meaning, and now uses the same trailing
     window.
   - Vectorised, it costs one matrix multiply and one moving median per span,
     not a function call per node, which is L4's "negligible" in MATLAB.
6. **`altStormerCowell`** runs the same sequence over its whole history - it
   refuses breakpoints, so it has no restarts. It reports in `Diagnostics` and
   `report()`, not with a warning: it is an oracle, not a propagator.
   `altIrkGauss` has no difference table, and keeps reporting NaN.

*How it will be shown to work*, each test run against the unchanged code first:
- **`tLte`:** the sequence form flags exactly the windows that hold an injected
  step, and its per-window values equal the M-column call on each window.
- **`tGjPropagate`, contract:** the undeclared step is flagged once, near
  1800 s, with the warning. The declared one is not flagged, with no warning.
- **`tGjPropagate`, L4's [UNIT]:** a smooth `referenceJ2` day is not flagged.
- **`tStormerCowell`:** the undeclared step is flagged once.

**D-194 WHAT WAS BUILT - A CRITERION D-193 DID NOT HAVE, FORCED BY ELEVEN FALSE
FLAGS - WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT, WRITTEN AFTER THE CODE
AND BEFORE THE GATE.**

*D-193's criterion, built as written, was wrong, and the suite said so.* A
trailing median of 64 against a threshold of 10 flagged the step and not the J2
day, as measured. Scanned for the warning, eleven existing tests of `tEvents`,
`tSolution` and `tGjPropagate` then raised it on smooth arcs: 65 flags in
`tFiveDayEnergyDrift`, the rest 1 or 2 each. Every one was on an eccentric orbit
(e 0.1 to 0.3), the first flag about one orbit in. D-193 had measured a circular
J2 day only.

*Measured, to replace it.* Two-body arcs over 1.5 orbits, at e = 0, 0.1, 0.3
and 0.5, orders 4, 8, 12 and 14, and h = 30, 60, 120 and 240 s, against steps of
1e-7, 1e-6 and 1e-5 m/s^2 at e = 0, 0.1 and 0.3:
- **On an eccentric arc the highest difference swings about a hundred-fold over
  an orbit** (5e-9 to 9e-7 at e = 0.1, order 8, h = 60 s).
- **Neither ratio separates the populations on its own.** The ratio to a
  trailing median of 8 reaches 255 at e = 0.5, order 14, h = 240 s, and of 4
  still 20.8. The step-to-step ratio reaches 13.6 at e = 0.5, order 12,
  h = 240 s.
- **Where either exceeded its bound on a smooth arc, the other did not.** A
  median ratio over 10 AND a step-to-step ratio over 5 flagged **no** smooth
  arc of the sweep.
- **The same pair flags every step of 1e-6 and 1e-5 m/s^2 at e <= 0.3, and 1e-7
  on the circular arc.** It misses 1e-7 at e = 0.1 and 0.3, where the step is
  under the eccentric arc's own highest difference.
- **One order-12 arc at h = 60 s sits at roundoff at apogee**: 1.95e-13 against
  a floor of 7.7e-12. Its step-to-step ratio of noise over noise was 28.8, so
  both denominators are floored at the difference's roundoff,
  eps * 2^(M-1) * max|a| over the window.

*The rule as built*, replacing D-193's rules 1 and 2. Rules 3 to 6 stand.
1. **A window is suspect when its highest difference exceeds `Threshold` (10)
   times the median of the `Window` (8) values before it AND `JumpRatio` (5)
   times the value just before it**, both denominators floored at roundoff. A
   window with no value before it is never suspect.
2. **The run-length is what the short window costs.** Inside a step's windows
   the step-to-step ratio falls below 5 as the binomial weights level off. So a
   step flags a run of its first few windows, not every window that holds it,
   and D-193's rule 4 counts that run once.
3. **The node a declared restart is at belongs to the new side.** A source that
   sees only t evaluates the boundary on the side it opens, D-187's
   convention. So the old span's row at a restart node already carries the new
   acceleration, and the monitor leaves it to the restart's rows. Without this,
   the declared step at 1800 s is flagged at 1800 s.

*Built.*
- **`coreSmoothness`**
  - The sequence form, one pass of M whole-row additions for every window, used
    for one window too, so the two agree to the bit.
  - The trailing median over `Window`, the step-to-step ratio `.Jump`, the
    roundoff floor, and the options `Window` and `JumpRatio`.
  - `gjToolbox:smoothness:size` now means fewer than M columns.
- **`propagate`**
  - `iMonitor` examines each collected span: the startup's rows, each stepped
    span, and each restart's stencil.
  - It carries at most M-1 rows, so no window is examined twice, and drops the
    row at a node about to restart.
  - `iMonitorRestart` clears the rows after every restart.
  - The warning names the first flag, and `Diagnostics.DiscontinuityTimes`
    holds all of them.
  - The old once-per-span call on `state.Aw` is gone.
- **`altStormerCowell`** runs the sequence over its whole history into
  `DiscontinuitiesFlagged` and `DiscontinuityTimes`. `altIrkGauss` carries an
  empty `DiscontinuityTimes` beside its NaN count.
- **`Solution`**: `report()` prints the first flag's time. `append` joins
  `DiscontinuityTimes`, and joins `CondPhi` as the second arc's final and both
  arcs' closings; D-188 had left that out.
- **Help**: `coreSmoothness`, `propagate` (the warning) and `Solution`
  (`Diagnostics`). The reference pages were regenerated.

*Five tests.*
- `tLte.tTheSequenceFormFlagsTheWindowsThatHoldAStep`: first flag where the step
  enters, none outside its windows, per-window values equal to the one-window
  call, and a history of 8.
- `tGjPropagate.tAnUndeclaredDiscontinuityIsFlaggedAndADeclaredOneIsNot`: one
  flag at 1800 s with the warning; none, and no warning, when declared.
- `tGjPropagate.tAnEccentricArcIsNotFlagged`: e = 0.5, order 14, h = 240 s,
  the sweep's worst median ratio, not flagged. It was added after the first
  injections, when dropping the step-to-step condition failed nothing - no
  test held an arc that needed it.
- `tGjPropagate.tASmoothJ2DayIsNotFlagged`: L4's [UNIT].
- `tStormerCowell.tAnUndeclaredDiscontinuityIsFlagged`: one flag at 1800 s.

*A full default run of the finished tree before the gate*, `precheck D-194`, with
four of the five tests: `result : 826 / 826 passed`, and the warning inventory
`none`. That is the evidence that no other test's arc raises the warning.

**Fault-injected, both ways**, on the 152 tests of `tLte`, `tGjPropagate`,
`tStormerCowell`, `tEvents`, `tReseed`, `tVariational`, `tEncke`, `tIrkGauss`
and `tSolution`:
- *Against the unchanged code* (`1fe1e37`, the first four tests added): 3 of 4
  fail, and none of the other 148.
- `tASmoothJ2DayIsNotFlagged` passed there, and so would the eccentric test: a
  monitor that cannot fire raises no false flag. Their evidence is the
  injections below that make it fire too easily.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - `propagate` examining no span: 1 of 4, the step test;
  - a restart not resetting the rows: 1 of 4, the declared step flagged;
  - the restart node's old row examined: 1 of 4, likewise;
  - every flagged window counted: 1 of 4, a count of more than one;
  - the median trailing over 64: 1 of 4, `tLte`'s history of 8;
  - `altStormerCowell` watching nothing: 1 of 4;
  - after the eccentric test was added (5 named, 153 in all):
    - the step-to-step condition dropped: 1 of 5, the eccentric arc;
    - the thresholds lowered to 2 and 1.2: 1 of 5, the eccentric arc;
    - the oldest sample left out of the difference: 3 of 5, and the older
      `tLte.tSmoothnessFiresOnAnInjectedStep` with them.
  - One injection is not reported as evidence: reversing the order of the
    binomial sum. It is an equivalent mutant: the sum is palindromic up to
    sign, and the norm removes the sign, so no test could fail on it.
- *The finished code*: 0 of 153.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean. `TestRepository` ran 39 tests, OK, and its CRLF rewrites were checked and
restored.

**Predicted before the gate:** `822 + 5 =` **827** default and `838 + 5 =`
**843** `Full`, all five in default tags. 35 of 35 classes; **227
files**; `TestRepository` **39** and the mirror suite **159**, both unchanged.

**D-195 COMMIT `977e422` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 827 / 827 passed, 0 failed, 0 incomplete`, `wall : 53.81
  s`, `gate : GREEN`.
- `Full`: `result : 843 / 843 passed, 0 failed, 0 incomplete`, `wall : 44.73 s`,
  `gate : GREEN`.
- Both: 227 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tGjPropagate 27/27`, `tLte 9/9`.
  `tStormerCowell` is 21/21 by default and 22/22 in `Full`.

*CI, run 35022123668, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 827 / 827 passed, 0 failed, 0
  incomplete`, `wall : 104.21 s`, `gate : GREEN`. Also `manifest OK, 227 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.**
- **`gjToolbox:propagate:discontinuity` can now be raised.** A caller whose
  model has an undeclared step of about 1e-6 m/s^2 or more sees it, with the
  first time; `Diagnostics.DiscontinuityTimes` has all of them. The cure is a
  declared breakpoint, not a raised threshold.
- **The monitor's reach is measured, not general.**
  - It misses a step below an eccentric arc's own highest difference: 1e-7
    m/s^2 at e >= 0.1, order 8, h = 60 s.
  - It has not been run beyond e = 0.5, order 14 and h = 240 s. An arc
    rougher than that can raise a false flag.
  - A caller who sees one on a model with no discontinuity should raise
    `Threshold` or `JumpRatio` on `coreSmoothness`, not switch it off.
- **A new warning in any test is RED.** A test arc that raises the monitor
  expects the warning, or carries a declared breakpoint.

---

## 5a.3w TWO OWED L1 AND L3.3 CHECKS, D-196 to D-198
## *(2026-09-15)*

*Two items of D-185 that finish existing levels without new functionality. D-196
was written before the code.*

**D-196 THE STATE TRANSITION MATRIX IS CHECKED TO EIGHT DIGITS, AS L3.3 ASKS,
AND `coeffVerify` GRADES THE ORDINATE ROWS, AS D-85 OWED.**

*1. Phi against central differences.*
- **L3.3 asks** that "columns of Phi match central finite differences of the
  propagated trajectory to 8 digits (not 5 - the gradients are exact, so a
  loose tolerance here would hide a real sign error)".
- **`tGjPropagate.tStmMatchesFiniteDifferences`** says "to eight digits" in its
  comment, and asserts `RelTol 1e-6` on the three `d r/d r0` columns only. Its
  perturbation is 1e-2 m, which its comment sizes against "1e-11 integration
  noise".
- **Measured on Tier A**, eccentric two-body over 2400 s at order 8. Worst
  relative agreement over all six columns and both halves of each, with the
  velocity perturbation set to 1e-3 of the position one:

  | perturbation (m) | h = 60 s, d/dr0 | h = 60 s, d/dv0 | h = 30 s, d/dr0 | h = 30 s, d/dv0 |
  |---|---|---|---|---|
  | 1 | **5.30e-10** | **3.67e-10** | 3.43e-9 | 8.81e-10 |
  | 1e-1 | 9.04e-9 | 2.28e-8 | 4.89e-8 | 4.14e-9 |
  | 1e-2 | 9.01e-8 | 1.66e-7 | 2.97e-8 | 1.00e-7 |
  | 1e-3 | 1.51e-6 | 7.00e-7 | 9.78e-7 | 1.08e-6 |
  | 1e-4 | 3.82e-5 | 3.40e-5 | 1.71e-5 | 2.23e-5 |

- **The agreement IMPROVES as the perturbation grows.** Down to 1 m the error is
  the difference's roundoff, not its curvature. The final positions are
  7e6 m and carry the startup's convergence tolerance, and the test's comment
  had that the wrong way round. At 1 m the curvature is still below it, and
  L3.3's eight digits hold with a margin of 19.
- **The rule.** Perturb by 1 m and 1e-3 m/s. Check all six columns, both
  halves, and assert `RelTol 1e-8`, with the measurement in the comment.

*2. The ordinate rows in `coeffVerify`.*
- **D-85** shipped the four ordinate rows for `altStormerCowell` and recorded
  that no `coeffVerify` property reads them. So `tCoeffVerify`'s corruption test
  leaves them out on purpose, and "a ninth coeffVerify property covering them
  is owed L1 work".
- **The rule: a new property, "ordinate predictor and corrector, one step".**
  - For every monomial of degree 0..order, in index units, one ordinate
    predictor step and one corrector step - arranged as `altStormerCowell`
    arranges them - must both be exact, in position and velocity.
  - It uses the tolerance model the summed one-step property uses.
  - Degree 0 exercises every entry at full weight, which the summed property
    found necessary.
- `tCoeffVerify`'s `rowTable` gains the four ordinate rows, and its comment
  explaining their absence goes. The corruption test then shows a 1e-12
  relative perturbation of any of their entries is noticed.

*Not taken, and recorded as unchanged:* D-31's exactness check above order 10 on
the Lagrange basis. Those orders are already covered: `coeff_reference.py`
checks them in arbitrary precision, and the byte-for-byte gate binds the shipped
file to it. D-31 calls the Lagrange route "an open improvement", and it stays
one.

*How it will be shown to work*, each run against the unchanged code first:
- The tightened finite-difference test passes at 1 m and fails at the old
  1e-2 m.
- The four new `tCorruptionIsDetected` parameters fail against the verifier
  without the new property.

**D-197 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`tGjPropagate.tStmMatchesFiniteDifferences`** perturbs by 1 m and
  1e-3 m/s, checks all six columns and both halves, and asserts `RelTol 1e-8`.
  Its comment carries D-196's measurement.
- **`coeffVerify` gains `iOrdinateStep`**, property 7 in its help, which now
  counts seven.
  - In index units, from the exact position and velocity at the top node, one
    ordinate predictor step and one corrector step must be exact on every
    monomial of degree 0..order.
  - Its tolerance is the roundoff budget the other properties use.
  - The shipped tables pass it at every order, 2 to 14, with
    `tResidualsAreWellInsideTolerance`'s margin of ten.
- **`tCoeffVerify`**: the four ordinate rows join `rowTable`, `reTranspose`
  keeps their transposed copies in step, and the comment explaining their
  absence goes. The reference page was regenerated.

**Fault-injected, both ways**, on the 204 tests of `tGjPropagate`,
`tCoeffVerify`, `tStormerCowell` and `tCoeffTables`:
- *Against the unchanged code* (`bf115b6`, tests changed):
  - the four new `tCorruptionIsDetected` parameters fail, and none of the
    other 199;
  - the tightened finite-difference test passes, as a change to a test alone
    must.
- *On the finished code*, one mechanism at a time, each file restored and
  compared byte for byte afterwards:
  - the finite-difference test's old 1e-2 m perturbation: it fails at 1e-8.
    That is the evidence D-196 asked for.
  - `coeffVerify` without `iOrdinateStep`: the 4 new parameters fail.
  - Phi's position and velocity ROWS swapped in `Solution.phiAt`: the
    finite-difference test fails, and no other test does.
- **One injection is not evidence, and is recorded so it is not repeated:**
  swapping Phi's position and velocity COLUMN blocks. `stm` is P2 / P1, so a
  permutation of both matrices' columns cancels, and it is an equivalent mutant.
- *The finished code*: 0 of 204.

*Static, on Tier A:* manifest, `doc_sync`, `sync_header` and the help-page check
all clean; `TestRepository` ran 39 tests, OK.

**Predicted before the gate:** `827 + 4 =` **831** default and `843 + 4 =`
**847** `Full` - four parameters of one existing test. 35 of 35 classes;
**227 files**; `TestRepository` **39** and the mirror suite **159**, both
unchanged.

**D-198 COMMIT `f883243` IS GREEN ON THE LOCAL TIER, BOTH TAG SETS, AND ON CI,
AT EVERY PREDICTED COUNT.**

*Local tier A.* MATLAB R2026a Update 4, `matlab -batch`, after the default
`gjToolboxSetup()`, with the kernel built.
- Default: `result : 831 / 831 passed, 0 failed, 0 incomplete`, `wall : 54.49
  s`, `gate : GREEN`.
- `Full`: `result : 847 / 847 passed, 0 failed, 0 incomplete`, `wall : 44.97 s`,
  `gate : GREEN`.
- Both: 227 files verified, 35 of 35 classes loaded, `native kernel : BUILT`,
  warning inventory `none`, `tCoeffVerify 45/45`, `tGjPropagate 27/27`.

*CI, run 35023255631, same commit, first attempt.*
- Static job: `manifest: OK`, `TestRepository` `Ran 39 tests`, and the mirror
  suite `Ran 159 tests`.
- MATLAB gate: `invoked : CI`, `result : 831 / 831 passed, 0 failed, 0
  incomplete`, `wall : 105.75 s`, `gate : GREEN`. Also `manifest OK, 227 file(s)
  verified`, `LOADED (35 of 35)`, `WARNINGS : none`, `STATIC : OK`,
  `tCoeffVerify 45/45`, `tGjPropagate 27/27`.
- The `Full` tier was not dispatched, for D-149's reason.

**WHAT THE NEXT SESSION COULD BE WRONG FOR NOT READING.** A finite-difference
check of an integrator's Jacobian is limited by roundoff in the difference, not
by curvature, down to perturbations far larger than instinct suggests. Measure
the agreement over a decade of perturbations before choosing one. Two mutants
of this round cancelled inside a quotient, and no test can catch a mutant that
changes nothing.

---

## 5a.3x L8.1, THE RUNGE-KUTTA-NYSTROM 12(10), D-199
## *(2026-09-16)*

*L8.1 was deferred by D-91 for a sourcing reason. The owner ruled on
2026-09-16 that the coefficients may be fetched from a public source. D-199
records what was fetched, what it was checked against, and the design; it was
written before the code.*

**D-199 THE TABLEAU IS THE PUBLISHED ONE AND IS VERIFIED HERE, AND THE
INTEGRATOR STEPS ADAPTIVELY BETWEEN THE PLAN'S NODES AND REPORTS AT THEM.**

*Where the numbers come from.*
- The method is Dormand, El-Mikkawy and Prince, "High-Order Embedded
  Runge-Kutta-Nystrom Formulae", IMA J. Numer. Anal. (1987) 7, 423-430, whose
  coefficients the paper says are available from the authors and were published
  as the Fortran `rknint.f`.
- The digits were read from `rkn1210.m` of `github.com/rodyo/FEX-RKN1210`, a
  BSD 2-clause MATLAB implementation that cites both the paper and that
  Fortran. **Only the numbers were taken**, not a line of its code, and both
  sources are cited in the data file. The numbers themselves are the published
  method, not that implementation's expression of it.
- **Nothing is trusted because of where it came from.** The tableau is checked
  against conditions derived from the method's own definition, in 60-digit
  decimal arithmetic, before any of it is used:

  | check | worst residual |
  |---|---|
  | every row: sum_j A(i,j) = c_i^2 / 2 | 8.60e-29 |
  | high-order b exact on u^m, m = 0..10 | 1.76e-31 |
  | high-order b' exact on u^m, m = 0..11 | 3.10e-31 |
  | embedded b exact on u^m, m = 0..8 | 1.23e-30 |
  | embedded b' exact on u^m, m = 0..9 | 4.14e-31 |

  And each pair stops being exact exactly where its order says: the high-order
  b at degree 11 and b' at 12, the embedded b at 9 and b' at 10. **That is
  order 12 with an embedded 10, measured rather than believed.** The simplifying
  assumption sum_j A(i,j) c_j = c_i^3/6 does NOT hold for this method (worst
  1.3e-6), which is a property of the method and is recorded so the next reader
  does not treat it as a defect.

*The rule.*
1. **`gjToolbox.rknData` is a generated data file** in the shape of
   `gjToolbox.coeffData`: the 17 abscissae, the 17 x 17 strictly lower
   triangular A, and the four weight rows, at the published 30 significant
   digits. Its help carries the provenance above.
2. **`tools/python/rkn_reference.py` re-runs every check of the table above**,
   and a repository test asserts the data file and the mirror agree digit for
   digit. The mirror is the authority the MATLAB file is bound to, as
   `coeff_reference.py` is for the coefficients.
3. **The integrator steps adaptively and reports on the plan's grid.** Every
   internal step is clipped so that it lands on the next node, so the Solution
   it returns has one row per node of `opts.Step`, like every other
   integrator's. That is what keeps it a drop-in substitute: `eval`, `stm`,
   `OutputTimes`, `append` and the output selection all read rows through
   nodes.
   - So `opts.Step` is the REPORTING step here, not the integration step. A
     caller who wants the adaptive advantage on an eccentric arc asks for a
     coarse reporting step.
   - A declared breakpoint is a node the step is also clipped at. It needs no
     reseed: this method carries no difference table.
4. **`Options` gains `RelTol` (1e-10) and `AbsTol` (1e-9)**, which L8.1's text
   asks for and which no fixed-step integrator reads. Adaptive integrators read
   them; everything else ignores them.
5. **Standard PI step-size control** on the embedded pair, with the
   documented exponents, a refusal when the step would fall below the arc's
   own resolution (`gjToolbox:altRkn1210:stepFloor`), and every stage
   evaluation charged to the budget.
6. **n-by-m aware.** The stages act on the whole state matrix, so a caller's
   extended system propagates as it does through the summed kernel.
   `Variational = "stm"` is supported and wrapped as `gjToolbox.propagate`
   wraps it; `"params"` and `"stm+params"` are refused, because the
   time-windowed scheme needs the window switching D-187 built into the
   driver's segment walk, which this integrator does not have.
7. **Dense output is the Solution's own**, not an RKN interpolant: the run
   reports at nodes, and `eval` and `OutputTimes` read those rows through the
   Gauss-Jackson node interpolant, as they do for `altStormerCowell`. L8.1
   offers "the published interpolant if available, otherwise Hermite on the
   stage values"; neither is needed once every reported row is a node, and
   spending stages on an interpolant nothing would call is not a saving.
   Recorded as a deviation from the component text rather than a silent
   choice.
8. **Refused by name, each with a message:** `Events`, an Encke reference,
   `Startup = "seeded"` or a resume, a natively bound dynamics, and
   `Variational` beyond `"stm"`.

*How it will be shown to work.* `tests/tRkn.m`, with L8.1's four test classes:
- [PROPERTY] order of convergence 12 on a smooth problem, measured by
  tightening the tolerance rather than the step;
- [UNIT] agreement with `gjToolbox.propagate` to 1e-10 relative on a one-day
  Kepler arc;
- [CONTRACT] the drop-in substitutability L9.3 will assert, and every refusal;
- [PERF] force evaluations per unit accuracy against GJ8 on a circular and an
  e = 0.7 orbit, with the crossover reported.


## 5a.3y WHAT D-199 DID NOT SEE: THE TABLEAU IS A *SPECIAL* RKN, D-200
## *(2026-09-16)*

*D-199 was written from the tableau's verified numbers and from L8.1's
component text, and it specified an integrator for `a(t, r, v)`. Reading the
verified table back while building the stepper showed that it cannot be one.
D-200 corrects D-199 before any of the code was written, and carries the
design deltas the correction forces.*

**D-200 RKN12(10) INTEGRATES `y'' = f(t, y)`. A VELOCITY-DEPENDENT MODEL IS
REFUSED, MEASURED RATHER THAN ASSUMED, AND THE ORDER IS MEASURED BY THE STEP
AND NOT BY THE TOLERANCE.**

*The correction.* The table has ONE stage matrix `A` and four weight rows, and
the row condition it satisfies is `sum_j A(i,j) = c_i^2 / 2`. That is the
classical Nystrom form: a stage is

    Y_i = y_n + c_i h y'_n + h^2 sum_j A(i,j) f_j,   f_i = f(t_n + c_i h, Y_i)

and **there are no stage velocities in it**. A general RKN, which `a(t, r, v)`
would need, carries a second matrix for `Y'_i`; this method does not have one,
and no combination of the rows it does have is a substitute - the missing rows
are free parameters of a different method, not something derivable from these.
So the integrator cannot be handed a model whose acceleration reads `v`.

1. **A velocity-dependent model is REFUSED**, with
   `gjToolbox:altRkn1210:velocityDependent`, and the refusal is a MEASUREMENT
   (rule R3):
   - wherever the dynamics has partials, `dyn.accelAndGradient` at the initial
     state gives `da/dv` and any nonzero entry refuses. **That is exact in
     BOTH gradient modes**, which is the point worth recording: an analytic
     `Gv` is exact by construction, and the central-difference fallback of a
     model that ignores `v` differences two bitwise-identical accelerations
     and returns exactly zero, so the 1e-8 the fallback is otherwise worth
     does not weaken this particular question;
   - where there are no partials at all - a caller who built the dynamics
     with `FiniteDifferenceFallback = false` - the acceleration is evaluated
     twice at the initial state, at `v0` and at a perturbed velocity, and
     anything but BITWISE equality refuses. **That branch is reachable and is
     not dead code**, which is why it is written rather than assumed away.
   - **What neither branch can see is stated rather than glossed:** a model
     whose dependence on `v` vanishes exactly at the initial state passes.
     The test is a measurement at one state; repeating it at every node would
     spend a force evaluation per node to catch a model that is pathological
     by construction. The help says so.
2. **`Variational = "stm"` SURVIVES the correction, and for a reason worth
   writing down.** Column j of the extended system obeys
   `Gr R(:,j) + Gv V(:,j)`; a model that passes the refusal above has
   `Gv = 0`, so the extended system is velocity-independent too, exactly as
   the trajectory is. The refusal therefore guards both. `"params"` and
   `"stm+params"` stay refused for D-199's reason - the time-windowed scheme
   needs the driver's segment walk.
3. **The order is measured by HALVING THE STEP, not by tightening the
   tolerance.** D-199 asked for the latter. It measures the wrong thing: with
   a working controller the global error of a tolerance-driven run behaves
   like `tol^(p/(p+1))`, so the slope it reports is about 0.92 whatever the
   tableau is, and an order-8 tableau would report the same. Loose tolerances
   make the run fixed-step - every step is clipped to the next node and
   accepted - so halving `opts.Step` halves the REAL step, and the slope then
   measures the tableau. The tolerance-driven slope is worth one test of its
   own, as a statement about the controller.

*The rest of the design, decided here because D-199 could not have.*
4. **The budget cap is checked BEFORE a step is spent.** `corePlanLayout`
   compares its predicted budget against `MaxForceEvals`, and that prediction
   is the summed kernel's two evaluations per step; this method spends 17 per
   accepted step and understates by a factor of eight. A stage count known in
   advance is exactly what makes the pre-check possible, so the run refuses
   with `gjToolbox:altRkn1210:budget` before starting a step it cannot afford,
   rather than reporting an overrun after spending it.
5. **17 evaluations per accepted step, 16 per rejected one.** Stage 1 sits at
   `c = 0`, which is the acceleration at the node the step starts from, so it
   is cached and reused: an accepted step pays 16 stages plus the acceleration
   at the node it lands on, which becomes the next step's stage 1 and is also
   the row this integrator reports. A rejected step pays 16 and re-uses the
   cached first stage. The method is not FSAL - `c(16) = c(17) = 1` are stages
   at the endpoint, not at the corrected state - and nothing here pretends it
   is.
6. **CLIPPING TO A NODE IS NOT THE CONTROLLER ASKING FOR A SMALL STEP.** The
   controller's step is carried separately from the step actually taken. An
   arc reporting every 60 s whose controller wants 400 s would otherwise
   collapse to 60 s permanently after the first clip, and the adaptive
   advantage - the whole reason for the component - would silently disappear
   on exactly the arcs it exists for.
7. **The step is chosen by the trajectory column alone.** The error norm is
   the RMS of the embedded difference over position and velocity of column 1,
   scaled by `AbsTol + RelTol * max(|y_n|, |y_(n+1)|)` componentwise, in the
   state's own units for each half, which is the ODE-suite convention. The
   variational columns ride on that step. Scaling `Phi`'s entries by a
   position tolerance would be a units error, and a step chosen by the
   trajectory is what `gjToolbox.propagate` does when the caller fixes it.
8. **PI control, Hairer's form**, on the accepted step: with `p = 12`,
   `beta = 0.4/(p+1)` and `alpha = 1/(p+1) - 0.75*beta`, a safety factor of
   0.9, growth clipped to [0.2, 5] on an accepted step and to [0.1, 1] on a
   rejected one, and `errPrev` updated on acceptance only.
9. **`Diagnostics.LteMax` and `.LteMean` are the embedded estimate** - the
   worst and the mean scaled per-step error of the accepted steps - and not
   NaN. `altStormerCowell` reports NaN because the Milne device needs the
   error constants of the formulation being stepped and it has none; this
   method carries its own estimate by construction, which is what the step
   control reads.
10. **`Diagnostics` gains `.Steps`** - `.Taken`, `.Rejected`, `.Min`, `.Max`
    of `|h|` - because an adaptive run whose step count cannot be read is a
    run whose cost cannot be explained. `gjToolbox.Solution.append` joins it
    where both arcs carry it, as it joins the fields D-187 and D-193 added.
11. **Breakpoints are ACCEPTED**, unlike in `altStormerCowell`. A declared
    breakpoint is a grid node, every step is clipped to a node, and there is
    no difference table to reseed - so honouring one costs nothing and
    refusing it would be a refusal with no reason behind it.

---

## 5a.3z L8.1 AS BUILT, AND WHAT THE INJECTIONS CAUGHT, D-201
## *(2026-09-16)*

**D-201 WHAT WAS BUILT, WHAT THE TESTS WERE SHOWN TO CATCH, AND THE COUNT,
WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`tools/python/rkn_reference.py`**, the authority: it holds the published
  digits, re-runs every check of D-199's table in 60-digit decimals, and
  EMITS the MATLAB data file, so no number is transcribed by hand. Measured
  again on this tree, and identical to D-199's table: rows 8.60e-29,
  high-order b 1.76e-31 and b' 3.10e-31, embedded b 1.23e-30 and b'
  4.14e-31, first inexact at 1.81e-08 and 6.87e-07, and the simplifying
  assumption missing by 1.33e-06.
- **`toolbox/+gjToolbox/rknData.m`**, generated, 347 lines, bound to the
  mirror byte for byte by `TestRknTableau`.
- **`toolbox/+gjToolbox/altRkn1210.m`**, the integrator D-199 and D-200
  specify, and **`tests/tRkn.m`**, 22 tests.
- **`gjToolbox.Options` gains `RelTol` and `AbsTol`** with
  `gjToolbox:options:tolerance`, **`gjToolbox.Solution`** gains the "rkn"
  report header, the `.Steps` join and the adaptive step line in `report`.

*Measured on Tier A, and these are the numbers the tests assert against.*

| | measured | asserted |
|---|---|---|
| order of convergence, h = 1350..675 s | 11.77, 11.93, 12.03 | > 11 |
| one-day Kepler arc against the kernel | 2.3e-12 relative | 1e-10 |
| Phi against the kernel's, 2400 s | 8.7e-12 relative | 1e-9 |
| det(Phi) - 1 | 1.4e-14 (the kernel: 8.5e-12) | 1e-10 |
| symplectic defect of Phi | 1.8e-12 (the kernel: 3.5e-8) | 1e-9 |
| step range, e = 0.7 orbit | 76.5 s to 2312.6 s, 30x | > 10x |
| backward round trip, 5400 s | 5.2e-8 m | 1e-5 m |
| OutputTimes against `eval` | bitwise equal | bitwise |

**The crossover L8 asks for, measured on both sides.** On a circular LEO
orbit the summed kernel wins: 258 evaluations for 9.1e-8 m against this
method's 1532 for 7.0e-8 m, a factor of 5.9. On an e = 0.7 orbit this method
wins: 779 evaluations for 1.1e-4 m against GJ8's 2537 for 3.1e-4 m, a factor
of 3.3 at better accuracy. **That is the component's whole claim and it holds
in both directions.**

**Fault-injected, one mechanism at a time**, each file restored and compared
byte for byte afterwards (all six restorations verified identical):

| injection | caught by |
|---|---|
| advance on the EMBEDDED pair | order falls to 10.2 / 10.0 / 9.8; 2 tests |
| the cached first stage not re-used | the cost test, 1622 against 1532 |
| the velocity refusal removed | both branches of the refusal test, and the cost test, which sees the probe's one evaluation vanish |
| the budget pre-check removed | both budget tests |
| one coefficient wrong by 1.2e-9 relative | **9 of 22**, the tableau test first |
| **the clip guard removed** | **nothing - see below** |

**THE CLIP INJECTION PASSED ALL TWENTY-ONE TESTS THAT EXISTED WHEN IT WAS
RUN, AND THAT IS THE FINDING OF THIS ROUND.** Letting `hCur` become the
CLIPPED step times the controller's factor - D-200 rule 6, dropped - changes
neither the accuracy nor the step RANGE, so every accuracy test and the
adaptivity test stayed silent. What it changes is the COST: reporting more
often makes the controller forget what the arc needed. Measured over one
e = 0.7 period, healthy 742 evaluations reporting every period/4 and 779
every period/16, a ratio of 1.05; broken, 744 and 935, a ratio of 1.26.
`tTheCostIsSetByTheArcAndNotByHowOftenItReports` was written from that
measurement, asserts 1.15, and fires on the mutation and on nothing else.
**A rule that no test can see is not implemented, it is merely written down.**

**And one injection was NOT evidence, which is recorded so it is not
repeated:** the first attempt at the coefficient mutation changed the 24th
decimal place. That is below what a double holds, both strings parse to the
SAME double, and MATLAB could not have seen it - 0 of 22 failed while the
Python byte-for-byte binding failed correctly. The two instruments inspect
different things and the mutation has to be inside what each can see; the
injection was re-run at 1.2e-9 relative, which is inside both.

*Static, on Tier A:* `buildtool check` 3 of 3, the structural lint clean -
**it caught the generated file shipping without a provenance footer**, which
is exactly the kind of thing a generator gets wrong once - manifest 233
files, and `buildtool doc` regenerated 67 reference pages. Three untouched
files that the doc build rewrote with CR line endings were restored and
verified CR-only against HEAD.

**Predicted before the gate:** `831 + 20 =` **851** default and
`847 + 22 =` **869** `Full` - tRkn's 22 tests, of which the 2 `perf` ones
are outside the default tier. **36 of 36** classes; **233 files**;
`TestRepository` **39** unchanged and the mirror suite **159 + 4 = 163**.

**GREEN ON BOTH LOCAL TIER-A TIERS 2026-09-16, AND BOTH RECONCILED WITH THE
PREDICTION.**
- default: `result : 851 / 851 passed, 0 failed, 0 incomplete`,
  `gate : GREEN`, 62.71 s;
- `Full`: `result : 869 / 869 passed, 0 failed, 0 incomplete`,
  `gate : GREEN`, 64.95 s, `tRkn 22/22` in 1.37 s;
- both: `CLASSES THAT LOADED (36 of 36)`, `WARNING INVENTORY: none`,
  `233 file(s) verified against docs_src/MANIFEST.txt`, static checks 3 of 3.

**GREEN ON CI 2026-09-16 on commit `0c71b90`, run 35052980565**, both jobs:
`invoked : CI`, `result : 851 / 851 passed, 0 failed, 0 incomplete`,
`gate : GREEN`, 107.22 s, `manifest OK, 233 file(s) verified`; the static job
ran `TestRepository` **39** and the Python mirror **163**, both exactly as
predicted. **Every number of the prediction came back: 851, 869, 233, 39 and
163.**

**AND THE `Full` TIER GREEN ON CI TOO**, dispatched on the same commit
(run 35055035526): `tags : unit property contract precision regression perf`,
`result : 869 / 869 passed, 0 failed, 0 incomplete`, `gate : GREEN`,
`tRkn 22/22` in 2.34 s. `Full` is a `workflow_dispatch` rather than part of
the `pull_request` run, because `perf` is the only machine-dependent tag and
a busy runner would otherwise turn a pull request red for something that is
not the code.

**BOTH TIERS, BOTH MACHINES, ALL FOUR NUMBERS PREDICTED IN ADVANCE AND ALL
FOUR RETURNED: 851 and 869 local, 851 and 869 on CI.**

**AND THE FIRST DEFAULT DISPATCH WAS NOT GREEN, for the reason rule S2
exists:** `851 / 851` passed but the gate read `NOT GREEN`, because the
manifest had been regenerated BEFORE the last edits to this file and to
`tests/tRkn.m` and still carried their old line counts. The manifest is a
transfer check and it did its job; it is regenerated after the edits, not
before them.

**One more finding, in a file this round did not otherwise touch.**
`.gitattributes` makes line endings part of this repository's contract -
`tCoeffGenerate` compares the committed `coeffData.m` byte for byte - and
`rkn_reference.py`'s first emitter wrote the data file with Python's default
translation, which is CRLF on Windows. It is fixed here with an explicit
`newline="\n"` and the reason is in the code. **Every other writer in
`tools/python` has the same latent defect** - `coeff_reference.py:728`,
`irk_reference.py:489`, `make_manifest.py:230` and `make_doc_html.py:224`.
`--check` cannot see it, because `read_text` translates the endings back on
the way in, so a regeneration run on a Windows machine rewrites the shipped
file with CRLF and only the MATLAB byte-for-byte test would notice, at the
point of shipping. `.gitignore` normalisation hides it again in the
committed blob, which is why it has survived: the working tree is wrong and
the repository is right. **This is the same shape as the CRLF finding of
D-132's round and it has now appeared three times**, so the fix belongs in
one place across all five writers rather than in whichever file a round
happens to touch. Recorded here and raised separately rather than fixed in
this round, which is about L8.1.


---

## 5a.3aa L8.3 ROUND C, THE THREE DEBTS D-96 AND D-98 LEFT, D-202
## *(2026-09-16)*

*D-96 deferred two spec requirements with reasons and D-98 left two bands at
the requirement rather than at a measurement, because round B was Tier B and
could not measure MATLAB's own arithmetic. Tier A is reachable now. D-202 is
written before the code, and it corrects the deferred design rather than
implementing it as sketched.*

**D-202 THE VARIATIONAL COLUMNS REUSE THE FACTORISATION AND NOT THE
JACOBIAN, THE TWO-BODY SYMPLECTICITY TEST IS WHAT MAKES THE DIFFERENCE
OBSERVABLE, AND THE TWO BANDS MOVE TO THE NUMBERS TIER A MEASURES.**

*The correction, and it is the whole of this decision.* D-96 recorded the
deferred design as "the linear variational columns solved in one Newton step
against the same factorised `M`" - `M = I - h (A kron J)`, where `J` is the
Jacobian **at the node**, formed once per step because that is what makes the
trajectory's iteration SIMPLIFIED Newton. For the trajectory that choice is
free: a simplified Newton converges to the exact stage values whatever
Jacobian preconditions it, because the residual is evaluated with the true
model. **For the variational columns it is not free, because there is no
residual to converge - one solve IS the answer, so the answer inherits
whatever Jacobian the matrix was built from.**

Measured on Tier A before deciding, two-body at `h = 60` s, `s = 4`, the
Gauss stages against the node:

| stage | c | \|Gr(stage) - Gr(node)\| / \|Gr(node)\| |
|---|---|---|
| 1 | 0.0694 | 6.916e-03 |
| 2 | 0.3300 | 3.286e-02 |
| 3 | 0.6700 | 6.665e-02 |
| 4 | 0.9306 | 9.246e-02 |

**Nine per cent.** A `Phi` from one solve against the node Jacobian is
therefore accurate to about a part in ten, not to 1e-14, and it would fail
the symplecticity test the columns were deferred to make possible. So:

1. **The factorisation is reused; the linearisation is not.** The
   variational stage system is the EXACT linearisation of the converged
   stage equations,
   `Z_j,i = y0_j + h sum_l a_il J(t + c_l h, Z_l) Z_j,l`,
   with the Jacobian of each STAGE. It is linear, and it is solved to the
   same `CorrectorTol` by simplified Newton **preconditioned by the `M`
   already factorised for the trajectory**. That is what "nearly free" can
   honestly mean here: one `lu` per step still serves everything, and no
   second factorisation is formed.
2. **The stage Jacobians cost nothing extra under an analytic gradient.**
   The closing sweep over the converged stages already visits every stage to
   form `F`; it calls `accelAndGradient` instead of `accel` when columns are
   carried, so the same visit returns both and the budget is unchanged.
   **Under the finite-difference fallback it costs `4n` per stage per step**,
   which is stated here and in the help rather than discovered in a
   measurement: that is the opposite of D-98 item 3's finding, where the
   fallback did NOT touch the converged answer, because here the Jacobian
   enters the answer itself.
3. **THE OSCILLATOR CANNOT TELL THE TWO DESIGNS APART, AND THAT IS WHY THE
   TWO-BODY TEST IS OWED.** `gjToolbox.referenceOscillator` has
   `Gr = -diag(omega.^2)`, a CONSTANT: every stage Jacobian equals the node's
   and both designs give the identical `Phi`. D-96's replacement test - exact
   `Phi` by stepping `2n` unit initial conditions on the linear problem -
   therefore passes at 1.11e-16 either way, and would have passed on a design
   carrying nine per cent error on any real force model. The two-body test is
   not a stricter version of the oscillator one; **it is the only one of the
   two that can see this decision at all.**
4. **`Variational = "stm"` is what this round delivers**; `"params"` and
   `"stm+params"` stay refused, for D-199 rule 6's reason - the time-windowed
   scheme needs the window switching that lives in `gjToolbox.propagate`'s
   segment walk.

*The step control, D-96 item 2, is recorded as unmeetable AS WRITTEN rather
than met.* The component text asks for step control "from the embedded
estimate". Gauss-Legendre collocation has no embedded pair: no lower-order
formula shares its stages, which is exactly why RADAU5 uses Radau IIA. The
honest options are step doubling, at slightly over twice the cost per step,
or an `s` versus `s-1` comparison, which needs a second tableau and a second
factorisation. **Neither is "embedded" and neither is free, so this
integrator stays fixed-step**, and a caller who wants an adaptive step now
has `gjToolbox.altRkn1210`, which L8.1 delivered and which is adaptive by
construction. This is a deviation from the component text, recorded as one.

*The two bands D-98 left at the requirement move to what Tier A measures.*
Oscillator, `h = 0.05`, `Phi` assembled exactly:

| s | symplectic defect | \|det(Phi) - 1\| | one-step error |
|---|---|---|---|
| 2 | 0.000e+00 | 2.220e-16 | 3.392e-09 |
| 3 | 1.110e-16 | 2.220e-16 | 1.751e-13 |
| 4 | 1.110e-16 | 0.000e+00 | 5.551e-17 |
| 5-8 | 1.110e-16 | 0.000e+00 | 0.000e+00 |

**The MATLAB arithmetic reaches exactly what the mirror reached**, which is
what D-98 said the first green MATLAB run would decide. The symplectic
defect band moves from **1e-14 to 1e-15** and the one-step band at `s = 4`
from `RelTol 1e-14` to the measured `5.551e-17` with a margin - **but not to
zero**, because `s >= 5` reaching exactly 0 is a property of this problem at
this step and not a promise. Widening either would be a finding (rule R6);
tightening is the discharge D-98 named.

*How it will be shown to work.* In `tests/tIrkGauss.m`:
- [PRECISION] two-body `Phi' J Phi = J` to 1e-14, and `det(Phi) = 1` - the
  test D-96 deferred, and the one that can see D-202's correction;
- [PRECISION] `Phi` against `gjToolbox.propagate`'s on the same arc, which is
  an independent kernel with independent coefficients;
- [PROPERTY] the oscillator defect and the one-step error at the tightened
  bands, every stage count;
- [CONTRACT] `"params"` and `"stm+params"` still refused by name, and the
  columns' cost measured against the analytic-gradient claim in item 2.


**D-203 WHAT WAS BUILT, AND THE CORRECTION THE FAULT INJECTIONS FORCED TO
D-202 ITSELF, WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.*
- **`gjToolbox.altIrkGauss` carries `Variational = "stm"`**, exactly as D-202
  specifies: the variational stage system is the exact linearisation about
  the converged stages, solved to `opts.CorrectorTol` by an iteration
  preconditioned by the `M` already factorised for the trajectory, with the
  stage Jacobians taken in the closing sweep. `iAdvancePhi` and `iCondPhi`
  are the new locals; `gjToolbox:altIrkGauss:variational` is the new
  identifier.
- **The cost claim is exact, not approximate.** Measured on two-body,
  2400 s, with and without the columns: **441, 641, 841, 1041, 1241, 1441,
  1641 evaluations at `s = 2..8` - identical to the digit in both runs.**
  The test asserts integer equality rather than a ratio.
- **`tests/tIrkGauss.m` gains three tests** and tightens two bands.

*Measured on Tier A, and these are what the tests assert against.*

| | measured | asserted |
|---|---|---|
| two-body Phi against the summed kernel, 2400 s | 8.7e-12 relative | 1e-9 |
| normalised symplectic defect, s = 2..8 | 4.2e-23 to 1.7e-19 | 1e-18 |
| \|det(Phi) - 1\|, two-body, s = 2..8 | up to 1.19e-14 | 1e-13 |
| oscillator defect, s = 2,4,6,8 x h = 0.1, 0.5 | 0 to 2.220e-16 | 1e-15 |
| one step, s = 4, h = 0.05 | 1.22e-16 relative | 1e-15 |
| Phi blocks over one step | see below | 0.02 and 1e-3 |

**THE SYMPLECTIC DEFECT HAD TO BE NORMALISED, AND THAT IS RULE R6 IN ONE
LINE.** `|Phi' J Phi - J|` is a difference of products of `Phi`'s entries, so
its scale is `|Phi|^2` - and `Phi`'s position-velocity block grows like the
arc length. Measured over 600, 1200, 2400 and 5400 s the ABSOLUTE defect runs
5.7e-14, 5.7e-13, 3.6e-12, 1.1e-11 while the NORMALISED one is flat at
1.2e-19, 2.4e-19, 8.7e-20, 4.0e-20. **The 1e-14 the component text asks for is
therefore a claim about how long the arc is**, and a 600 s arc already misses
it at 5.7e-14 while being symplectic to 1.2e-19. The test asserts the
normalised quantity and the help says why.

**Fault-injected, one mechanism at a time**, each file restored and compared
byte for byte afterwards (all four restorations verified identical):

| injection | caught by |
|---|---|
| `oneshot` - the right stage Jacobians, iteration stopped after one pass | the two-body defect (6.9e-10 normalised) AND the kernel comparison (3.9e-4) |
| `nodejac` - **D-96's sketch implemented exactly**, the columns solved against the NODE Jacobian | the kernel comparison alone, at **39 per cent** |
| `rows` - Phi's position and velocity ROW blocks swapped on the way out | the kernel comparison (4.5e6) and, after it was written, the layout test |

**AND THE FIRST INJECTION CORRECTS D-202's OWN CLAIM.** D-202 said the
two-body symplecticity test "is the only one of the two that can see this
decision". **It is not, and the injection proves it: `nodejac` passes the
two-body symplecticity test.** The reason is worth keeping. Freezing the
Jacobian at the node does not produce a non-symplectic map - it produces the
exact Gauss-collocation map of the LINEAR system `y' = J_node y`, and that
system is Hamiltonian whenever `Gr` is symmetric and `Gv = 0`, which two-body
is. A Gauss method is symplectic for every Hamiltonian system, so the wrong
`Phi` is symplectic too. **It is symplectic for the wrong problem.**

So the correction: **symplecticity pins down the FORM of `Phi`, never WHICH
system it linearises.** What pins the system down is agreement with an
integrator that reaches `Phi` by a different route, and that is why
`tPhiMatchesTheSummedKernels` is the load-bearing test of this round rather
than the one D-96 asked for. The two-body defect test still earns its place -
it catches an unconverged solve, which the comparison also catches but less
sharply - and the oscillator one still cannot see either, for D-202's reason.

**A THIRD TEST WAS WRITTEN BECAUSE THE SECOND INJECTION EXPOSED A GAP.**
`rows` was caught only by the comparison, which means the column layout
rested entirely on another integrator being right. It also slips past the
symplecticity test for a reason worth recording: `stm(t1, t2)` returns
`Phi(t2) / Phi(t1)`, so swapping the row blocks returns `P Phi P` rather than
`P Phi`, and since `P J P = -J` the conjugation maps `J` to `-J` twice and
cancels - `P Phi P` is symplectic whenever `Phi` is.
`tThePhiBlocksAreWhereTheLayoutSaysTheyAre` closes it using only the model's
own gradient: over one step `Phi = I + h J + O(h^2)`, so each block is
identifiable without a second integrator. Measured at `h = 60` s:
`|Phi_rr - I| = 4.4e-3`, `|Phi_rv - hI| / h = 1.5e-3`, `|Phi_vv - I| = 4.4e-3`,
`|Phi_vr - h Gr| = 7.3e-6`.

*Static, on Tier A:* `buildtool check` 3 of 3, including the
documented-equals-raised scan that the new identifier passes.

**Predicted before the gate:** `851 + 3 =` **854** default and `869 + 3 =`
**872** `Full` - two `precision` tests and one `contract` test, all three in
the default tier. **36 of 36** classes; **233 files**, unchanged, since this
round adds no file; `TestRepository` **39** and the mirror suite **163**, both
unchanged.

**GREEN ON BOTH LOCAL TIER-A TIERS 2026-09-16, BOTH RECONCILED WITH THE
PREDICTION.** default `result : 854 / 854 passed, 0 failed, 0 incomplete`,
`gate : GREEN`, 62.40 s; `Full` **872 / 872**, `gate : GREEN`, 65.29 s,
`tIrkGauss 28/28`; both `CLASSES THAT LOADED (36 of 36)` and
`233 file(s) verified against docs_src/MANIFEST.txt`. The Python mirror ran
**163**, with the one known Windows-only failure D-144 records
(`TestKeplerOracle.test_round_trip`, green on CI's Linux runner) and nothing
else. The reference page for the changed help was regenerated and the gate
re-run after it, because the pages are in the manifest.


---

## 5a.3ab L8.4, MODIFIED CHEBYSHEV-PICARD ITERATION, D-204
## *(2026-09-16)*

*L8.4 is the last component of L8 and the last undelivered function of the
toolbox. D-204 is written before the code, and every number in it was
measured in a prototype first.*

**D-204 THE PICARD OPERATOR IS BUILT AT RUN TIME AND NOT SHIPPED, THE SEGMENT
IS ONE GRID STEP, AND THE COST IS REPORTED AS MEASURED RATHER THAN SOLD.**

*The method.* On a segment mapped to `tau` in [-1, 1] with `w = T/2`, sample
at the `N+1` Chebyshev-Gauss-Lobatto nodes and iterate the Picard operator:

    V(k+1) = v0 + w * P * a(t, R(k), V(k))
    R(k+1) = r0 + w * P * V(k+1)

where `P` maps the nodal values of a function to the nodal values of its
integral from `-1`. Every force evaluation inside one iteration depends only
on the PREVIOUS iterate, which is the whole reason this component exists: it
is the only way to parallelise a single arc.

**1. THE OPERATORS ARE BUILT AT RUN TIME, AND THAT IS A DEPARTURE FROM R2
WITH A MEASURED REASON.** Rule R2 ships `coeffData` as constants because
v1.8 solved the monomial system on every call at condition numbers reaching
**2.2e12**. That reason does not transfer. `P = Tx * S * Ca` is a product of
three closed forms - a cosine table, a bidiagonal integration recurrence, and
the discrete Chebyshev transform whose inverse the CGL points give in closed
form - so nothing is solved, nothing is inverted, and there is no
conditioning to lose. Measured in the prototype:

| N | worst residual, every monomial to degree N-1 | cond(P) |
|---|---|---|
| 8 | 4.441e-16 | 7.220e+01 |
| 16 | 3.331e-16 | 2.680e+02 |
| 32 | 3.886e-16 | 1.042e+03 |
| 64 | 4.441e-16 | 4.122e+03 |
| 96 | 6.661e-16 | 9.242e+03 |

**Eight orders better conditioned than the thing R2 was written about**, and
exact to roundoff. So `gjToolbox.mcpiTables(N)` builds them, no data file
ships, and `tools/python/mcpi_reference.py` is the mirror that verifies the
construction rather than a generator that emits a table.

**2. THE ORACLE IS EXACTNESS ON POLYNOMIALS, and it has already earned its
place.** `P` applied to the nodal values of `tau^m` must equal the nodal
values of `(tau^(m+1) - (-1)^(m+1))/(m+1)` for every `m` up to `N-1`. The
FIRST prototype of the transform applied the end-point weights twice to one
index and never to the other - a defect no eye would catch in a cosine
table - and the check reported a residual of **1.9 instead of 3e-16** on the
first run. The same oracle is what the shipped tests assert.

**3. ONE SEGMENT PER GRID STEP, so `opts.Step` IS the segment length.** The
integrator reports at grid nodes like every other, which is what keeps the
`Solution` substitutable for reading; a caller who wants long Picard segments
asks for a coarse `Step`, exactly as `gjToolbox.altRkn1210` documents for its
reporting step. A declared breakpoint is a grid node and therefore a segment
boundary, so it is ACCEPTED and costs nothing, as in D-200 rule 11.

**4. `N` IS AN ARGUMENT, NOT AN OPTION**, in the fifth position with the
options sixth - `gjToolbox.altMcpi(dyn, tspan, r0, v0, N, opts)` - for the
reason D-98 item 1 gives for `altIrkGauss`'s stage count: `opts.Order` indexes
a stencil of integer nodes and cannot also index a Chebyshev node count. The
swapped call is refused by name.

**5. THE DENSE OUTPUT IS THE CHEBYSHEV EXPANSION**, returned as a second
output and read by `OutputTimes` (D-190), exactly as `altIrkGauss` returns its
collocation polynomial. It is the one place this method is genuinely better
than everything else here, and it costs nothing extra because the expansion
is what the iteration already converged.

**6. `Parallel = "nodes"` IS ADDED TO `Options`**, which accepts only "off"
and "batch" today. It parallelises the force evaluations WITHIN one
iteration, never across iterations or segments, and it is refused with a
named identifier when no pool is available rather than silently running
serially - `gjToolbox.propagateBatch` already sets that precedent with
`gjToolbox:propagateBatch:noPool`.

**7. THE COST IS REPORTED AS MEASURED. IT IS NOT COMPETITIVE IN SERIAL AND
THE HELP WILL SAY SO IN THE FIRST PARAGRAPH.** Measured in the prototype on a
circular LEO orbit, against the exact solution:

| segment | N | iterations | force evaluations | position error |
|---|---|---|---|---|
| 1/8 period | 24 | 9 | 225 | 1.317e-09 m |
| 1/4 period | 32 | 12 | 396 | 1.865e-09 m |
| 1/2 period | 64 | 16 | 1040 | 4.077e-09 m |
| one period | 96 | 23 | 2231 | 4.775e-09 m |

*Superseded 2026-12-03 by D-275:* these were the prototype's numbers. The MATLAB
integrator, after its stopping test was fixed (D-274) and measured against an exact
truth, gives 7.3e-10 / 3.7e-09 / 7.3e-09 / 2.7e-08 m at 227 / 398 / 1042 / 2524
evaluations; the one-period row is the rounding floor. See 5a.3bq.

Gauss-Jackson over the same full period at `h = 60` s costs **190**
evaluations. **2231 against 190 is 11.7x**, which lands inside the component
text's own "5-15x MORE force evaluations" and is the number the help and the
Alternatives page will carry. Its value is wall-clock with many workers and
an expensive model, and nothing here will claim otherwise.

**8. Refused by name:** `Events`, every `Variational` mode, an Encke
reference, `Startup = "seeded"`, and a natively bound dynamics. Picard
non-convergence is an error with its own identifier, never an unconverged
iterate returned as a trajectory (rule R4).

*How it will be shown to work.* `tests/tMcpi.m`, with L8.4's three test
classes and the operator tests the mirror shares:
- [PROPERTY] the operator is exact on every monomial to degree `N-1`, swept
  over the supported `N`, and agreement with `gjToolbox.propagate` to 1e-9
  relative on a one-day Kepler arc;
- [CONTRACT] the drop-in substitutability L9.3 will assert, `N` as an
  argument and the swapped call refused, every refusal, and the dense output
  answering `OutputTimes`;
- [PERF] force evaluations against GJ8 with the crossover reported and NOT
  oversold, and the parallel path exercised where a pool exists.


**D-205 L8.4 AS BUILT, THE TWO CLAIMS THE INJECTIONS CORRECTED, AND THE
COUNT, WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.* `gjToolbox.mcpiTables` (the operators, built not shipped),
`gjToolbox.altMcpi` (the integrator, with the dense output as its second
return), `tools/python/gj_mcpi_mirror.py` (the mirror), `tests/tMcpi.m`
(10 tests) and `TestMcpiOperators` in the mirror suite (5). `Options` accepts
`Parallel = "nodes"`; `Solution` learns its FIFTH formulation, "picard", with
a report line and a `.Picard` diagnostics field joined on append.

*Measured on Tier A, and these are what the tests assert against.*

| | measured | asserted |
|---|---|---|
| operator exactness, N = 8..128 | 2.5e-16 to 1.6e-15 | 1e-13 |
| cond(P), N = 8 to 128 | 7.2e1 to 1.6e4 | the R2 departure |
| one day against the summed kernel | 1.924e-12 relative | 1e-9 |
| one day, cost against GJ8 | 25409 / 2958 = **8.59x** | 4 to 20 |
| one day, accuracy against Kepler | 5.7e-06 m, GJ8's 1.9e-05 m | better than GJ8 |
| dense output against the exact orbit | 4.4e-08 m, 4.8e-11 m/s, 6.5e-13 m/s^2 | 1e-6, 1e-9, 1e-11 |
| Picard iterations, 1350 s segment | 12 | < 15 |

**The component's own cost claim is confirmed rather than repeated:** "5-15x
MORE force evaluations than Gauss-Jackson in serial" measures 8.59x, and the
help says so in its FIRST paragraph rather than in a footnote. It buys 3.3x
the accuracy for 8.6x the cost, which is not a bargain and is not presented
as one.

**Fault-injected, one mechanism at a time**, each file restored and compared
byte for byte afterwards (all five restorations verified identical):

| injection | caught by |
|---|---|
| `weights` - **the defect that actually happened in the prototype**, the end-point weights twice on one index and never on the other | **7 of 9**, the operator test reporting the same 1.9 residual the prototype did |
| `constant` - the constant of integration never fixed, so P is an antiderivative and not an integral from -1 | 5 of 9, the operator test at exactly 1.0 |
| `stale` - the position integrating the OLD velocity | see below |
| `coldstart` - the first-order warm start removed | **nothing at all** - see below |

**THE `stale` INJECTION WAS CAUGHT ONLY BY THE [PERF] TEST, AND perf IS THE
ONE TAG THE DEFAULT TIER DOES NOT RUN.** Both orderings are valid Picard
iterations converging to the SAME fixed point, so no accuracy test can
separate them; what differs is the RATE, measured at 12 iterations and 1589
evaluations against 20 and 2645. On a pull request the ordering was therefore
unguarded. `tTheIterationCountIsWhatTheOrderingBuys` was written from that
measurement, sits in `property`, and asserts 15 - above the healthy 12 and
below the broken 20. **A claim guarded only by a Full-only test is a claim
the default gate cannot see.**

**AND THE `coldstart` INJECTION CORRECTS THE HELP RATHER THAN THE CODE.**
Removing the first-order warm start changes nothing at all on a circular arc
- 12 iterations and 1589 evaluations either way - and saves 2.6 per cent on
an e = 0.7 orbit, 2484 evaluations against 2550, with the worst iteration
count unchanged at 14. The help had implied it mattered. It now states what
was measured, including that **no test guards it**, because a 2.6 per cent
difference is below any band worth asserting and pretending otherwise would
be a tolerance chosen to make a sentence true. The lines stay, because the
acceleration is already in hand and a real saving is a real saving.

*Static, on Tier A:* `buildtool check` 3 of 3 including the
documented-equals-raised scan over six new identifiers; `buildtool doc`
generated 69 reference pages, two of them new.

**Predicted before the gate:** `854 + 9 =` **863** default and `872 + 10 =`
**882** `Full` - tMcpi's 10 tests, of which the one `perf` test is outside
the default tier. **37 of 37** classes, one more than before; **239 files**,
six more - the integrator, the operators, the mirror, the test class and two
reference pages; `TestRepository` **39** unchanged and the mirror suite
`163 + 5 =` **168**.

**GREEN ON BOTH LOCAL TIER-A TIERS 2026-09-16, BOTH RECONCILED WITH THE
PREDICTION.** default `result : 863 / 863 passed, 0 failed, 0 incomplete`,
`gate : GREEN`, 100.43 s; `Full` **882 / 882**, `gate : GREEN`, 66.71 s,
`tMcpi 10/10`; both `CLASSES THAT LOADED (37 of 37)`,
`WARNING INVENTORY: none` and `239 file(s) verified against
docs_src/MANIFEST.txt`. The Python mirror ran **168** with only the known
Windows-only failure D-144 records. **Every number predicted came back: 863,
882, 37, 239 and 168.**

**L8 IS NOW COMPLETE AS A SET OF FUNCTIONS.** L8.1 to L8.5 all exist and all
are green; what L8 still owes is its GATE - drop-in substitutability asserted
across the five, and the crossovers collected in one place. L8.1's crossover
is in D-201 and L8.4's in this entry.


**D-206 THE perf TAG IS A BLIND SPOT OF THE DEFAULT GATE, AND THE SWEEP FOUND
A SECOND CLAIM SITTING IN IT.**

*D-205 found the pattern; this is what looking for more of it turned up.*
`run_gjToolbox` runs `unit property contract precision regression` by
default and `perf` only under `Full`, which is right - `perf` is the one
machine-dependent tag and a busy desktop must not turn a pull request red.
**The consequence is that a claim asserted only by a `[PERF]` test is not
checked on any pull request**, and two such claims existed.

*The sweep.* All 19 `[PERF]` tests were listed and read. Most assert cost
and nothing else, which is what the tag is for. **One asserted a mechanism:**
`tRkn.tTheCostPerAcceptedStepIsSeventeen`, which is the only thing standing
behind D-200 rule 5 - that stage 1 sits at `c = 0` and IS the acceleration
at the node the step starts from, so it is cached and re-used rather than
re-evaluated.

*Measured, on the merged code.* With the cached stage not re-used - an 18th
evaluation per step for a number already in hand - **0 of the 20 default-tier
tests of `tRkn` fail, and 1 of the 22 with `perf` included.** The defect was
therefore invisible to every CI run on a pull request since #54 merged.

*The rule.* **A `[PERF]` test may assert what something COSTS. It may not be
the only thing asserting what something DOES.** Where a cost is the
observable of a mechanism, the mechanism gets its own default-tier test and
the perf one keeps the ratio. `tRkn.tTheCachedFirstStageIsActuallyReused` is
that test; it fails 1 of 21 on the injection and 0 on the healthy tree.
`tMcpi.tTheIterationCountIsWhatTheOrderingBuys` is the same repair for the
same reason, one round earlier.

*The count.* Two tests added, both in the default tier - one for the stage
count and one for the integrator list: `863 + 2 =` **865** default and
`882 + 2 =` **884** `Full`. **Green on both local Tier-A tiers, both
reconciled with the prediction:** default `result : 865 / 865 passed, 0
failed, 0 incomplete`, `gate : GREEN`; `Full` **884 / 884**,
`gate : GREEN`.

**AND THE SAME SHAPE OF DEFECT WAS FOUND A THIRD TIME, in the list that
says "every integrator".** `tSolution.tEveryIntegratorKeepsTheSameSelection`
asserts that one rule, `Plan.stored`, is applied by all of them - and it is
only as true as a list maintained by hand. That list fell behind when
`altRkn1210` arrived (caught in D-201) and fell behind AGAIN when `altMcpi`
arrived, both times silently, because a list naming four of five integrators
passes every test there is.

It is mechanical now: `tSolution.integrators` is the single list, and
`tTheListAboveNamesEveryIntegratorThereIs` counts it against the shipped
namespace - `gjToolbox.propagate` plus every `alt*.m`. A sixth integrator
fails that test until it joins. Verified by removing `altMcpi` from the list
again: 1 of 1 fails. `propagateBatch` is deliberately not counted, because it
drives arcs THROUGH an integrator rather than being one.

*The other seventeen were read and left alone*, because each asserts a
genuine cost: a cache being worth having, an amortised counter, a batch
overhead, a MEX ceiling, an interpreter overhead per step. The two
integrator-cost tests that remain - `tIrkGauss`'s documented multiple and
`tMcpi`'s serial factor - are ratios against another integrator, which is a
statement about cost and not about mechanism.


---

## 5a.3ac THE L8 ACCEPTANCE GATE, AND THE FIELD THAT MEANT TWO THINGS, D-207
## *(2026-09-16)*

*The L8 gate asks that "all alternatives are drop-in substitutable (except
stormerCowell, deliberately excluded)". Measuring that before writing the
gate found it is not true today. D-207 is written before the fix.*

**D-207 `Solution.Coefficients` DESCRIBES THE INTERPOLATION STENCIL AND
NOTHING ELSE, THE METHOD'S OWN ORDER MOVES TO `Sums`, AND THE L8 CROSSOVERS
GO THROUGH `workPrecision`'s `Custom` RATHER THAN THROUGH A SECOND
COMPARISON.**

*The finding.* `sol.eval` builds the Gauss-Jackson node interpolant from
`sol.Coefficients`, and refuses above order 14 because no such stencil
exists. Measured on the merged code, a 1200 s arc at `h = 60`:

| integrator | `Coefficients.Order` is | `eval(630)` |
|---|---|---|
| `gjToolbox.propagate` | 8, `opts.Order` | works |
| `gjToolbox.altStormerCowell` | 8, `opts.Order` | works |
| `gjToolbox.altRkn1210` | 8, `opts.Order` | works |
| `gjToolbox.altIrkGauss`, s = 4, 6, 7 | 8, 12, 14, the METHOD's `2s` | works |
| **`gjToolbox.altIrkGauss`, s = 8** | **16, the METHOD's `2s`** | **REFUSED** |
| **`gjToolbox.altMcpi`, N = 32 (the default)** | **32, the Chebyshev degree** | **REFUSED** |

**Two integrators fail `eval` at settings a caller would reach without doing
anything unusual - `altMcpi` at its own DEFAULT degree - and the L8 gate's
substitutability clause is therefore false as it stands.**

*Why it happened, and it is not a typo in either place.* One field has two
honest readings and both were written deliberately.
- `Solution.eval` reads `Coefficients` to build an interpolant, so to `eval`
  the field means **the stencil**.
- D-98 item 1's third consequence made `altIrkGauss` report `2*stages` there
  "read from the tableau that ran, never `opts.Order`", so that the REPORTED
  ORDER IS MEASURED. `tIrkGauss` asserts it. To that decision the field means
  **the method**.

Both are defensible. **Neither is defensible while the other is also true**,
which is rule R1's failure mode exactly: one field, two authorities. And it
stayed invisible because `altIrkGauss` was only ever `eval`-ed at `s = 4` in
its own tests, which is inside the stencil.

*AND THE FIRST DRAFT OF THIS DECISION WAS WRONG, which is recorded because
the next session could make the same mistake.* It ruled that the method's
order must move out of `Coefficients` for EVERY formulation, `altIrkGauss`
included. Then `tIrkGauss.tEvalRefusesAnOrderTheStencilCannotBeBuiltFor`
turned up: the s = 8 refusal is not an oversight, it is a DELIBERATE,
documented and tested decision, and its comment says so - "before this round
that call failed with a message about a bad order for a run whose order is
perfectly good". The draft would have overturned a considered decision to
make a gate sentence true. **A gate is evidence about the code, not a licence
to change the code until the sentence fits.**

*The ruling, as corrected.*
1. **`Coefficients` describes the INTERPOLATION STENCIL** `eval` builds - its
   order, `M`, nodes and provenance - because `eval` is what reads it.
   `gjToolbox.propagate`, `altStormerCowell` and `altRkn1210` already set it
   from `gjToolbox.coeffTables(opts.Order)` and are unchanged.
2. **`altMcpi`'s use of it was simply wrong, and the fault is this session's,
   from D-205's round.** A Chebyshev degree is not a stencil order in any
   units, and putting it there made `eval` fail at the integrator's OWN
   DEFAULT - the worst kind of substitutability break, needing no unusual
   choice by the caller to reach. It is fixed to
   `gjToolbox.coeffTables(opts.Order)`; the degree already lives in
   `Sums.Degree` and `Diagnostics.Picard.Degree`, so nothing is lost and the
   method's own provenance moves to `Sums.Source`.
3. **`altIrkGauss` KEEPS D-98's reading and keeps refusing at s = 8.** `2s` is
   a genuine method order in the same units as `opts.Order`; the refusal is
   documented, tested, and reached only by a caller who explicitly asks for
   eight stages. The gate ASSERTS the refusal rather than removing it.
4. **Substitutability is therefore claimed over the settings where it holds,
   and the one documented exception is asserted AS an exception.** A gate
   that quietly narrowed its own claim would be worth nothing; one that names
   its exception is worth what it says.

*The crossovers.* `gjToolbox.workPrecision` already refuses to grow a list of
method names and says why in its own error: an integrator it has never heard
of, **"L8's among them"**, joins through `Custom`, "which hands in its own
runner rather than having its name guessed from a string". That decision
stands and this round obeys it: the four alternatives are handed in as
`Custom` entries. **`workPrecision` itself is not modified** - one authority
for "how many evaluations buy this accuracy", and it already drives both
sides through one `gjToolbox.Budget`.

The runners live in the gate's own test class for now. If L10.4's
`doc/benchmarks.md` needs them they get PROMOTED to a shipped function
rather than copied, and that is recorded here so the copy is not made
absent-mindedly.

*What the gate delivers.* `tests/tAlternatives.m`:
- [CONTRACT] substitutability, over `tSolution.integrators`' list minus
  `altStormerCowell`: same inputs, a `gjToolbox.Solution` out, and `eval`,
  `report`, `Nodes`, `T` and the output selection responding with the same
  shapes. **It sweeps the settings that broke it** - `altIrkGauss` at every
  stage count and `altMcpi` at its default degree - because the defect above
  was invisible at `s = 4` alone.
- [CONTRACT] `altStormerCowell` is excluded BY NAME and the exclusion is
  asserted, so that "deliberately excluded" is a statement the suite makes
  rather than a sentence in a gate text.
- [PERF] the crossover table through `workPrecision(Custom = ...)`, asserting
  the DIRECTIONS D-201 and D-205 measured rather than re-deriving them.

**L9.3 item 4 is discharged by this test**, not duplicated later; when
`tContracts.m` is written it points here.


**D-208 THE L8 GATE AS BUILT, THE CROSSOVER TABLE, AND THE COST CLAIM IT
CORRECTED, WRITTEN AFTER THE CODE AND BEFORE THE GATE RUN.**

*Built.* `tests/tAlternatives.m` - four `[CONTRACT]` tests and one `[PERF]` -
plus one `[CONTRACT]` test in `tWorkPrecision`. `altMcpi`'s `Coefficients` is
the interpolation stencil, its own provenance moved to `Sums.Source`, and
`Solution.report` reads the METHOD's order from `Sums.Order` when a
formulation offers one so that the header line names the method rather than
the interpolant.

**THE GATE FOUND ITS FIRST DEFECT BEFORE IT WAS WRITTEN**, which is recorded
in D-207: `altMcpi` refused `eval` at its own DEFAULT degree. Fixed here.

*The crossover table.* Force evaluations to reach a stated accuracy on one
circular LEO day, every method counted by one `gjToolbox.Budget`, no
extrapolation across the roundoff bend:

| series | 1e-3 m | 1e-5 m |
|---|---|---|
| **GJ-8** | **2089** | **3313** |
| rkn1210 | 2468 | 3480 |
| mcpi | 8389 | 8772 |
| irk-gauss | 16606 | 20824 |

**The summed kernel is the cheapest at both targets on this problem, which is
why it is the default**, and `altRkn1210` is within 5 to 18 per cent of it -
much closer than the fixed-step comparison in D-201 suggested, because there
the two were compared at settings rather than at accuracy.

**AND THE TABLE CORRECTS A NUMBER THE TOOLBOX WAS ABOUT TO BELIEVE.**
`altMcpi`'s help headlined **8.59x** the summed kernel's cost. That is a
FIXED-SETTING ratio - one MCPI configuration against one GJ-8 configuration,
at accuracies differing by 3.3x. **At equal accuracy it is 2.6x**, from this
study. Both are true and they answer different questions, so the help now
gives both and says which is which; quoting only the first overstates this
method's cost by about three. The component text's "5-15x MORE force
evaluations" is a claim of the fixed-setting kind, and is labelled as one.

*The sweep control follows the method, and that was a real design question.*
Gauss-Jackson and Stormer-Cowell sweep the STEP, `altMcpi` the DEGREE,
`altIrkGauss` the STAGE COUNT, and `altRkn1210` the TOLERANCE - **whose
reporting step must be coarse enough for the tolerance to bind.** Measured:
at `Step = 600` over a day, tolerances of 1e-8 and 1e-11 both return exactly
2450 evaluations, because every internal step is clipped to a node and the
control controls nothing. At `Step = 5400` the same sweep runs 1105, 2159 and
3808. **A flat work-precision curve can mean the method is insensitive or
that the sweep is,** and only the second is a mistake.

*And one modification to `workPrecision`, for a trap found by using it.* A
`Custom` runner receives the problem when it declares a second argument.
Without it a runner integrates a span it hard-coded, returns a perfectly
well-shaped state at the WRONG TIME, and the study reports it against the
truth at the right one - **a plausible error in metres that means nothing**,
which is exactly what happened on the first use of `Custom` in this round.
The existing shape check could not see it; it checks that `R` is `[n x 1]`,
and a wrong-span `R` is. The change is compatible - a one-argument runner
still works, and `tWorkPrecision` asserts both paths. **`workPrecision` is
otherwise untouched, and no method name was added to it**, which is the
decision its own error message defends.

**Fault-injected**, each file restored and compared byte for byte (both
restorations verified identical):

| injection | caught by |
|---|---|
| the Chebyshev degree back in `Coefficients` - D-207's defect | `tAlternatives`'s substitutability test, and `tMcpi` |
| the problem no longer offered to a span-aware runner | `tAlternatives`'s crossover test - and **`tWorkPrecision` did NOT catch it**, because no existing test used a two-argument runner, so a test was added there where the contract lives |

**Predicted before the gate:** `865 + 5 =` **870** default and `884 + 6 =`
**890** `Full` - `tAlternatives`' 4 contract and 1 perf, plus one contract
test in `tWorkPrecision`. **38 of 38** classes, one more; **240 files**, one
more; `TestRepository` **39** and the mirror suite **168**, both unchanged.

**GREEN ON BOTH LOCAL TIER-A TIERS 2026-09-16, BOTH RECONCILED WITH THE
PREDICTION.** default `result : 870 / 870 passed, 0 failed, 0 incomplete`,
`gate : GREEN`, `CLASSES THAT LOADED (38 of 38)`, `240 file(s) verified
against docs_src/MANIFEST.txt`; `Full` **890 / 890**, `gate : GREEN`,
`tAlternatives 5/5`. Every number predicted came back: 870, 890, 38 and 240.

**GREEN ON CI 2026-09-16 on commit `fcc7a6b`, run 35064769204**, default
tier: `result : 870 / 870 passed, 0 failed, 0 incomplete`, `gate : GREEN`,
with `TestRepository` **39** and the Python mirror **168** on the static job -
every predicted number returned on the second machine too.

**L8 IS NOW COMPLETE, GATE INCLUDED.** Its three clauses are asserted rather
than recorded: substitutability over the four in `tAlternatives`, the
symplecticity in `tIrkGauss` (D-203), and the crossovers in the table above,
measured through `gjToolbox.workPrecision`. What L8 owes now is nothing.


---

## 5a.3ad L9.1, THE SHARED FIXTURES AND THE TOLERANCE REGISTRY, D-209
## *(2026-09-16)*

*L9.1 is the first component of L9 and every other one consumes it, so it
goes first. D-209 is written before the code, and it carries one ruling the
owner approved in advance and one discovery that changes what the component
can mean.*

**D-209 THE FIXTURES ARE EXTRACTED FROM WHAT IS ALREADY DUPLICATED, THE
CANONICAL INCLINED STATE IS NEW AND DOES NOT REPLACE IT, AND THE TOLERANCE
REGISTRY HOLDS WHAT IS SHARED RATHER THAN EVERYTHING.**

*The duplication, measured on the merged tree.* **21 test files define their
own `Mu = 3.986004418e14`** and **17 their own `R0 = [6.878e6; 0; 0]`**.
Three of those classes were added in this session's own rounds, which is
precisely the drift L9.1's "so no test hard-codes an orbit again" exists to
stop.

**1. `fixtures.leoState()` IS A DIFFERENT ORBIT FROM THE ONE THE SUITE USES,
AND THAT IS THE DISCOVERY.** L9.1 specifies it as `a = 6878 km, i = 89 deg,
e = 0.001` - a GRACE-like inclined, slightly eccentric orbit. Every existing
test uses a CIRCULAR EQUATORIAL state: `r0 = [6.878e6; 0; 0]`,
`v0 = [0; sqrt(mu/a); 0]`. **They are not the same problem, so
`fixtures.leoState` cannot be a drop-in replacement for the duplicated
constants** - substituting it would change the problem every measured band in
the suite was measured against, and dozens of tolerances would have to be
re-derived to keep tests passing. That is not consolidation, it is a rewrite
wearing its clothes.

So the package carries BOTH, and says which is which:
- **`fixtures.circular()`** - the circular equatorial state the suite already
  uses, extracted unchanged so that 21 copies become one. **No number
  changes**, which is what makes the change verifiable: the gate must return
  the same counts and the same green.
- **`fixtures.leoState()`** - the canonical inclined state L9.1 asks for, for
  L9.2 to L9.6 and everything after. It is NEW work rather than a
  replacement, and nothing is migrated onto it in this round.

**2. THE CONVERSION IS INCREMENTAL, AND ONLY THIS ROUND'S OWN CLASSES MOVE.**
`tRkn`, `tMcpi` and `tAlternatives` - the three this session wrote - are
converted, which proves the fixtures work in situ and pays back the drift
this session caused. The other eighteen are a separate round: a
twenty-one-file mechanical edit landing in the same pull request as brand-new
fixture code would be one diff nobody can review as two things.

**3. THE EXISTING HELPERS ARE WRAPPED, NOT REWRITTEN.**
`tests/mockDynamicsSource.m` (214 lines, used by nine classes),
`mockDynamicsLog.m`, `callCounter.m`, `bucketDynamicsSource.m` and
`nativeJ2Source.m` stay where they are and keep their names;
`fixtures.mockDynamics()` RETURNS one built from `mockDynamicsSource`. **A
second mock would be worse than none**, because the next reader could not
tell which is authoritative - and the classes are referenced by name from
nine files, so moving them buys churn and no clarity.

**4. THE TOLERANCE REGISTRY HOLDS WHAT IS SHARED, NOT EVERYTHING - APPROVED
BY THE OWNER ON 2026-09-16.** L9.1's words are "no bare magic numbers
anywhere in the suite". Taken literally that is about three hundred edits
across forty files, and it would make the suite WORSE in a specific way:
most of those literals already carry their origin in a comment on the line
above - "measured 1.22e-16, asserted at 1e-15 with a margin of eight" - and
moving the number into a registry puts the number and its justification in
different files. **The rule's purpose is that a tolerance carries its origin,
and a comment beside the assertion serves that better than an indirection.**

So `fixtures.tolerance(name)` holds a tolerance that encodes a fact SHARED
between classes, because those are one fact and must not drift apart:

| name | value | origin |
|---|---|---|
| `keplerOracle` | 1e-8 m | `gjToolbox.workPrecision`'s own help: on a 7e6 m orbit an error below this is at `referenceKepler`'s floor, not the integrator's |
| `keplerAnomaly` | 1e-14 | `gjToolbox.referenceKepler`'s documented default `Tol` on the universal anomaly |
| `fdGradient` | 1e-8 | `gjToolbox.Dynamics`'s fallback warning: central differences reach about this, which caps any Phi built from them |
| `correctorFloor` | 8*eps | `gjToolbox.Options`'s documented `CorrectorTol` default, the convergence floor every kernel iterates to |
| `leoRoundoff` | 1.6e-9 m | `eps * 6.878e6`, the last-bit resolution of a position on this orbit - below it a difference is arithmetic, not integration |

**A band measured once, for one assertion, stays beside that assertion.** The
deviation from the component text is recorded here rather than the item being
quietly half-done.

*How it will be shown to work.* `tests/tFixtures.m`:
- [UNIT] every fixture returns what its help documents, including that
  `circular()` returns EXACTLY the constants the converted classes used to
  hard-code - which is what makes the conversion a no-op rather than a hope;
- [UNIT] `leoState()` really is inclined and eccentric, so the two states
  cannot be confused for one another;
- [CONTRACT] the mock records a known call sequence;
- [CONTRACT] every `tolerance` name resolves, an unknown one is refused by
  name, and the registry's values match the sources the table above cites.


**D-210 L9.1 AS BUILT, AND THE INJECTION THAT PROVED WHY ONE OF ITS TESTS HAS
TO EXIST, WRITTEN AFTER THE CODE AND BEFORE THE GATE.**

*Built.* `tests/+fixtures/` with seven fixtures - `circular`, `leoState`,
`eccentricState`, `oscillator`, `polynomial`, `mockDynamics`,
`discontinuous` - and `tolerance`, the registry. `tests/tFixtures.m`, nine
tests. `tRkn`, `tMcpi` and `tAlternatives` converted, and their counts are
unchanged at 23, 10 and 5, which is what makes the conversion a no-op rather
than a hope.

*Measured while building.*
- `fixtures.polynomial(4)` integrates to **exactly zero** error under an
  order-8 kernel over [0, 10] at `h = 1`. Exactness is exact.
- `fixtures.discontinuous` does both of its jobs: DECLARED, the plan honours
  one breakpoint and the monitor flags nothing; UNDECLARED, the monitor
  flags once, **at exactly 1800 s**, the offset the jump was put at.
- `fixtures.mockDynamics`'s log and `Diagnostics.ForceEvals` agree on the
  evaluation count - two counters on opposite sides of the adapter, which is
  what makes either one evidence.

**THE INJECTION IS THE INTERESTING PART, AND IT JUSTIFIES A TEST THAT LOOKS
REDUNDANT.** `tFixtures.tCircularIsExactlyWhatTheSuiteHardCoded` asserts that
the fixture returns the literal constants twenty-one classes used to hold,
which reads like testing that a constant is a constant. Moving the fixture's
orbit radius by **1 km** - 6.878e6 to 6.879e6, one part in 6878 - gives:

| class | failed |
|---|---|
| `tFixtures` | **2 of 9** |
| `tAlternatives` | 1 of 5 |
| `tRkn` | **0 of 23** |
| `tMcpi` | **0 of 10** |

**The two converted classes with the most numerical assertions in the suite
do not notice that their orbit moved a kilometre**, because every band in
them has a margin and a slightly different orbit is still an orbit. So a
wrong fixture would not fail: it would quietly make thirty-three tests
measure a problem nobody chose, and all of them would pass. That is the
failure mode a fixture has that a function does not, and the exact-constants
test is the only thing standing in front of it.

**AND THE FIRST GATE RUN WAS NOT GREEN, FOR A REASON THE DIAGNOSIS ORDER
FOUND AT ITS FIRST STEP.** `878 / 879`, with
`tMcpi.tTheDenseOutputIsTheExpansionAndOutputTimesReadIt` reporting a dense
position 75.8 m out against a 1e-6 m band - while `tMcpi` passed 10 of 10 on
its own. Configuration before criterion before code: a test class reads the
fixture into `properties (Constant)`, MATLAB evaluates those ONCE at class
load and caches them for the session, and the session still held the values
from the 1 km injection above. A cached `R0` beside a freshly called
`velocity()` describes an orbit that is not circular, and the dense output
disagrees with the closed form by about that much. `clear classes`, same
tree, and it returns **879 / 879, GREEN**.

**It was session state, and it is ALSO a fragility this round introduced**,
so it is documented rather than filed as a nuisance: before L9.1 those
constants were literals and no cache could be stale.
`fixtures.circular`'s LIMITATIONS now says that editing a fixture needs
`clear classes`, that the symptom is one test failing in a full run and
passing alone, and that CI never sees it because every job starts a fresh
MATLAB.

*Static, on Tier A:* `buildtool check` 3 of 3, which includes the help
conformance scan over the new `tests/+fixtures` folder.

**Predicted before the gate:** `870 + 9 =` **879** default and `890 + 9 =`
**899** `Full` - `tFixtures`' five unit and four contract tests, none of them
`perf`. **39 of 39** classes, one more; `TestRepository` **39** and the
mirror suite **168**, both unchanged.

**AND THE FILE COUNT WAS PREDICTED WRONG, BY ONE, WHICH IS RECORDED RATHER
THAN QUIETLY CORRECTED.** The prediction said **248**, "eight more - seven
fixtures and the test class". The manifest returned **249**: there are EIGHT
fixtures, not seven - `circular`, `discontinuous`, `eccentricState`,
`leoState`, `mockDynamics`, `oscillator`, `polynomial` and `tolerance` - and
the miscount was in the prediction, not in the tree. A missed count is a
finding even when the gate is green (rule S5), and the discipline it
enforces is exactly this: the number had to be written down before the run
for the mistake to be visible at all.

**GREEN ON BOTH LOCAL TIER-A TIERS 2026-09-16, BOTH RECONCILED WITH THE TEST
COUNTS PREDICTED.** default `result : 879 / 879 passed, 0 failed, 0
incomplete`, `gate : GREEN`, `CLASSES THAT LOADED (39 of 39)`, `249 file(s)
verified against docs_src/MANIFEST.txt`; `Full` **899 / 899**,
`gate : GREEN`, `tFixtures 9/9`, `WARNING INVENTORY: none`.

**GREEN ON CI 2026-09-16 on commit `7895204`, run 35071677995**, default
tier: `result : 879 / 879 passed, 0 failed, 0 incomplete`, `gate : GREEN`,
with `TestRepository` **39** and the Python mirror **168** on the static job.


---

## 5a.3ae L9.2, AND THE EXTERNAL ORACLE THE TABLES NEVER HAD, D-211
## *(2026-09-16)*

*L1.1 asked that the shipped order-8 table match the published Berry & Healy
/ Koblick tables EXACTLY, and `tools/python/coeff_reference.py` has carried a
substitution ever since: the table was not reachable, so the Adams-Moulton
identity stood in its place, and the substitution was recorded rather than
glossed. The owner cleared a fetch on 2026-09-16 and then supplied the source
directly. D-211 records what it settled.*

**D-211 THE ORDER-8 TABLE IS NOW CHECKED AGAINST THE PUBLISHED ONE, INTEGER
FOR INTEGER, AND THE ONE DIFFERENCE IS AN IDENTITY RATHER THAN A TOLERANCE.**

*Why this matters more than another property test.* Everything the toolbox
knew about its coefficients, it had derived itself: the exact-rational
generation in `derive.py` and `lagrange.py`, the seven properties of
`gjToolbox.coeffVerify`, the Adams-Moulton identity in `coeff_reference.py`.
Each is a good check and **all of them are internally consistent by
construction** - they are the same mathematics asked in different ways. A
table that was wrong in a way the derivation itself was wrong about would
pass every one. **These numbers were computed by other people, decades ago,
and published.** That is what an external oracle is for.

*The source, and what was taken.* Berry, M. M. and Healy, L. M. (2004),
"Implementation of Gauss-Jackson Integration for Orbit Propagation", J.
Astronaut. Sci. 52(3), 331-357, Tables 5 and 6. The digits were read from
`GJ8.m` of Darin Koblick's "Gauss-Jackson Eighth-Order ODE Solver", MATLAB
Central File Exchange #36542, **BSD 2-clause, Copyright (c) 2012 Darin
Koblick**, which carries the table in source form and cites the paper.
**ONLY THE NUMBERS WERE TAKEN** - no code - and on the owner's instruction
**the archive is not redistributed**: the constants live in
`tests/+fixtures/publishedGj8.m` with the citation, and nothing else from it
is kept.

*The result, and every claim in it is exact.* The published columns run
`-4 -3 -2 -1 0 +1 +2 +3 +4`, which is `coeffData(8).nodes` exactly, so no
reordering or interpretation is involved:

| our table | against | result |
|---|---|---|
| `bSummedNum`, `bSummedDen` 9x9 | published velocity mid-correctors | **IDENTICAL as int64** |
| `aSummedNum`, `aSummedDen` 9x9 | published position mid-correctors | **IDENTICAL as int64** |
| `aPredictNum`, `aPredictDen` 1x9 | published position predictor | **IDENTICAL as int64** |
| `bPredict` 1x9 | published velocity predictor | differs by an IDENTITY, below |

**The comparison is of the stored INTEGERS, not of the doubles they divide
to.** Two different rationals can round to the same double; these do not
merely agree to 1e-16, they are the same numerators over the same
denominators.

**THE ONE DIFFERENCE IS THE PAPER'S OWN OTHER FORMULATION.**
`published - ours = (-1)^k C(9,k) / 2` exactly - `[0.5, -4.5, 18, -42, 63,
-63, 42, -18, 4.5]`, maximum deviation exactly zero. Berry and Healy give
two formulations, their equations (68) and (70), differing in whether the
leading sum term is carried with the COEFFICIENTS or with the SUM, and they
say plainly that the coefficients then differ. **So the velocity predictor is
not a disagreement; it is the other convention, identified exactly.** The
test asserts the identity, because an identity asserted is a statement and a
tolerance asserted is a hope.

*What the round does NOT do, and why.* L9.2 lists seven properties to verify
over orders 2 to 14. **Items 1 to 5 are already discharged** and are NOT
re-asserted in a second class: `gjToolbox.coeffVerify` implements exactness,
symmetry, shift invariance, predictor/corrector consistency and the error
constants, and `tCoeffVerify.tAllCoversEveryOrder` already runs all of them
over EVERY supported order against the shipped data. The verifier also has
two properties L9.2 does not list - the Milne device and the ordinate rows -
so the shipped instrument is ahead of the component text, not behind it.
Writing a second class that re-ran them would be the duplication this stage
exists to remove. `tCoefficientProperties` therefore carries the three things
that were genuinely missing: **item 6, above**; **item 7**, that every entry
is finite and of plausible magnitude, which nothing asserted; and **item 5's
second half**, that the error constants predict a MEASURED order of
convergence rather than only satisfying their own definition.

*A FINDING FROM THIS ROUND: TWO INSTRUMENTS ARE BOTH CALLED THE MANIFEST
CHECK, AND THEY INSPECT DIFFERENT THINGS.* `tCoefficientProperties.m` was
committed without regenerating the manifest - a rule S2 miss - and the local
gate reported `MANIFEST: OK, 250 file(s) verified` over it, three separate
times. It was not wrong: `run_gjToolbox`'s check verifies that every file the
manifest LISTS is present and unaltered, which is the transfer loss rule S2
exists for, and an unlisted extra file is not a loss. **The stale LIST is a
different defect**, and the instrument that catches it is
`tools/python/make_manifest.py --check`, which reports `STALE` and which the
static CI job runs - so CI would have gone red where the local gate went
green. Both instruments are correct; neither is sufficient alone.

**The lesson is the one the discipline already states: name which instrument
establishes a claim, and read what it inspects.** "The manifest was verified"
is not a single fact. Recorded rather than repaired here, because repairing it
means changing the gate, and a change to the gate carries nothing else.

*THREE MORE FINDINGS, AND THE FIRST IS A PROCESS MISS.* The local gate was
green at 902 / 902 and CI was RED, on `tests/+fixtures/publishedGj8.m`: twelve
generated rows of integers ran past the 88-column structural limit. The check
that catches it is `test_structural_lint` in `tools/python/test_l0_mirror.py`,
**which CLAUDE.md names as a command to run and which this round did not run
before pushing.** The pre-check step of the loop exists precisely so CI is a
confirmation rather than a discovery, and skipping it turned CI into the
discovery. The rows are now wrapped; the wrap was applied by a script that
re-read all 436 integers afterwards and refused to write unless they were
unchanged and in the same order, because a re-indentation of a table of
constants is exactly where a silent digit change would hide.

*And running the mirror surfaced two defects that are NOT this round's.* Both
were measured, and both are invisible to CI because CI is Linux:

- `test_handover_records_this_revision` **errors on Windows** with a
  `UnicodeDecodeError`: it calls `read_text()` with no encoding, so Python
  takes the platform default - `cp1252` here - and fails on the first non-ASCII
  byte of this file. Proven pre-existing rather than assumed: `origin/main`'s
  copy and this branch's copy fail at the **same byte offset, 27351**, in a
  region this round never touched. On the hosted runner the default is UTF-8
  and it passes. **A check that cannot run on the local tier is a CI-only
  check**, and nothing said so.
- `TestKeplerOracle.test_round_trip` fails on Windows at the hyperbolic case,
  `e = 1.5`, `dt = 432000 s`: error `3.11e-11` against a tolerance of `1e-11`.
  This is the Windows Kepler round trip D-144 already owes, now with a
  measured number attached to it.

Neither is repaired here. The first is a change to the static gate and the
second is D-144's, and in both cases a fix would be arriving inside a round
that is about coefficient tables.

*And `coeff_reference.py`'s substitution is retired.* Its note that the
published table "is not reachable from this sandbox" is no longer true, and
the file says the check was written so that adding the table would be a
lookup. It is now a lookup.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 902 | **902 / 902 green** |
| local Tier A, `Full` | 922 | **922 / 922 green** |
| CI, default, commit `d52cf2e` | 902 | **902 / 902 green** |

Per-tag on the default tier: unit 260, property 251, contract 306, precision
67, regression 15, **reference 3 - judged**. That last figure is the one worth
reading: until D-212 landed, those three points existed and did not run.
Manifest verified at 251 files, static checks clean, 40 of 40 classes loaded,
no warning identifiers, tag audit clean.

**CI was RED on the first attempt and that is recorded above as a process
miss, not smoothed over.** The second attempt is the green one.

---

## 5a.3af THE GATE COULD SUBTRACT TESTS SILENTLY, AND HAD DONE IT TWICE, D-212
## *(2026-09-16)*

*This is a change to the gate and it carries nothing else. It was found while
building L9.2: a new class was written, ran 18 of 18 green by hand, and the
gate ran 15 and printed GREEN.*

**D-212 THE TAGS A TEST MAY CARRY ARE NOW A REGISTRY, AND A TAG NO TIER NAMES
IS A RED GATE RATHER THAN A QUIET SUBTRACTION.**

*What happened, measured.* `tCoefficientProperties` tags its three external
oracle tests `reference` - the category `VALIDATION_GUIDE` names for agreement
with an authority not built here. `iResolveTags` did not list `reference`, so
`runtests` never selected those three. They were **not skipped**: an
unselected point is not reported at all, it does not exist as far as the run
is concerned. `run_gjToolbox("Suite", "tCoefficientProperties")` returned
`15 / 15 passed`, `skipped` empty, `GATE: GREEN` - over the three tests that
were the entire point of the round.

*And this is the SECOND time, which is what makes it a mechanism problem
rather than a mistake.* `iResolveTags`'s own help block records the first:
`regression` and `precision` were excluded from the default tier out of
habit, which silently dropped fifteen points at L1 - including the
byte-for-byte regeneration test that WAS that level's acceptance gate - and
three green runs reported a gate that had not executed. It was found by
reconciling a missed prediction. **The repair then fixed the LIST and left
the MECHANISM alone**, so the same defect was available to anyone who added a
tag, and it was taken.

*The root cause, in the language of rule R1.* Two places knew which tags
exist - `iResolveTags`, and every `TestTags` block in the tree - and nothing
compared them. That is one fact with two authorities, and the failure mode of
that arrangement is silence, not a contradiction.

**THE FIX IS A REGISTRY PLUS A COMPARISON, NOT A LONGER LIST.**

1. `iKnownTags` is the single authority: one row per tag, with `FullOnly` and
   a sentence saying what the tag is for. `FullOnly` is **a claim about
   determinism, not about cost** - `perf` is the only one, because a budget is
   a ratio against a baseline on the same machine and a hosted runner is a
   different machine every run. A slow but deterministic tag belongs in the
   default tier, slow.
2. `iResolveTags` now BUILDS both tiers from the registry instead of holding
   two literals. Adding a row reaches the gate; nobody has to remember a list.
3. `iScanTags` reads the tags the tree actually carries and compares them
   against the registry. **A tag outside it sets `.ok` false and the gate is
   red**, naming the class, the tag and how many points would have been lost.
4. A deliberate exclusion is **reported, not judged**: every run now prints
   `tag audit: N point(s) not in this tier (perf)`, which is the number the
   next reader needs to reconcile a predicted count without re-deriving where
   the difference came from.

*The tags are measured from the suite, not parsed out of the text.* Building
the unfiltered `TestSuite` asks MATLAB the same question `runtests` will ask,
so a tag inherited from a superclass or set on a method group counts exactly
as it will count when it runs - rule R3. A regular expression over `TestTags`
would agree with the file and not necessarily with the framework, and it is
the framework that decides. Measured cost on the shipped tree: **39 classes,
899 points, 1.3 s**, against a gate that runs for minutes.

*Fault injection, both directions, and it found a defect in the instrument.*
`tAnUnregisteredTagIsNotGreen` writes a real class carrying an invented tag
into a temporary folder - a real class, because what must be tested is that
the tag survives the framework. On its first run `iScanTags` **threw** instead
of reporting: `split` on a scalar string returns a column and on a vector a
matrix, so the single-offender case - the overwhelmingly likely one - indexed
out of bounds. An instrument that fails in the situation it was built for is
not an instrument. Replaced with `extractBefore` / `extractAfter`, which are
shape-stable.

*What it discharges, and what it does not.* §12 item 5 says "this project uses
the handover's six tags and counts nothing". It is seven tags now, and the
audit **counts them per tag on every run**. That is not the per-function
category coverage §12 asks for, which stays open; it is the prerequisite,
because a category cannot be counted per function while a whole category can
vanish from the run.

*Found and NOT fixed here, because a workflow change carries nothing else.*
This file's closing revision line appears TWICE, the line beginning
`*Revision P, 2026-08-24` - the first of the pair is an orphan and the second
is the real footer. It belongs with the §6 / §7 record cleanup. **Quoted
rather than given as a line number**, because the number moved while this very
section was being written and a stale locator is worse than none.

*The verdicts, both tiers, and the counts were predicted in writing first.*

| tier | predicted | measured | tag audit |
|---|---|---|---|
| local Tier A, default | 884 | **884 / 884 green** | OK, 20 excluded (`perf`) |
| local Tier A, `Full` | 904 | **904 / 904 green** | OK, 0 excluded |
| CI, default, commit `c2985ee` | 884 | **884 / 884 green** | OK, 20 excluded |

The prediction reconciled three ways before the run - tag sums
(260 + 237 + 305 + 67 + 15), per-class (`tRunner` 37 to 42, nothing else
moved), and pass-plus-skip - and all three agreed with what ran. **The
per-tag figures the audit now prints are what makes that reconciliation a
lookup rather than a derivation**, which is the whole point of printing them:
the first occurrence of this defect was found by a missed prediction, and
nothing made the next one easy to find.

Manifest verified at 249 files, static checks clean, 39 of 39 classes loaded,
no warning identifiers, native kernel built.

---

## 5a.3ag THE HOLE BELOW THE REFUSAL BAND, D-213
## *(2026-09-16)*

*Found while measuring L9.3's contraction contracts, items 8 to 10. The
component text asks for a test that PECE and PECEC diverge when the
contraction factor exceeds 1. Trying to reach that regime is what found this.*

**D-213 A STEP THAT CANNOT RESOLVE THE MOTION IS REFUSED, BECAUSE THE
CORRECTOR'S OWN CONVERGENCE STOPS BEING EVIDENCE OF CORRECTNESS BEYOND
NYQUIST.**

*The defect, measured on `fixtures.leoState` at order 8 against
`referenceKepler`.* Sweeping the step from 240 s to one full period:

| steps per period | h·ω | outcome |
|---|---|---|
| 23.7, 15.8 | 0.27, 0.40 | runs, relative error 1.5e-9 and 1.4e-7 |
| 11.8 down to 2.4 | 0.53 to 2.6 | **REFUSED**, `gjToolbox:startup:noConvergence` |
| 2.00 | π | runs, **relative error 30.1** |
| 1.97 | 3.19 | runs, **relative error 30.9** |
| 1.58 | 3.98 | runs, **relative error 48.5** |
| 1.00 | 2π | runs, **relative error 117** |

**The band that is wrong is BELOW the band that is refused**, and nothing
warns: `lastwarn` is empty on every one of those runs. A position 30 to 117
orbit radii from the truth is returned as an ordinary answer.

*Why the existing guards do not catch it, and this is the part worth
keeping.* `coreStep` reports a corrector contraction θ and warns above 0.5.
At h = 2880 s - under two steps per orbit - **the reported θ is 6.19e-05**,
which reads as a corrector contracting beautifully. It is not wrong about what
it measures: the corrector really does converge, **to a spurious fixed point**.
Beyond Nyquist the startup's iteration has a second, locally attracting
solution, and "converged" and "correct" come apart. **A convergence rate is
not a correctness check**, and every instrument the toolbox had in this area
was measuring convergence.

*The criterion, and it is not a tolerance.* `coreStartup`'s own help already
names the parameter - "order 12 at h·ω = 1.1, at the edge of the stability
region". The new guard sits far outside that, at **h·ω ≥ π: fewer than two
steps per cycle of the dominant dynamical frequency.** That is Nyquist, which
is a theorem rather than a tuned constant, so rule R6 is satisfied in the
strongest available way - there is no band to widen and nothing to re-tune when
a fixture changes. Everything the toolbox accepts today is below 0.40 and is
untouched.

*How ω is obtained, and what it assumes.* **ω = sqrt(|a| / |r|)** at the base
node, taken from the stencil accelerations the startup has already computed,
so the check costs **zero extra force evaluations** - which matters, because
`tStep.tForceEvaluationsAreExact` and the `tStartup` budget tests assert exact
counts and would have caught a probe. For a central force this is exact: at the
LEO fixture it gives 1.1070e-3 against the true 2π/T = 1.1068e-3. **The
assumption is named rather than buried**: it is a central-force estimate, it is
skipped when |r| or |a| is zero because there is then no scale to compare, and
being a Nyquist-level bound it can only misfire on a step already at least half
an estimated period long.

*Refuse, not warn, and that was the owner's ruling.* The band immediately above
this one already errors with `noConvergence`. Warning here would mean the same
physical mistake - a step too large to represent the motion - is an error at
2.4 steps per period and a warning at 1.9, which is the kind of inconsistency
that teaches a user the diagnostics are arbitrary. The new identifier is
`gjToolbox:startup:unresolved` and its message carries h, ω, h·ω and the
implied steps per cycle, because "no answer" without a number is not
actionable.

*What this does NOT do.* It does not make θ a correctness check, and it does
not touch the 8·eps floor guard in `coreStep` - see the finding below, which is
recorded and left open.

*A SECOND FINDING, RECORDED AND LEFT OPEN: the θ floor guard admits ratios of
roundings.* `coreStep` takes a contraction sample only while the previous
correction is above `8 * eps * max|R|` (decision D-58). Measured on
`fixtures.leoState` with a matched step count on both sides, halving h gives
these ratios for orders 4 to 12:

`5.9, 4.1, 6.7, 4.2, 1.65, 0.43, 4.6, 3.1, 3.0`

**A contraction factor that grows when the step is halved is not a contraction
factor**, and orders 8 and 9 do exactly that. Raising the floor to `1e6 * eps`
as a probe makes orders 7 to 12 report θ = 0 at h = 120 s - every sample was
below the raised floor - which identifies the non-physical values as samples
between `8*eps` and `1e6*eps`, where `delta / prev` is one rounding over
another. The file restored byte-identical afterwards.

The consequence is bounded and one-directional: a spurious sample can only make
θ look WORSE, so the risk is a false "not contracting" warning rather than a
missed one, and the measured spurious values reached 0.024 against a threshold
of 0.5. **It is therefore a soundness debt, not a correctness hole**, and it is
left open rather than repaired inside a round that is already changing refusal
behaviour.

*And it settles L9.3 item 9, by measurement rather than by preference.* The
component text asks that halving h quarter θ "within 20 %". **That cannot be
met with the shipped instrument and the reason is structural, not a tolerance
choice**: θ is a WORST CASE over the arc, and at orders 7 and above a realistic
LEO step drives the corrector below the roundoff floor after a single
correction, so there is no second rate to form a ratio from. The numbers above
are the evidence. `tStep.tContractionIsFarInsideTheBound` already reached the
same conclusion at order 8 and chose a factor-of-two band for exactly this
reason, documenting it in place. **Item 9 is therefore asserted only where θ is
above the floor on both sides**, and the band is justified by the measurement
rather than copied from the component text.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 905 | **905 / 905 green** |
| local Tier A, `Full` | 925 | **925 / 925 green** |
| CI, default, commit `99896c4` | 905 | **905 / 905 green** |

**No existing test changed behaviour**, which is the claim that matters for a
change to refusal behaviour: the three new tests are the entire delta, and two
of them exist to guard against OVER-refusing - the steps the suite actually
uses must still run, and a model with no scale to compare must be left alone.
The Python mirror was run locally before pushing this time, and CI was green
first time as a result.

---

## 5a.3ah L9.3's CONTRACTION CONTRACTS, AND TWO ITEMS THE MEASUREMENT REWROTE, D-214
## *(2026-09-16)*

*Items 8 to 11 of component L9.3, in `tests/tContracts.m`. The interface
contracts, items 1 to 3 and 5, are a separate round. Items 4, 6 and 7 are
discharged elsewhere and are POINTED AT, per the handover's own instruction at
§5a.3ac: "when `tContracts.m` is written it points here."*

**D-214 WHERE THE COMPONENT TEXT AND THE MEASUREMENT DISAGREE, THE MEASUREMENT
WINS - AND THE TEXT IS QUOTED SO THE DIFFERENCE IS VISIBLE RATHER THAN QUIETLY
DROPPED.**

*Item 8, asserted as written.* θ < 0.5 for orders 4 to 12 on
`fixtures.leoState` at h = 240 s, which is 23.7 steps per period and gives
1.5e-9 relative accuracy at order 8. **Measured θ runs from 0.0073 to
0.0121** - the worst is forty times inside the bound. 0.5 is not invented here:
it is the threshold `selectStep` uses to mark a candidate unstable and
`coreStep` warns above, so the test asserts the number the shipped code acts on.

*Item 10's first half, asserted, and it is the quantitative justification for
the `"auto"` corrector policy.* If a second corrector iteration moved the
answer by more than the method's own local truncation error, truncating at one
would be discarding something that mattered. **Measured at h = 240, the
PECE-to-PECEC difference divided by the REPORTED `LteMax` is 0.762, 1.014,
0.771, 0.824 and 0.852 at orders 4, 6, 8, 10 and 12.** The difference IS the
truncation error, to within a factor of about one. The asserted bound is 1.5 -
half as much again as the worst measured - and it bounds a RATIO, so it does
not need restating when a fixture or a step changes. That is rule R6 satisfied
in the form the rule asks for: the tolerance names which error dominates.

**ITEM 10's SECOND HALF IS NOW UNREACHABLE, AND THAT IS A STRONGER RESULT THAN
THE ONE ASKED FOR.** The text wants PECE and PECEC shown DIVERGING when θ > 1.
Since D-213 you cannot get there. Measured by sweeping 59 step sizes from 200 s
to 6000 s at order 8: **ten ran, worst θ = 0.0246, and every other one was
refused by name** - `startup:noConvergence` or `startup:unresolved`. The test
therefore asserts the guarantee that actually holds: *every step that runs
contracts, and every step that would not is refused with an identifier that
says which problem it was.* A sweep that found a bare crash, or a step that ran
with θ ≥ 0.5, fails it.

**ITEM 9's "WITHIN 20 PER CENT" CANNOT BE MET, AND NOT BECAUSE OF A TOLERANCE
CHOICE.** θ is a WORST CASE over the arc, and at order 7 and above a realistic
LEO step drives the corrector below the roundoff floor after a single
correction, leaving no second rate to form a ratio from. Measured, 240 to 120
at a matched step count: `5.9, 4.1, 6.7` at orders 4 to 6, then `4.2, 1.65,
0.43` at orders 7 to 9 - **a contraction factor that GROWS as the step halves,
which a contraction factor cannot do.** Raising the floor guard to `1e6*eps` as
a probe makes orders 7 to 12 report exactly zero, which identifies those values
as ratios of roundings (§5a.3ag carries that measurement). **So the claim is
asserted only where it can be measured, orders 4 to 6, with the same two-to-
eight band, for the same reason, that `tStep.tContractionIsFarInsideTheBound`
chose at order 8.** Widening it further would not be conservatism; it would be
giving up the claim.

*Item 11, widened from four orders to all eleven, and the margin is now
asserted too.* Every order 4 to 14 converges at h = 240, taking 7 to 11
iterations against a `MaxIter` of 12. The error half - that failing to converge
ERRORS rather than exiting a loop quietly, as v1.8 did - stays in
`tStartup.tNonConvergenceErrors` and is not repeated.

**AND MEASURING IT CONTRADICTED THE HELP, WHICH IS NOW CORRECTED.**
`coreStartup` said the residual "reaches roundoff in four to six" iterations
and that twelve is therefore "generous for any step a POD run would use". The
four-to-six is true at h = 60 s and the text did not say so. Measured:

| order | h=360 | h=240 | h=120 | h=60 |
|---|---|---|---|---|
| 4 | 9 | 7 | 5 | 4 |
| 8 | **12** | 8 | 6 | 5 |
| 12 | refused | 10 | 7 | 5 |
| 14 | refused | 11 | 8 | 5 |

**At h = 360 - a usable step, 15.8 per period, 1.4e-7 relative accuracy - order
8 uses the entire budget.** Twelve is *adequate*, not generous, and the help now
says so with the table. **`MaxIter` is NOT raised**: a larger cap lets a step
that should be refused iterate its way to a converged answer, and D-213 records
what converging to the wrong solution costs. The test asserts the remaining
margin so it cannot quietly reach zero; the first symptom otherwise would be a
spurious `noConvergence` in someone's run.

*One risk taken deliberately.* That margin assertion sits one iteration from
the measurement, so a platform needing one more iteration fails it. **That is
the wanted outcome**: an iteration count that differs between Windows and a
hosted runner is a real finding about the convergence test, not something to
absorb into a looser bound before anyone has seen it.

*A FINDING FROM BUILDING IT, AND THE DIAGNOSIS ORDER IS WHY IT COST MINUTES
RATHER THAN HOURS.* The first full gate run of this round reported **eight
failures in four unrelated classes** - `tBatch`, `tFixtures`, `tGrid`,
`tInterpolant`, `tInvariants` - every one of them a `verifyWarning` reporting
that no warning was issued. `tContracts` itself passed 6 of 6, and three of the
failing classes run BEFORE it alphabetically, so it could not have broken them.

**A cluster of unrelated failures sharing one symptom is session state, not
code**, which is what the validation guide says to suspect first, and it was.
The interactive sweep that produced this section's own θ numbers did
`warning('off', 'all')` inside a `try` and restored it after the call - so on
the 136 step sizes out of 146 that THREW, the restore never ran. The MATLAB
session was left with warnings globally off and the gate inherited it. Nothing
was wrong with the tree: re-running after restoring the state gave 911 of 911.

The same leak was available inside the test, and is now closed by construction:
the state is captured ONCE before the loop and restored ONCE on exit. Capturing
inside the loop is the subtle version of the same bug - the second pass
captures the already-disabled state and the final restore re-applies it.

*And the pointers cannot rot.* `tThePointersStillLand` checks that each item
discharged elsewhere still exists by name. A renamed or deleted test would
otherwise stop covering its item silently, and the class help above would
become a false statement about what is tested.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 911 | **911 / 911 green** |
| local Tier A, `Full` | 931 | **931 / 931 green** |
| CI, default, commit `bcd123d` | 911 | **911 / 911 green** |

**AND THE DELIBERATE TRIPWIRE DID NOT FIRE.** The iteration-margin assertion
sits one iteration from the Windows measurement and was pushed expecting that a
hosted Linux runner might disagree. It did not: orders 4 to 14 take the same
counts on both, so the startup's convergence test is platform-stable at these
orders, which is now known rather than assumed.

Manifest verified at 252 files, static checks clean, 41 of 41 classes loaded,
no warning identifiers, tag audit clean.

---

## 5a.3ai L9.3's ITEMS 1 AND 2, AND THREE UNDOCUMENTED ERRORS THEY FOUND, D-215
## *(2026-09-17)*

*The two interface contracts that ask whether the help text and the code still
agree with each other. Both are swept mechanically over the shipped tree,
because the component text says so - "Parse the source; do not maintain a list
by hand" - and because a hand-maintained list of error identifiers is the thing
most likely to be out of date. Items 3 and 5 are a separate round.*

**D-215 THE HELP TEXT IS NOW CHECKED AGAINST THE CODE IN BOTH DIRECTIONS, AND
THE SWEEP FOUND THREE ERRORS A USER COULD HIT WITH NOTHING IN THE HELP TO
EXPLAIN THEM.**

*What was already covered, and what was not.* `gjToolboxBuild.scanHelpConformance`
runs inside the gate and fails on its `Missing` column - the REQUIRED sections.
It has always also reported a `Warnings` column - `ALGORITHM`, `EXAMPLE`,
`See also` - **which the gate did not fail on**, so those were reported and
tolerated. Measured before asserting: **every shipped file already has all
three**, so promoting them costs nothing today and stops the next file shipping
without them. That is the whole value; it locks in a state that was reached but
never defended.

*And nothing had ever looked INSIDE a section.* The scanner matches section
HEADERS. Item 1 also asks that the INPUTS and OUTPUTS entries list type and
dimension, and no instrument read an entry. There are **239 of them** across 51
function files.

**THE PARSE TOOK TWO ATTEMPTS AND THE FIRST WAS WRONG IN AN INSTRUCTIVE WAY.**
An entry is an identifier followed by **two or more** spaces; a single space
means prose continuing the entry above. A first pass that allowed one space
over-collected twelve continuation lines - `"THE PRE-TRAN..."`, `"transpose
is..."` - and would have reported them as untyped entries. **An instrument that
reports the wrong thing confidently is worse than none**, and the only reason
it was caught is that the measurement was run and read before the assertion was
written.

*The dimension is excused only where it is meaningless, and the list is short
and reasoned:* an object or `function_handle` has no `[n x m]`, `varargin` is
not one argument, and a name-value group is a set rather than an array.
Measured over the tree, exactly two entries hit those exemptions. **The
exemption is matched against the TYPE, which is the first token, not against
the whole line** - otherwise a description mentioning `gjToolbox.Options` would
exempt its own entry.

**ITEM 2, BOTH DIRECTIONS, AND WHAT IT FOUND.** 161 identifiers documented, 158
raised. Three classes already swept themselves - `tValidators`, `tVersionInfo`,
`tBudget` - covering three files out of 66.

*Raised but not documented where it is raised - three real gaps, now fixed:*

| file | identifier | what it is |
|---|---|---|
| `altMcpi` | `gjToolbox:altMcpi:noDense` | `eval` asked for a time when the run stored no segment expansions |
| `altMcpi` | `gjToolbox:altMcpi:outsideArc` | `eval` asked for a time outside the integrated arc |
| `Dynamics` | `gjToolbox:dynamics:noGradient` | partials wanted, no analytic gradient, fallback off |

All three are reachable by a user. All three now have entries in their own
`ERRORS` blocks.

*Documented but raised nowhere - five, of which none is a defect, and the
exemptions carry their reasons rather than "it failed":*

- **`gjToolbox:native:entry`, `:field`, `:shape`, `:usage`** are raised by the
  compiled kernel. That is a `.mexw64`, not a source file this sweep can read -
  the identifiers are real and the instrument simply cannot see them.
- **`gjToolbox:dynamics:spanUnavailable`** is documented by `DynamicsSource` as
  part of the contract a SUBCLASS must honour. No shipped subclass needs it;
  the base class names it so that someone writing one knows which identifier to
  use.

**AND THE EXEMPTIONS ARE THEMSELVES ASSERTED.** If the native identifiers
stopped being documented, or `spanUnavailable` were deleted, the exemption would
silently cover less while the test still passed. Both are checked to still
exist.

*Fault injection, four defects at once, one per instrument.* A documented
identifier renamed so the raise no longer matches; an identifier documented that
nothing raises; an INPUTS entry stripped of its dimension; a `See also` removed.
**Exactly four of ten tests failed, each naming its own file and identifier** -
`orderRange.m (See also)`, `referenceKepler: r0`, `altMcpi raises
gjToolbox:altMcpi:noDense and does not document it`, and the two orphans. All
four files restored byte-identical.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 915 | **915 / 915 green** |
| local Tier A, `Full` | 935 | **935 / 935 green** |
| CI, default, commit `1917be8` | 915 | **915 / 915 green** |

Manifest verified at 252 files, static checks clean, 41 of 41 classes loaded,
no warning identifiers, tag audit clean.

**WHAT L9.3 STILL OWES:** items 3 and 5. Item 3 is the shape harness - every
public entry point at m = 1 and at m = 13, checked against the dimension string
in its own OUTPUTS block; the batch shape is `nodes x (n*m)`, measured, so the
documented dimensions have to be read rather than assumed. Item 5 is one clause
of the force-model call contract, that no logged argument is NaN; the other four
clauses are already covered by `tStep`, `tStartup`, `tGjDynamics`, `tPlan` and
`tGjPropagate`.

---

## 5a.3aj L9.3 CLOSED - THE SHAPES AND THE ONE CLAUSE LEFT, D-216
## *(2026-09-17)*

*Items 3 and 5, the last two of component L9.3. With D-214 and D-215 the
component is complete: items 1, 2, 3, 5 and 8 to 11 are asserted in
`tests/tContracts.m`, and items 4, 6 and 7 are pointed at with a test that
fails if a pointer stops landing.*

**D-216 THE DOCUMENTED DIMENSIONS ARE NOW BOUND TO A RUN AND CHECKED, AND THE
FORCE MODEL IS NEVER HANDED A NUMBER THAT IS NOT ONE.**

*Item 3, and the hour it cost to read rather than assume.* `gjToolbox.Solution`
states its shapes in symbols - `T` and `Nodes` `[N x 1]`, `R`, `V`, `A`
`[N x n]`, `Y` and `Yv` `[n x m x N]` - and nothing had ever bound those
symbols to an actual run.

**THE FIRST ATTEMPT AT m = 13 WAS A MISREADING OF THE API, AND IT LOOKED
EXACTLY LIKE A DEFECT.** Passing a 3-by-13 `r0` gives `R` as `[N x 39]` and `Y`
as `[39 x 1 x N]`, which contradicts both documented shapes. It is not a
defect: **`propagate` documents `r0` as `[n x 1]` and coerces to columns**, so
that run has `n = 39` and `m = 1` and is behaving exactly as written. `m` is
the number of CARRIED COLUMNS - one nominal, six for the state transition
matrix, and one per active parameter - not a batch of initial states. Had this
been written up before the documentation was read, it would have been a
"finding" that was really a misuse, which is the same trap `tIrkGauss` caught
at D-207.

*Thirteen is awkward on purpose:* not one, not a power of two, and not equal to
`n`. A hard-coded 3, or a confusion between `n` and `m`, survives `m = 1` and
dies at thirteen. Reaching it needed six parameter columns carried at once, and
`bucketDynamicsSource` declared exactly three - `repelem(declared, 3)` - so it
**gained a `PerBucket` option defaulting to 3**. Every existing caller is
unchanged, and `eye(3, PerBucket)` is `eye(3)` at the default, so the shipped
behaviour is identical to the bit. Its `ParameterRule` string is now DERIVED
from `PerBucket` rather than the literal `"3 per bucket"`, which would have
become a statement the object contradicts (rule R3).

*And the assertion checks it cannot pass vacuously.* `N` must exceed one and
must differ from `n`, or `[N x 1]` and `[1 x N]`, or `[N x n]` and `[n x N]`,
would be indistinguishable and the check would pass on a transposed result.

*Item 5's remaining clause.* Four of its five were already covered - exact call
counts per phase in `tStep`, the span in `tStartup`, argument shapes in
`tGjDynamics`, nothing-before-a-planning-error in `tPlan` and `tGjPropagate`.
The fifth, **that no argument is ever NaN**, had nowhere to look:
`mockDynamicsLog` recorded `Times` and `Columns` and never whether what the
source was handed was a number. It now carries a `NonFinite` count.

**WHY THAT CLAUSE MATTERS MORE THAN IT LOOKS.** A force model is entitled to
assume its arguments are numbers. Hand it a NaN and it returns a NaN, the
corrector "converges" on NaNs, and the run finishes with a result of the right
SHAPE and no warning. That is the same failure shape as D-213's: an answer that
passes every structural check and is wrong. **The mock RECORDS rather than
throws**, because a fixture that throws turns a contract violation into a stack
trace from inside the fixture and reads like a broken test rather than a broken
caller.

*Fault injection, one per instrument.* One parameter column removed from the
bucketed source, and the finiteness check forced true. Exactly two of twelve
tests failed - `carried columns` reporting 12 against 13, and `135 of 135
evaluations were handed a NaN or an Inf` - and both files restored
byte-identical.

**AND THE INJECTION IMPROVED THE INSTRUMENT.** `verifySize` prints the whole
actual value on failure, so the shape mismatch dumped 2379 numbers per failing
case into the log. `tests/last_run.txt` is the artefact a review reads, and a
shape mismatch that buries the rest of the run under a matrix is a worse
diagnostic than one line naming two sizes. The assertions compare `size(...)`
instead. **That is only visible if the failure is actually looked at**, which is
what fault injection is for - a check that fires is not the same as a check
that is useful when it fires.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 917 | **917 / 917 green** |
| local Tier A, `Full` | 937 | **937 / 937 green** |
| CI, default, commit `7593640` | 917 | **917 / 917 green** |

**AND COMPONENT L9.3 IS CLOSED.** Items 1, 2, 3, 5 and 8 to 11 are asserted in
`tests/tContracts.m`; items 4, 6 and 7 are discharged elsewhere and pointed at,
with `tThePointersStillLand` failing if one stops landing. Three of the eleven
do not say what the component text asked for, and each says so in place with the
measurement that overruled it: item 9's twenty per cent (D-214), item 10's
divergence demonstration (D-214), and item 3's m, which is a column count and
not a batch (D-216).

**The shared fixtures changed and nothing else moved**: `bucketDynamicsSource`
gained `PerBucket`, `mockDynamicsLog` gained `NonFinite`, and the whole suite
ran unchanged at both tiers, which is the claim that matters when a fixture
every class reaches is edited.

---

## 5a.3ak L9.4, AND A BUDGET ITS OWN STEP SIZE CANNOT MEET, D-217
## *(2026-09-17)*

*Component L9.4, the precision suite, in `tests/tPrecision.m`. Four of its ten
items were already discharged - two of them in a STRONGER form than the text
asks for - and are pointed at rather than repeated, the L9.3 idiom.*

**D-217 THE PRECISION CLAIMS ARE ASSERTED WHERE THEY ARE CLAIMS ABOUT
ROUNDOFF, AND WHERE THE COMPONENT TEXT PUT ONE SOMEWHERE ELSE THE MEASUREMENT
SAYS SO IN PLACE.**

*Item 1, the epoch, and it is an IDENTITY.* The gap was the dense output: node
values were already compared at 2026-03-01, and `coreInterpolant` was compared
on a synthetic state, but nothing ran the dense output end to end through
`Solution.eval`, and nothing used the 7.5e8 s separation the item names.
Measured across **8.2e8 s of epoch separation**, the node values, the node
TIMES and 97 off-node evaluations are **bit identical** - not "agree to the
roundoff floor", identical - because the run keeps its own axis (D-159) and the
epoch never reaches the arithmetic. Asserted with `AbsTol 0`. v1.8 lost 375 m
here, and the comment says so, so that nobody removes it as redundant with the
node test.

*Item 3, canonical units, which nothing covered.* The same arc in SI and with
`DU = 6878 km` and `TU` chosen so `mu = 1`: **7.287e-16 relative, 3.3 eps**.
What it catches that an SI-only suite cannot is a constant with units baked
into it, and any absolute tolerance that should have been relative - in
canonical units the same state has magnitude 1 rather than 1e7.

**ITEM 5's BUDGET CANNOT BE MET AT THE STEP THE ITEM NAMES, AND THAT IS NOT A
DEFECT.** The text asks for relative energy drift below 1e-13 AND non-secular
over five days at h = 60 s, order 8. Measured at exactly that configuration:
**1.896e-13, with the fitted slope accounting for all of it.** Both halves
fail. Sweeping the step over the same arc says why:

| h | steps | max drift | slope × arc |
|---|---|---|---|
| 240 | 1800 | 5.068e-07 | 4.985e-07 |
| 120 | 3600 | 3.636e-10 | 3.634e-10 |
| 60 | 7200 | **1.896e-13** | 1.898e-13 |
| 30 | 14400 | **1.414e-15** | −2.713e-16 |

That is about `2^10` per halving - the method's TRUNCATION at order + 2 - until
h = 30, where it reaches the roundoff floor and the slope collapses. **At h = 60
the drift is truncation and is correctly secular.** The item's bound implicitly
claims roundoff dominates there, which is precisely the claim rule R6 says a
tolerance makes, and the measurement refutes it.

*So the claim is asserted where it is a claim about roundoff*, at h = 30, and
**the h^10 fall is asserted separately** so the h = 60 figure is pinned as
truncation rather than excused. The pair is stronger than the original: a
genuine conservation defect breaks the scaling, and a step-size regression
breaks the floor. The existing five-day tests stay as they are - order 12 at
1e-12 - and the slope is compared by SIZE rather than by a t-statistic, because
`tStep` already records, with measurement, that a circular case gives t = 18719
on a total drift of 1.5e-15.

*Item 6, and the first instrument was wrong.* Comparing the last interval with
the MEDIAN OF THE WHOLE ARC gave 5.2x and an apparent failure of the item's
budget of two. **The global error grows along the arc**, so the median of every
interval is not what the last one should be compared with; against its own three
neighbours the same run gives **1.143**. And the budget is the larger of two and
the interior's own spread, for a measured reason: at order 10, h = 30 the
interpolation error is near the roundoff floor and **the interior intervals
already scatter by a factor of 3 between neighbours**, so a boundary ratio of 2
is not an outlier and a flat 2 would be asserting noise.

*Item 8 at the driver level.* `tStep` reverses `coreStep`; nothing reversed
`gjToolbox.propagate`, which is what a user does and which exercises the plan,
the startup and the output policy as well as the kernel. Measured **9.066e-08 m
over a 120-step round trip, 1.32e-14 relative**, against a single-rounding floor
of 1.53e-09 m - about sixty roundings, which is what a trip of that length
costs. The return needs the step NEGATED, and the grid refuses the mismatch and
says so.

*Item 9, which nothing covered.* The suite's smallest step had been 0.01 s, its
largest integrated state six components, and every integrated state of orbital
magnitude. Now `h = 1e-6`, `n = 3000`, and states of 1e-3 and 1e11: **5.74e-16,
2.06e-16, 2.01e-16 and 2.82e-16**, every leg at eps level. The three legs are
sized separately on purpose - the small step costs step COUNT, the large state
costs a 3000-row history per step, and combining them would multiply two costs
to test nothing extra.

*What is pointed at, not repeated.* Item 2 (`tGrid`, already k = 1e7 at h = 5 s
against an exact rational oracle over six step sizes), item 4 (`tStep` at
N = 1e5, with `tCompensated` carrying the sqrt(N) law), item 7 and item 10's
flagging half. **Item 7 is discharged in a stronger form than the text asks
for** - `tInterpolant` compares the interpolant COEFFICIENTS over orders 2 to 14
- and it records in place why the finite-difference form must not be written.
**That was confirmed independently here before the note was read**: on a LEO arc
a central difference floors at about 2.5e-10 relative, two orders of magnitude
above the 1e-12 the item wants, so such a test would measure the differencing
rather than the interpolant. Two instruments, the same conclusion, arrived at
separately.

**ITEM 10's CONVERGENCE HALF IS NOT DELIVERED, AND THE MEASUREMENT IS RECORDED
RATHER THAN A TEST GUESSED AT.** Its flagging half is discharged twice over. The
remaining half - that full order is retained across a DECLARED breakpoint -
measured on `fixtures.discontinuous` at order 8, span [0 3600], jump 1e-3 m/s^2
at 1800 s, every step landing the breakpoint on a node:

| h | declared | undeclared |
|---|---|---|
| 60 | 63.64 | 110.6 |
| 40 | 40.34 | 70.15 |
| 30 | 28.76 | 50.03 |
| 20 | 17.22 | 29.97 |

Rates `1.12, 1.18, 1.27` DECLARED and `1.12, 1.18, 1.26` undeclared. **Declaring
the breakpoint changes the error by a factor of about 1.7 and does not restore
the order**, and a smooth arc at h = 60 has an error near 1e-2 m against the
63.6 m here. Either the restart is not doing what the component text assumes, or
this fixture's jump is outside what a restart can recover, or the comparison
needs a reference the method did not produce. **That is a diagnosis this round
did not do, so no assertion is written on it** - a test whose passing condition
is not understood is worse than an acknowledged gap. `tReseed` already asserts
that a restart recovers what interpolation does not, as a ratio.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 925 | **925 / 925 green** |
| local Tier A, `Full` | 945 | **945 / 945 green** |
| CI, default, commit `0a48451` | 925 | **925 / 925 green** |

Per-tag on the default tier: unit 260, property 252, contract 321, precision
**74**, regression 15, reference 3. Manifest verified at 253 files, static
checks clean, 42 of 42 classes loaded, no warning identifiers, tag audit clean.
The new class costs 6.8 s, four five-day arcs and an n = 3000 leg included.

**WHAT L9 STILL OWES:** L9.5, the performance suite with
`resources/perfBaseline.mat`; L9.6, regression and external validation, whose
oracle now exists in `fixtures.publishedGj8`; coverage at or above 90 per cent;
and the `Full` tier on CI. **And one item inside L9.4 is open rather than
done** - item 10's convergence half, with the measurement above and no
assertion written on it.

---

## 5a.3al ONE ACCELERATION SAMPLE, AND THE WHOLE ORDER, D-218
## *(2026-09-17)*

*L9.4 item 10's convergence half was left open by D-217 because the measurement
did not support the claim. Diagnosing why is what found this.*

**D-218 EACH SEGMENT NOW ASKS THE FORCE MODEL ON ITS OWN SIDE OF A DECLARED
BREAKPOINT, BECAUSE ONE SAMPLE ON THE WRONG SIDE COSTS THE ENTIRE ORDER.**

*The symptom.* With the breakpoint DECLARED - a 1e-3 m/s^2 step at t = 1800 s
in a circular LEO arc, order 8, the breakpoint on a node at every step tried -
the final position error was **69.4 m at h = 60 and fell as O(h)**, where the
method is order 10 in position. Declaring the breakpoint improved the error by
a factor of only 1.7 over not declaring it. A smooth arc at the same step sits
near 1e-2 m.

*The diagnosis, in the order the guide prescribes.* **Configuration first**: the
source did declare `Breakpoints = 1800`, `BreakpointKinds = "restart"`, and the
run did restart - `DiscontinuitiesFlagged` 0 against 1 undeclared, `LteMax`
0.024 against 1.71, and five times the wall clock. The machinery was working.
**Then the criterion**: the reference was an adaptive RKN at `RelTol` 1e-13, and
its spread from 1e-10 to 1e-13 is 0.0092 m, so a 69 m disagreement is not the
reference. **Only then the code.**

*What it was.* Hand-splitting the arc into two GJ runs reproduced the toolbox's
own numbers to the digit, so the restart was behaving exactly like a clean
split. **Giving each segment its own SMOOTH BRANCH instead - no jump for the
first, the jump everywhere for the second - gave 2.678e-05 m, flat in h.** So
the entire 69 m was a single acceleration sample.

**A BREAKPOINT SITS ON A NODE, AND THE MODEL IS ASKED FOR THE ACCELERATION AT
THAT NODE WITH NOTHING TO SAY WHICH SEGMENT IS ASKING.** It can only answer one
of the two one-sided limits, so one segment always gets the wrong branch: the
closing segment's last sample or the opening segment's first. Testing both
conventions confirmed it - `t >= at` and `t > at` give 69.36 and 67.72, the same
O(h) either way, because each contaminates the other end. **A model cannot fix
this by itself.**

*Why one sample is worth 69 m.* A wrong acceleration over one step is a VELOCITY
error proportional to h, and that velocity error then has the rest of the arc to
grow in. Here 1e-3 m/s^2 over one step at h = 60, carried for the remaining
1800 s, is tens of metres - and it scales as h^1, which is exactly the measured
rate.

*The fix, and it is not a tolerance.* The closing segment evaluates its final
node at `t - delta` and the opening segment its first node at `t + delta`, with
delta four ulp of t - about 9e-13 s at t = 1800. Enough to land on the right
branch of any comparison a model makes against the breakpoint time, and far
below any scale the smooth part of a force model can resolve. Only **declared
restarts** count: an `"interpolate"` breakpoint says the acceleration is
continuous, so both sides agree and there is nothing to choose. Measured after:
**2.678e-05 m, flat in h** - identical to the each-segment-own-branch figure,
and now limited by the reference rather than the method.

**THE FIRST IMPLEMENTATION WAS WRONG IN A WAY THE SUITE CAUGHT.** It wrapped
`BoundAccel` and cached the unwrapped handle to restore later. That cache went
stale the moment anything else rebound the dynamics - which `iSwitchWindows`
does whenever a parameter window opens - and the wrapper then reinstated the
PRE-SWITCH closure, so a newly opened bucket was never forced. Three tests
failed, two of them in `tVariational`, and they were right. **Holding the two
times as state and mapping t where the handle is CALLED cannot go stale, because
it never holds a handle**; that is what shipped.

*And one test was measuring the wrong thing before this.*
`tGjPropagate.tEachBoundaryIsReseededTheWayItsBreakpointSays` classified startup
evaluations with `mod(t, 60) ~= 0` - exact modular arithmetic on floating-point
times - and read the nudged samples as Runge-Kutta half-steps. A half-step sits
30 s from a node and a nudge sits 1e-12 s from one. It now classifies by
distance with a threshold of 1e-6 s: **six orders of magnitude above the nudge
and seven below a half-step, so it separates the two categories by a wider
margin than exact equality ever did.** That is a repaired classifier, not a
widened tolerance.

*What this changes for a user.* A model is now asked for t a few ulp off the
node at a declared breakpoint, so **a model must not assume its t is exactly a
node time** - which was already true of dense output and event location. Nothing
else in the suite depended on it.

*And L9.4 item 10 is now closed.* `tPrecision.tADeclaredBreakpointKeepsTheOrderAcrossIt`
asserts the declared error below 1e-3 m at h = 60 and h = 20 - forty times the
measurement and five orders below what a lost order costs - and that declaring
gains more than 1e4 over not declaring. With the fix reverted it fails on all
three assertions with the old numbers, 69.36 m, 22.94 m and a gain of 1.74.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 926 | **926 / 926 green** |
| local Tier A, `Full` | 946 | **946 / 946 green** |
| CI, default, commit `7051cc4` | 926 | **926 / 926 green** |

**AND COMPONENT L9.4 IS NOW CLOSED**, item 10 included. Manifest verified at 253
files, static checks clean, 42 of 42 classes loaded, no warning identifiers, tag
audit clean.

*What the whole L9.4 round cost, and what it bought.* Two decisions overruled
the component text with measurements in place - item 5's budget at a step where
truncation dominates, and item 9's instrument - and one of them, item 10, turned
out to be a real defect in shipped behaviour rather than a specification that
was too strict. **The component text was right and the toolbox was wrong**,
which is the outcome a specification is for.

---

## 5a.3am THE REGISTRY WAS BUILT FROM THE TREE, NOT THE RECORD, D-219
## *(2026-09-17)*

*A change to the gate, carrying nothing else.*

**D-219 "external" IS A REGISTERED TAG, BECAUSE §5a's TAG LIST HAS SAID SO ALL
ALONG AND THE REGISTRY DID NOT.**

*The gap, and it is the same shape as the one D-212 closed.* `iKnownTags` was
written from the tags the tests actually carried. §5a of this record lists the
tags the project HAS - "`unit`, `property`, `contract`, `precision`, `perf`,
`regression`, `external`" - and adds that `external` runs "only when the Koblick
files are on the path". **No test carries it yet**, so building the registry
from the tree omitted it, and the gate would have gone red the moment L9.6 added
the class this record has specified since that list was written.

That is not the registry misbehaving - it is D-212 working exactly as intended,
refusing a tag nobody registered. **The fix is that the registry is built from
the RECORD, which is the authority on what the project's tags are, rather than
from the tree, which is only the authority on which of them have been used
yet.**

*Not Full-only, and the reason is D-212's own read backwards.* `external` marks
a test needing a resource that may be absent, and such a test SKIPS with a
message when it is. **A skip is a reported outcome the runner already counts;
excluding the tag from the default tier would instead make the test INVISIBLE**,
which is the failure D-212 exists to prevent. What such a test needs is to be in
a tier and to say when it did nothing.

*No counts move.* Nothing carries the tag yet, so the tier gains a name and no
points: 926 and 946 before and after. The tripwire in
`tRunner.tDefaultRunsEveryDeterministicTag` names the new set, so the next change
to it stays deliberate.

---

*The verdicts.* Local Tier A **926 / 926** default and **946 / 946** Full, CI
**926 / 926** on commit `ffd8f9d` - the same counts as before the change, which
is the claim: a tier gained a name and no points.

*And the mirror earned its place in the loop again.* A section sign had gone
into a source comment and the structural lint requires ASCII. Caught locally,
before CI, which is the ordering that should hold.

---

## 5a.3an L9.6, AND THE CROSS-VALIDATION THAT HAD NEVER BEEN RUN, D-220
## *(2026-09-17)*

*Component L9.6, in `tests/tRegression.m` and `tests/tExternal.m`. The L6
acceptance gate has asked for the Koblick cross-validation since the level was
written, and section 5a's own open-items list records that it **has never been
run**. It has now been run, once, and this section is its verdict.*

**D-220 THE FROZEN ANSWERS ARE HELD BITWISE AND IN PLAIN SIGHT, AND THE
CROSS-VALIDATION IS DISCHARGED BY A MEASUREMENT RATHER THAN BY A SKIP.**

### The cross-validation, run once, 2026-09-17

*Provenance and its limits.* Darin Koblick's "Gauss-Jackson Eighth-Order ODE
Solver", MATLAB Central File Exchange #36542, BSD 2-clause, Copyright (c) 2012
Darin Koblick. On the owner's instruction the archive is **not redistributed**
(D-211), so it was extracted to a scratchpad OUTSIDE the tree, read before being
executed - no file I/O, no `system`, no `eval`, no network - run once, and
deleted. Nothing from it entered the repository. Koblick's code was run in its
native km units, as its own demo does, because feeding it metres would hand it
an `AbsTol` nine orders out of scale and measure that instead of the method.

**THE MOST VALUABLE RESULT WAS THE ONE NOBODY ASKED FOR.** Koblick ships
`keplerUniversal`, an independently written universal-variable solver, so the
run also checked `gjToolbox.referenceKepler` - **the oracle every precision,
reference and regression claim in this suite is measured against** - against
something outside this repository, for the first time ever:

| arc | difference | relative |
|---|---|---|
| 12 h | 1.25e-07 m | 1.82e-14 |
| 5 day | 2.705e-06 m | 3.94e-13 |

If that oracle had been wrong, every accuracy claim here would have been wrong
together and consistently, and nothing in the tree could have noticed.

*Position, both integrators against analytic truth, order 8 at h = 60 s:*

| arc | Koblick GJ8 | gjToolbox | ratio |
|---|---|---|---|
| 12 h | 4.357e-06 m | 5.403e-06 m | 1.24 |
| 5 day | 4.278e-04 m | 4.751e-04 m | 1.11 |

**Two independent implementations of the same method, in the same accuracy
class**, with Koblick marginally ahead. That is what a cross-validation passing
looks like; agreement to a factor of ten would have been the interesting result.

*Energy drift over the five-day arc, which is the "better energy behaviour"
clause the component text asks for:*

| | max relative drift |
|---|---|
| Koblick GJ8 | **2.072e-12** |
| gjToolbox | **1.896e-13** |

**About eleven times better.** One fixture at one step, so it is recorded as
measured rather than as a general claim; it is consistent with the compensated
summation this toolbox documents, but the cause was NOT isolated and is not
asserted.

**The L6 gate line and section 7's checklist box are therefore discharged**, and
by a measurement rather than by an argument.

### The frozen fixtures

*Bitwise, not banded, because that was measured.* The same one-day arc run twice
in one session and again after `clear classes` agrees to the bit - max `|dR|`
exactly 0. The component text allows 1e-9 m; that would be nine orders of margin
over a measurement that has none, and it would hide exactly the drift the class
exists to catch. Four fixtures: the one-day LEO arc, the five-day worst energy
drift, the one-orbit STM through its determinant, and a `stm+params` run.

*Held as literals in the file, not in a `.mat`.* `resources/` is still empty and
stays so. **A number a reviewer can see in the diff is a number a reviewer can
question; a binary fixture changes silently in a pull request**, and the whole
point of a frozen answer is that moving it should be hard to do without noticing.

*The `stm+params` fixture freezes a number only that path produces.* The column
and node counts catch a change to WHICH parameters are carried and when; they do
not catch a change to the arithmetic inside the carried columns, and that is the
silent break the component text warns about. The norm of the parameter block at
the last node - `709306.76791924704` - is frozen for that reason. Nothing in the
orbit a user reads depends on it, which is precisely why it needs a test.

*And the procedure is now enforced rather than merely written.* The handover has
said since L0 that a frozen fixture moves only with a CHANGELOG entry, and
**nothing in the code had ever mentioned `CHANGELOG.md`**. Every diagnostic in
`tRegression` now prints the procedure, and one test asserts that the file those
diagnostics name still exists - an instruction pointing at a missing file is
worst read at the moment someone is following it.

### A correction to D-219, found by building on it

D-219 argued that `external` belongs in the default tier because "a skip is a
reported outcome the runner already counts". **It counts it as INCOMPLETE, and
the gate's green requires zero incomplete** - so the first version of
`tExternal`, which used `assumeFail` when the archive was absent, would have
turned every run on every machine red. The reasoning was right about visibility
and wrong about the consequence.

**Nothing in `tExternal` skips now.** A test that cannot run its comparison
asserts the thing that can actually rot in its absence: that the record still
carries the one-time figures, matched on the NUMBERS rather than on a section
heading, because a heading can be renamed while the measurement survives. Both
halves are falsifiable, neither is silent, and the gate stays a gate. **A number
measured once and written down is exactly the kind of claim that rots**, and on
a machine that cannot recompute it the record IS the artefact under test.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 935 | **935 / 935 green** |
| local Tier A, `Full` | 955 | **955 / 955 green** |
| CI, default, commit `06e9b86` | 935 | **935 / 935 green** |

Per-tag: unit 260, property 252, contract 321, precision 75, regression **20**,
reference 3, **external 4 - judged, on CI as well as here**. 44 of 44 classes
loaded, manifest verified, static clean, no warning identifiers.

**AND COMPONENT L9.6 IS CLOSED**, which closes every component of L9 except L9.5.
What L9 still owes is the performance suite with `resources/perfBaseline.mat`,
coverage at or above 90 per cent, and the `Full` tier on CI - the three items of
the L9 acceptance gate that are not test classes.

---

## 5a.3ao A QUERY GOT DEARER THE LONGER THE ARC, D-221
## *(2026-09-17)*

*Found while measuring L9.5 item 5, which asks for 2e5 dense-output queries
under 50 ms. They took 686 ms. The budget is a separate question - this section
is about why the number depended on something it should not have.*

**D-221 DENSE OUTPUT GROUPS ITS QUERIES BY SORTING ONCE INSTEAD OF SCANNING
THEM ONCE PER GROUP, WHICH IS THE SAME ARITHMETIC AND A DIFFERENT COST.**

*The symptom, and it is the shape that gives it away.* Holding the QUERY COUNT
fixed at 5e4 and varying only the length of the arc:

| nodes | time | per query |
|---|---|---|
| 61 | 44.3 ms | 0.89 us |
| 241 | 73.9 ms | 1.48 us |
| 721 | 166.9 ms | 3.34 us |
| 1441 | 267.9 ms | 5.36 us |

**Each query is independent of every other and of the arc's length**, so a query
asked of a one-day solution cannot legitimately cost six times a query asked of
a one-hour one. Fitted, the cost was about `34 ms + 0.162 ms x nodes` for a
fixed 5e4 queries.

*What it was.* `Solution.interpolateRows` groups the queries by their bracketing
node and does ONE matrix multiply per group - which is right, and its comment
says so. The grouping was found with `pick = base == g` INSIDE the loop, so
every distinct base node read all K queries: **O(groups x K)**. At 2e5 queries
over 1441 nodes that is 2.9e8 element comparisons before any interpolation
happens.

*The fix is bookkeeping, not arithmetic.* Sort the base nodes once, walk the
contiguous runs, and index by position. MATLAB's sort is stable, so queries
inside a group keep the order they were given, each still gets its own sigma and
its own output row, and the stencils and `coreInterpolant` calls are untouched.
**Measured 686 ms to 270 ms at 2e5 queries, and the node dependence falls from
5.36 to 2.34 us per query.**

**PROVEN IDENTICAL, NOT MERELY CLOSE.** D-190 requires `eval` and the
`OutputTimes` path to agree to the bit, and both go through this function. The
old and new groupings were run over 5003 queries - shuffled, with duplicates,
and including node-exact times - and `isequal` holds for r, v and a with a
maximum difference of exactly 0.

**AND THE BUDGET IS STILL NOT MET, WHICH IS SAID HERE RATHER THAN LEFT TO BE
DISCOVERED.** 270 ms against 50 ms. What remains is genuinely per-group: 1441
distinct base nodes means 1441 struct builds and 1441 `coreInterpolant` calls,
about 53 us each, and no amount of indexing removes them. Reaching 50 ms would
need the interpolation itself batched across groups - a different and much
larger change, since each group has a different stencil. **So item 5's budget
remains unmet and is now unmet for one reason instead of two**, with the
remaining reason named and measured.

*Why this was worth doing anyway, separately from the budget.* The cost that was
removed scaled with the arc, and long arcs are what this toolbox is for: a
thirty-day precise-orbit run queried at every second is the case the function's
own comment cites. The improvement is largest exactly where it matters and
invisible on the short arcs a test suite mostly uses - which is why nothing had
noticed.

---

*The verdicts.* Local Tier A **935 / 935** default and **955 / 955** Full, CI
**935 / 935** on commit `e18ca14` - the same counts as before, which is what a
change proven bitwise should produce. Zero new analyzer findings.

---

## 5a.3ap L9.5, AND A BASELINE THAT CANNOT DO WHAT IT WAS ASKED TO, D-222
## *(2026-09-17)*

*Component L9.5, in `tests/tPerformance.m` and `resources/perfBaseline.json`.
Its GATING RULE is followed literally - gate on force evaluations, report
wall-clock - and the one place the component's own remedy does not hold is
recorded rather than worked around.*

**D-222 EVERY ASSERTION IS ON A COUNT AND EVERY TIME IS PRINTED, BECAUSE THE
TIMES ON THIS MACHINE SPREAD BY A FACTOR OF FIFTEEN.**

*The measurement that settled it.* The component suggests gating wall-clock
"against a stored baseline with a 3x margin, so CI does not fail on a busy
machine". Taken seven times in ONE session, the interpreter overhead for the
same zero-cost run spread from **12.43 to 192.41 microseconds per step**. A 3x
margin is five times too narrow for that, and a later run in the same session
came in at 13.60 against a recorded median of 51.21. **A gate that fires on
which other process woke up is not a gate**, so nothing here gates on a time.

*What IS gated, and all of it is exact.*

**The startup law, which was the one count of item 1 with no exact assertion**
- PECE, PECEC and the reseed already have theirs elsewhere, and the startup was
only ever bounded by "> 60" and a ratio. Measured over orders 4 to 14 at two
step sizes:

> **startup evaluations = (5M - 4) + iterations x M**

The constant is the Runge-Kutta seed; the rest is one evaluation per stencil
node per iteration. It also explains the zero-cost case, `6M - 4`, which is the
same law at one iteration. The startup is the only phase whose cost depends on
something the caller cannot see, so a change that added a sweep over the stencil
would raise it by M per iteration while every bound-style test kept passing.

**O(N) as an identity.** Exactly **2.000** evaluations per extra step at
N = 100, 200, 400 and 800, asserted as an identity rather than a fitted slope -
a change adding one evaluation every hundred steps fails at once instead of
hiding inside a tolerance on a regression line.

**The memory estimate's arithmetic**, three arrays per stored node: 37 324 872
bytes for `"all"` on the 30-day 5 s arc against 72 for `"final"`.

*And two things the estimate does not say, both now measured.* D-178 already
records that `MemoryEstimate` is printed as a peak while counting only the
stored history and the stencil. **A second gap is measured here**: the same
30-day arc leaves **71.2 MB resident against a 35.6 MB estimate**, because the
estimate counts R, V and A and not T, Nodes, Y or Yv. So the figure understates
a user's workspace by about a factor of two, quite apart from the peak question.
Recorded, not asserted; both belong to D-178's open debt.

*Item 5's budget is not met and the class says so in place.* 2e5 dense queries
take 270 ms against the component's 50 ms, for the single remaining reason D-221
names. What the class DOES assert about dense output is deterministic and is the
claim a user actually relies on: **evaluating it costs no force evaluations at
all**.

**AND THE BASELINE COULD NOT BE WHAT THIS ROUND FIRST MADE IT.** It was written
as `resources/perfBaseline.m`, on the reasoning that put `tRegression`'s frozen
answers in plain text. **MATLAB refuses to add a folder named `resources` to the
path** - the name is reserved for packaging - so the file was unreachable and
`perfBaseline` silently resolved to an unrelated built-in, which is how it was
noticed. **That is why the component asked for a `.mat`: a data file is read by
path and needs no path entry.** The reasoning for plain text still held, so the
baseline is `resources/perfBaseline.json` - in the location the component names,
read by path as a data file, and still a number a reviewer can see in a diff.

*Items 6 and 7 are not delivered, and the reasons are not effort.* Item 6 asks
for batch parallel efficiency at 1, 2, 4 and 8 workers and an assertion of "> 3x
at 4 workers". **No pool exists on CI and `tBatch`'s own policy forbids starting
one** - its header says "THE POOL IS NOT ASSUMED EITHER WAY" and its perf test
already states the clause "neither CI nor a pool-less machine can supply". Item
7's measured PEAK needs sampling inside the run rather than after it, and the
estimate it would be compared against is the one D-178 records as not being a
peak. **Both are recorded as owed rather than approximated**, which is the same
choice D-217 made for item 10 before that turned out to be a real defect.

---

*The verdicts, both tiers, counts predicted in writing first.*

| tier | predicted | measured |
|---|---|---|
| local Tier A, default | 935 | **935 / 935 green** |
| local Tier A, `Full` | 961 | **961 / 961 green** |
| CI, default, commit `abda3a9` | 935 | **935 / 935 green** |

The default tier is unchanged because `perf` is Full-only; the six new points
raise that tag from 20 to 26. 45 of 45 classes loaded.

**EVERY L9 COMPONENT IS NOW BUILT**: L9.1 fixtures, L9.2 coefficients, L9.3
contracts, L9.4 precision, L9.5 performance, L9.6 regression and external. What
the LEVEL still owes is its acceptance gate, which is not a component: coverage
at or above 90 per cent of statements and 100 per cent of public functions, and
the `Full` tier on CI. Two items inside the components are owed rather than
done, both recorded with measurements: L9.5's items 6 and 7.

---

## 5a.3aq THE L9 ACCEPTANCE GATE, MEASURED, D-223
## *(2026-09-17)*

*The gate says: "Report the MEASURED numbers, not a claim that it passed." So
these are the numbers, and `tests/coverageReport.m` is how they were taken, so
the next person can take them again rather than trust this paragraph.*

**D-223 THE L9 GATE IS MET ON COVERAGE AND ON BOTH OF ITS ASSERTION CLAUSES;
WHAT IT STILL OWES IS THE `Full` TIER ON CI AND THE NAMES OF FOURTEEN
FUNCTIONS.**

### Coverage, over `toolbox/+gjToolbox` with subfolders

| quantity | measured | the gate asks |
|---|---|---|
| statements | **5698 / 6028 = 94.53 %** | >= 90 % |
| functions | 472 / 486 = 97.12 % | - |
| files no test ever enters | **0** of 66 | - |

**EVERY SHIPPED FILE IS ENTERED BY THE SUITE.** That is the strongest thing the
instrument can say about "100 % of public functions" without naming individual
methods: there is no file the tests never reach. The 14 functions never entered
sit inside six files that ARE entered -

| file | entered |
|---|---|
| `Dynamics` | 27 of 28 |
| `DynamicsSource` | 8 of 10 |
| `Rat` | 25 of 31 |
| `Solution` | 22 of 24 |
| `VariationalSource` | 7 of 9 |
| `coeffGenerate` | 26 of 27 |

- so they are local helpers, unexercised operator overloads and abstract-base
stubs rather than unreached entry points. `Rat`'s six are the largest group and
that is what a value class with a full set of arithmetic overloads looks like.
**Naming all fourteen and ruling on each is owed**; asserting "100 % of public
functions" before that would be a claim about a set nobody has enumerated.

### The other two clauses

*"Every documented error identifier fires."* Discharged by D-215, which sweeps
the tree in BOTH directions: every `gjToolbox:*` identifier raised in a file is
documented in that file's ERRORS block, and every documented identifier is
raised somewhere. It found three that were not - `altMcpi:noDense`,
`altMcpi:outsideArc` and `dynamics:noGradient` - and they are documented now.

*"The contraction bound and its h^2 scaling are asserted."* Discharged by
D-214. The bound is asserted over orders 4 to 12 on the LEO fixture, and the
scaling is asserted over the orders where it can be measured, with the reason
the others cannot recorded in place.

### A finding about the instrument, not the toolbox

**Three tests do not pass under a bare `TestRunner` and do pass through
`run_gjToolbox`**: `tGjDynamics.tFallbackWarnsExactlyOnce`,
`tInterpolant.tExtrapolationWarnsThenRefuses` and
`tInvariants.tOmittingMuWarnsRatherThanAssumingSilently`. All three assert that
a WARNING is raised, and MATLAB does not re-raise a warning already issued in
the session; the runner manages that state and a bare harness does not.

So **961 through the gate and 958 under coverage is not a regression**, and
`coverageReport` prints the three by name rather than leaving a reader to
reconcile two totals. This is the third time in this stage that two instruments
with similar names have been found to inspect different things - after the two
manifest checks (5a.3ae) and the two tag lists (D-212) - and the lesson each
time has been the same one: name which instrument established a claim.

### What the level still owes

**The `Full` tier on CI.** Today CI runs the default tier, so the 26 `perf`
points are never executed by anything except a local `Full` run. That is a
change to the workflow and gets its own round.

---

*The verdicts.* Local Tier A **935 / 935** default and **961 / 961** Full, CI
**935 / 935** on commit `e0d412c`. Counts unchanged, because `coverageReport.m`
does not match the `t*.m` discovery glob and contributes no test points.

**WHERE L9 STANDS.** All six components are built and their gate is measured.
Three things are owed and each is recorded with a measurement rather than an
intention: the `Full` tier on CI (a workflow change), the names of the fourteen
un-entered functions, and L9.5's items 6 and 7.

---

## 5a.3ar THE `Full` TIER ON CI WAS NOT A THING TO BUILD, D-224
## *(2026-09-17)*

*A change to the workflow, carrying nothing else: one stale comment corrected,
and the verdict of a dispatch.*

**D-224 THE `Full` TIER RUNS ON CI, GREEN AT 961 OF 961 INCLUDING EVERY `perf`
POINT, AND WHAT WAS OWED WAS A DISPATCH RATHER THAN AN IMPLEMENTATION.**

*The mistake this round nearly made.* "The `Full` tier on CI" has sat on the
owed list for several rounds and was about to be built as a second CI job.
**It has existed all along**: `workflow_dispatch` carries a `full` boolean that
feeds `run_gjToolbox("Strict", true, "Label", "CI", "Full", full)`, and section
5a.3ad records it being dispatched once already, green at 869 points. It is
deliberately NOT part of the `pull_request` run, and the workflow says why in
its own header - `perf` is the only machine-dependent tag, and a hosted runner
is a different machine every run.

**So the item was never "make CI able to run Full". It was "run it".** The last
dispatch was at 869 test points and the suite is now 961. Reading the workflow
before changing it is the only reason a job that already existed was not added
a second time - the same trap `tIrkGauss` caught at D-207 and the shape check
caught at D-216.

*The verdict, dispatched on `main` on 2026-09-17, run 35231646573:*

> `invoked : CI`
> `tags : unit property contract precision regression reference external perf`
> `result : 961 / 961 passed, 0 failed, 0 incomplete`
> `gate : GREEN`, `LOADED (45 of 45)`, `WARNINGS : none`

**AND THE PERF TESTS SURVIVED A HOSTED RUNNER**, the pre-existing wall-clock
ones included - `tCoeffTables`'s cache ratio, `tBatch`'s batch-against-serial,
`tStormerCowell`'s no-slower-than, `tBudget`'s per-call cost. That is worth
recording precisely because D-222 argued that absolute timing gates are unsound
on a busy machine: **those assertions pass because they are RATIOS measured
inside one run, which is the form the guide prescribes.** It is evidence for the
ratio discipline and it licenses nothing about absolute budgets - the one
absolute figure in the suite, `tBudget`'s "1e7 calls under a second", is
reported as 1.09 s against its own specification even on the fast machine.

*And the workflow's own description of itself was stale.* Its header said "The
default tag set - unit, property, contract - is what blocks". That set has been
seven tags since D-212 and D-219. The comment now describes the registry rather
than duplicating it, and says outright that if the two disagree the registry is
right - which is the only way a comment about a list can stay true.

---

*The verdicts.* Local Tier A default **935 / 935** green and CI green on commit
`6596af7`; the `Full` tier's verdict is the dispatch above, 961 of 961.

**LEVEL L9 IS COMPLETE.** All six components are built, its acceptance gate is
measured, and the `Full` tier has run on CI. Two things inside L9.5 are recorded
as owed rather than done - items 6 and 7, each with the measurement that says why
- and one clause of the gate is owed in the same way: the names of the fourteen
functions the suite never enters.

---

## 5a.3as L10.1 BEGINS, AND AN INSTRUMENT THAT TOOK THREE TRIES, D-225
## *(2026-09-17)*

*The first round of L10.1. `Contents.m` is delivered with the test that keeps
it true; the units clause is measured and NOT shipped as a checker, for a
reason worth recording.*

**D-225 THE NAMESPACE INDEX IS CHECKED AGAINST THE NAMESPACE, AND THE UNITS
AUDIT IS NOT AUTOMATED UNTIL AN INSTRUMENT EXISTS THAT IS RIGHT.**

*`Contents.m`, and where it goes.* The component's prose says "at the TOOLBOX
ROOT (not in a subfolder - v1.8 put it in code/, where `help
GaussJacksonToolbox` could not find it)" and its file manifest says
`toolbox/+gjToolbox/Contents.m`. **They disagree in words and agree in intent**:
for a NAMESPACE, `help gjToolbox` reads `+gjToolbox/Contents.m`, so the manifest
location is the one that makes the prose's requirement true. `tContents` asserts
that `help gjToolbox` actually prints it rather than assuming the location works.

*Why an index needs a test.* It is the only file in the toolbox whose entire
content is a claim about OTHER files, and **nothing fails when it stops being
true**: a function added without a line is invisible to `help`, a rename leaves
a line pointing at nothing, and a summary edited in the source leaves the index
describing the old behaviour. All three are silent. The test compares the index
with the folder listing and each entry with the file's own H1.

**THE SUMMARY IS ASSERTED AS A PREFIX OF THE H1, NOT AS EQUAL TO IT.** A
Contents line must fit one line and some H1 lines do not, so the generator
truncates at a word boundary. Equality would force every H1 short; a prefix lets
the index be shortened and still forbids it being invented - which is the
property that matters. Fault injection: rewriting one summary fires the check
and prints both strings.

**AND THE UNITS CLAUSE IS MEASURED BUT NOT ENFORCED, AFTER THREE INSTRUMENTS.**
L10.1 requires every INPUTS/OUTPUTS entry to state type, dimension, description
AND UNIT. Three attempts at an automated check:

1. A unit-token list: reported **170 of 228 entries (75 %) missing a unit** -
   almost all false, because `tspan ... Offsets in seconds` names its unit as a
   WORD, `stages ... Stage count` is dimensionless, and an `Options` argument has
   no unit at all.
2. With object types and count-like entries excluded: **93 of 93**, which is
   absurd on its face and was - `Initial position, m.` was being reported as
   missing a unit.
3. The bug found: **an unescaped `(` inside the character class `[\s,;(]`**, which
   silently broke the group it was in. Corrected: **27 of 92 (29 %)**.

Reading those 27, most are still legitimate - indices, counts, `rad/s` spelled
with a solidus the pattern did not accept, "offsets in STEPS". **The genuine gap
is a handful**, `coreStartup`'s `R0` and `modelEncke`'s `mu` among them.

So the tree is largely conformant and **the requirement is owed as a
hand-classified audit rather than a regular expression**. Shipping instrument
three would have been shipping a check whose output a reader has to second-guess,
which is the failure D-216 named when `verifySize` buried a diagnostic and
D-215 named when a one-space rule over-collected twelve prose lines. **An
instrument that reports the wrong thing confidently is worse than none**, and
this one took three tries to stop doing that.

---

*The verdicts.* Local Tier A **938 / 938** default and **964 / 964** Full, CI
**938 / 938** on commit `c6c9e30`. 46 of 46 classes loaded; the reference pages
are 70 now that the index has one.

*What L10.1 still owes:* `info.xml`'s version read at build time (the file
exists), `helptoc.xml` as a deliverable in its own right rather than the
generated one under `doc/html`, and the hand-classified units audit above. The
other four components of L10 - the example live scripts, the J2 reference arc,
the theory restructure and packaging - have not been started.

---

## 5a.3at THE CAPSTONE, AND IT CATCHES D-218, D-226
## *(2026-09-17)*

*Component L10.3's test half, `tests/tJ2ReferenceArc.m`. The live script it is
paired with, `examples/J2ReferenceArc.mlx`, is a following round; this file is
the half that can FAIL.*

**D-226 THE TOOLBOX IS POD-CAPABLE ON `referenceJ2` ALONE, AND THE SIX STEPS
THAT SHOW IT ARE ASSERTED RATHER THAN NARRATED.**

*Why this file matters more than its size suggests.* If it passes, the
integrator is complete and correct on its own terms, and a later failure in a
real application is a FORCE-MODEL problem rather than an integrator problem.
**Preserving that separation of blame is one of the main reasons the toolboxes
are split**, and nothing else in the suite makes the whole claim end to end.

*The six steps, measured on the component's own scenario - a = 6878 km,
e = 0.001, i = 89 deg, one day, h = 5 s, order 8.*

| step | measured |
|---|---|
| 1 time tags | node times **exactly** right at k = 1, 1000, 8640, 17280 - `AbsTol 0` |
| 2 plan | 17281 nodes, **34638 predicted against 34611 spent** - a ceiling, above the outcome and within 0.1 % of it |
| 3 transition matrix | `det = 1.000000000000`; against central differences **9.78e-09** at a column's own optimum |
| 4 dense output | at the nodes it IS the stored state, difference **0** in r and v; off-grid range rate to 1.29e-07 |
| 5 Gauss-Newton | injected `[50 -30 20 m, 0.05 -0.02 0.03 m/s]` recovered as `[49.87 -30.03 19.99, 0.04973 -0.01995 0.03015]`, state error **449x smaller**, residual RMS 7334 m to 8.96 m |
| 6 impulse | declared **6.18e-06, 6.36e-06, 5.61e-06** (flat); undeclared **1.952, 0.975, 0.487** (rate 1.00) |

**STEP 3 IS PROBE-LIMITED AND THE COMMENT SAYS SO.** Sweeping the position
perturbation on one column gives 3.98e-05 at 0.01 m, 2.63e-07 at 1 m, 9.78e-09
at 10 m and 3.14e-08 at 100 m - the classic finite-difference V. **At its own
optimum each column reaches the eight digits the component asks for**; with ONE
shared step the worst sits near 1e-7, because the optimum is not the same for
all six. This is the fourth time this stage a requirement has turned out to be
stated against an instrument's precision rather than the toolbox's, after L9.4's
items 6 and 7 and L10.1's units clause.

**AND STEP 5 TAUGHT SOMETHING THE COMPONENT DID NOT SAY.** Its observation
epochs must be ON nodes, while step 4's are deliberately off them - because the
dense output interpolates the TRAJECTORY between nodes while the transition
matrix is stored only AT them, and asking for `stm` between two nodes is refused
with a message that says exactly that. A capstone should show both halves, and
the refusal is how the distinction was found.

**THE CAPSTONE CATCHES D-218.** Reverting the breakpoint side binding - one
acceleration sample taken on the wrong side of a declared discontinuity - makes
step 6's declared case degrade from 5.61e-06 m to **0.2795 m** at h = 5, and the
declared-to-undeclared gain collapse from about 87000 to **1.74**. So this file
is a live regression guard for the subtlest fix in the toolbox, and it is the
scenario that would have found it.

*One thing the test found in its own data.* The first version's off-grid epochs
stepped by 997.3 s from 2.5 s - not a multiple of the 5 s step, and therefore
apparently safe. One element landed exactly on a node anyway, and **the guard
asserting the epochs are off-grid caught it**. They are now built as half a step
past a node, which cannot do that for any element. A test's own data deserves
the same suspicion as its subject.

---

*The verdicts.* Local Tier A **944 / 944** default and **970 / 970** Full, CI
**944 / 944** on commit `867b48a`. 47 of 47 classes loaded; the capstone costs
8 s.

*What L10.3 still owes:* `examples/J2ReferenceArc.mlx`, the live script this
test is paired with. The measurements above are what it has to narrate, so it
has no numbers left to discover.

---

## 5a.3au THE MIRROR WAS RED ON WINDOWS AND NOBODY KNEW, D-227
## *(2026-09-17)*

*The mirror is the instrument every round is required to run before pushing. It
has been failing on the authoring machine and passing on CI, for two unrelated
reasons, neither of which is about the arithmetic it exists to check. Both were
found by reading its verdict line instead of the tail of its output.*

**D-227 THE MIRROR DECLARES ITS ENCODING, AND THE KEPLER ROUND TRIP'S TOLERANCE
IS SCALED BY THE CONDITIONING IT IS BOUNDING.**

### How it hid

`python -m unittest test_l0_mirror` ends with `FAILED (failures=1, errors=1)`.
The generators it invokes print their own `OK` lines *after* that verdict, so
`| tail -5` shows four cheerful `OK`s and no verdict at all. **That is how this
was nearly missed a second time** - the same shape as the PR #60 miss, where
the mirror was not run, and the same shape as the `verifySize` and units-checker
episodes: *read what the instrument actually reports, not what is nearby.*

### Defect one: the locale decides whether the tests pass

`test_handover_records_this_revision` calls `read_text()` with no encoding.
Python uses the platform default - UTF-8 on the Linux runner, **cp1252 on
Windows** - and the handover contains 32 non-ASCII characters, because it is a
document about Φ(t₂,t₁), ∂r/∂r₀, √, ≈, θ, π and ω. Byte 27351 is the second
byte of a ρ, and cp1252 has nothing there:

```
UnicodeDecodeError: 'charmap' codec can't decode byte 0x81 in position 27351
```

The file is valid UTF-8 and always was. **The test reads it wrongly**, and the
test is the thing that changes. Four calls in the mirror were bare; fourteen
already passed `encoding="utf-8"`, so this is an inconsistency rather than a
policy, and the majority was already right.

**THIS IS THE CRLF RULING AGAIN, ONE LAYER UP.** `.gitattributes` already
carries the reasoning for line endings: *a repository setting travels with every
clone and every new runner; machine configuration does not.* Character encoding
is the same property and had no such ruling. It has one now: **every read of a
repository file declares `encoding="utf-8"`.** A default that differs per
machine cannot be part of a contract.

### Defect two: one tolerance for four differently-conditioned problems

`test_round_trip` propagates `dt` then `-dt` and asserts the start returns to
1e-11 relative, over four conics and five spans. Measured on this tree:

| case | worst error | cosh H at the worst span |
|---|---|---|
| circular | 8.5e-14 | 1 |
| `e = 0.1` | 4.8e-13 | 1 |
| `e = 0.9` | 1.4e-13 | 1 |
| **hyperbolic `e = 1.5`** | **3.1e-11** | **116** |

Three cases clear the bound with twenty times to spare. The fourth exceeds it by
3.1x - **on MSVCRT; on glibc it lands just under, which is why CI is green.** A
bound a case straddles by a factor of three is not measuring the code, it is
measuring the platform's `cosh`.

**WHICH TERM DOMINATES.** The state is reached through the f and g series,
which reach it through the Stumpff functions. Their hyperbolic branch is
`(cosh(√-z) - 1)/(-z)`, so roundoff in χ arrives at the position amplified by
**cosh H**, `H = √(-α)·|χ|`. For every closed orbit `H` is an argument to a
bounded trigonometric function and the amplification is 1; for `e = 1.5` at five
days `H = 5.45` and `cosh H = 116`. The error grows with the span exactly where
that factor does - 1.4e-16, 1.4e-16, 1.9e-15, 3.6e-13, 3.1e-11 - and nowhere
else.

So the bound is written as **the closed-orbit floor times the case's own
amplification**, rather than as one number that is slack for three cases and
platform-dependent for the fourth. The floor stays 1e-11, measured; the
hyperbolic case is then allowed 1.2e-9 and uses 3.1e-11, a margin of 37.

**THE TOLERANCE WAS NOT WIDENED TO PASS.** Widening to pass is a finding, and
this is the opposite: the elliptic cases got *no* new room, and the hyperbolic
case got room that is derived from the term that dominates its error rather than
from the number that happened to fail. `cosh H` is computed from the solver's
own returned χ, so the claim is re-measured on every run instead of asserted.

### A third thing, found by fault-injecting the first

Both fixes were injected against, and the round trip caught a solver perturbed
by 1e-9 relative at once. **The revision check did not fire.** Mangling
`*Revision P, 2026-08-24` left it green, because §12 carries **two identical
revision lines** and the regex found the survivor. Corrupting both fires it.

That duplicated line has been on the cleanup list as cosmetic. It is not
cosmetic: **it is a redundant copy of the fact a check reads, and it degrades
that check to the point where half the defect it exists to catch is invisible.**
Rule R1 says one authority per fact, and this is what the rule is for. The
removal stays on the record-cleanup list, but it is no longer filed as tidying.

### And a fourth: the MATLAB session was lying about a perf number too

The `Full` tier came back **969 / 970**, failing
`tBudget/tPerCallCostIsBoundedAndReported`: `Budget.count` measured **9.86
µs/call against a 1.5 µs bound**, having measured 0.108 µs in the previous run
of the same commit. This round's diff contains **no MATLAB code at all**, so it
could not be the cause, and two wrong guesses were made before the right one -
that chaining both tiers in one session did it (it did not; standalone `Full`
gave 9.909), and that the pool or `tBatch` did it (it did not; 0.100 µs after
both).

What found it was **comparing every measured number in the two logs instead of
the failing one**. The long, allocating measurements were untouched -
`Rat.mtimes` 15.56 → 15.34 µs, `coeffTables` 1.557 → 1.517 ms, `invariants` over
1e6 nodes 0.036 → 0.034 s - while the tight per-call loops moved together:
`Budget.count` 0.108 → 9.86 µs and `interpreter overhead n = 3` 20.4 → 65.2
µs/step. **A cluster of unrelated measurements sharing one symptom is session
state**, and that is what it was: `clear classes` and the same tier returns
**970 / 970 green, `Budget.count` 0.103 µs, overhead 19.5 µs/step**, in 79.51 s.

The MCP session had been open for hours and held 2.6 GB. So:

**A PERF VERDICT IS ONLY VALID FROM A SESSION THAT HAS NOT BEEN USED
INTERACTIVELY.** Clear the class caches before the `Full` tier, or read its perf
rows as unmeasured. CI is unaffected - a runner is fresh by construction - which
is exactly why this has never appeared there and why it is the local tier that
has to carry the rule.

It also puts a second entry on the perf-honesty debt beside D-178: this bound is
**absolute** (1.5 µs), and its own comment explains that the specification's 100
ns figure was not gated *because absolute wall-clock varies with the machine*.
The replacement varies too - it just took a degraded session rather than a
different machine to show it. The fix is the one this discipline already knows:
**a ratio against a reference loop timed in the same repeat.** Not this round.

### What this says about the workflow

The mirror is run every round by rule, and its verdict was being read from the
wrong line. **Neither defect is in the toolbox**, and neither would ever have
been caught by CI, because CI is the platform on which both are invisible. A
second platform is not redundancy here; it is the only reason these were seen at
all.

---

*The verdicts.* **The mirror is green on Windows for the first time**: 168 tests,
`OK (skipped=12)`, the twelve being the native-prototype tests that need a C
compiler on PATH. Static gate clean - manifest, its self-test, `doc_sync`, its
self-test, `sync_header --check`. Local Tier A **944 / 944** default and, after
`clear classes`, **970 / 970** Full in 79.51 s. This round touches no MATLAB
source at all.

*What this round does not do:* it does not remove the duplicated revision line,
and it does not convert the `Budget.count` budget to a ratio. Both are named
above; both are their own rounds.

---

## 5a.3av L10.2 BEGINS WITH THE PAGE THE SPEC CALLS FIRST-CLASS, D-228
## *(2026-09-17)*

*L10.2 asks for ten example live scripts and names `DynamicsLifecycle` as
required and first-class, with its content specified verbatim in §4a. This
round writes that page. Three things in the specification could not be followed
literally, and each is ruled on here rather than quietly worked around.*

**D-228 THE EXAMPLES ARE PLAIN `.m` SCRIPTS, §4a's DragTerm IS ADAPTED INTO
THIS TOOLBOX'S OWN VOCABULARY, AND THE PAGE COUNT IS CHECKED RATHER THAN
WRITTEN DOWN TEN TIMES.**

### Ruling one: `FILES: examples/*.mlx` is not what ships

The component line says `.mlx`, and the level calls them live scripts. The nine
pages already in `examples/` are plain `.m`, and they stay that way:

- **`export()` refuses a plain `.m`.** Converting the existing nine is not a
  loop over a converter - `MATLAB:Editor:Export:UsePublishForPlainM`, "File
  must be a live script or function."
- **`.mlx` is a binary.** `.gitattributes` states, as a property of this
  repository, that it *contains no binary files*, and gives the reasoning for
  why line endings are a contract here. A binary page cannot be reviewed in a
  diff, and the whole point of `tExamples` is that a page is checked by running
  it.
- **`tExamples` already runs every page through `evalc` on every gate run**, so
  the "cannot drift from behaviour" requirement is met by the format that is
  already in use.

**Consequence, named because it is now dead code:** `buildfile.m` exports
`examples/*.mlx`, finds none, and prints `ok exported 0 Live Script topic
page(s)`. A build step that reports success over an empty set is the shape of
silence this project keeps finding. It is build infrastructure, so it gets its
own round; it is not fixed here.

### Ruling two: §4a's DragTerm subclasses a class this repository does not have

The specification's item 3 asks for "the fully annotated DragTerm example from
4a, running it". That class is `ofm.force.Term`, from the separate force-model
toolbox, and **rule R9 forbids an example depending on it**. Writing the page
without item 3 would have dropped the only part that shows a term genuinely
needing all three phases.

So the SAME term is written in this toolbox's own vocabulary and **it runs**: an
area-to-mass ratio and a parsed density-scale table for CONSTRUCT, a span check
that refuses and an interpolant over the planner's span for PREPARE, and
allocation-free physics for EVALUATE. It is a local function with a persistent,
not a class, because `examples/` ships no classes - example 9 already points at
`tests/mockDynamicsSource.m` for a worked subclass. The area-to-mass ratio is
exaggerated to 1 m²/kg and said to be, so that one hour moves the position a
visible **625.3 m**.

### Ruling three, and it is a correction to §4a

§4a says the wrong-span mistake shows up as **a NaN in the answer**, with no
error at the boundary. That was written about what happens in a toolbox that
does not check. **This toolbox checks.** Prepared deliberately over `[0 3600]`
when the stencil reaches to `t = -30`, the run does not return a NaN - it
refuses, with `gjToolbox:dynamics:nonFinite`. Rule R4 got there first.

The page therefore shows the refusal and says what the NaN would have been,
which is a stronger lesson than the one the specification anticipated. **§4a's
prose is stale on this point** and is corrected by this entry rather than left
to mislead the next reader.

### What the page measures, rather than asserts

| claim | measured in the run |
|---|---|
| evaluation before `prepare` is refused | `gjToolbox:dynamics:notPrepared` |
| `prepare` may refuse an arc | four-day arc, `gjExample10:drag:spanUnavailable` |
| a wrong span is caught, not ignored | `gjToolbox:dynamics:nonFinite` |
| the stencil reaches before `t0` | asked for `t = -30 s`, `t0 = 0` |
| calls are **not** monotonic in time | **14 of 200** go backward |
| drag actually changed the answer | 625.3 m over one hour |

### The count was written down ten times and checked nowhere

Adding a tenth page made all nine existing ones wrong: each ends its preamble
with "Gauss-Jackson Toolbox example N **of 9**". Nothing noticed - the scripts
still run, so `tExamples` stayed green over nine false statements.

`tEachExampleStatesItsPlaceInTheSetCorrectly` now asserts that the stated total
equals the discovered count and that the numbers are exactly `1..M`, so a gap, a
repeat and a stale total are all red. Both were injected against: a stale total
reports *"the pages claim a total of 9/10; 10 were discovered"*, and a duplicate
reports the index and the expected value.

### A re-run hazard in the warning guard

The pages silence `gjToolbox:dynamics:fdGradient` and restore it with
`onCleanup`. **Assigning `restore` destroys the object a previous run left in
the workspace, and destroying it runs `warning('on')` - after the new
`warning('off')` has already run.** The second run in a session then prints the
warning it just silenced. This page clears the stale guard before setting the
state; the idiom in example 9 has the same hazard and is left for its own round,
since the gate gives each example a fresh workspace and never sees it.

### What L10.2 still owes

Six of the specification's ten names are covered by pages that already exist,
under different names: GettingStarted by 01, ChoosingOrderAndStep by 02 and 06,
VariationalEquations by 04, Breakpoints by 05 and 08, DenseOutput by 03, and now
DynamicsLifecycle by 10. `GettingStarted`'s required lifecycle paragraph
pointing at this page is added to 01 in this round.

**Still owed: Diagnostics, Performance, Alternatives and Validation** - and the
flagship requirement on VariationalEquations (STM against finite differences, a
covariance mapped forward, the RTN error ellipse) is not met by 04 as it stands.

---

*The verdicts.* Local Tier A **946 / 946** default and **972 / 972** `Full`,
taken from a session cleared per D-227. Mirror `OK (skipped=12)`, static gate
clean. CI on the commit named in the pull request.

---

## 5a.3aw READING A RUN, AND WHAT IT COSTS, D-229
## *(2026-09-18)*

*Two more of L10.2's ten pages: Diagnostics and Performance. Writing them meant
reading the diagnostics as a new user would, and one field does not mean what it
looks like.*

**D-229 `Diagnostics.Contraction` REPORTS `0` FOR "NO RATE WAS MEASURABLE", AND
THE PAGES SAY SO; THE SENTINEL ITSELF IS OWED A FIX.**

### The finding: a numeric status printed as a measurement

`sol.report()` prints `contraction  0`. A reader takes that as *the corrector
contracted perfectly*. It means the opposite of informative: **no sample was
taken.**

θ is accumulated in `coreStep` only when `c > 1` **and** the previous correction
is above `8·eps·max|R|` - decision D-58, and the reasoning there is sound: once
the corrector has converged, `delta/prev` is the ratio of one rounding to
another, and a fixed three-iteration run once reported 8.6e304 that way. So the
sample is skipped. `worstTheta` is initialised to `0` and stays there.

Measured on the LEO fixture, order 8, h = 30 s:

| CorrectorIters | contraction | force evals |
|---|---|---|
| 1 | 0 | 429 |
| 2 | 0 | 605 |
| 3 | 0 | 781 |

**Every configuration reports 0**, and the extra iterations buy nothing but 176
evaluations each - itself the useful finding, since it says the step is well
inside the corrector's range.

`0` is therefore doing double duty as a value and as "not measured", which is
what rule R4 means by a numeric status return. **The honest repair is a NaN
sentinel and a `report()` line that says `not measured`**, but
`gjToolbox.selectStep` reads `sol.Diagnostics.Contraction` and branches on it,
and `Solution`'s merge takes `max(a, b)` - so the change needs its own tests and
its own fault injection. **It is owed, not done here.** What is done here is
that the documentation stops repeating the misreading: example 11 states what
`0` means and shows the table above.

### What the two pages establish, measured

**Startup is a fixed cost**, so a per-step figure is meaningless without the arc
length. Same configuration throughout:

| span | nodes | startup evals | total | per stepped node |
|---|---|---|---|---|
| 900 s | 31 | 77 | 129 | 4.962 |
| 5400 s | 181 | 77 | 429 | 2.438 |
| 43200 s | 1441 | 77 | 2949 | 2.054 |
| 86400 s | 2881 | 77 | 5829 | 2.027 |

The asymptote is **2.000**, one predictor and one corrector, which is the entire
argument for a multistep method.

**Order is nearly free.** Over one orbit, order 4 → 12 costs **+17.6 %**
evaluations and reduces the error by a factor of **160 192**. Above order 10 the
gain stops - that is roundoff, not the method.

**The lifecycle, in seconds** (L10.2 requires preparation cost be reported
separately from evaluation cost): construct **54.0 ms**, prepare **0.6 ms**,
evaluate **95.4 ms** for a one-day arc. Construction is 36 % of the first arc and
**0 % of the second**. Over an 8-member batch, constructing per member instead of
once would add **378 ms**.

**The STM is free on an analytic model.** `Variational = "stm"` on
`referenceJ2` costs **429 evaluations - exactly the same as without it**, because
the gradient rides inside the same evaluation. That is the strongest argument
this toolbox can make for writing an analytic gradient, and it is a measurement
rather than an assertion.

### Two defects the pages' own verification blocks caught

**`predictor` is not `numel(T) - 1`.** The startup produces the first
`StartupNodes` nodes, so the stepper walks `numel(T) - StartupNodes` - 176, not
180. The draft asserted "one per step" against the wrong denominator and the
verification line went `false`.

**A fabricated demonstration.** Section 6 was written to show a non-empty
warning inventory, with the warning silenced three lines above - so it printed a
claim followed by an empty list. **A shipped example cannot demonstrate a
non-empty inventory at all**, because a raised identifier lands in the gate's
warning inventory and the gate requires it empty. The page now says that, which
is the more useful fact.

Both were caught because every page ends with a verification block computed from
its own run. That is the requirement earning its keep rather than decorating.

### What L10.2 still owes

**Alternatives and Validation**, the flagship requirement on
VariationalEquations (STM against finite differences, a covariance mapped
forward, an RTN error ellipse), and the Breakpoints requirement that the WRONG
result - order silently lost with no breakpoint declared - is shown beside the
right one. D-218 has already measured that case at 69.4 m, so the page has its
numbers waiting.

---

*The verdicts.* Local Tier A **948 / 948** default and **974 / 974** `Full`, from
sessions cleared per D-227. Mirror `OK (skipped=12)`, static gate clean, manifest
265 files. CI on the commit named in the pull request.

---

## 5a.3ax THE WITNESSES, AND WHAT EACH CHECK IS BLIND TO, D-230
## *(2026-09-18)*

*Alternatives and Validation, the last two of L10.2's ten names that had no
page. Both are about evidence rather than about the integrator, so both are
written around what a check CANNOT see.*

**D-230 THE ALTERNATIVES ARE WITNESSES, NOT A LEADERBOARD, AND THE VALIDATION
PAGE STATES EACH CHECK'S BLIND SPOT BESIDE ITS RESULT.**

### The controlled comparison, which is the one that means something

Five integrators, one arc, against `referenceKepler`, order 8 and h = 30 s
throughout:

| method | evals, 1 orbit | error | evals, 1 day | error |
|---|---|---|---|---|
| **gauss-jackson 8** | **429** | **8.945e-09** | **5 829** | **4.120e-07** |
| `altIrkGauss` s=6 | 5 581 | 4.288e-08 | 89 281 | 2.115e-06 |
| `altMcpi` N=40 | 29 701 | 5.051e-08 | 475 201 | 1.524e-06 |
| `altRkn1210` | 3 062 | 4.046e-08 | 48 962 | 8.139e-06 |
| `altStormerCowell` | 429 | 7.507e-08 | 5 829 | 3.525e-05 |

Gauss-Jackson is the cheapest **and** the most accurate of the five, and the
page says plainly that this is one problem class - smooth, non-stiff, fixed
step, closed-form oracle - and names what each alternative is actually for.

**The last row is the only controlled experiment in the table.**
`altStormerCowell` is the same order, the same step and **the same 5 829
evaluations**; it differs from row one in the double summation and in nothing
else. The ratio is **8.4x over one orbit and 85.6x over one day** - the error is
not larger, it is *secular*, and the growing ratio is the evidence for that.

### The finding the Validation page is built around

**Energy conservation cannot rank those two runs.** Measured over one day:

| | energy drift | position error |
|---|---|---|
| doubly summed | 1.029e-15 | 4.120e-07 m |
| non-summed | 7.315e-14 | 3.525e-05 m |

The position errors differ by **86x**; both energy drifts are at roundoff. **An
energy check would have passed both.** The reason is structural rather than
numerical: energy and angular momentum are functions of the orbit's *shape*, and
an along-track phase error moves the spacecraft along an orbit it is still on.

This is why the page is a table of blind spots rather than a list of checks:

| check | catches | blind to |
|---|---|---|
| closed form | everything | needs an analytic problem |
| invariants | orbit-shape error | **along-track phase** |
| convergence | order and implementation | a consistently wrong model |
| second method | nearly everything | shared mathematics |
| interpolant self-check | dense-output error | the nodes themselves |

### A tolerance that is a claim about the test, not the toolbox

The interpolant self-check differences dense output either side of an off-grid
epoch and compares with the interpolated velocity. It returns **5.934e-11**
relative - against a **cancellation floor of 1.003e-10** for that test:
differencing two positions of 6.9e6 m loses `eps·|r|` and dividing by
`2·dt = 2e-3 s` turns that into ~8e-7 m/s.

**The measurement is at the floor.** So the page reports "no inconsistency this
test could have detected" rather than "1e-11 of error", and asserts against the
floor rather than a constant. Rule R6 asks which error dominates; here it is the
question, not the answer.

### Also measured

Halving the step at order 4 gives error ratios **71.7 and 68.8** against the
predicted `2^6 = 64`. Order 8 cannot be measured this way on this problem - it
reaches roundoff first, which is itself the answer to "is the step small
enough". And `compare` reports cross-track error of **exactly 0** for a planar
two-body orbit, which is a check on the comparison rather than on either
integrator.

### What L10 still owes after this

- **L10.2**: a Breakpoints page showing the WRONG result - order silently lost
  with no breakpoint declared - beside the right one. D-218 already measured
  that case at 69.4 m. And the flagship requirement on example 4: a covariance
  mapped forward and an RTN error ellipse; the Phi identity, composition,
  symplecticity and finite-difference checks are already there.
- **L10.3**: `examples/J2ReferenceArc`, plain `.m` under D-228.
- **L10.1**: `toolbox/doc/helptoc.xml`, `info.xml`'s version read at build time,
  and the hand-classified units audit.
- **L10.4**: `doc/theory.tex`'s thirteen sections, `CHANGELOG.md`'s v3.0.0
  entry, `doc/benchmarks.md` as a generated artefact.
- **L10.5**: removing `buildtool package` per **D-182**, and reading the L10
  gate's packaging clause as that ruling directs.

---

*The verdicts.* Local Tier A **950 / 950** default and **976 / 976** `Full`, from
sessions cleared per D-227. Mirror `OK (skipped=12)`, static gate clean, manifest
267 files. Page 13 runs in 4.0 s and page 14 in 0.2 s, both inside L10.2's 30 s
requirement. CI on the commit named in the pull request.

---

## 5a.3ay L10 IS COMPLETE, AND FOUR THINGS WERE FOUND FINISHING IT, D-231
## *(2026-09-18)*

*The remaining five components of L10, in one round on the owner's
instruction. Each is recorded below with what was built, what the
specification could not be followed on, and what the work turned up.*

**D-231 L10 IS DELIVERED. THE SPECIFICATION IS FOLLOWED EXCEPT WHERE IT IS
SUPERSEDED BY AN EARLIER RULING OR WRONG ON A FACT, AND EACH SUCH PLACE IS
NAMED HERE.**

### L10.2, finished: Breakpoints and the flagship

**The Breakpoints page shows the wrong result first**, as the component
demands. A thruster switches on mid-arc; the reference is the same physics
integrated as two smooth pieces, so the discontinuity falls on the join and
is never inside a stencil. Measured against it:

| h | declared | undeclared |
|---|---|---|
| 60 s | 2.267e-07 m | **24.61 m** |
| 30 s | 2.794e-09 m | **12.34 m** |
| 15 s | 7.509e-09 m | **6.176 m** |

The undeclared error **halves when the step halves** - ratios of 2.00 and
2.00. That is first-order convergence from a method that is `O(h^10)`: the
order is not degraded, it is **absent**, and one bad stencil costs all of
it. Declaring the breakpoint costs **+79 evaluations (40 %)** and buys a
factor of **1e8**. The monitor flags the undeclared case at exactly the
switch epoch without being told it exists.

**The flagship requirement on example 4 is met**: the arc is
`referenceJ2`, a covariance is mapped forward by `Phi P0 Phi'`, and the
1-sigma ellipse is reported in RTN - **31.797 / 1.550 / 0.934 m**, with the
major axis **98.6 % along-track**. Cross-track stays at 0.93 m because J2
does not couple in-plane error out of the plane.

**A stale claim in that page was corrected.** It asserted that "with
ANALYTIC gradients the tolerance is 1e-12 and not 1e-6". Measured across
two sources, two eccentricities and three spans, **the symplecticity
residual tracks `eps·cond(Phi)` every time** - 2.0e-08 against 1.16e-08,
7.2e-08 against 6.6e-08, 1.9e-07 against 2.6e-07 - and is identical for
`referenceTwoBody` and `referenceJ2`. Forming `Phi'JPhi` multiplies by Phi
twice, so at `cond(Phi) ~ 5e8` the floor is near 1e-7 whatever the
gradient's quality. **1e-12 was never achievable and the gradient is not
what limits it.** The page now asserts against `eps·cond(Phi)`, which names
the dominating term (rule R6).

### L10.3: the capstone page, and two tests that did not exist

`examples/gjExample16J2ReferenceArc.m` walks all nine steps of the
component - the test only ever covered six. Measured on the component's own
scenario (a = 6878 km, e = 0.001, i = 89 deg, one day, h = 5 s, order 8):

| step | result |
|---|---|
| 1 time | 17281 nodes, worst node-time error **exactly 0** |
| 2 plan | predicted 34638, spent 34611, **+0.08 %** |
| 3 Phi | `cond(Phi)` 6.5e10; column 1 against re-propagation 2.07e-09 |
| 4 dense | 10 off-grid epochs, `|d/dt r - v|/|v|` worst 3.80e-10 |
| 5 fit | injected [12, -7, 3.5] m, recovered to **18.5 mm in one step** |
| 6 burn | suppressed manoeuvre flagged at 43200 s |
| 7 stream | streamed sum equals in-memory **to the last bit** |
| 8 witness | `altIrkGauss` agrees to 1.35e-07 m |
| 9 cost | m=7 and m=1 use **identical** force evaluations |

The page runs in **12.5 s**, inside the component's 60 s.

**Two tests were added because the component requires them and they were
absent**: the streaming contract and the m=7 cost. Both were got wrong
first, and both mistakes are worth keeping:

- **`OutputFcn` reports STEPS, not nodes** - 17276 calls for 17281 nodes,
  first at t = 25 s, because the startup's nodes are produced before any
  step. Summing all the nodes on the other side compares two different
  sets.
- **`R` arrives as one step's `[n x 1]` column.** `vecnorm(R, 2, 2)` on a
  3-by-1 returns the three components separately and silently sums
  `|x|+|y|+|z|`.
- **The accumulation order is part of the value.** `sum()` over a column is
  blocked; the callback adds one term at a time, and over 17276 terms the
  two differ in the last two digits. Floating-point addition is not
  associative, so the in-memory side is summed in the callback's order -
  and then the agreement is exact.

**On "m = 7 costs under 2x m = 1": it does not, on this force model, and
the reason is the finding.** Force evaluations are identical - the gradient
rides inside the same call - so the extra cost is entirely the integrator's
linear algebra. `referenceJ2` is analytic and costs well under a
microsecond, so the integrator dominates and wall clock comes out near 5.
Computing the ratio as a function of force-model cost from the measured
numbers, the crossover is at about **27 us per evaluation** in a cleared
session, and this project's own reference force model costs **30 us**
(tBudget). **The requirement holds for a real model and fails for a toy
one.** The crossover is wall clock and moves with the session (D-227), so
what the test asserts is the force-evaluation ratio, which is 1.00 on every
machine.

### L10.1: the metadata, and two things the specification has wrong

**`info.xml` is now generated**, by `gjToolboxBuild.writeInfoXml`, with the
version read from `gjToolbox.versionInfo` at build time. D-10 keeps the
version literal in one file and `scanHardcodedVersions` enforces it - but
that scanner reads only `.m`, so an XML copy sits outside the rule. R1
allows a duplicated fact when the copy is mechanical and compared, so
`tToolboxMetadata` asserts the values against `versionInfo` **and** that
regenerating reproduces the committed file byte for byte. The second check
is the one that fails on a hand edit the first would pass.

**`helptoc.xml` already existed.** The component names
`toolbox/doc/helptoc.xml`; `exportHelpHtml` writes
`toolbox/doc/html/helptoc.xml`, which is inside the `help_location`
`info.xml` declares and where MATLAB looks. **The specification's path is
wrong and the implementation is right.** The test asserts the
RELATIONSHIP - helptoc.xml lives wherever info.xml says - so the two cannot
drift apart, and every `tocitem` target is checked to be a file that
exists.

**The units audit, hand-classified.** Measured over
`toolbox/+gjToolbox`: **257 INPUTS/OUTPUTS entries, 26 naming no unit
(10 %)**, of which **five were genuine** and are fixed -
`referenceTruthOscillator`'s `r0`, `v0`, `r`, `v` and `a` carried no unit
anywhere. Every other entry is legitimately dimensionless: an order, a
stage count, a Chebyshev degree, an iteration cap, a ratio, an index, a
count. The instrument is shipped as `tools/python/units_audit.py` so the
audit can be repeated rather than believed, and **it was wrong twice before
it was right** - once from an unescaped `(` inside a character class that
silently broke the group and reported 75 %, and once from reading only an
entry's first line, which reported `mu`, `omega`, `Windows` and `Targets`
as unit-less when every one names its unit on the continuation line.

### L10.4: three missing topics, and a document nobody compiles

`doc/theory.tex` was missing three of the component's thirteen topics, and
they are added: **stability and the practical ceiling** (with D-213's
measured table, and the reason a reported contraction of 0 means "not
measured"), **the gauge freedom in S and how the seed fixes it**, and
**known limitations as a numbered list** of ten.

**The document is compiled by nobody.** `buildtool doc` runs pdflatex only
when it is on PATH and prints SKIP otherwise; the authoring machine has no
TeX, and **the CI workflow installs none**. So theory.tex could be broken
LaTeX and every gate would stay green. `tTheoryDocument` now checks what
can be checked from the text - environments balance, every `\ref` resolves,
the thirteen topics are present, and the changelog and benchmarks are NOT
(the component says so explicitly). **Installing TeX in CI is a change to
the workflow and gets its own round; it is owed.**

*Two parts of L10.4 need no work.* `CHANGELOG.md` is already
Keep-a-Changelog, and its opening entry is **0.1.0, not the 3.0.0 the
component asks for** - the renumber is recorded there with its reasoning,
and supersedes the component. `doc/benchmarks.md` is generated by
`buildtool bench` and git-ignored, which is exactly "GENERATED. Never
hand-edited."

### L10.5: the packaging task is gone, and it was hiding a defect

**`buildtool package` is removed**, with its `ToolboxOptions`, its `.mltbx`
and its install smoke test, per **D-182**. `tToolboxMetadata` asserts the
removal, so reinstating it is a conversation rather than a commit.

D-182 reads the gate's packaging clause as a property, and a property can
be tested: **nothing a user needs may live outside `toolbox/`**. Asserting
it found a real defect. `gjToolbox.coeffGenerate` is public and shipped,
and with no target it resolved its default path through
`gjToolboxBuild.repoRoot()` - which lives in `tools/`, a folder a user
never has on the path. **A user who installed only `toolbox/` and called
`gjToolbox.coeffGenerate()` got an undefined-function error.** The default
is now this file's own folder, which is the same path computed from
something that ships.

### What L10 owed and no longer owes

Every component is delivered. Two items are named above as owed and both
are workflow changes that may not be mixed with anything else: **installing
TeX in CI** so theory.tex is compiled by something, and **replacing
`Diagnostics.Contraction`'s zero sentinel** with a NaN and a `report()`
line that says "not measured" (D-229).

---

*The verdicts.* Local Tier A **963 / 963** default and **990 / 990** `Full`,
from sessions cleared per D-227. Mirror `OK (skipped=12)`, static gate
clean, manifest 273 files. CI on the commit named in the pull request.

*The prediction was missed, and how.* Written before the run: 961 default
and 988 `Full`. Measured: 963 and 990. **Every per-tag prediction was
exact** - `contract` 324 to **336**, `unit` 265 to **267**, `perf` 26 to
**27** - and so was every per-class count: `tExamples` 16 to 18,
`tJ2ReferenceArc` 6 to 8, `tToolboxMetadata` 6 new, `tTheoryDocument` 4
new, which is +13 in the default tier and +14 in `Full`. The arithmetic
added them to **948**, which was the default total before D-230's round;
the number after it is **950**. The reasoning was right and the baseline
was stale. S5 asks for the prediction to be reconciled three ways, and
reconciling against the tags would have caught this before the run rather
than after it.

---

## 5a.3az THE THEORY DOCUMENT IS COMPILED BY SOMETHING NOW, D-232
## *(2026-09-18)*

*A change to the workflow, so it is its own round and carries nothing else.
It discharges the first of the two debts D-231 named.*

**D-232 CI COMPILES `doc/theory.tex` ON EVERY RUN, IN ITS OWN ALWAYS-ON JOB,
AND FAILS ON AN UNRESOLVED CROSS-REFERENCE AS WELL AS ON A LaTeX ERROR.**

### What was true until now

`doc/theory.tex` was compiled by **nobody**. `buildtool doc` runs `pdflatex`
only when it is on PATH and prints `SKIP` otherwise; the authoring machine has
no TeX; and this workflow installed none. A 762-line document that is a
deliverable of L10.4 could have been broken LaTeX for any length of time with
every gate green. `tTheoryDocument` (D-231) checks what text alone can check -
environments balance, references resolve, the topics are present - and was
explicit that it is **not** a substitute for compiling.

### The shape of the job, and why each choice

**Its own job, not a step in `static`.** It runs in parallel with the MATLAB
gate, which takes three and a half minutes, so compiling costs nothing on the
critical path.

**Always on, deliberately not behind a `paths` filter.** A check that runs only
when someone touched the file it guards stops firing the moment a macro moves
to an included file or a package changes underneath it. This project has been
bitten by conditional checks before, and the run is cheap.

**`--no-install-recommends` and four packages**, not `texlive-full`: about
250 MB against 4 GB. The document needs `geometry`, `amsmath`, `amssymb`,
`booktabs`, `longtable`, `hyperref` and `parskip`.

**Two passes, then a check the exit code cannot make.** A PDF containing `??`
is a *successful* `pdflatex` run, so the exit status says nothing about it. The
log does: the step fails on `undefined references` and on `Rerun to get
cross-references right`, and asserts the page count is at least ten so a
document that collapsed to a title page is red rather than green.

### What the first run found: TWO PASSES ARE NOT ENOUGH

The job went **red on its first run**, and it was the right failure.

**The document compiles.** `pdflatex` exited 0, raised no error and produced a
PDF. What failed was the check that the exit code cannot make: after the second
pass the log still said **"Rerun to get cross-references right"**.

The cause is the `longtable` in *The public surface*. A `longtable` measures its
column widths on one pass and writes them to the `.aux` for the next, so it
needs a third pass to settle - on top of the two the contents and the `\ref`s
need. **"Twice" was stated in three places and wrong in all of them**:
`buildfile.m`'s `docTask`, `theory.tex`'s own header, and this job as first
written. All three now run **until LaTeX stops asking**, with four as a ceiling
rather than a target, because a document still unstable after four passes has a
genuine cycle and quietly running more would hide it.

This is the second time this task's pass count has been wrong. It ran **one**
pass until it was corrected to two; two is what the document's header claimed;
and nobody could find out that two was also wrong, because **nothing compiled
the file**. A fixed count is a number someone has to keep correct against a
document that changes; "until it stops asking" is not.

---

*The verdicts.* Tier A **cannot judge this change**: no TeX on the authoring
machine, which is the whole reason the job exists. The MATLAB gate and the
mirror are untouched by it and stayed green on the first run. CI on the commit
named in the pull request is the only tier that can speak about the new job,
and it is named there.

---

## 5a.3ba CONTRACTION SAYS "NOT MEASURED" WHEN IT WAS NOT, D-233
## *(2026-09-18)*

*The second of the two debts D-231 named, and the one D-229 found. It is a
small change with three consumers, so the consumers are what this entry is
mostly about.*

**D-233 `Diagnostics.Contraction` IS `NaN` WHEN NO RATE WAS MEASURABLE, AND A
NUMBER ONLY WHEN ONE WAS. `selectStep`'s `Stable` COLUMN BECOMES A VERDICT
INSTEAD OF A CONSTANT.**

### The defect

θ is sampled in `coreStep` only when `c > 1` **and** the previous correction is
above `8·eps·max|R|`. Both guards are right, and D-58 records why: once the
corrector has converged, `delta/prev` is the ratio of one rounding to another,
and a fixed three-iteration run once reported **8.6e304** that way.

But `worstTheta` was initialised to **0** and stayed there, so `0` meant both
*"the corrector contracted with rate zero"* - the best number achievable - and
*"no rate could be measured"*. Every consumer read the optimistic one.

### What it cost, measured before the change

**The weak-contraction warning was unreachable on the default path.** With
`CorrectorIters = 1` there is no second correction, so θ is never sampled, so it
can never exceed 0.5, so neither `report()`'s `WEAK - the step is large for this
order` suffix nor `gjToolbox:step:weakContraction` can fire. The diagnostic that
exists to say the step is too large cannot speak in the configuration almost
everyone runs.

**`selectStep`'s stability column screened nothing.** `Stable = theta < 0.5`,
and θ was always 0, so `Stable` was always true:

| Order | Step | Contraction | Stable |
|---|---|---|---|
| 6, 8, 10 | 120 | 0 | true |
| 6, 8, 10 | 60 | 0 | true |
| 6, 8, 10 | 30 | 0 | true |

Nine rows, nine identical verdicts. The screening that users would attribute to
that column was actually being done by the startup's own refusals -
`noConvergence` and D-213's Nyquist guard - which `iProbe` catches and skips. So
no bad recommendation was ever issued; a verdict was reported that nobody made.

**The codebase already had the right sentinel.** `altMcpi` and `altRkn1210` set
`Contraction = NaN` for "no contraction to report", while `propagate` set `0`
for the same thing. One fact, two spellings, one field - rule R1, and exactly
what R4 means by a numeric status return.

### When θ is actually measurable, measured

Order 8 on the LEO fixture, two orbits, sweeping step and iteration count:

| h | steps/orbit | iters = 1 | iters = 2 | iters = 3 |
|---|---|---|---|---|
| 30 | 189 | none | **none** | **none** |
| 120 | 47 | none | 0.002546 | 0.01282 |
| 300 | 19 | none | 0.01605 | 0.01694 |
| >= 500 | <= 11 | refused | refused | refused |

This is what makes `NaN` informative rather than merely honest. **With two or
more corrector iterations, "no sample" means the corrector converged below the
roundoff floor** - which is strong evidence the step is comfortable. With one
iteration it means nothing at all. And steps beyond the contraction region never
reach the question: the startup refuses them first.

Note also that every measured θ here is between 0.0025 and 0.017, far below the
0.5 bound. On this problem class the region where θ would approach 0.5 is
already refused by the startup, so the 0.5 warning may be unreachable for a
different and better reason than the one this decision fixes.

### The change, and why it is small

MATLAB's `max` **omits NaN by default**: `max(NaN, θ)` is θ, `max(NaN, NaN)` is
NaN, and `NaN > 0.5` is false. So every accumulation and every guard already
behaves correctly once the seed changes - **only the initialisations move**, in
`coreStep`, `propagate`, `altIrkGauss` and `altStormerCowell`.

**The C kernel keeps `0`.** `gj_arc.c`, `gj_step.c` and `gj_conform.c` use 0.0
as their internal sentinel, and `gj_conform.c` prints it for the cross-language
conformance check the mirror reads. Replumbing NaN through C - which cannot be
compiled on the authoring machine at all - would be a much larger change for no
gain, so `coreStepNative` **normalises at the boundary**: a kernel θ of exactly
0 becomes NaN, and both engines then report the same sentinel to MATLAB. A
genuinely measured θ of exactly 0 would be indistinguishable, and that requires
a bitwise-zero correction - which means the corrector converged exactly, so
"not measured" is the right thing to say about it anyway.

**`report()` now gives the reason**, read from the run rather than guessed:
`not measured (one corrector iteration)` when `CorrectorIters` is 1, and
`not measured (converged below roundoff)` otherwise. Rule R3 - a diagnostic is
a claim, so derive it from what the run holds.

**`selectStep` probes with `CorrectorIters = 2`**, so that `NaN` carries the
meaning the table above establishes, and `Stable` is then
`theta < 0.5 | isnan(theta)` - measured and comfortable, or converged below
roundoff. The column is a verdict now. The probe costs one extra evaluation per
probe step, over `Probe` of the arc only.

---

*The verdicts.* Local Tier A **966 / 966** default and **993 / 993** `Full`,
from sessions cleared per D-227. Mirror `OK (skipped=12)`, static gate clean,
manifest 273 files. The counts were predicted as 966 and 993 and reconciled
against the tags before the run - `contract` 336 to **339**, the three new
points - after D-231 missed on a stale baseline. CI on the commit named in the
pull request.

---

## 5a.3bb THE RECORD'S OWN DEFECTS, AND TWO CHECKS SO THEY CANNOT RECUR, D-234
## *(2026-09-18)*

*This document is the single point of truth, and it had four structural
defects. One of them was degrading a check that reads it.*

**D-234 THE DUPLICATED REVISION FOOTER AND THE DUPLICATED SECTION NUMBER ARE
REMOVED, AND `test_handover_records_this_revision` NOW FAILS ON EITHER.**

### The duplicated revision footer, which was not cosmetic

§12 carried **two byte-identical copies** of the footer's first line - same
md5 - so the closing sentence read its opening line twice before continuing.

It had been on the cleanup list as tidying. It is not. Fault-injecting the
mirror's revision check while writing D-227 showed why: **mangling one copy left
the other satisfying the regex, and the check stayed green.** Corrupting both
fired it. A duplicated copy of the fact a check reads degrades that check to the
point where half the defect it exists to catch is invisible - rule R1, and the
sharpest demonstration of it this project has produced.

The check now asserts **exactly one footer**, and the clause is anchored to the
start of a line. Its first draft was not, and **failed on a healthy tree**: two
decision entries quote `` `*Revision P, 2026-08-24` `` in backticks while
discussing this very defect, and an unanchored count reads a citation as a
footer. A footer starts its line; a citation does not.

### One section number, two sections

`## 4. Test guidelines` appeared **twice**, 137 lines apart. The first was a
stray paste sitting above §4a; the real §4, with §4.1 to §4.3, was below it. A
document whose entire purpose is to be cited by section number had two different
places answering to "§4".

The stray heading is removed, so **§4a now sits under §3 Documentation
guidelines** - which is where its content belongs, by its own words: it is *"the
source of truth for three deliverables"*, all of them documentation pages.

**The label `4a` is kept deliberately.** Renumbering it to `3a` would be tidier
and would break three live citations - `CLAUDE.md`'s pointer table, the L10.2
component specification (*"SPECIFIED VERBATIM in section 4a"*) and the comment
in shipped `examples/gjExample10DynamicsLifecycle.m`. A digit is not worth three
broken references. The second new clause asserts **no `## N.` number is used
twice**, so the ambiguity cannot return.

### Two stale claims

**"Two are OPEN and need a ruling before L1 closes."** §5a.3's table intro said
so; the States are 21 `settled` and 1 `frozen`, **none open**, and L1 closed long
ago.

**The repository was named `matweigelt/odeSuite`** in §12, in two places. It is
`astrobayer/odeSuite`. A third mention of `matweigelt/geomapper` is left alone -
that is a citation of the *different* repository this CI was modelled on, and it
is correct.

### The progress tracker, which said L8, L9 and L10 were unfinished

| row | said | is |
|---|---|---|
| **L8** | ◐ "L8.4 `altMcpi` remains" | ☑ `altMcpi` ships; tMcpi 10/10, tIrkGauss 28/28, tRkn 23/23, tStormerCowell 22/22, tAlternatives 5/5 |
| **L9** | ◐ "the rest waits on L8" | ☑ acceptance gate measured in D-223 - 94.53 % statements, 0 of 66 files unreached |
| **L10** | ☐ | ☑ complete, D-231 |

The consolidation stage's own note is updated with it: **L8, L9 and L10 are
finalised**, and what the stage still owes is **§7's checklist**, which is the
acceptance evidence itself and gets its own round rather than a tick-fest.

### A note on line endings, since it nearly mattered

Editing this file from Python on Windows rewrites it as CRLF, because
`write_text` translates `\n`. `.gitattributes` normalises it back to LF on
commit, so the diff stayed at **7 insertions and 10 deletions** rather than the
whole file - but the working copy differs from the committed one until git
touches it, and a byte-anchored script that reads with `read_text` and writes
with `write_bytes` will not find its own anchor. That cost two attempts at the
fault injection above.

---

*The verdicts.* This round changes no MATLAB source and adds no MATLAB test
point, so the gate totals are unchanged at **966 / 966** default and
**993 / 993** `Full`. The mirror stays at 169 tests - the two new clauses extend
an existing one - and both were injected against, with the handover restored
byte-identical. CI on the commit named in the pull request.

---

## 5a.3bc A REVIEW OF THE LAST FOUR ROUNDS, AND WHAT IT FOUND, D-235
## *(2026-09-18)*

*A review pass over the four rounds that finished L10 and closed D-231's two
debts. Six defects, fixed here. Three of them were checks that could not fail,
and two were claims this document had already recorded as true.*

**D-235 A DIAGNOSTIC THAT NAMES A CAUSE MUST READ THE THING THAT CAUSED IT, AND
A CHECK THAT STRIPS COMMENTS MUST KNOW WHAT A COMMENT IS.**

### The report stated a cause it had not established

D-233 gave `report()` a reason for `not measured`, read from
`Options.CorrectorIters`. Measured across all five integrators:

| method | formulation | printed |
|---|---|---|
| `propagate` | summed | not measured (one corrector iteration) |
| `altStormerCowell` | ordinate | not measured (one corrector iteration) |
| **`altRkn1210`** | rkn | **not measured (one corrector iteration)** |
| **`altMcpi`** | picard | **not measured (one corrector iteration)** |

**`altRkn1210` iterates nothing** - it is an explicit Runge-Kutta-Nystrom pair -
and **`altMcpi`'s Picard iteration is not a corrector**. Both set `Contraction`
to NaN because the quantity does not apply to them at all, and `CorrectorIters`
was simply its default for a field they never read. The reason now comes from
the `Formulation` marker, which is already the one authority for turning a
method into a sentence (`iHeaderFor`), so the two that have no corrector say so
and the two that have one still report the iteration count.

**This is D-229's own lesson recurring one level up.** That decision was about a
field reporting a value it had not measured; this is about the *explanation*
doing the same thing. Rule R3 covers both: a diagnostic is a claim, and it must
be derived from what the run holds rather than from a field that happens to be
in scope.

### A cost this document recorded as true, measured

`selectStep`'s help said the probe is *"under two per cent of the cheapest
candidate's predicted cost"*. Measured on the documented example - one day,
default `Orders` and `Steps`, 32 candidates:

| quantity | value |
|---|---|
| probe force evaluations | **18 681** |
| cheapest candidate, whole arc | 675 |
| recommended candidate, whole arc | 2 525 |
| probe / cheapest | **2 768 %** |

Wrong by three orders of magnitude, and **already wrong before this work**: at
two evaluations per probe step it was about 1 845 %. D-233 then added a second
corrector iteration to `iProbe` - for good reason, it is what makes `Stable` a
verdict - and raised it a further 50 % **while leaving the sentence standing**.
The help now states the measured figures and the reason the cost scales with
`numel(Orders) * numel(Steps)`.

### Three checks that could not fail

**The comment stripper ate format strings.** `regexprep(text, '%[^\n]*', '')`
on `sprintf('%d items', n); y = gjToolboxBuild.repoRoot();` leaves
`x = sprintf('` - the reference the check hunts for does not survive. So
`tNothingAUserNeedsLivesOutsideToolbox`, added one round earlier to guard
D-182's packaging property, would miss a violation on any line following a
`sprintf`. It is quote-aware now, and the `packageToolbox` check uses the same
stripper.

**The units audit exempted entries by substring.** `"any" in rest` matched
`coreSmoothness`'s `Window` - *"How many previous values the median trails"* -
and excused it from naming a unit. The class is general: `cell` hides in
*excellent*, `char` in *character*, `table` in *suitable*. Token matching now,
and **the measured count is 26, not the 25 this record carried**; `Window` is
still dimensionless, but it reaches the hand-classification instead of being
silently exempted. §5a.3ay is corrected.

**The theory topics were checked by words that survive removal.** `"startup"`
and `"variational"` occur throughout a document about an integrator, so those
rows would pass with the sections deleted. They cite distinctive text now; the
header also said thirteen topics over fifteen rows, and says why.

### And one the NaN sentinel left behind

`tContracts`'s theta assertions compare against a value that is now NaN when no
rate was sampled, and **every comparison against NaN is false** - so an
unmeasured run would have failed with *"theta must not be negative"*, which is
not what went wrong. They pass today only because `tContracts.arc` passes
`CorrectorIters = 3`, a precondition stated nowhere. It is asserted now, and the
sweep no longer reads an unmeasured step as a counter-example to the bound.

### What was found and NOT fixed

`tNothingAUserNeedsLivesOutsideToolbox` checks two identifiers by name. A
shipped file reaching for `fixtures.circular`, `mockDynamicsSource` or any
future helper outside `toolbox/` would break the same property and pass. The
real check is that every identifier a shipped file resolves is itself shipped,
which needs to separate built-ins from namespace-internal calls from genuine
escapes - **a design job, not a widening, and it is owed.**

---

*The verdicts.* Local Tier A **966 / 966** default and **993 / 993** `Full`,
unchanged: the fixes edit assertions and prose in place and add no test point.
Mirror `OK (skipped=12)`, static gate clean, manifest 273 files. CI on the
commit named in the pull request.

---

## 5a.3bd ONE BUILD FUNCTION, SO AN INSTALLER CAN BUILD THE KERNEL, D-236
## *(2026-11-08)*

*After 0.2.0, a toolbox updated with git, or installed or updated by
toolboxInstaller, has `csrc/` but no `gj_stepper` binary. Measured 2026-11-08:
NonGravForces' `DynamicsSourceMetamorphic` test errored with
`gjToolbox:native:notBuilt` until `buildtool mex` was run by hand.*

**D-236 THE NATIVE BUILD IS `gjToolboxBuild.buildMex`, AND `buildtool mex`
CALLS IT.** toolboxInstaller runs a package's build after its setup, but only
a function it finds inside the package folder, called with no arguments. A
`buildfile.m` local function is not such a function, and `buildtool` is a
MATLAB built-in, so the installer could not run the build at all. The body of
`mexTask` moved, unchanged, to `tools/+gjToolboxBuild/buildMex.m`: compile,
load, `checkNativeEntry`, one evaluation. `mexTask` now adds the paths and
calls it. Two callers, one definition, so the build the installer runs is the
one CI runs.

It lives in `tools/`, not `toolbox/`, because it compiles `csrc/`, which does
not ship in the `.mltbx`. An installer clone carries `tools/`, and
`gjToolboxSetup` puts it on the path. toolboxInstaller's `registry/odeSuite.json`
gains `"build": {"function": "gjToolboxBuild.buildMex", "style": "none"}` in
its own pull request. A machine without a C compiler gets a warning from the
installer and the same `gjToolbox:native:notBuilt` refusal as before.

`tNative.tTheBuildIsOneFunctionAnInstallerCanCall` [UNIT] asserts that the
function resolves inside the repository, takes no arguments, and that
`mexTask` calls it and compiles nothing itself. It compiles nothing: CI's
`buildtool mex` step does that before the gate.

*Count predicted before the run:* default 966 + 1 = **967**, `Full`
993 + 1 = **994**, 49 classes. Released as 0.2.1.

## 5a.3be THE GRADIENT CHECK PROBES THE CALLER'S STATE, D-237
## *(2026-11-18)*

*orbitIntegration's model mode builds its non-gravitational force from
NonGravForces' native source, whose density scale is defined only inside
the Swarm height bracket. `validateGradient` probed the fixed state
r = 1e6 [6.878; 1.234; -2.345] m, about 990 km up, where that source
refuses (status 20). The check then reported `gradientMismatch` for a
gradient that was never wrong (orbitIntegration PR #14, 377 of 378).*

**D-237 `gjToolbox.Dynamics` TAKES `ProbeState`, THE STATE [r; v] THE
PREPARE-TIME GRADIENT CHECK PROBES.** It is 2n x 1, it is checked at
construction (`gjToolbox:dynamics:probeState`), and it defaults to empty,
which keeps the built-in asymmetric probe bit for bit. The check itself is
unchanged: the same central differences, the same tolerance and floor
(D-102), the same 4n unbilled evaluations (D-55), at t = 0. Only the state
moves. A caller whose model serves only part of space passes a state it
serves, normally the arc's initial state; for a gravity field that is a
better probe than a synthetic state 990 km up, because it is where the
gradient will be used. A caller's state can be more symmetric than the
built-in one, so it can hide a transpose the built-in probe would show;
that is the caller's choice, stated in the help.

`tGjDynamics.tProbeStateValidatesWhereTheSourceIsDefined` [CONTRACT]: a
two-body source that refuses beyond 7.0e6 m fails the built-in probe and
passes at a served state, and a sign error is still caught there.
`tGjDynamics.tProbeStateOfTheWrongSizeIsRefused` [CONTRACT]: a 3 x 1 state
for a 3-dimensional source is refused, and the default is empty.

*Count predicted before the run:* default 967 + 2 = **969**, `Full`
994 + 2 = **996**, 49 classes. Released as 0.3.0 (MINOR: a new option).

## 5a.3bf THE VARIATIONAL COLUMNS NATIVELY, FROM A NATIVE GRADIENT, D-238
## *(2026-11-18)*

*orbitIntegration's P17 (20x for an integration with Phi at degree 250) needs the
transition matrix and the fit's sensitivities advanced in C: a native model's
acceleration was steppable natively, its variational columns were not, because
gjToolbox.modelVariational formed them in MATLAB and csrc/gj_native.h had no gradient.
The kernel's buffers also held 3 x 16, and a fit with a full accelerometer scale
carries 1 + 6 + 12 columns.*

**D-238 A NATIVE MODEL MAY PUBLISH A `NativeGradient` BESIDE ITS `NativeEntry`, AND THE
VARIATIONAL COLUMNS ARE THEN FORMED IN C.** The gradient is a SEPARATE struct
(`gj_native_gradient`, its own `GJ_NATIVE_GRADIENT_ABI_VERSION 1`) rather than new fields
in `gj_native_entry`, so every entry built against ABI 1 - NonGravForces' among them - is
unchanged. `csrc/gj_variational.{h,c}` is an adapter that IS a `gj_native_entry`: column 1
from the inner entry, then each carried column as `Gr * R + Gv * V`, then each forced
parameter column `+= Gp(:, pid)` - `VariationalSource.accel`'s arithmetic in its order,
with its window rule and its `withActive`. `gj_stepper` gains `varCreate`, `varActive`,
`varFree`, `varCount` (a registry: a foreign handle is refused, every adapter freed when the
MEX is cleared), `modelGradient` (the J2 fixture's partials, `gj_model_j2_gradient`, the C
twin of `referenceJ2`'s) and `gradient`. `DynamicsSource` gains `NativeGradient`,
`checkNativeGradient` and `declaresNativeGradient` (asked by the planner before prepare);
`VariationalSource` builds the adapter at prepare when its inner dynamics is native and
frees it at release; `modelVariational` keeps a native inner binding native; the planner and
`Dynamics` refuse a native variational run only when the source declares no gradient;
`coreStepNative` charges a native variational run as its MATLAB twin (the inner dynamics,
one column per evaluation); `propagate` releases the wrapper as well as the inner dynamics.
`GJ_MAX_NM` = 3 x 64 replaces the kernel's 3 x 16 buffers.

`tNative.tNativeVariationalEqualsTheMatlabColumns` [PRECISION]: the J2 fixture with its
gradient, Phi over 3600 s native against the MATLAB variational run of the same C model,
1e-12 relative, the orbit 1e-6 m, no adapter left behind.
`tNative.tNativeVariationalWithoutAGradientIsRefused` [CONTRACT], and
`tNative.tTheAdapterRefusesWhatItCannotServe` [CONTRACT].

*Count predicted before the run:* default 969 + 3 = **972**, 49 classes. Released as 0.4.0
(MINOR: new API).

## 5a.3bg THE SETUP SAVES THE PATH, UNLESS TOLD NOT TO, D-240
## *(2026-11-28)*

*toolboxInstaller (3.0.1) offers a "Save path (savepath)" tick box for the
packages whose setup takes a `Save` option, geoMap's and referenceSystem's
today. It passes setup options by name. gjToolboxSetup had no such option and
its help said it never calls SAVEPATH, so the installer could not offer the
box for odeSuite. The owner ruled on 2026-11-28 that gracefoReading,
odeSuite, lgdToolbox, lsqvce and timeSeriesPreparation all take `Save`,
default ON.*

**D-240 `gjToolboxSetup` TAKES `Save (1,1) logical = true`.** After the path
is complete, and before the help index, it calls `savepath`. A nonzero status,
or an error from `savepath`, becomes the warning `gjToolbox:setup:savepath` and
never an error: the path is set for the session either way, and a read-only
`pathdef.m` must not stop anyone from computing. Existing calls keep working;
what changes is that the bare `gjToolboxSetup()`, S3's first command included,
now writes `pathdef.m`. This replaces the help's earlier "it does NOT call
SAVEPATH" paragraph, which argued that a machine-global edit is the user's
decision, not the toolbox's. The installer's tick box is now where the user
makes that decision. CI's gate session passes `Save = false`, so a runner's
`pathdef.m` is never written. The installer's `registry/odeSuite.json` gains
`{"name": "Save", "type": "logical", "label": "Save path (savepath)",
"default": true}` in its own pull request.

`tSetup` [CONTRACT], a new class, four tests: the default calls `savepath`
once, `Save = false` never calls it, a status of 1 warns
`gjToolbox:setup:savepath` and still returns, and a non-logical `Save` is
refused. **No test writes the real `pathdef.m`.** Each test puts a stub
`savepath.m` first on the path, and a fatal assertion in the method setup
checks that `which('savepath')` is the stub before anything is called.

*Count predicted before the run:* default 972 + 4 = **976**, 49 + 1 = **50**
classes. Released as 0.5.0 (MINOR: a new option, and a changed default
behaviour of the bare call).

## 5a.3bh THE SETUP IS THE INSTALLATION, AND IT BUILDS THE KERNEL, D-241
## *(2026-11-28)*

*The owner deprecated toolboxInstaller on 2026-11-28, as "another layer of a
job that a git command is doing". Each toolbox's own setup now does the
whole installation, every option on by default, and all data follow one
convention (toolboxInstaller's `DATA_POOL_CONVENTION.md`, approved the same
day). The installer was the only caller of `gjToolboxBuild.buildMex` after an
install or update (D-236), so without this decision a `git pull` followed by
`gjToolboxSetup()` leaves the native binding refusing with
`gjToolbox:native:notBuilt`.*

**D-241 `gjToolboxSetup` TAKES `Build (1,1) string = "auto"`, ONE OF
`"auto"`, `"always"`, `"never"`, AND BUILDS THE NATIVE KERNEL ITSELF.** The
order is path, save, build, docs, report. With `"auto"` it asks the new
`gjToolboxBuild.mexState` whether `gj_stepper.<mexext>` is missing or older
than any `csrc/*.c` or `csrc/*.h`, and only then calls `gjToolboxBuild.buildMex`,
still the one definition of the build. All of `csrc/` counts rather than
buildMex's four translation units, so that the source list is not held twice;
an edit to `gj_bench.c` costs one unneeded rebuild, never a stale kernel.
Before building it asks the new `gjToolboxBuild.compilerName`; with no C
compiler selected the setup warns `gjToolbox:setup:noCompiler` and continues,
and a build that raises warns `gjToolbox:setup:build` and continues. Neither
is an error, for the reason D-240 gives for `savepath`: the path and every
MATLAB binding work without the kernel, and the native binding refuses on
its own with `gjToolbox:native:notBuilt`. With `Verbose = false` the build's
compiler output is captured by `evalc` and dropped; its warnings are not.

The setup now reports what it did: a second output `report` (`Added`,
`Saved`, `Build`, `BuildDetail`, `Docs`) and, with `Verbose`, one printed line
per step - `path`, `saved`, `build`, `docs`, `data`. The `data` line says the
toolbox reads and writes no data, which `docs/DATA_POOL.md` records:
sections 1 to 5 copied verbatim from the convention, section 6 "odeSuite
reads and writes no data". There is therefore no `DataPool`, `Fetch` or
`TestData` option.

CI keeps its `buildtool mex` step before the gate, so its setup call finds the
kernel current and builds nothing. **No test compiles.** `tSetup` puts stub
`gjToolboxBuild.mexState`, `compilerName` and `buildMex` beside its stub
`savepath`, first on the path, and its method-setup fatal assertion checks
`which` for all four; the real `mexState` is tested on a scratch tree.

`tSetup` [CONTRACT] gains eight tests: a stale kernel is built once by the
default, a current one is left alone by `"auto"` and built by `"always"`,
`"never"` skips a stale one, no compiler warns `noCompiler` and the later
steps still run, a failing build warns `build` and the report quotes its
identifier, an unknown mode is refused, and `Verbose` prints one line per
step while `Verbose = false` prints nothing, the build's own output included.
`tMexState` [CONTRACT], a new class, five tests: a missing gateway is stale, a
gateway older than a header is stale, one newer than every source is
current, an empty `csrc/` is not stale, and `compilerName` is a string
scalar.

*Count predicted before the run:* default 976 + 8 + 5 = **989**, 50 + 1 =
**51** classes. Released as 0.6.0 (MINOR: a new option, a new output, and a
changed default behaviour of the bare call).

## 5a.3bi THE TIMING TIER IS CALLED "speed", AND A PULL REQUEST GETS 8 MINUTES, D-242
## *(2026-11-29)*

*The owner approved toolboxInstaller's `PLAN_USER_DATA_LEAN_CI.md` on
2026-11-29: no toolbox downloads data, pull-request tests use committed data
only, every CI job takes 5 minutes or less, and the timing and full-data tiers
run only when started by hand, under the tag names `speed` and `realdata` in
every repository. odeSuite reads no data and has no download code, and its
timing tag already ran only on dispatch (D-224), so what changes here is the
name, the dispatch input and a hard stop.*

**D-242 THE TAG `perf` IS RENAMED `speed`; THE CI DISPATCH INPUT `full` BECOMES
`tier` (`fast` | `speed`); THE MATLAB JOB HAS `timeout-minutes` 8 FOR `fast`.**
Renamed, not aliased: the registry in `iKnownTags` is the single authority on
tags (D-212), and a second name for one tier would be a second row to keep in
step with the first. `speed` stays the one Full-only row, for the reason
D-212 gives. The 16 classes that carried `perf` (tAlternatives, tBatch,
tBudget, tCoeffTables, tInvariants, tIrkGauss, tJ2ReferenceArc, tMcpi,
tPerformance, tRat, tReseed, tRkn, tStep, tStormerCowell, tValidators,
tWorkPrecision; 27 points) carry `speed`, and the `[PERF]` markers in their
comments read `[SPEED]`. The `perf` mentions above this section are history
and keep the old name. The file `resources/perfBaseline.json` keeps its name:
it is read by path.

The fast tier is unchanged at 989 points: the last CI run before this change
(PR #94, run 46191956223) took 3.5 minutes for the MATLAB job and 162 s for
the gate, so no test leaves it. A pull request runs tier `fast`; a dispatch
with `tier = speed` sets `GJT_FULL` and runs the full set, with 20 minutes,
because the shared `matlab-local` workflow applies one timeout to the whole
job. odeSuite has no `realdata` tier: it reads no data (`DATA_POOL.md`
section 6). `DATA_POOL.md` sections 4 and 5 take the plan's text; section 3
is the convention's table and is updated in toolboxInstaller, not here.
`gjToolboxSetup` is unchanged and keeps the kernel build (D-241).

`tRunner` [UNIT, CONTRACT] asserts `speed` where it asserted `perf`: Full adds
exactly `speed`, an explicit `Tag = "speed"` wins over Full, and `speed` is
the only thing the default tier leaves out.

*Count predicted before the run:* default **989** (unchanged), **51** classes;
Full 989 + 27 = **1016**. Released as 0.7.0 (MINOR: no public function or
setup option is removed; `run_gjToolbox` lives in `tests/` and does not ship).

## 5a.3bj THE MEX CEILING IS PRINTED ONLY WHERE IT IS MEASURED, D-243
## *(2026-11-29)*

*D-109 recorded on 2026-09-14 that `tStep`'s speed-tier table printed a
"MEX ceiling" of 1.4e17, and asked: "give the ceiling a floor, or print
'unbounded' when the force model costs nothing, and say which". D-132 and
D-133 saw it again (7.5e16, and 7.6e16 against 2541 for the same two-body row
45 minutes apart) and held the fix out of round 4. On 2026-11-29 the local
`Full` run on 0.7.0 printed 5.7e16 and 5.5e16.*

**D-243 THE CEILING `us / (us - bare)` IS PRINTED ONLY WHEN THE REMAINDER
`us - bare` IS LARGER THAN A MEASURED RESOLUTION; OTHERWISE THE COLUMN READS
`unbounded`.** "Unbounded", not a floor: a floor would print a number that
nothing measured, and "no force-model cost the timer can see" is exactly what
the zero and two-body rows show. The resolution is measured on every run, not
assumed: the zero row is a second measurement of the bare loop, so
`|zero - bare|` is how far two runs of the same thing disagree, and
`microsecondsPerStep` now also returns the median absolute deviation of its
seven repeats, so each row adds its own scatter and the bare loop's. The table
prints the resolution as its last line.

The arithmetic moved into two static helpers of `tStep`, `mexCeiling` and
`ceilingText`, so it can be checked where the timings cannot be: the new
`tMexCeilingIsUnboundedBelowResolution` [UNIT] is in the default tier and
checks a quotient, a zero, a negative and an in-noise remainder, and both
spellings of the column. The two timing tests stay in the `speed` tier and
assert nothing new. No tolerance changed.

First run (R2026a, Windows): `zero 19.64 us 99.6 % unbounded`, `two-body
19.44 us 100.0 % unbounded`, `synthetic 100 us 139.09 us 14.1 % 1.16x`,
resolution 0.08 us drift and 0.44 us scatter. D-78's conclusion rests on the
last row, and that row is unchanged in kind.

*Count predicted before the run:* default 989 + 1 = **990**, **51** classes;
Full 1016 + 1 = **1017**; `tStep` alone with Full 19 + 2 = 21 (measured 21).
Released as 0.7.1 (PATCH: tests only, nothing that ships changes).

## 5a.3bk A THIRD MACHINE, AND WHAT "BITWISE" WAS A CLAIM ABOUT, D-244
## *(2026-11-30)*

*`run_gjToolbox` on 0.7.1, on a third machine - Windows, R2026a Update 5, the
same release as CI's runner `A8` - read `984 / 990`, `gate : NOT GREEN`: one
`tInterpolant`, one `tPrecision` and four `tRegression` tests. The same tree is
`990 / 990` GREEN on `A8` and on the development machine (Update 4, AMD Ryzen 9
7950X). Same code, same release, different CPU: configuration first, as the
diagnosis order says. This machine's `version('-blas')` reads MKL 2025.0.1
"CNR branch auto" - MKL chooses its kernels, and with them the summation order,
by CPU.*

**D-244 A FROZEN ANSWER IS HELD TO A ROUNDOFF BAND WHOSE TWO EDGES ARE
MEASURED; A BATCHED CALL IS MADE BITWISE BY CONSTRUCTION, NOT BY BLAS.** Three
findings, three repairs, and one of them amends D-220.

*`tInterpolant/tManyQueriesAtOnce` was a CODE defect.* `coreInterpolant`
contracted the window with `W * dQ`: a BLAS gemv for one query, a gemm for 17,
and on the third CPU the two kernels round differently (1 ulp, three of 17
queries). The vectorisation contract is bitwise, and it was only true where
both kernels happened to agree. The contraction is now an explicit loop over
the window, `Y = Y + W(:, i) .* X(i, :)`: elementwise operations are correctly
rounded per element, so column k depends on column k alone, whatever K is.
The help's ALGORITHM says so. Dense-output values move by ulps; no test
tolerance moved.

*`tPrecision/tTheBoundaryIntervalsAreNoWorseThanTheInterior` was a CRITERION
defect.* At order 10, h = 30 the interval errors are whole and half ulps of the
orbit radius (measured here: 2, 1, 1, 2, 1, 1, 0.5, 1 ulp), so every ratio in
the test is a ratio of small integers; the third machine measured the first
interval at exactly 3 against an interior spread of exactly 3, and a strict
`<` failed. "No worse than the interior" is `<=`. The budget did not move.

*`tRegression`'s four fixtures were a CRITERION defect, and this amends
D-220.* D-220 held the frozen answers bitwise "because that was measured" - but
what was measured was ONE machine, twice in a session and across `clear
classes`. It said nothing about a second CPU, and on one the answers moved:
the one-day position by 1.35e-7 m, velocity 1.4e-10 m/s, the five-day worst
energy drift by 1.03e-15, the one-orbit STM determinant by 8 eps, the
`stm+params` position by 1.35e-8 m (its parameter block stayed bitwise).
Making the arithmetic CPU-independent would mean taking every matrix product
in the stepping path away from BLAS, or `MKL_CBWR`, which must be set before
MATLAB starts and so cannot be the toolbox's to set. So each fixture is now
held to a band, and BOTH edges of each band are measured rather than assumed:

| Fixture | Band | Third CPU moved it | Smallest deliberate change moved it |
|---|---|---|---|
| one-day R | 1440 eps \|R\| = 2.2e-6 m | 1.35e-7 m (16 x inside) | Order 10: 1.9e-5 m (9 x outside) |
| one-day V | 1440 eps \|V\| = 2.4e-9 m/s | 1.4e-10 (17 x inside) | Order 10: 2.2e-8 (9 x outside) |
| five-day energy drift | 32 eps = 7.1e-15 | 1.03e-15 (7 x inside) | Startup onesided: 4.3e-14 (6 x outside) |
| one-orbit det(Phi) | 64 eps = 1.4e-14 | 1.78e-15 (8 x inside) | Order 10: 7.4e-12 (500 x outside) |
| stm+params R | 60 eps \|R\| = 9.2e-8 m | 1.35e-8 m (7 x inside) | Order 10: 7.6e-7 m (8 x outside) |
| stm+params block | 60 eps \|b\| = 9.4e-9 | 0 | Order 10: 1.0e-5 (1000 x outside) |

The trajectory bands are one eps per step relative to the frozen size; the two
scalars that are themselves roundoff (the drift, det - 1) get a fixed count of
eps in their own units, because a band relative to a roundoff quantity is a
band on its last digits. A one-ulp nudge to R0 moves the one-day position by
5.3e-7 m - inside its band, as roundoff should be. The fault injection is the
table: the band was checked silent on all five third-machine values and firing
on the Order 10 values. The procedure is unchanged: a fixture that leaves its
band moves only with a CHANGELOG entry.

*What this does not give:* nothing further on the three machines measured -
the third ran 0.7.2 GREEN on 2026-11-30, 990 / 990 (the 0.7.2 row). The
margins are 6 to 17 x on each side, measured on two
CPUs; a fourth CPU that differs more is a finding, not a reason to widen.

*Count predicted before the run:* default **990** (unchanged: no test added or
removed), **51** classes; Full **1017**. Released as 0.7.2 (PATCH: a shipped
function's arithmetic changes by ulps to keep its documented contract).

---

## 5a.3bl AFTER THE DATA-POOL ROLLOUT: ci-actions v1.6.0, AND THE REVISED CONVENTION TEXT, D-245
## *(2026-11-30)*

*The organisation's user-provides-data rollout (toolboxInstaller
`docs/rollout/`) is merged in all ten repositories. Its cleanup round pins
every repository to `astrobayer/ci-actions` `v1.6.0`, which passes the
organisation variable under its new name `DATAPOOL`, and brings sections 1
to 5 of `docs/DATA_POOL.md` to the convention as revised on 2026-11-30.
odeSuite reads and writes no data, so it has no pool fallback to remove and
no workaround for the old variable name.*

**D-245 BOTH WORKFLOWS PIN `astrobayer/ci-actions@v1.6.0`; `docs/DATA_POOL.md`
SECTIONS 1 TO 5 ARE THE REVISED CONVENTION, WORD FOR WORD.** `ci.yml`'s `local`
job calls `matlab-local.yml@v1.6.0` (was `v1.5.0`; the only change is that the
MATLAB session also sees `DATAPOOL`). `release.yml` uses
`matlab-release@v1.6.0` (was `v1.3.1`; that action's folder is identical in
both tags). `docs/DATA_POOL.md` loses the removed download functions
(`downloadEop`, `downloadKernels`, `fetchL1b`, `fetch*`): the owner column
reads "documents it", and section 4 names `referenceSystem.downloadData` as the
one download function. Its introduction points to the convention's new place.
Section 6 is unchanged. No MATLAB file changes.

*Count predicted before the run:* default **990** (unchanged), **51** classes.
No version step: like D-239, a change to CI and documentation ships nothing.

---

## 5a.3bm THE CONVENTION TEXT OF 2026-12-01: FILES STAY AS DOWNLOADED, D-246
## *(2026-12-01)*

*The organisation revised the data-pool convention once more: every file in
the pool stays exactly as it was downloaded (no unpacking, no renaming, no
sorting into day or month folders), and the readers open archives themselves,
extracting into `<pool>/cache/<toolbox>/`. odeSuite reads and writes no data,
so only its copy of the text changes.*

**D-246 `docs/DATA_POOL.md` SECTIONS 1 TO 5 ARE THE CONVENTION OF 2026-12-01,
WORD FOR WORD.** Sections 1 to 5 are replaced byte for byte by the revised
text; section 6 is unchanged (odeSuite owns and reads no product, so it has no
reader, catalogue or test to move to the new layout). The manifest is
regenerated. No MATLAB file changes.

*Count predicted before the run:* default **990** (unchanged), **51** classes.
No version step: like D-245, a change to documentation ships nothing.

---

## 5a.3bn THE INTERFACE REVIEW: NAMES A USER CAN GUESS, D-247 TO D-256
## *(2026-12-02)*

*A review of variable names, comments and the user-facing interface, asked for
by the owner on 2026-12-02, found the code readable and the `odeset`-style
names intuitive, and six places where a user could not guess right: option
names matched only in one capitalisation, an `Order` that is two less than the
convergence order, two integrators whose method parameter sat where every other
integrator takes its options, `Solution` fields named `Y` and `Yv`, a `Verbose`
option that a single arc never read, and an Earth `mu` assumed where the
dynamics may orbit something else. It also found comments that narrate this
toolbox's own earlier defects ("this used to ...") where they should state what
the code does now. The owner asked for the long-term answer: rename once, now,
while the only consumers are orbitintegration and NonGravForces (about 35 call
sites), rather than keep aliases. Consolidation stage (D-181): these are
interface corrections of existing functionality, not new features.*

**D-247 OPTION NAMES ARE MATCHED WITHOUT REGARD TO CASE, AND TAB COMPLETION IS
REAL.** `gjToolbox.Options` parses its name-value pairs itself (it accepts a
template object first, which an `arguments` block cannot), and matched them
with an exact `ismember`, so `Options(order = 10)` was refused while every
function with an `arguments` block accepts any case. `iParse` now matches with
`strcmpi` and stores the canonical name. The help claimed "gjToolbox.Options(
then Tab lists the options"; nothing provided it. `toolbox/resources/
functionSignatures.json` now does, and because it is a second list of the
option names, `tGjOptions/tTheSignatureFileNamesEveryOption` compares it with
`Options.defaults()` in both directions and runs `validateFunctionSignaturesJSON`
on it (rule R1).

**D-248 `Order` KEEPS ITS NAME; ITS HELP LEADS WITH "CONVERGENCE ORDER
Order+2".** `Order = 8` is "GJ8" in Berry and Healy and in orbitintegration's
own `arc.order`, so a rename would leave the literature and ripple into user
configuration files. The property text now opens with the convergence order;
the error message already stated it.

**D-249 `Startup = "centered"` IS ACCEPTED AND STORED AS `"centred"`.** One
spelling is stored, so every reader compares against one string.

**D-250 `Solution.Y`, `.Yv`, `.Columns`, `.Closed` ARE `RColumns`, `VColumns`,
`ColumnMap`, `ClosedWindows`.** `Y` conventionally means the whole state
vector; here it was the position of every state column beside `R`, the
position of column 1. `Columns` was what `Plan` calls `ColumnMap` (so
`sol.Columns.Columns` read as nonsense; it is now `sol.ColumnMap.Columns`).
`Closed` said nothing about what closed. Values and shapes are unchanged; the
`Solution` constructor's field names follow. No aliases: one name per fact.
The `Solution` PROPERTIES table now has one line per property and a NOTES
section for the detail that had made single entries 20 lines long.

**D-251 `Verbose` IS AN ARGUMENT OF `gjToolbox.propagateBatch`, NOT AN OPTION.**
`gjToolbox.propagate` and every alternative integrator ignored it (library code
does not print), and orbitintegration passed it on its main path believing it
did something. `Options(Verbose = ...)` is refused with `gjToolbox:options:value`
and a message naming `propagateBatch`; `propagateBatch(..., Verbose = true)`
prints one line per member. The batch-level agreement check now covers
`Parallel` alone.

**D-252 `altIrkGauss(dyn, tspan, r0, v0, opts, Stages = s)` AND `altMcpi(dyn,
tspan, r0, v0, opts, Degree = N)`.** The method parameter took the fifth
position, where every other integrator takes its options, and both functions
needed an `iRefuseSwappedArguments` guard because callers swapped them. The
options are now fifth and the parameter is a name-value argument. A NUMBER in
the fifth position is refused with `:arguments`, not read as a step size: a
call written for the old signature would otherwise run on a step nobody chose
with the default stage count or degree, silently (rule R4). The step-size
shorthand is gone from these two functions for that reason.

**D-253 `mu` IS NEVER SILENTLY EARTH'S WHERE THE DYNAMICS IS ARBITRARY.** The
rule: a function that IS an Earth model (`referenceTwoBody`, `referenceJ2`,
`referenceJ2Secular`, `referenceKepler`, `referenceInvariants`) keeps its
documented Earth constants as positional defaults - they are its definition. A
function that wraps or analyses an arbitrary dynamics cannot read its central
body and never assumes one: `modelEncke`'s positional `mu` is required (refused
with `gjToolbox:encke:osculating`, like `R0` and `V0`); `selectStep`'s `Mu`
defaults to empty, uses Earth's value and warns `gjToolbox:selectStep:assumedMu`,
as `invariants` has done since D-70.

**D-254 `propagate` REFUSES A `tspan` THAT IS NOT TWO FINITE TIMES**, with
`gjToolbox:propagate:tspan` and a message pointing at `OutputTimes`. A longer
vector is the `ode113` habit; it used to reach `corePlan`'s size validator and
fail with MATLAB's generic message naming the planner.

**D-255 A COMMENT STATES WHAT THE CODE DOES NOW AND WHY; ITS HISTORY IS HERE.**
Twenty-five "used to / until now / previously" passages in the shipped code were
rewritten to present tense with their decision numbers. Comparisons with the
predecessor v1.8 that motivate a design rule (R2's exact coefficients, the
relative startup test) stay. `propagate`'s "about 250 lines excluding help"
limit, which the file exceeded twofold, is replaced by what the file holds.

**D-256 THE PUBLIC/INTERNAL BOUNDARY IS RECORDED, NOT YET MOVED.** Every
`core*` function is public in the flat namespace, and orbitintegration calls
`corePlanGrid` (to build a `prepare` context outside `propagate`), `coreStep`
and `nativeStepper`; NonGravForces calls `nativeStepper`. Moving the kernels to
`private/` would break both, and odeSuite's own suite calls eleven kernels
directly about 140 times, which a `private/` folder would forbid. OWED, as its
own round: give the two needs a documented public form (a prepare context for
a span; whether the native stepper is available), migrate the siblings to it,
then decide how the kernel tests reach `private/` before anything moves. **Discharged by D-257 (5a.3bo), 2026-12-02.**

*Sibling migrations, in the same round, no compatibility shim:* each sibling
gets one pull request. NonGravForces' (one test reads the final position
through `sol.R`) works with every version. orbitintegration's stops passing
`Verbose` and reads Phi through `RColumns`/`VColumns`/`ColumnMap`, so it needs
0.8.0: MERGE ORDER odeSuite first, then orbitintegration, whose CI clones
odeSuite `main`. Reading Phi through `Solution.stm` instead would have worked
with both versions, at one node search per node - quadratic in the arc, too
slow for a month at 5 s - so the clean rename and a stated merge order win.

*Count predicted before the run:* default 990 + 7 = **997**, **51** classes:
`tGjOptions` +4 (`tNamesMatchWithoutRegardToCase`,
`tCenteredIsStoredAsCentred`, `tVerboseIsRefusedAndRedirected`,
`tTheSignatureFileNamesEveryOption`), `tBatch` +1
(`tVerboseIsTheBatchsOwnArgument`), `tGjSelectStep` +1
(`tAnOmittedMuIsStatedNotAssumedSilently`), `tGjPropagate` +1
(`tATspanOfOutputTimesIsRefusedAndRedirected`); two `tIrkGauss` tests renamed,
none removed. Full 1017 + 7 = **1024**. Released as 0.8.0 (MINOR, pre-1.0:
public names and two signatures change).

---

## 5a.3bo THE KERNELS ARE gjToolbox.internal, D-257 AND D-258
## *(2026-12-02)*

*D-256 left the public/internal boundary owed: every `core*` kernel was public in
the flat namespace, orbitintegration called `corePlanGrid` (to prepare a model
outside a run) and `nativeStepper`, NonGravForces called `nativeStepper`, the
README told users to call `gjToolbox.corePlan(...).summary()`, and the suite
called eleven kernels directly about 140 times. The owner: "D256 go".*

**D-257 THE ELEVEN `core*` KERNELS ARE `gjToolbox.internal.*`; WHAT A CALLER NEEDS
FROM THEM IS PUBLIC.** `coreEvents`, `coreInterpolant`, `coreLte`, `corePlan`,
`corePlanGrid`, `corePlanLayout`, `coreReseed`, `coreSmoothness`,
`coreStartup`, `coreStep` and `coreStepNative` move to
`toolbox/+gjToolbox/+internal/`, names unchanged, so every call reads
`gjToolbox.internal.coreStep` and says at the call site that it has no
compatibility promise.

*Why not `private/`, which D-24 named as the boundary:* a `private/` folder is
reachable only from its parent folder, and the kernels' own tests - the
precision evidence of L1-L6, about 140 direct calls - would have had nothing to
call. A test gateway that hands out handles to private functions would be a
public door with a different name. `+internal` is MATLAB's own convention for
"callable, not supported" (`matlab.internal.*`). **This amends D-24's "one flat
level":** the namespace is flat plus this one sub-namespace. D-24's reason for
flattening - a short name shadowing a built-in from every member - does not
apply to a sub-namespace, whose members are reached only qualified. `private/`
keeps what only its parent folder calls (the native MEX).

*The public forms*, static methods of the public `gjToolbox.Plan`, because both
are planning:
- `gjToolbox.Plan.preview(dyn, tspan, opts)` - the plan `propagate` would make:
  the model is prepared, planned against and released, never evaluated. The
  README's "see the cost before paying it" and two examples use it.
- `gjToolbox.Plan.context(tspan, opts, n)` - the struct `prepare()` receives,
  exactly as a run builds it, for a model prepared outside a run.
- `gjToolbox.nativeStepper` stays public: "is the native stepper there" is a
  caller's question.

*Checked, not maintained:* `+internal/Contents.m` is `help gjToolbox.internal`,
and `tContents` holds it to the same two rules as the public index; a second new
test refuses any example that calls `gjToolbox.internal`, since the examples are
what a user copies.

**D-258 THE SIBLINGS MOVE TO THE PUBLIC FORMS, AFTER THIS ONE.** orbitintegration
replaces `gjToolbox.corePlanGrid` with `gjToolbox.Plan.context` (one example,
three tests); its `nativeStepper` calls stay. NonGravForces calls only
`nativeStepper` and is unchanged. MERGE ORDER: this pull request first, then
orbitintegration's, whose CI clones odeSuite `main` - as for 0.8.0 (D-247..D-256).

*Count predicted before the run:* default 997 + 4 = **1001**, **51** classes:
`tPlan` +2 (`tPreviewIsThePlanARunMakesAndCostsNothing`,
`tContextIsWhatARunHandsPrepare`), `tContents` +2
(`tTheInternalIndexListsEveryKernel`,
`tTheExamplesUseOnlyThePublicNamespace`). Full 1024 + 4 = **1028**. Released as
0.9.0 (MINOR, pre-1.0: the kernels leave the public namespace).

*Two instruments had to follow the kernels, which is itself the finding they exist
for:* `units_audit.py` read `+gjToolbox/*.m` only and found 175 INPUTS/OUTPUTS
entries where it demands more than 200, and `doc_sync.py`'s self-test planted its
drift into the first source in sorted order, now `+internal/Contents.m`, a help-only
file whose page holds nothing to compare. The audit recurses; the self-test plants
into the first function or class. Both fire again (mirror 169 OK).

*Verdicts (local, R2026a Update 4, Windows):* the first run read 1000 / 1001 - a
CRITERION defect in the new `tPreviewIsThePlanARunMakesAndCostsNothing`, which
propagated the a = -r mock (1 rad/s) at a 60 s step, outside the startup's
contraction region (`gjToolbox:startup:noConvergence`); it now uses 0.1 s over 10 s.
Then `run_gjToolbox` **1001 / 1001** GREEN and `Full` **1028 / 1028** GREEN, both as
predicted, 51 of 51 classes, warning inventory none.

## 5a.3bp THE NUMERICS REVIEW'S CRITICAL FINDINGS, D-259 TO D-262
## *(2026-12-03)*

*A numerics review of `45478e1` (0.9.0) reported three silent wrong results inside
the documented domain and one untested path, each reproduced by a probe against an
exact solution. The owner: "Start the fixes". The review's other findings (N-004
onward, R-*, the rest of L-*) are NOT in this round.*

**D-259 A VELOCITY-DEPENDENT FORCE IS TESTED AGAINST ITS EXACT SOLUTION.** No test
drove a force that reads V, so three faults that cut the stepper to order 2 for such
a force - the predictor's velocity row (`bPredict` for `bPredictStep`), the
corrector's Vp contraction, and the startup's velocity sum (`aSummed` for
`bSummed`) - each left the 1001-point gate green. On the damped oscillator
x'' = -w^2 x - c x' (w = 2 pi / 5400 s, c = 2e-4 / s) they give 319 m and 1.8e3 m at
h = 60 s (order 8), against 6.5e-8 m and a measured slope of 10.3 for the real
kernel. `tStep` gains two [PRECISION] tests: the slope from h = 120 to 60 s at order
8 must exceed 8, and the error at h = 60 s must stay under 1e-6 m (15x the measured
value, 3e8x under a fault); and the error at order 12, h = 120 s (measured 2.0e-8
m, 8.1e3 m under the predictor fault) must stay under 1e-6 m.

**D-260 A LEAP SECOND COUNTS FROM THE END OF ITS INSERTION DAY.** MATLAB's
`leapseconds()` dates each leap second by the day it is inserted at the end of,
and `Grid.utcToTai` compared that date with `<=`, so the whole insertion day took
the new offset: TAI - UTC read 37 s from 2016-12-31 00:00 to 23:59:59, where IERS
Bulletin C says 36 s, a 1 s epoch error (about 7.6 km along-track in LEO). The
comparison is now `Date + 1 day <= epoch`. The same error had been invisible to
`tGrid`, whose epochs never fell on an insertion day; `tGrid` gains a [PRECISION]
test at noon and 23:59:59 of 2016-12-31 and 1972-06-30 and at the following
midnight, tolerance zero.

**D-261 THE SIDE BINDING FOLLOWS THE DIRECTION OF THE STEP.** D-218 nudged the
closing segment to t - 4 ulp and the opening one to t + 4 ulp. On a backward arc
the closing segment lies at LATER times, so both samples landed on the wrong branch:
0.45 m at h = -60 s and O(h^2), against 4.9e-8 m forward - D-218's "flat in h" held
forward only. `withBreakpointSides` now takes the sign of the step, and the closing
side is t - sign(h) delta, the opening t + sign(h) delta. A forward arc is unchanged
to the bit. `tGjPropagate` gains a [PRECISION] test: the backward arc through a
declared restart, against the exact piecewise solution, under 1e-6 m. The native
engine's handling of declared restarts is not checked here (the review's S-001).

**D-262 DENSE OUTPUT KEEPS ITS STENCIL ON ONE SIDE OF A DECLARED RESTART.** The M
nodes ending at the query's base node crossed every declared restart, so `eval` and
`OutputTimes` mixed accelerations from both sides of the jump in the M - 1 intervals
after it: 0.16 to 0.40 m at interval midpoints (order 8, h = 60 s), where the nodes
are right to 1e-8 m. The rule that already held the base at the arc's first node +
M - 1 now holds it at every restart node + M - 1, and the restart node's row in that
stencil takes the acceleration of the side it opens - read from the restart's own
stencil, stored as `Solution.Restarts` and carried by `append`. The node itself
still reports the closing side's acceleration, which is what the closing segment
integrated. A run without a declared restart is unchanged to the bit, and eval and
Output still agree to the bit (D-190). `tGjPropagate` gains a [PRECISION] test:
interval midpoints after a restart, by `eval` and by `OutputTimes`, under 1e-6 m.
*Not covered:* two restarts closer than M - 1 nodes, which the planner does not
refuse (the review's R-series); between them the stencil still crosses one of them.

*Count predicted before the run:* default 1001 + 5 = **1006**, **51** classes:
`tStep` +2, `tGrid` +1, `tGjPropagate` +2. `Full` 1028 + 5 =
**1033**. Released as 0.9.1 (PATCH: corrected results, no interface removed;
`Solution.Restarts` is a new read-only property).

*Measured after the fixes (order 8):* eval and Output after the restart 4.1e-08 m
at h = 60 s and 2.8e-09 m at 30 s, equal to each other to the bit; the backward arc
6.0e-08 m at h = -60 s and 3.8e-09 m at -30 s, and its false
undeclared-discontinuity flag gone (0 flagged, was 1).

*Every new test fault-injected in the same round* (a copy of the tree per defect,
the five tests run on each): the old `Grid.m` fails the leap-second test only; the
old side binding (`Dynamics.m` + `propagate.m`) and the old dense output
(`Solution.m` + `propagate.m`) each fail both restart tests; the three stepper
faults of D-259 - predictor velocity row, Vp contraction dropped, startup velocity
sum - each fail both velocity tests and nothing else.

*Verdict (local, R2026a Update 4, Windows):* `run_gjToolbox` **1006 / 1006** GREEN,
0 failed, 0 incomplete, 51 of 51 classes, manifest OK (285 files), static OK,
warnings none, 91.8 s, as predicted. Python mirror 169 OK (12 skipped), doc_sync
OK, units audit OK; `buildtool doc` regenerated `info.xml` and 71 pages.`
`run_gjToolbox("Full", true)` **1033 / 1033** GREEN, as predicted, 86.6 s.

*Verdict (CI, 2026-12-03):* run 47133966262 on `38512e3`, MATLAB gate on A8`
**1006 / 1006** GREEN, as predicted, 51 of 51 classes, warnings none, 164.9 s; static
gates + mirror and the theory build green. Merged as `b983630` (PR #109); the
release workflow published `v0.9.1`. The CI `Full` tier was not dispatched.

## 5a.3bq THE REST OF THE NUMERICS REVIEW, D-263 TO D-295
## *(2026-12-03)*

*After 0.9.1 the owner: "fix the rest". Every remaining finding of the review of
`45478e1` - High, Medium and Low - is in this round; the suspected ones (S-*) are
not, except S-004, which is the mechanism N-008 needs. SCOPE, FROZEN before any
code, with the decision each finding becomes:*

| Decision | Finding(s) | What |
|---|---|---|
| D-263 | N-004 | dense output in the arc's first M - 1 intervals |
| D-264 | N-005 | interpolant roundoff at orders 11-14 |
| D-265 | L-002 | the boundary-interval and event-timing tests |
| D-266 | N-007 | `referenceKepler` at negative dt and high e |
| D-267 | R-008 | `referenceKepler` Newton safeguarded |
| D-268 | R-009 | the hyperbolic starter's units |
| D-269 | R-012 | `referenceKepler` mu validated |
| D-270 | N-010 | `workPrecision`'s floor and its oracle |
| D-271 | N-014 | `referenceJ2Secular`'s stated accuracy |
| D-272 | L-003 | the J2 constant pinned by a test |
| D-273 | N-006 | `altIrkGauss` state update and its one-day claim |
| D-274 | R-003 | `altMcpi` stopping test |
| D-275 | N-009 | `altMcpi` accuracy table |
| D-276 | N-016 | `altMcpi` reports truncation |
| D-277 | N-018, N-019, R-007 (Stormer-Cowell) | IRK and MCPI help numbers; zero corrector passes |
| D-278 | N-008 (S-004) | Encke rectification accuracy |
| D-279 | R-001 | a breakpoint outside the span |
| D-280 | R-002 | backward centred StencilSpan |
| D-281 | R-004 | restarts that do not fit the stencil |
| D-282 | R-005 | `Solution.restart` start time |
| D-283 | R-006 (Solution, plan) | non-finite times |
| D-284 | N-011 | span misfit tolerance |
| D-285 | R-014, R-016 to R-019, R-007 (kernel) | kernel and grid input guards |
| D-286 | R-007 (Options) | corrector and budget options validated |
| D-287 | R-010 | `selectStep` recommends a runnable step |
| D-288 | R-011 | "stm+params" before prepare |
| D-289 | R-013 | `propagateBatch` row-vector state |
| D-290 | R-015 | `Budget.count` of a non-finite number |
| D-291 | R-020, R-006 (Options) | Order, CorrectorIters and OutputTimes types |
| D-292 | N-012 | invariant drift scale |
| D-293 | N-013 | `compare` on a backward arc |
| D-294 | N-015, N-017, N-020, N-021 | help corrections: events, reseed, LTE, coefficients |
| D-295 | L-004 | the gradient probe under "stm" |

*How:* six file groups with no file in common, each fixed in its own worktree and
merged here, one commit per decision. Every new test was run against the unfixed
source (or a planted fault where the finding was text) and failed there.

**THE DECISIONS, AS MEASURED (Tier A, R2026a Update 4, Windows).**

*Dense output.* **D-264:** `coreInterpolant` no longer runs Horner on the monomial
tables and differences them; it integrates each Lagrange basis function from the
base node by Gauss-Legendre quadrature, ceil((M+1)/2) points, exact for those
polynomials, the nodes and weights literals checked against 80-digit values, every
product in a fixed elementwise order (D-244 holds). On exact polynomials: r <= 2.5
eps and v <= 3.9 eps at every order, was up to 656 / 1540 eps at orders 11-14. The
tables stay the exact record and a test holds the quadrature to them. Dense output
moves by roundoff at every order (1 ulp at order 8, up to 6e-08 m at order 14);
nodes and A are bit-identical. **D-263:** the window is unchanged, the integral
starts from the stored node at or after the query rather than from the window's
far end; first-interval / interior ratio 0.72 / 0.65 / 0.56 at orders 4 / 8 / 12,
was 5.8 / 12 / 20. Storing the centred startup's pre-arc accelerations was
measured (12 -> 5.9 alone) and not taken. **D-265:** the boundary test now uses the
arc's own first and last intervals (0.60 and 1.00, was 12.2); event timing held to
the L4 1e-9 s (measured 9.1e-13 s; a planted 10 ns bias now fails).

*The oracles.* **D-266:** `referenceKepler` reduces by `round`, and g is
(sigma0 chi^2 C + r0 chi (1 - zS)) / sqrt(mu): energy drift at e = 0.9 8.3e-15, was
1.4e-12. **D-267:** Newton keeps a closed bracket and bisects when it leaves it: 0
refusals of 301 at e = 0.99 and 0.999 (were 27 and 6); the help's iteration counts
are the measured maxima (9 at e = 0.9, not 7). **D-268:** the hyperbolic starter's
denominator is sigma0 + sgn sqrt(-a)(1 - r0 alpha): 3 to 7 steps, no refusals (15 of
30 refused). **D-269:** mu is checked as in `referenceTwoBody`,
`gjToolbox:reference:mu`. **D-270:** the 2.6e-07 m "floor" of `workPrecision` was
`referenceKepler`'s own, from alpha = 1/a and the k P reduction rounded in double;
both are now carried in double-double and 1 - zS is formed as sin(sqrt z)/sqrt z:
one LEO day 2.0e-09 m from the 35-digit truth, 8.3e-16 on the 110-digit set. The
study's best point is 3.3e-08 m (order 10, h = 60 s); order 12 at h = 60 s is 6.6e-08
m, not the 3.3e-07 m it used to report. `referenceKepler` outputs move by at most
4.2e-13 relative, toward the truth. **D-271:** `referenceJ2Secular`'s node rate is
4.2e-3 to 4.7e-3 relative with osculating inputs and 5e-4 to 1e-3 with day-averaged
ones; the help says so. **D-272:** a test pins `referenceJ2`'s (mu, Re, J2) bitwise.
*Owed, not decided here:* the constants look like a mixed set (S-002: IERS GM and J2
with an EGM2008 radius) and the J2 citation may be wrong; checked from memory only,
so nothing was changed.

*The alternatives.* **D-273:** `altIrkGauss` carries [r; v] as hi + lo with a
two-sum: one LEO day 6.1e-07 m at s = 6, h = 60 s, was 2.0e-06 m. The claim 4.6e-07 m
is not met; the remainder is roundoff (it is not monotone in s or h, and a tighter
Newton tolerance changes nothing), and the help states 6.1e-07 m and a 1e-07 to
7e-07 m band. **D-274:** `altMcpi` also stops when two passes bring no new minimum
within 16 eps times the state scale (16 from the measured stall, 0.8 to 8.9 times the
scale over 1/8 to 1.1 periods and N = 12 to 128; a sqrt(N) floor has the wrong
shape): one period 26 iterations / 2524 evaluations, was 48 / 4658. **D-275:** the
table re-measured against a 60-digit Kepler truth: 7.3e-10 / 3.7e-09 / 7.3e-09 /
2.7e-08 m; the last row is the rounding floor. (That truth also shows the review's
35-digit LEO truth drifting by 4e-14 m/s.) **D-276:** `Diagnostics.LteMax` is the
largest |c_(N-1)| + |c_N| of the position expansion, m: 40 m for a true 1.67 m at
N = 12, 7.7e-09 m at N = 96. **D-277:** CorrectorTol outside (0, 1) refused by the
IRK and MCPI integrators; a Stormer-Cowell pass count that is not a positive integer
refused (MaxCorrectorIters = Inf used to hang); the symplectic defect is one ulp of
J, 2.2e-16; `mcpiTables`' condition number is that of P(2:end, 2:end).

*The planner and driver.* **D-279:** source breakpoints outside nodes 0..N are
dropped with their kinds (a source may declare a day's edges for a shorter arc);
those AT node 0 or N are kept, since the side binding reads them. **D-280:** the
centred StencilSpan is [min(tspan) - half |h|, max(tspan) + half |h|].
**D-281:** a restart needs M - 1 nodes before the next boundary or N, else
`gjToolbox:plan:restartSpacing` before any force evaluation. **D-282:**
`Solution.restart` refuses a span not starting at the node of `Sums.Node`.
**D-283:** non-finite times are outside: `solution:outside`, `plan:outputTimes`;
`eval([])` is 0-by-n. **D-284:** `stepsInSpan` tolerates 4 eps max|tspan| / |h|
steps, the roundoff of the span (a 2 ms misfit at 30 days is now refused). **D-285:**
`coreStep` refuses a LastNode past the grid and a corrector cap that is not a whole
number >= 1; `Grid` refuses a non-finite breakpoint and a NaN/NaT epoch
(`gjToolbox:grid:epoch`); `propagate` and `coreStartup` refuse an empty state; the
startup's non-convergence message counts its own evaluations.
*Owed:* a restart inside the startup's reach is still dropped silently (window
edges there are refused); `coreStepNative` has no LastNode check.

*Options and utilities.* **D-286, D-291:** `Options` refuses a CorrectorTol that is
not positive and finite, a MaxCorrectorIters that is not a whole number >= 1, a NaN
or negative MaxForceEvals, a non-real or non-double Order or CorrectorIters, and
non-finite OutputTimes. **D-287:** `selectStep` snaps every candidate to
arc / round(arc / h), scales the default steps with the arc when no period exists,
and validates Mu: the help example now runs. **D-288:** "stm+params" on an
unprepared dynamics is refused, `gjToolbox:variational:notPrepared`. **D-289:**
`propagateBatch` reads a 1-by-n row as one member, as `propagate` does.
**D-290:** `Budget.count` refuses a non-finite, negative or fractional increment,
`gjToolbox:budget:count`. **D-292:** `invariants` scales h's components by |h| and
the Laplace vector's by mu (drift 1.5e-15 on exact orbits, was up to 31); a new
`Scale` option for user quantities. **D-293:** `compare` fits on |t - t0|.
**D-294:** help: two crossings in one step are missed (coreEvents, Options);
"interpolate" refines and does not coarsen (coreReseed); the LTE factor at order 8
is 3.70 (coreLte); the top moment is a choice, the shipped rows Euler-Maclaurin's
(coeffGenerate). **D-295:** the gradient probe runs once per dynamics value.

*Count predicted before the run:* default 1006 + 85 = **1091**, `Full` **1118**, 51
classes. **The prediction missed by two:** the run counted 1089. The per-class
difference against 0.9.1's CI run accounts for every point; `tReference` gained 8
and not the 10 its group reported - the group's own list sums to 8. The prediction
was the reported total, not the list, and the list was right. Corrected: **1089**
default, **1116** `Full`.

*First merged run:* 1088 / 1089, NOT GREEN - `tEncke/tRectificationKeepsTheAccuracy`
(1.99e-06 m rectified against 5.63e-07 m unrectified, bound 2x). The two groups were
each green alone: D-278 was measured against the old `referenceKepler`, and D-266 /
D-270 changed the conic it re-osculates onto.

*Encke.* **D-278:** the suspected mechanism S-004 was WRONG - the top-row summed
coefficients equal the corrector rows, so the old re-seed was the startup relation.
What it was fed was the fault: the newest node's state, the least accurate one the
table holds (3.1e-08 m/s against 1.4e-09 m/s at the centred node, order 8, h = 120
s), frozen into each new conic. `rectify` now shifts the window by the conic
acceleration difference (formed through q and F(q), cancellation-free) and SHIFTS
the sums by the summed relations of that difference at the centred node, carried to
the newest node by their own recursion; each conic's energy gap at the centred node
is taken in double-double and applied to the velocity DIFFERENCE. Still no force
evaluation and no moved node; a force-evaluating startup at the node was measured
and is worse. Re-measured on the merged tree, after the interaction above: the
probe at order 10, h = 60 s, default Tolerance, 1.51e-07 m rectified against
5.63e-07 m unrectified (was 6.0e-06 m); order 8, h = 120 s, Tolerance 1e-4,
0.0349 m against 0.0211 m (was 0.438 m). The time reversal the first version needed
against the old `referenceKepler` is gone - with the new one it changed no printed
digit. `modelEncke`'s table is now Cowell / Encke default / Encke never rectified, as
12-orbit RMS; the "conic binds" claim is withdrawn. Non-rectifying Encke runs are
bit-identical. *Owed, for a decision:* at orders 2 and 4 rectifying at the default
Tolerance still costs a factor 12 and 5 against never rectifying; the default is the
owner's to choose.

*Verdict (local, R2026a Update 4, Windows), on the merged tree after the rework:*
`run_gjToolbox` **1089 / 1089** GREEN, 0 failed, 0 incomplete, 51 of 51 classes,
manifest OK (285 files), static OK, warnings none, 88.6 s, as corrected;
`run_gjToolbox("Full", true)` **1116 / 1116** GREEN, 93.9 s. Python mirror 170 OK
(12 skipped), doc_sync OK, units audit OK; `buildtool doc` regenerated `info.xml` and
71 pages. Every new test failed on its group's unfixed source; D-278's again on the
merged tree. Released as 0.10.0 (MINOR: new refusals).

*Verdict (CI, 2026-12-03):* run 47149767838 on `c0f32f3`, MATLAB gate on A8
**1089 / 1089** GREEN, 51 of 51 classes, warnings none, 176.6 s; static gates +
mirror and the theory build green. Merged as `db45e82` (PR #111); the release
workflow published `v0.10.0`. The CI `Full` tier was not dispatched.

*Also owed, found while fixing and outside the frozen scope:* `altMcpi` dense output
is about 20x less accurate than its nodes on period-long segments (6.2e-07 m against
2.7e-08 m; suspected `Ca` built from cos(i acos(tau))); the review's probe classes
whose expectations the decisions changed (D-271, D-275, D-288, D-289, D-292) and the
review's 35-digit LEO truth (4e-14 m/s drift) are scratch material, not in the
repository.

## 5a.3br THE OWNER'S RULINGS ON 5a.3bq, AND ITS LOOSE ENDS, D-296 TO D-302
## *(2026-12-03)*

*The owner, on the four decisions 0.10.0 left: "1 keep, 2 approved, 3 change the
default, 4 as proposed. Fix the loose ends".*

| Decision | Ruling or loose end |
|---|---|
| D-296 | `invariants`' `Scale` option (D-292) is KEPT. |
| D-297 | The J2 fixture's constants become ONE cited set, and the citation says which (S-002). |
| D-298 | Encke's default rectification Tolerance CHANGES, to a value chosen by measurement. |
| D-299 | A declared restart inside the startup's reach is REFUSED at plan time, as a window edge there is. |
| D-300 | `altMcpi` dense output on period-long segments (about 20x its nodes). |
| D-301 | `coreStepNative` refuses a LastNode past the grid, as `coreStep` does (D-285). |
| D-302 | The native engine's side of a declared restart on a backward arc (S-001). |

**AS MEASURED (Tier A, R2026a Update 4, Windows).**

**D-296:** nothing to change; the option stays as D-292 built it.

**D-297:** read from the source this time, not from memory: IERS Conventions
(2010) chapter 1, table 1.1 gives GM = 3.986004418e14 m^3/s^2 (TCG-compatible), a_E =
6378136.6 m and J2 = 1.0826359e-3, the latter two zero-tide (Groten 2004). The fixture
had EGM2008's 6378136.3 m beside IERS's J2, and its help credited that J2 to EGM2008.
`referenceJ2`, `referenceJ2Secular`, `csrc/gj_model.h`, the Python mirror, example 7
and D-272's pinning test now carry the IERS radius; J2 Re^2 moves by 9.4e-08
relative. Every J2 class, the native comparison (still 1.00 ulp) and `tRegression`
pass unchanged. Example 16's own two-body-plus-J2 function keeps its EGM2008 pair: it
is a consistent set and the page compares that model only with itself.

**D-298:** the default is **0.05** (was 1e-3), held once as
`EnckeSource.DefaultTolerance` and read by `modelEncke`. Measured over 1, 7 and 30
days on the twelve D-278 orbits against Cowell order 12 at h = 5 s (checked by
halving), sweeping 1e-4 to "never": never rectifying is 20 to 30x worse than 0.05 at
30 days; 0.05 beats the old 1e-3 by 2 to 16x everywhere except two cells (a tie at
order 12 over one day, on the reference's floor, and 1.2x worse at 8 / 240 s over 30
days, a step far too long for the order), and is within 2.4x of the best tolerance in
every swept cell. The best value drifts mildly with order (0.1 to 0.2 at low order,
0.03 at high), by at most 2x - not enough for an order-dependent default. It
rectifies about 2.4 times a day instead of 65, and a 30-day arc is about 28 per cent
cheaper in wall time. *Also measured:* at orders 10 and 12 on short steps Cowell beats
Encke by 2 to 5x over 7 and 30 days at every tolerance; the help says so.

**D-299:** a restart at a node in (0, reach] - reach max(C.nodes) centred, M - 1
one-sided - is refused with `gjToolbox:plan:restartInStartup` before any evaluation.
One at node 0 and an "interpolate" breakpoint inside the reach are kept. No existing
test declared such a restart. The new test fails on the old planner.

**D-300:** the cause was `mcpiTables` building T_i(tau_j) as cos(i acos(tau_j)): the
rounding of tau_j through acos, times i, gave entries up to 6.8e-14 off at N = 96,
systematically, and Tx Ca missed the identity by 7.5e-14. The table is now built
from the integer i(N - j), folded to [0, pi/4] before one rounding: residual 1.3e-15.
Between-node / node error: 22 / 12 / 22 / 14x before, 2.2 / 1.2 / 1.0 / 0.94x after,
for 1/8 to one period. The nodes move by rounding (P is built from the same table);
D-275's table is re-measured: 6.0e-10 / 2.1e-09 / 9.5e-09 / 2.1e-08 m, one period 24
iterations / 2330 evaluations. The Python mirror builds the table the same way with
its own code; D-205's warm-start figures did not move.

**D-301:** `coreStepNative` refuses a LastNode that is not a whole node or lies past
the grid, `gjToolbox:step:node`, as `coreStep` does.

**D-302 - S-001 WAS REAL, AND FORWARD, NOT BACKWARD.** The C arc evaluated the
closing restart node at exactly t, with no side at all; a model with H(0) = 1 then
gave the forward closing segment the post-step branch: 14.8 m at h = 60 s and 7.4 m at
30 s, O(h), where the MATLAB engine gives 6.4e-08 m. Backward was right only because
of that convention. The arc spec now carries [SideOpen SideClose SideSign], applied
in `arc_accel` exactly as `Dynamics.onOwnSide` applies them; `coreStepNative` reads
them through a new read-only `Dynamics.breakpointSides()`. Native now equals the
MATLAB engine to 1e-4 ulp at h = +-60 and +-30 s. A test-only native step model
(`gj_model_step`, the gateway's `modelStep`, `tests/nativeStepSource.m`) makes it
testable. Runs without restarts, and the MATLAB engine, are bit-identical.

**D-303 - FOUND, NOT DECIDED.** `Solution.eval` on an `altMcpi` solution interpolates
the segment-boundary nodes with the Gauss-Jackson stencil (D-207): on a day at 1350 s
segments `eval(40000)` is 1.5e+05 m off while `altMcpi`'s own dense output at that time
is 2.0e-06 m off - silently, before and after D-300. D-207 made eval work on Picard
runs on purpose (substitutability), so a refusal would amend it; the alternative is
to store the Chebyshev expansion in the Solution and let eval use it. The owner's.

*Also found:* the machine's saved MATLAB path (`toolbox/local/pathdef.m`) puts a
worktree at 0.9.0 (`.claude/worktrees/vigilant-payne-fcd9b8`) ahead of the
repository, and `gjToolboxSetup` skips folders already on the path, so a bare setup
here leaves that worktree first and builds ITS native kernel. Test verdicts were not
affected - every test class puts the repository's `toolbox` first through a
`PathFixture` - but the repository's kernel was not rebuilt for D-297's C change until
a run started from `restoredefaultpath`. Every run of this round's verdict does. The
saved path is the owner's to change.

*Count predicted before the run:* default 1089 + 5 = **1094**, `Full` **1121**, 51
classes: `tPlan` +1, `tNative` +2, `tMcpi` +1, `tEncke` +1. Released as 0.11.0
(MINOR: a changed default and new refusals).

*Verdict (local, R2026a Update 4, Windows, every run from `restoredefaultpath`):*
the first run read 1092 / 1094 - D-299's refusal fired before `altIrkGauss`' and
`altStormerCowell`'s own refusal of breakpoints, whose tests declared a restart at
node 2; on [0 600] at 60 s every restart is now refused by the planner, so those
tests declare an `interpolate` breakpoint (the integrators refuse any kind). Then
`run_gjToolbox` **1094 / 1094** GREEN, 51 of 51 classes, manifest OK (286 files),
static OK, warnings none, 89.5 s; `Full` **1121 / 1121** GREEN, 94.5 s; both as
predicted. Python mirror 171 OK (12 skipped), doc_sync OK, units audit OK.

*First CI run (47168362069 on `ddedf8c`): 1093 / 1094, NOT GREEN* -
`tMcpi/tTheAccuracyTableHolds`: one period at N = 96 took 30 Picard iterations on
A8 against 24 here, the error inside its band. That row is the rounding floor, and
the stagnation stop of D-274 fires where the passes' rounding lets it, which differs
between CPUs (D-244's lesson again). A CRITERION defect: the help now states the
iteration count there as machine-dependent (24 here, 30 on A8), and the test bounds
that row by the stall test's own 35; the three rows above the floor keep stated + 2.

## 5a.3bs THE REVIEW CLOSED OUT, D-304 TO D-310
## *(2026-12-03)*

*0.11.0 is GREEN on CI (run 47175598163 on the merge of `484ab38`, 1094 / 1094, 51 of 51
classes, warnings none, 180.3 s on A8; merged as `10121b3`, PR #113, released
`v0.11.0`). **CORRECTION, found in this round:** this entry first read `9cf6c0b` and
1095 / 1095. The owner merged #113 at 18:50 with its head at `484ab38`; the D-303 commits
(`d1b3f9c`, `9cf6c0b`) were pushed after the merge, so no CI run ever tested them and
`v0.11.0` does NOT contain D-303 - its record above still reads \"found, not decided\",
which is what shipped. The dispatched `Full` run on `10121b3` (47181030571) counted
1121 / 1121 GREEN, which is 0.11.0 without D-303's test, and exposed it: it was one
`tMcpi` test short of the local `Full` count. D-303 is carried into this round below.
LESSON: read the merge commit's content, not the branch head, before recording what a
release contains. The
owner, on what was left: "Fix all of it. The review shall be finished". SCOPE, FROZEN:*

| Decision | Item |
|---|---|
| D-303 | (carried in) `Solution.eval` refuses a Chebyshev-Picard solution - decided in 0.11.0's PR, released only now |
| D-304 | S-003: a fused source's evaluate, BoundGradient and the finite-difference Gv at a declared restart take the raw t, not the segment's side |
| D-305 | S-005: `LteMax` is a maximum over columns of mixed units |
| D-306 | S-006: RKN12(10)'s step floor and MCPI's 1e-9 s end slack at large time offsets |
| D-307 | S-007: what an event's `direction` means on a backward arc |
| D-308 | Encke at orders 10-12 on short steps trails Cowell by 2-5x over 7 and 30 days; the cause |
| D-309 | `altMcpi`'s warm-start saving stated for one configuration only |
| D-310 | the siblings (orbitintegration, NonGravForces) verified against 0.11.0 and fixed where it moved them |

*Not in this scope, and not review findings:* L11 and the consolidation stage's
section 7 checklist. *Housekeeping done alongside:* the machine's saved MATLAB path
(5a.3br) and the agent worktrees of 0.10.0 and 0.11.0; the CI `Full` tier,
never dispatched for 0.9.1 to 0.11.0, dispatched on `main` at 0.11.0 (run
47181030571).

**AS MEASURED (Tier A, R2026a Update 4, Windows, every run from `restoredefaultpath`).**

**D-303 (carried in from 0.11.0's PR, released only now):** `Solution.eval` refuses a
Chebyshev-Picard solution with `gjToolbox:solution:formulation`, fine segments
included, and points to `Options.OutputTimes` and `altMcpi`'s second output, which
answer from the expansion: on a day at 1350 s segments, at 40000 s, Output 2.05e-06 m
from `referenceKepler`, the old eval 1.51e+05 m. **Amends D-207:** a Picard `Solution`
is substitutable in every method but `eval`, and `tAlternatives` names that exception.
Storing the expansion so eval could answer from it is an L11 item.

**D-304 (S-003):** no pipeline was wrong, but `Dynamics.accelAndGradient` was: asked at
a declared restart with a side set it answered A 0.074 m/s^2 off on the fused path,
Gr and Gv on the wrong branch on every path, and the finite-difference gradient never
saw a side (`BoundGradient` holds a copy taken before any side is set; Gv was also
differenced at the raw t). Every pipeline happened to move t before calling it.
`accelAndGradient` now moves t once and hands it to all three; a fused source without
an analytic gradient is no longer fused (it raised `noGradient`). A test-only fused
source (`tests/fusedStepSource.m`) with an exact matrix-exponential Phi; the STM through
a restart is 5.4e-12 relative forward, 6.0e-12 backward, fused equal to unfused to the
bit.

**D-305 (S-005), a defect:** the parameter columns dominated the reported LTE - 3.0e-06
under "stm+params" against the trajectory's 5.2e-09 m. Both engines (`coreStep` and
the C step's gap loop) now take the trajectory column only; runs without variational
columns are bit-identical, and native and MATLAB `LteMax` agree to the bit.
`selectStep` and `propagateBatch`'s `WorstLte` now see the trajectory's error.

**D-306 (S-006), three defects:** (a) RKN12(10) applied its step floor to a step
clipped to a node, refusing a run a few ulp short of one (constructed by replaying the
controller); the floor now skips clipped steps and scales as
16 eps max(|t0|, |tN|, span, |h|). (b) Found while measuring: at a 1e8 s offset the state
advanced by h while t + h rounded, so the state's time drifted from t - 7.4e-05 m on a
LEO arc, 2.65e-04 m a day; an unclipped step is now the representable (t + h) - t
(exact by Sterbenz), 1.1e-08 m and 2.7e-06 m. (c) `altMcpi`'s dense range check had an
absolute 1e-9 s slack: at 1e8 s it admitted nothing past the ends, at 0 a query just
before t0 crashed with `MATLAB:innerdim`; it now uses `Solution.eval`'s rule
4 eps max(|t|, segment), and refuses NaN. MCPI's iteration is bit-identical at 1e8 s and
0. Adaptive RKN runs at offset 0 move at rounding level.

**D-307 (S-007), not a defect:** gjToolbox reads `direction` in INTEGRATION ORDER, as
`ode45` does (measured: on a decreasing tspan ode45 fires +1 where the value
decreases in time, and lists events latest first), on both engines. Documented in
`Options` and `coreEvents`, and pinned by a test that runs both directions against
ode45's crossing times and fails under either flipped convention.

**D-308, the cause found and fixed:** Encke's right-hand side depends on time through
the conic, so an error in any term built from r_ref is a force aimed at the conic's
position, not the orbit's; once the deviation is a sizeable fraction of the radius it
does work, and the error grows as t^2 to t^3 (never-rectified energy drift 2.7e-13 in
30 days, Cowell 1e-15). The two sources, each about 1e-16 relative:
`referenceKepler`'s evaluation, and a +6.3e-17 mean bias of `norm(rRef)^3`. Fixed
together (either alone does nothing measurable): `referenceKepler` finishes a closed
conic in double-double (one more Kepler correction, f/g and the state, rounded once;
every component now equals a 45-digit closed form rounded to double; open conics
bit-identical), and `EnckeSource` forms mu(r/|r|^3 - r_ref/|r_ref|^3) in double-double
about r = D + r_ref. Twelve-orbit RMS at 30 days, order 12 / 30 s: default 1.4e-04 ->
1.9e-05 m, never 4.8e-03 -> 4.7e-05 m, Cowell 3.0e-05 m; order 10 / 60 s: 1.6e-04 ->
3.7e-05 m against Cowell 8.9e-05 m. Encke now beats Cowell at high order over a month
and ties elsewhere; low orders unchanged; D-298's 0.05 is still within 1.4x of the best
tolerance. **COST:** one Encke evaluation 13.2 -> 32.7 us (2.5x), `referenceKepler` 1.8x
per time in a vector call, a 30-day probe arc 4.3 -> 9.3 s (Cowell 1.0 s). The oracle
moves by up to 8e-09 m on a LEO day; every Encke output changes. Also found: the
35-digit LEO "truth" in `tReference` / `tWorkPrecision` is 3.4e-09 m from the closed form
at one day (two 45-digit formulations agree); the 5e-09 m bound stands.

**D-309:** the warm start saves 0 to 9 per cent depending on segment length
(re-measured: 0 on a circular orbit; 1.95 / 2.32 / 2.59 per cent at P/4, P/2, P/8; up to
8.9 per cent at P/32; 4.5 to 7.6 per cent over an e = 0.7 day). D-205's 2484-vs-2550
pair was at P/8, not P/4. The help states the range.

**D-310, nothing to fix:** both siblings were run against 0.9.0 and 0.11.0 in scratch
clones with every other sibling pinned to its last green CI's SHA. orbitintegration
509 / 509 GREEN both, every tutorial number identical; NonGravForces 396 / 396 GREEN
both, every recorded bound identical, `gj_native.h` unchanged, its rhs MEX builds
against 0.11.0. *Found and NOT odeSuite's:* both siblings' `main` is red against
referenceSystem 7.0.0, released 2026-12-03 (orbitintegration 413 / 509: the renamed
`convertTimeScale` option `DeltaUt1` -> `Dut1`; NonGravForces 389 / 396: removed
`gpsNanoseconds` handling, `gpsNanosecondsToEpoch`, a narrowed `Resolution`, a removed
`quaternion` field); and the owner's pool holds dtm2020's licence as
`LICENSE_MCM_DTM.txt` where NonGravForces' build now wants `LICENSE`.

*Housekeeping:* the saved MATLAB path came back each session through toolboxInstaller's
`installed.json`, which had recorded five `.claude/worktrees` entries under odeSuite
(and two under lsqvce); those entries are removed (backup in the session scratch) and
`pathdef.m` saved clean, and a fresh MATLAB now resolves `gjToolbox` into the
repository. toolboxInstaller records any path entry under a package folder, worktrees
included - its own defect. Nine merged agent worktrees removed.

*Count predicted before the run:* against 0.11.0 on main (1094 default, 1121 `Full`):
+13 - `tMcpi` +3 (D-303, D-306), `tGjDynamics` +2, `tVariational` +2, `tNative` +1,
`tRkn` +3, `tEvents` +1, `tEncke` +1 - default **1107**, `Full` **1134**, 51 classes.
Released as 0.12.0 (MINOR: a refusal in `eval`, slower Encke, changed outputs).

*Verdict (CI, 2026-12-03):* run 47199453064 checked out the merge of `196c473`, the
head #114 was merged at (verified: `196c473` is an ancestor of the merge `001a42f`),
MATLAB gate on A8 **1107 / 1107** GREEN as predicted, 51 of 51 classes, warnings none,
195.9 s; static gates + mirror and theory green. Released `v0.12.0`. The `Full` tier is
dispatched on `main` (run 47202374749).

**D-311 THE OWNER'S RULING ON D-308's COST: THE PRECISION STAYS THE DEFAULT.** Asked
whether the double-double conic should stay the default or become opt-in with the fast
form as default, the owner: \"Keep the precision\". One Encke evaluation costs 2.5x what it
did (13.2 -> 32.7 us) and a 30-day arc 2.2x; in return Encke at orders 10 to 12 is 3 to 100x
more accurate over a month and beats Cowell there. No option is added: a fast form that
loses the order of a long arc is the defect D-308 removed, not a setting.

*THE REVIEW IS FINISHED.* Every finding of the numerics review of `45478e1` - N, R, L,
and the suspected S-001 to S-007 - is decided above (5a.3bp to 5a.3bs) and released in
0.9.1, 0.10.0, 0.11.0 and 0.12.0. What it left OUTSIDE odeSuite, for their own records:
orbitintegration and NonGravForces red against referenceSystem 7.0.0; the owner's pool
naming dtm2020's licence `LICENSE_MCM_DTM.txt`; toolboxInstaller recording worktree path
entries. What it left for L11: a Picard `Solution` storing its expansion (D-303).

---

## 5a.3bt THE CONVENTION TEXT OF 2026-12-04: ACX2 AND gracefoReading's DOWNLOADS, D-312
## *(2026-12-04)*

*The owner approved an amendment of the data-pool convention (gracefoReading's
HANDOVER O-20): section 3 names the GRACE-FO set `ACX2` (Level-1B
`<noLRI|LRI|ACX|ACX2>`, Level-1A `<noLRI|LRI|ACX2>`), and section 4 counts four
toolboxes with a download function, naming `gracefoReading.downloadL1b` and
`gracefoReading.downloadL1a`. odeSuite reads and writes no data, so only its copy
of the text changes.*

**D-312 `docs/DATA_POOL.md` SECTIONS 1 TO 5 ARE THE CONVENTION OF 2026-12-04,
WORD FOR WORD.** Sections 1 to 5 are replaced byte for byte by the amended text
(SHA-256 of the sections, by the convention's hash rule: `3beb0742...437e`, was
`b18fa2b0...0015`); section 6 is unchanged. odeSuite holds no digest of the text;
its only check of the file is the ship manifest, which is regenerated. No MATLAB
file changes.

*Count predicted before the run:* default **1107** (unchanged), **51** classes.
No version step: like D-246, a change to documentation ships nothing.

---

## 5a.3bu THE READABILITY REVIEW, D-313 TO D-325
## *(2026-12-04)*

*A readability and usability review of `main` at `55ea436` (0.12.0, after #115), run
with the `matlab-readability-review` procedure: every one of the 68 files under
`toolbox/+gjToolbox` read in full by five group reviewers, a mechanical pre-pass
(`checkcode -cyc`, identifiers raised against documented, section order, shadowing,
`requiredFilesAndProducts`), and every help EXAMPLE and the README quick start RUN on a
fresh path. The report (kept with the session, not in the repository) has 32 High, 35
Medium and 12 Low rows. Its headline: the code is consistent and validated, the TEXT is
behind it - 15 help EXAMPLEs fail as written, the README's quick start fails, about 25
help blocks or comments describe behaviour that has since changed, and four names
collide at the interface. The owner: "Fix all". SCOPE, FROZEN: every High, Medium and
Low row of that report, and the one defect it found outside readability that its own
text depends on (`buildtool coeff`, E-012). The other "outside this review" items are
numerical and are NOT in this scope; they are listed at the end of this entry for a
later round. Every change here leaves results bit-identical except where a decision
below says a refusal or a label changes.*

| Decision | Item |
|---|---|
| D-313 | The conventions as practised: the H1 form, the footer, what the help template binds |
| D-314 | The error-identifier rule, recorded |
| D-315 | Every help EXAMPLE runs, and a test makes it stay so |
| D-316 | Encke's osculation time is `ConicTime`, not `Epoch` |
| D-317 | One identifier per condition: five identifiers corrected or added |
| D-318 | Three names that said the wrong thing: `AccelFcn`, `scaleFloor`, `Stencil.Nodes` |
| D-319 | A Solution's labels: a Picard degree is not an order; `CondPhi` and `StartupNodes` everywhere |
| D-320 | The coefficient tables: one spelling, orientation documented, not reshaped |
| D-321 | Validation that refuses only what already failed or was wrong |
| D-322 | `propagate`'s calling forms, and which integrator takes a bare step |
| D-323 | The README is an entry point, not a status board; `buildtool coeff` works |
| D-324 | Structure: the long functions split, the copies made one, results unchanged |
| D-325 | Option names for anything new |

**D-313 THE CONVENTIONS AS PRACTISED.** The section 2.1 template writes the H1 line as
`%GJTOOLBOX.THING`; all 66 help blocks write `%THING`, which is what MATLAB's own
namespaced functions do and what `lookfor` and `help gjToolbox.thing` read. The
TEMPLATE is corrected, not the 66 files. D-20's footer names the model; 23 files say
`by Claude (Anthropic)`, because their authoring session did not record one. A model
name that was not recorded is not reconstructed: the footer names the model WHEN
KNOWN. The template's section order stands, with the optional sections placed as
practised: SYNTAX, INPUTS, OUTPUTS (classes: PROPERTIES, METHODS), OPTIONS, ERRORS,
WARNINGS, ACCURACY, ALGORITHM, LIMITATIONS, EXAMPLE, REFERENCES, See also. The
H1 line SAYS WHAT THE FUNCTION DOES (`lookfor` finds it); "THE entry point" did not.
A help block states the current rule and the current numbers; how it got there
belongs in the decision it cites, not in the help ("before D-308 ..." moves here).

**D-314 THE ERROR-IDENTIFIER RULE.** `gjToolbox:<area>:<reason>`, where `<area>` is
an AREA name (`dynamics`, `plan`, `grid`, `step`, `startup`, `solution`, ...) when
several files can raise the same condition, and otherwise the function's own name
(`altMcpi`, `workPrecision`). Both forms are in use, roughly half each, and both are
kept: renaming a shipped identifier breaks every caller's `catch`. One identifier names
ONE condition, and one condition has ONE identifier across the toolbox (D-317 applies
this).

**D-315 EVERY HELP EXAMPLE RUNS.** Fifteen EXAMPLE sections (eight public, seven
internal) failed when pasted unchanged - undefined `dyn`/`r0`/`v0`, a `'TAI'` time
zone the same help says does not exist, a matrix product of the wrong shape - because
nothing ran them: the gate runs `examples/`, `doc_sync` compares pages, neither
executes a help block. Each is rewritten to run from a fresh workspace, and a new
`[CONTRACT]` test class extracts the EXAMPLE section of every public file and every
`gjToolbox.internal` kernel and runs it in its own function workspace with figures
suppressed. An example that cannot run in the gate (it needs the built native kernel,
or it is a classdef body to be saved as a file) is listed in the test with the reason,
and the reason is checked (the kernel is reported absent, the text is a classdef).

**D-316 ENCKE'S OSCULATION TIME IS `ConicTime`.** `EnckeSource.Epoch` and
`modelEncke(..., Epoch = t0)` held a DOUBLE offset in seconds, while `Options.Epoch` and
the planner context's `Epoch` are a DATETIME (unzoned TAI). A user reading one passes
the other. The property and the option are `ConicTime`; `modelEncke` still accepts
`Epoch` for one release, warning `gjToolbox:modelEncke:epochDeprecated`, and
`EnckeSource.Epoch` stays readable as a hidden alias.

**D-317 ONE IDENTIFIER PER CONDITION.**
`gjToolbox:altIrkGauss:denseSpan` covered both "no dense output stored" and "query
outside the arc"; it becomes `:noDense` and `:outsideArc`, the two `altMcpi` already
uses for the same two conditions. `Solution.sensitivity` on a run without sensitivity
columns raised `solution:noStm`; it raises `solution:noSensitivity`. An incomplete beta
that does not converge in `invariants` raised `invariants:samples` ("fewer than three
samples"); it raises `invariants:betaInc`. A malformed `NativeGradient.StateSize` raised
`dynamics:nativeEntry` with a message naming `NativeEntry`; it raises
`dynamics:nativeGradient` naming the struct it came from. `Solution.export` to `.csv`
with a state of more than three components failed with a MATLAB indexing error; it
raises `solution:export` (one and two components export correctly and still do). An identifier cannot be aliased, so the old ones are gone; the
CHANGELOG lists them.

**D-318 THREE NAMES THAT SAID THE WRONG THING.** `FunctionHandleSource.Accel` (a
property) differed from `accel()` (a method) only by case: it is `AccelFcn`, with
`Accel` readable as a hidden alias. `EnckeSource.roundoffFloor` returns mu/|r|^2,
about 8.4 m/s^2 in LEO - a SCALE the rectification threshold is taken against, not a
roundoff floor: it is `scaleFloor`, with `roundoffFloor` kept as a hidden alias for
one release. The startup report's `Stencil.Offsets` held absolute NODE INDICES where
every other "offset" in the toolbox is seconds; it is `Stencil.Nodes` (internal), which
also makes `coreEvents`' statement that a stencil is a valid `Span` true.

**D-319 A SOLUTION'S LABELS.** A Picard solution carried `Sums.Order = 32` (the
Chebyshev degree) beside `Coefficients.Order = 8`; `Sums` carries `Degree` only and the
report prints "degree". `altRkn1210` labelled its interpolant coefficients
`"gjToolbox.rknData"`; they come from `coeffTables` and say `"gjToolbox.coeffData"`.
`Diagnostics.CondPhi` is documented as always present and now is, for every
integrator (NaN without columns). `StartupNodes` counts the nodes a run holds before
its first step; a self-starting integrator holds one, so `altIrkGauss` reports 1, as
`altMcpi` and `altRkn1210` do.

**D-320 THE COEFFICIENT TABLES.** `rknData` spells its provenance field `.Source`, as
`mcpiTables` does. Node and abscissa vectors keep their orientations (a row in
`coeffData` and `irkData`, a column in `mcpiTables` and `rknData`): each kernel's
arithmetic is written for its table, and reshaping a table to satisfy a convention
would move arithmetic for no reader. Each table's help now STATES its orientation, and
states which precomputed copies no kernel reads.

**D-321 VALIDATION THAT REFUSES ONLY WHAT ALREADY FAILED OR WAS WRONG.**
`EnckeSource`'s `mode` accepted `"drect"`, which `accel` read as direct and `gradient`
as derived - an inconsistent model, a wrong answer: it is validated. `Dynamics`'
`Budget = 42` failed later with `MATLAB:structRefFromNonStruct`, `evaluate`'s `want` read
a typo as "all": both validated. `invariants` parsed its name-value pairs by hand
behind a public `varargin` (against R8); each calling form is now validated by an
`arguments` block, and `Vectorized` is in SYNTAX. No input that worked before is
refused.

**D-322 `propagate`'S CALLING FORMS.** `propagate` accepts name-value options after
`v0` (`propagate(dyn, tspan, r0, v0, Step = 60)`); it always did and it is now
documented. The positional step `h` stays: L6.3 specifies it as the one shorthand, and
R8 forbids positional OPTION overloads, of which `h` is the single documented,
type-distinct exception. Of the alternatives, `altRkn1210` and `altStormerCowell` take
`h`, `altIrkGauss` and `altMcpi` refuse it (D-252); every alternative's help now says
which.

**D-323 THE README AND `buildtool coeff`.** Followed literally, the README's Install
added `toolbox/` and its Examples then failed (the examples folder was not on the
path); it named a `buildtool package` task and an `.mltbx` that do not exist
(distribution is GitHub only); and it restated the project status at "L0 to L6",
against rule 6. Install is `gjToolboxSetup(Save = false)` and comes first; the status
block points here. `buildtool coeff` called `coeffGenerate(tmp)` with a file path as the
MODE and failed with "Unknown mode"; it calls `coeffGenerate("write", Target = tmp)`.

**D-324 STRUCTURE, RESULTS UNCHANGED.** Functions above McCabe 15 are split along
their existing section breaks with the expressions moved, not rewritten:
`propagate`'s `iRun` (35), `Options.validate` (43), `coeffGenerate`'s `iValidate` (35),
`referenceKepler` (29), `coreStep` (24, whose pre- and post-loop blocks it shared by copy
with `coreStepNative`), `altIrkGauss`' `iRun`, `coreEvents`' `iCheckSpan`, `selectStep`,
`Solution.append`, `modelVariational`, and `mustBeDynamics` (whose L0 "degraded branch"
was dead). Five copies of `iTernary` and five of the default `mu` literal become one
each (`gjToolbox.internal.ternary`, `gjToolbox.internal.earthConstants`). Locals that
shadowed built-ins (`diag`, `cond`, `inv`, `open`, `floor`, `pi`, `single`, `path`) are
renamed. The evidence that nothing moved is the unchanged gate: every frozen answer and
every bitwise test passes untouched.

**D-325 OPTION NAMES FOR ANYTHING NEW.** Tolerances and caps are spelled five ways
(`Tol`, `Tolerance`, `CorrectorTol`, `GradientTolerance`, `RelTol`; `MaxIter`,
`MaxCorrectorIters`). The shipped names stay. A NEW option spells the quantity in full
(`Tolerance`, `MaxIterations`) with a qualifier in front where one is needed
(`GradientTolerance`).

*Outside this review, recorded for a later round (numerical, not readability):*
`coreReseed`'s "interpolate" keeps the old grid's Origin and Epoch on a new grid;
`corePlanGrid`'s `MaxColumns` ignores parameter columns; the planner's budget credits
only a "centred" startup; `coreEvents`' Brent returns an unconverged root silently at
MaxIter (now DOCUMENTED, D-315's text, not changed); `EnckeSource.gradient` bypasses the
breakpoint side (D-304); `FunctionHandleSource`'s size probe evaluates at r = 0;
`VariationalSource`'s `varFree` swallows every error; NaN parameter windows; the
joined `LteMean` unweighted; `iWhyNoContraction` comparing "auto" as text; `selectStep`'s
`startsWith('gjToolbox:startup')` prefix and its hand-copied cost model; `altMcpi`'s
dense output still using `cos(acos(tau)*k)`; the precomputed table transposes no kernel
reads; a plain `propagate` with a bare handle warning about an STM it does not compute.

**AS MEASURED (Tier A, R2026a Update 4, Windows, every run from `restoredefaultpath`).**
The five group reviewers fixed their own findings in five worktrees (`claude/rr-api`,
`-dyn`, `-kern`, `-alt`, `-coef`) on a shared base that did the cross-file renames
first (`Stencil.Nodes`, `scaleFloor`, the Picard degree, one `ternary`, one
`earthConstants`), so no two agents touched one file; the five branches merged
without a conflict. Every test that pins a number - frozen answers, restart bit for
bit, regression, precision, events, Encke, variational - passed UNCHANGED, which is
the evidence D-324 asks for; the agents also compared report text, joined arcs and
`referenceKepler` outputs `isequal` before and after their splits. Every new test was
fault-injected (fails on the base, passes on the fix); `tHelpExamples` failed on
exactly the fifteen examples the review found. Two D-317 identifiers have no test:
`invariants:betaInc` and `altIrkGauss:noDense` are unreachable through the public
interface (histories of 1e3 to 1e6 samples converge; asking for dense output stores
it), and are documented as guards. The mirror carried its own `"0.1.0"` and had
passed only because `versionInfo`'s help showed a stale banner with the same text;
it now READS the version from `versionInfo.m` (D-10). `buildtool coeff` regenerates
the tables bit-identically again.

*Count predicted before the run:* against 0.12.0 (1107 default, 1134 `Full`): +82 -
`tHelpExamples` +71 (one per help file, 70, and the discovery test; a new class, 52),
`tSolution` +2, `tEncke` +2, `tGjDynamics` +2, `tNative` +1, `tMcpi` +1,
`tStormerCowell` +1, `tInvariants` +1, `tRkn` +1 - default **1189**, `Full` **1216**,
52 classes. Measured: `run_gjToolbox` 1189 / 1189 GREEN, 52 of 52 classes, warnings
none, 104.4 s; `Full` 1216 / 1216 GREEN, 90.7 s; mirror 171 OK; `doc_sync` OK;
manifest 296 files. Both as predicted. Released as 0.13.0 (MINOR: identifiers
renamed, deprecations, refusals of input that already failed).

*Verdict (CI, 2026-12-04):* run 47250345127 tested `00783d9`, the head #117 was
merged at (verified: `00783d9` is an ancestor of the merge `078696b`). MATLAB gate on
A8 **1189 / 1189** GREEN as predicted, 52 of 52 classes, warnings none, 209.7 s;
static gates + mirror and theory green. Released `v0.13.0`. The `Full` tier is
dispatched on `main` (run 47252405884). *Numbering:* this round was first written as
D-312 to D-324 in 5a.3bt; #116 merged first with D-312 in 5a.3bt for the data-pool
convention, so this round moved to D-313 to D-325 in 5a.3bu before its merge (157
references in 67 files, all in this round's own text).

---

## 5a.3bv THE TRAJECTORY DOES NOT DEPEND ON THE COLUMNS THAT RIDE WITH IT, D-326
## *(2026-12-04)*

**The finding (Tier A, R2026a Update 5, Windows, `run_gjToolbox` 1188 / 1189, NOT
GREEN).** `tVariational/tLteMaxIsTheTrajectorysOnAVariationalRun` failed at its
`LteMean` check under "stm" and "stm+params" alike: 4.6266e-09 against 4.6303e-09 m,
8.0e-04 relative; `LteMax` held to the bit. The same head was GREEN on CI (A8, Linux)
and on Tier A under Update 4. D-305's oracle, "the same arc with no variational
columns, whose trajectory is the same to the bit", was held by the platform, not by
construction: a maximum taken before the first restart and a mean that moves after one
is what a trajectory perturbed at rounding level from the first restart on looks like.

**D-326 THE TRAJECTORY IS COMPUTED AS IF IT RAN ALONE.** Two places let column 1
depend on how many columns ride with it; both are removed.
(a) *The contractions.* `coreStep` (predictor and corrector), `coreStartup`
(`iContractPages`) and `coreReseed`'s interpolate seed contracted the window as one
BLAS product over n*m rows. MKL may choose its kernel, and with it the rounding of the
first n rows, by the row count - the effect `coreInterpolant`'s `iContract` already
records across query counts. Rows 1..n are now contracted by the same n-row product a
single-column run makes; at m = 1 nothing changes, to the bit.
(b) *The startup's stop.* `coreStartup`'s fixed-point iteration stopped on a residual
over every column, so a variational column still contracting iterated the trajectory
past the pass a single-column run returns at. Column 1 never reads another column;
once it meets the test on its own it is now held and the others iterate against it.
At m = 1 the two tests are one test.
The test now also compares `sol.R` across the three modes to the bit, ahead of the LTE,
so a recurrence names the trajectory rather than its symptom.

*Which of (a) and (b) moved the Update 5 run is NOT MEASURED* - the session that wrote
this had no MATLAB. The owner's local run on Update 5 decides it, and is owed: the
gate, and which of the two fixes the run needs.
*Not changed, same class, recorded for a later round:* `coreStep`'s
`CorrectorIters = "auto"` stop and its theta sample are maxima over every column (the
default is a fixed pass count, which is unaffected); the C kernel loops per element
and is not width-dependent.

*Count predicted before the run:* no test added or removed - default **1189**, `Full`
**1216**, 52 classes, unchanged from 0.13.0.

*Verdict (CI, 2026-12-04):* run 47300152085 tested `fdad171`, the head #119 was
merged at (verified: `fdad171` is an ancestor of the merge `d3498ba`). MATLAB gate on
A8 - R2026a Update 5, PCWIN64, the build the finding was made on - **1189 / 1189**
GREEN as predicted, 52 of 52 classes, `tVariational` 20 / 20, manifest 296 files,
warnings none, 209.1 s; static gates + mirror and theory green. *Still owed:* which
of (a) and (b) the Update 5 run needed - the CI run carried both - and the `Full`
tier on this head. No version change: the fix is recorded here, not released.

---

## 5a.3bw ONE JOB ON A8 PER PULL REQUEST, D-327
## *(2026-12-09)*

**The ask (owner, 2026-12-09).** "The work is consuming too many resources on
Github ... quick test rounds for the development with occasional in-depth rounds on
speed. The work shall be done on the A8 runner as much as possible." Measured across
the organisation: about 3750 billed hosted minutes in two weeks, against a free-plan
quota of 2000 a month. Every pull request here started three jobs - the hosted
`static` job, the hosted `latex` job and the A8 gate - and a hosted job is billed by
the rounded minute.

**D-327 THE STATIC GATES RUN IN FRONT OF MATLAB ON A8; THE THEORY DOCUMENT ON
REQUEST.** (a) `ci.yml`'s `static` job is gone. Its commands run, in the same
order, as the `script` input of `matlab-local.yml@v2.1.0` (Git Bash on A8, before
MATLAB starts): the manifest check and its self-test, `TestRepository`, the
documentation self-test, the whole mirror. numpy is the pinned one, in a venv per
run; the interpreter is the newest of 3.13 / 3.12 the py launcher has, else
`python3`, and the versions are printed. (b) D-25's escape hatch is kept inside one
job: `doc_sync.py` and `sync_header.py --check` write a marker instead of failing,
and the MATLAB command errors on it after the reference pages are exported, so a
stale page still reaches the artefact and the job is still red. `needs: static` and
`if: always()` went with the job they referred to. (c) `latex` (D-231, D-232) runs on
a dispatch with the new tier `docs` only. D-231's reason against a paths filter
stands; the check is behind a person asking, not behind a file pattern. A pull
request that changes `doc/` gets one docs dispatch on its branch before it is marked
ready. (d) The required check is `local / MATLAB local` alone (ci-admin
`settings/repos.json`).

**numpy 2.4.4 -> 2.5.5.** A8 has Python 3.15 only, and numpy 2.4.4 has no wheel for it
(the first real run failed building it from source). 2.5.5 has one; the mirror's 171 tests
pass on it (sandbox, Python 3.13). The pin moves; the oracle's numbers did not.

**What is given up.** A static failure is no longer reported in seconds from a
hosted runner: it is reported in the A8 job's first minute, after the queue. And
`theory.tex` is no longer compiled on every pull request.

**Verdict.** Local tier (sandbox, no MATLAB): manifest OK, mirror 171 OK, doc_sync
OK, header sync OK. CI on A8: open at the time of writing; the first run is also the
first time the venv is built on A8's interpreter.

## 5a.3bx THE COST TAG: DETERMINISTIC COST LAWS RUN ON EVERY PULL REQUEST, D-328
## *(2026-12-10)*

**The ask (owner, 2026-12-10).** ci-admin `docs/CI_GUIDE.md` D-27 across the
organisation: a test's tier follows from what it protects, not from its time; a
correctness test leaves the pull-request tier only if a fast test keeps its code path
at its tolerance. "Go" on the inventory, then "Go" on the proposal with its
recommended option (a), a new tag.

**What the inventory found.** D-212 already states the rule ("a slow-but-deterministic
tag does NOT belong here"), and "speed" is the only Full-only tag. But "speed" meant
"cost, in force evaluations first and seconds second" (tRunner's class map), so tests
that assert only force-evaluation counts, cost laws, memory arithmetic or a static scan
were tagged "speed" and ran on no pull request - the gap D-206 had already met once
(tRkn, tMcpi), closed then test by test. On `main` (9baf3cf) the speed tier held 27
tests and took 10.3 s on matthiaspc.

**D-328 "cost" IS A DEFAULT-TIER TAG FOR DETERMINISTIC COST LAWS; "speed" KEEPS THE
WALL CLOCK.** (a) `iKnownTags` gains "cost" (FullOnly false): "a deterministic cost
law: force-evaluation counts, memory arithmetic". (b) Sixteen tests move from "speed"
to "cost", unchanged except the class-map marker [COST]: tReseed (2), tPerformance (6:
the whole class, whose own rule is "every assertion below is on a count"),
tJ2ReferenceArc step 9, tIrkGauss, tRkn (2), tValidators/tValidatorsAreNotOnAPerStepPath,
tWorkPrecision/tTheDefaultStudyIsTheDeliverable, tAlternatives crossovers, tMcpi serial
cost. Three were found while building, beyond the 13 of the proposal - the
tAlternatives and tRkn crossovers and the tMcpi serial cost: they assert count ratios
with margins, and none reads a clock. (c) The eleven left under
"speed" read a clock. One of them, tBudget/tAmortisedCountingIsCheap, also asserts a
count; it names `tBudget/tCountAcceptsAnIncrement` as its representative.
(d) `repo_checks.speed_tier_findings` (TestRepository, so the static script runs it):
a "speed" test whose code makes an exact assertion (verifyEqual, verifyTrue, ...)
names a "% Representative: tClass/tMethod" outside the speed tag. On `main` it names
fifteen tests; on this tree none; its own test fires on five injected defects.
**Its reach, stated:** it cannot see a count claim made with verifyLessThan or
verifyGreaterThan (the tMcpi and tRkn crossovers were moved by reading, not by it).

**Counts.** Default tier 1189 + 16 = **1205**; speed 27 - 16 = **11**; Full 1216,
unchanged. `tRunner`'s tripwire literal names "cost".

**Verdict.** Static (sandbox, no MATLAB): manifest OK, TestRepository and the whole
mirror OK, doc_sync OK, header sync OK. matthiaspc (R2026a, a clone at 1e5e650):
`run_gjToolbox("Strict", true)` **1205 / 1205, GREEN**, 139 s; `Tag = "speed"`
11 / 11. CI on A8 (run 48624860669 on c46d93b, R2026a): **1205 / 1205, GREEN**,
the suite 237 s, the job 6:24 against D-27's 5-minute aim (6:03 before; reported, not
cut); the two new TestRepository tests ran in both static passes. No release: tests and checks only, the
version stays 0.13.0.

---

## 5a.3by ONE SETUP AND ONE TEST ENTRY POINT, NAMED AFTER THE REPOSITORY, D-329
## *(2026-12-11)*

**The ask (owner, 2026-12-11).** Across the organisation: "The setup of the various
repos is currently very confusing. Some do add path permanently, some download data,
some do testing, some have a data pool". Four rules, decided with the pilots
(gracefoReading 4.0.0, referenceSystem 9.0.0) and written down in ci-admin
`docs/SETUP_TEST_DATA.md` and `docs/CI_GUIDE.md` D-28: one `setup_<reponame>.m` and
one `runTest_<reponame>.m` in the repository root; no setup downloads; every function
takes absolute paths. "Go for odeSuite", the third repository.

**What the inventory found.** odeSuite already had one setup and one runner, no
download, no data, no environment variable and no preference (`docs/DATA_POOL.md`
section 6). What differed was the names, the place of the runner (`tests/`), the tier
switch (`Full`, a logical) and that the runner put `toolbox/` and `tools/` on the path
and left them there.

**D-329 THE SETUP IS `setup_odeSuite.m`, THE TEST ENTRY POINT IS
`runTest_odeSuite.m` IN THE ROOT, AND ITS TIERS ARE "fast" AND "deep".**
(a) `gjToolboxSetup.m` is renamed `setup_odeSuite.m` (`git mv`); options, outputs and
identifiers are unchanged. It gains the release check (`gjToolbox.versionInfo("check")`)
and the dependency check of the convention, on an empty table: odeSuite needs no other
toolbox. A failing row is `gjToolbox:setup:missingDependency`, raised before
`savepath`, build and docs; nothing is fetched. The check runs after the path is set,
because the release floor lives in `versionInfo` (D-10); the common text lists it first,
and `DATA_POOL.md` section 6 states the difference. The report has a `Needs` field and
the printed report a `needs` line and a `try` line. The repository root is put on the
path too, so both entry points are callable from any folder.
(b) `tests/run_gjToolbox.m` is renamed `runTest_odeSuite.m` and moved to the root.
`runTest_odeSuite(tier, Name, Value, ...)`: the tier is positional and optional,
`"fast"` (default, every deterministic tag of `iKnownTags`) or `"deep"` (adds
`speed`). `Full` is removed without an alias; an unknown tier is
`gjToolbox:runTests:badTier`. Pairs come in twos, so an odd argument count means the
first argument is the tier; `runTest_odeSuite("Suite", "tRat")` keeps working.
`Exit = true` ends MATLAB with status 0 for a green gate and 1 otherwise. The outer
call remembers the path, calls `setup_odeSuite(Save = false, RegisterDocs = false,
Verbose = false)` - so the kernel is built when it is stale - and restores the path it
found. S1 is unchanged in substance: one runner, one log, the same gate.
(c) `buildtool testFull` is `buildtool testDeep`; the CI dispatch tier `speed` is
`deep`, and the command passes the tier (`GJT_TIER`) instead of a logical
(`GJT_FULL`). The registry column `FullOnly` keeps its name: it is internal, and
renaming it would touch D-212's and D-328's text for no change in behaviour.
(d) The old names are retired in `doc_sync.py`'s list, so a source that still names
one is a red static gate. The scanners' root lists name both entry points.
(e) `docs/DATA_POOL.md` sections 1 to 5 are the common text of 2026-12-11, byte for
byte as in gracefoReading 4.0.0 (SHA-256 of the sections by the convention's hash
rule: `fe35e54b...5482`); section 6 says what of it has no counterpart here, and
carries the before/after table.

**The dependency check is tested here although the table is empty.** The pilots could
not exercise its error path (ci-admin `SETUP_TEST_DATA.md` section 5, "still open").
`setup_odeSuite('testHook', 'checkDependencies', rows)` runs the same function on rows
a test supplies; `tSetup` covers a toolbox that is missing, one below the minimum, one
at the minimum, two failing rows in one error, and the version comparison (2.10 above
2.9).

**Counts, predicted before the run.** Default tier 1205 + 15 = **1220** (tRunner + 7:
tier parsing 3, exit code 1, unknown tier 1, `Full` refused 1, the two entry points 1;
tSetup + 8: the six dependency tests, the unknown hook, the root on the path);
`speed` **11**, unchanged; deep **1231**; **52** classes.

**Verdict.** Static (sandbox, no MATLAB): manifest OK (296 files), TestRepository and
the whole mirror 173 OK, doc_sync OK and its self-test OK, header sync OK.
matthiaspc (R2026a Update 4, Windows, a copy of the branch in a scratch folder,
beside an installed 0.13.0 on the saved path): `runTest_odeSuite()` **1220 / 1220,
GREEN**, 52 of 52 classes, 127 s, the 11 speed points reported as not in tier;
`runTest_odeSuite("deep", "Strict", true)` **1231 / 1231, GREEN**, 113 s. Both as
predicted. After each run the path was the path before it and `pathdef.m` was
untouched; the log's `root` line names the scratch copy, so the copy under test won
over the installed one. CI on A8 (run 48802987960 on `17fd101`, R2026a Update 5):
**1220 / 1220, GREEN**, tier fast, 52 classes, the suite 218 s, the job 6:07 inside the
8-minute stop; both static passes and the mirror (173) green; 75 reference pages
regenerated after the gate, by the session's own setup call. The deep tier was not
dispatched on A8.

**MINOR, 0.13.0 -> 0.14.0.** The convention makes each conversion a major version;
this toolbox is below 1.0, where a breaking change is a minor step, as in 0.13.0.

---

**D-330 `docs/DATA_POOL.md` SECTIONS 1 TO 5 ARE THE COMMON TEXT AS AMENDED ON
2026-12-11 - 0.14.1.** Matthias, the same day, for every astrobayer toolbox: *"A
filename on the Matlab path shall be fine"*, files only. The first bullet of section 1
now reads: a function that reads a file is given its absolute path or a bare file name
that `which` finds on the MATLAB path (the current folder included); a name with a
folder part and a folder named relative stay refused. Nothing else in sections 1 to 5
changed, and they are byte for byte the text in gracefoReading 4.1.0 (SHA-256 by the
convention's hash rule: `2bc851fc...13f7`, replacing D-329's `fe35e54b...5482`).
odeSuite reads and writes no data (section 6), so no function changes and section 6
needs no edit. **PATCH, 0.14.0 -> 0.14.1:** documentation only.

`toolbox/info.xml` carries the version too, generated by `writeInfoXml` from
`versionInfo`; the first CI run (48851117936) failed `tToolboxMetadata` on the stale
copy, and it was regenerated - deterministic output, so the version line is the whole
difference. Recorded as a lesson: a version bump without MATLAB must regenerate every
file a generator stamps with it.

---

**D-331 THE COMMON REPOSITORY LAYOUT - 0.14.2.** Matthias, 2026-12-12, for every
astrobayer toolbox: *"Consolidate the file structure of each repo. They should be
similar for easy orientation"*, with the code root moved to `+<package>/` at the
root (ci-admin `docs/REPO_LAYOUT.md`). **This supersedes item 1 of the namespace
migration ("`toolbox/` stays")**: there is no `.mltbx` (D-182), so `toolbox/` as a
packaging root had no consumer left, and the property it stood for - nothing a user
needs reaches into `tests/` or `tools/` - is the one `tToolboxMetadata` checks, now
over `+gjToolbox/`. Moves (all `git mv`): `toolbox/+gjToolbox` -> `+gjToolbox`,
`toolbox/doc/html` -> `html`, `toolbox/info.xml` -> `info.xml` (help_location
`html`, from `writeInfoXml`), `toolbox/resources/functionSignatures.json` ->
`resources/` (MATLAB reads it beside the namespace folder), `csrc` -> `mex`,
`doc/theory.tex` -> `docs/src/`, `docs_src/MANIFEST.txt` -> `tools/MANIFEST.txt`,
`resources/perfBaseline.json` -> `tests/data/`, this document from
`GJT_Integrator_Handover.md`. Every scanner root `"toolbox"` is `"+gjToolbox"`;
every path fixture is the root. Earlier sections keep the paths of their day.
Checked without MATLAB: the manifest regenerated (`--check` OK), the mirror's
repository class 42 OK, `doc_sync`, `sync_header --check` and `make_doc_html --check`
clean (ten pages regenerated: their help named `csrc/`). **PATCH, 0.14.1 -> 0.14.2.**

**Verdict.** Static (sandbox, no MATLAB): manifest OK, doc_sync OK. No MATLAB run
here: nothing executable changed beyond the version literal; CI on A8 judges it.

---

---

## 5a.3bz EVERY OPTION THROUGH THE COMMON OPTIONS ENGINE, D-332
## *(2026-12-19)*

**The ask (owner, 2026-12-18).** Across the organisation: *"I wanted one single scheme for
all. It starts to become a confusing mix"*, then *"I want it applied to all repos"* and
*"Let's go for the three waves. It is worth the effort"*. The scheme is ci-admin
`docs/OPTIONS_STANDARD.md` (draft PR ci-admin #67): every public function with
name-value options takes them through the common options engine; odeSuite is in wave 1
(it depends on no other astrobayer toolbox).

**D-332 EVERY NAME-VALUE OPTION OF gjToolbox GOES THROUGH THE ENGINE - 0.15.0.**
(a) The common files are carried word for word from ci-admin `options/` (`PINS.txt`):
`+gjToolbox/private/optionsEngine.m` (engine 1.3.0 since the fifth run), `+gjToolbox/+internal/optionsEntry.m`,
`tests/tOptionsEngine.m`, `tests/tOptionsConformance.m`. odeSuite's own files:
`+gjToolbox/optionSet.m` (the front, `gjToolbox.optionSet(target, ...)`; not `options`,
which Windows cannot hold beside the class `Options`, owner's decision 18-Dec-2026
"optionSet everywhere"),
`+gjToolbox/private/optionsSchemas.m` (one schema per target), `tests/optionsFront.m`,
`tests/optionsExempt.txt` (empty: the kernels are in `+internal`, D-257, which the
standard leaves out).
(b) Eighteen functions and public methods are converted by ci-admin's
`convertToEngine.py` from their arguments blocks, so names, defaults, classes, sizes and
validators are those of 0.14.2: `Dynamics`, `FunctionHandleSource`, `Grid` and its four
static constructors, `altIrkGauss`, `altMcpi`, `coeffGenerate`, `coeffVerify`, `compare`,
`modelEncke`, `modelVariational`, `propagateBatch`, `referenceKepler`, `selectStep`,
`workPrecision`. Each takes pairs, a struct from `gjToolbox.optionSet(target)`, or both;
data given by name (handles, objects: `Dynamics`' `Budget` and `Phase`, ...) stay in a
local arguments block `dataArguments`; optional positional arguments before the options
(`modelEncke`'s `mu`, `altIrkGauss`' and `altMcpi`'s `opts`) are taken as the arguments
block took them (`leadingArguments`).
(c) `gjToolbox.Options` stays a class (it does work: the template copy, `epochDatetime`,
`correctorEstimate`, `disp`, and it is the carrier `Solution` stores), so the standard's
section 4 makes its CONSTRUCTOR follow the scheme: its options come through the engine
(target `Options`, written by hand), `Events` and `OutputFcn` are data, and the template's
values fill what a call does not give. `defaults()` reads the schema, which is the one
authority now. Its own checks (`validate`) stay, with their documented identifiers
`gjToolbox:options:order`, `:step`, `:tolerance`, `:epoch`, `:value`, `:handle`.
(d) **Names are exact (supersedes D-247's case-insensitive matching).** An unknown or
misspelt name is `gjToolbox:options:unknownName` with the nearest option named; the
case-insensitive `iParse` and the redirecting message for `Verbose` (D-251) are removed.
A value of another class is `gjToolbox:options:badType`. Every other identifier of
0.14.2 is unchanged.
(e) Positional arguments keep their arguments blocks; the six tests that expect
MATLAB's validator identifiers check positional arguments and are unchanged.
(f) The carried files follow the organisation's text, not this toolbox's rules: the
scanners (`gjToolboxBuild.listSourceFiles` and its mirror `repo_checks.list_source_files`)
leave them out, the reference pages leave out `private/` (as they always meant to: there
was no private .m file before), and the runner runs the two carried test classes whole in
every tier, because they carry no tag (the same file in every toolbox).

**Counts, predicted before the run.** Main `d898500` measured first on matthiaspc
(2026-12-18, R2026a Update 4): fast **1220 / 1220**, GREEN, 52 classes, 131 s. Branch:
fast **1263** = 1220 + 43 (`tOptionsEngine` 37, `tOptionsConformance` 6); the two renamed
tests in `tGjOptions` (`tNamesAreExact`, `tVerboseIsRefused`) keep the count; **54**
classes; `speed` 11, unchanged.

**First run (`78b4795`, matthiaspc): 1206 / 1265, NOT GREEN.** The count missed by two,
reconciled per class against main: `tHelpExamples` runs the EXAMPLE of every file of the
namespace and its `+internal`, so it gained `optionSet` and the carried `optionsEntry` (71
-> 73). The prediction overlooked that parametrisation. The failures: `coeffVerify`'s
target, whose name-value arguments are all data, was written as an empty `{}` instead of
`cell(0, 6)` (45 of 59; fixed in the generator too); `Contents.m` did not list
`optionSet`; the generated help entries lacked odeSuite's `[dims]`; `info.xml` kept
0.14.2; three tests expected the class's identifier for a complex or text value, which the
engine refuses first as `gjToolbox:options:badType`, and D-291's `int8(8)` for `Order` is
now taken exactly as 8 (tests updated to say so, (g) below); `tHelpExamples` ran the
carried `optionsEntry`'s template example (it now leaves the carried file out).
(g) **The engine does the class.** A complex or text value for a number is
`gjToolbox:options:badType` (was `:tolerance`, `:value`, `:order` or
`gjToolbox:selectStep:mu` for those inputs); a number of another class that converts
exactly is taken as the double, so `Order = int8(8)` is 8 (D-291 refused it because it
failed later under a foreign identifier, which it no longer can).

**Second run, predicted:** fast **1264** = 1220 + 43 + 1 (`tHelpExamples`: `optionSet`;
the carried file left out); **54** classes.

**Second run (`4177cec`): 1261 / 1264**, the count as predicted; three failures, all in
the help's bookkeeping: `Contents.m` gave `optionSet` another H1 than its file, the
internal `Contents.m` did not list `optionsEntry`, and `tContracts` found the engine's
identifier kinds documented but raised nowhere (the engine builds them from the prefix
and is left out of the sweep; the kinds are now a named exemption, as `gjToolbox:native:*`
is). **Third run (`cbf4d3f`, matthiaspc, R2026a Update 4, a scratch clone):
`runTest_odeSuite()` 1264 / 1264, GREEN**, 54 of 54 classes, warnings none, 251 s, as
predicted; `pathdef.m` untouched. Static (sandbox): manifest OK (305 files), mirror 173
OK, doc_sync OK, ci-admin `pinOptions.py --check`: the four common files equal the
originals. The deep tier was not run.

**The carried files moved on during wave 1** (ci-admin #67): `optionsEntry` 1.1.0 caches
the defaults of a call that gives no option (12 us instead of 0.7 ms, for small functions
in loops), and engine 1.2.0 admits an N-D array where a row's size is any and turns an
empty to its row's orientation, as arguments blocks do (`tOptionsEngine` + 1, 38). **Fourth
run, predicted:** fast **1265** (1264 + 1), 54 classes. **Fourth run (`cd3178e`,
matthiaspc, R2026a Update 4, a scratch clone): `runTest_odeSuite()` 1265 / 1265, GREEN**,
54 of 54 classes, warnings none, 209 s, as predicted; `pathdef.m` untouched. **Fifth run, predicted:** fast **1266** (1265 + 1: engine 1.3.0 and its carried test
`tAnEmptyDoubleIsTheEmptyOfTheClass`, ci-admin's standard as amended 2026-12-18; the retyping
of names declared without a class changes nothing here, every one of odeSuite's eight data
names is a handle, an object or a data struct). **Fifth run (`965d97a`, matthiaspc, scratch clone): 1266 / 1266, GREEN**, as predicted, 167 s. **Sixth run predicted:** **1267** (engine 1.3.1 and its carried test `tANameAndItsFormerNameAsPairsAreRefused`). **Sixth run (`8af455c`, matthiaspc, scratch clone): 1267 / 1267, GREEN**, as predicted, 166 s; `pathdef.m` untouched. **Seventh run predicted:** **1268** (engine 1.3.2: a scalar is expanded to a fixed size; one more carried test). Engine 1.3.3 added one more carried point (an unknown name of a target without options): **seventh run predicted 1269. Seventh run (`ebae2be`, matthiaspc, scratch clone): 1269 / 1269, GREEN**, 174 s; `pathdef.m` untouched. CI on A8 at `3c0a047`: 1268 / 1269, the one failure the new carried point itself (it compared a 1x0 with a 0x1 empty), fixed in `ebae2be`.

**MINOR, 0.14.2 -> 0.15.0.** Below 1.0 a breaking change is a minor step (as 0.14.0).

## 5a.3ca A COMMIT OF RECORDS ALONE SKIPS MATLAB, D-333
## *(2026-12-30)*

**D-333 `local` RUNS ON ci-actions v3.1.1 WITH `records-only`.** The owner, 2026-12-30:
"Merge and fix all of it", on the finding that odeSuite was the one toolbox whose
pull-request job was still on v2.1.2. (a) A commit that changes only `HANDOVER.md`,
`CHANGELOG.md` and `tools/MANIFEST.txt` since MATLAB last ran green on the same pull
request runs the static script and skips MATLAB; the job still reports. `actions: read`
is granted for the look-up. (b) **A MATLAB test does read the handover here**:
`tExternal.verdictIsRecorded` looks up the two cross-validation figures. The mirror's
`TestRepository` now makes the same check in the script, with the figures read from
`tExternal.m`, so a records commit that loses them is still red. The manifest is verified
by the script (`make_manifest.py --check`), and so is that both files exist. (c) The
documentation gates' marker (D-327 (b)) is judged by the MATLAB command and therefore not
on a skipped run; none of the three files is an input of those gates, so the verdict of
the green run stands. CI only: no version change.

**Predicted.** Fast **1280**, unchanged; the mirror one test more.

**Verdict.** Local (matthiaspc, scratch clone, no MATLAB): manifest OK, mirror 174 OK (12
skipped), doc_sync OK, header sync OK; the new check is red with a figure removed. CI on
A8, run 52782490315 on `e0d2b7e`: **1280 / 1280, GREEN**, as predicted, 55 of 55 classes,
job 7 min 11 s. This paragraph is the records-only commit of #133: its own run shows
whether MATLAB is skipped.

**D-334 A CHANGE OF SLOPE IS CARRIED AND CORRECTED: THE BREAKPOINT KIND "kink" - 0.17.0.** The
owner, 2026-12-31: "fix the integrator restarts in odeSuite too", on routeB's closed loop without
noise, whose error came from the restarts at the knots of the empirical accelerations.

*Measured first.* Bender's lower pair (397 km, field to degree 120, h = 5 s, order 8), knots with
values held at zero, against the same arc without knots, 6 h: 1.72e-7 m and 1.94e-10 m/s with knots
every 30 min, 8.7e-8 m every 2 h. A restart converges, but on a one-sided stencil, whose truncation
differs from the running table's and stays in the orbit. The knots are restarts because D-187 makes
every window edge one; for a hat, which is zero at the edges of its support, nothing jumps there.

*What was tried and rejected.* Carrying the table as it is (a second `"interpolate"`). Exact while the
acceleration is zero, and wrong as soon as it is not: at h = 5 s with knots every 30 min, 8.5e-6 m at
1e-7 m/s^2 and 7.0e-6 relative in the sensitivities (at h = 60 s 7.4e-3 m at 1e-6 m/s^2, 2.7e-3). A
closed loop without noise would not have shown it.

*The rule.*
1. A source declares `"kink"` and implements `kinkChange(t, r, v, tKink)`: the force formula that holds
   after the knot minus the one before it, evaluated at any t, and the same of Gp. It is zero at the
   knot; a source for which it is not is refused (`gjToolbox:reseed:kink`), one without the method
   before the run (`gjToolbox:plan:breakpointKind`).
2. `coreReseed("kink")` solves for the correction dA of the M-1 past accelerations:
   dA = D + a(R + dR) - a(R), dR and dV being what dA sums to with the state at the knot kept. The sums
   are linear, so they are corrected by those of dA. Everything is a difference: with D = 0 nothing
   moves, not by a bit.
3. A column that opens starts from a zero table and zero sums, its exact past, before the correction.
4. In placement, dense output and the smoothness monitor a kink is treated as a restart.
5. A window edge its source declares a kink stays one; every other edge is a restart (D-187).

*Measured after.* The Bender case: 0 m and 0 m/s, both spacings. `hatDynamicsSource`, against h/4 with
restarts: at h = 5 s sensitivities 5e-14 relative at every amplitude, as a restart; at h = 60 s 7.7e-10
and 1.4e-6 m, the smooth arc's own truncation. Cost at h = 5 s: 40 evaluations a knot (four passes)
where a restart adds 43; none where nothing changes. What is left out is the change of the
gradient's formula in the columns, second order in an empirical acceleration.

**Predicted.** Fast 1280 + 13 (`tKink`) = 1293. **Missed by two**: `tHelpExamples` has one point per
help block, and `stencilSums` and `stencilContract` are two new ones. Corrected: **1295**.

**Verdict.** Local (matthiaspc, scratch clone, R2026a, every class in a run of its own, four at a
time): **1295 / 1295**, 56 of 56 classes. `tMcpi` and `tStormerCowell` were red on the manifest in that
round, because a class running beside them in the same folder injects its faults into the tree; alone
both are GREEN. Manifest OK, mirror 174 OK (12 skipped), doc_sync OK, header sync OK. CI on A8,
run 52885081604 on `e37fc5d`: **1295 / 1295, GREEN**, 56 classes, warnings none.

## 5a.4 Errata found while building L0

1. **The structural lint mis-parsed `[a(1) '...']`.** The transpose-versus-string heuristic treated a
   quote after `)` as a transpose even when separated by a space, swallowed the rest of the line and
   reported false bracket imbalances. Rule now: *a quote preceded by whitespace opens a character
   literal.* That is what MATLAB does inside `[ ]`, and it is the case a naive implementation always
   gets wrong.
2. **`tGjVersion` contained a literal `9.9.9`** in the fixture it plants for the version scan — so the
   scan would have flagged the very test that proves the scan works. The literal is composed at run
   time with `sprintf` now, the file stays clean, and a second test proves the documented opt-out
   marker suppresses a finding. Both directions of the rule are covered.
3. **The first real MATLAB run died in the instrumentation, before a single test ran.**
   `iArmToolboxWarnings` called `strncmp(id, prefixes, lens)` with a *vector* of prefix lengths;
   `strncmp` requires a scalar length. Three things were wrong, and only one of them was the typo:
   the predicate was buried inside a state-mutating helper and so unreachable from `tRunner`; nothing
   in the Python mirror can catch a MATLAB API-semantics error; and a failure in a step that merely
   *observes* the run destroyed the whole round, log included. Fixed on all three counts - the
   predicate is now the pure `iIsProjectWarning`, reachable through the test hook and covered in both
   directions; the comparison uses `startsWith`, which takes a pattern list and needs no lengths; and
   every instrumentation step now runs through `iAttempt`, which records a failure, steps over it and
   turns the gate red instead of ending the run. **Rule: instrumentation may cost its own output, never
   the record.** Two neighbouring defects surfaced in the same audit - the log asked the
   help-conformance table for a `Warning` column that is named `Warnings`, and `datetime` was given a
   `z` format character without a time zone, which is an error rather than a silent drop. Both were on
   paths the first run had not yet reached.
4. **Two defects the first green-ish run exposed, both in the *acceptance* direction.** `Budget`
   listed its validators as `{mustBeNonnegative, mustBeNonNan}`; validators fire in order and NaN also
   fails `mustBeNonnegative` (`NaN >= 0` is false), so a NaN ceiling was rejected with the message
   "Value must be nonnegative" - true, and useless to the reader. Order swapped. Worse,
   `mustBeDynamics` accepted the string `"kepler"`, because `isobject` returns **true** for a string:
   MATLAB's fundamental types are objects too, so `isobject` is not the test it looks like. The
   degraded branch now names and refuses the container types explicitly. Both were tests that *should*
   have failed and did - the value of writing the rejection cases, not only the acceptance cases.
5. **The perf run was NOT GREEN for a warning nobody needed to act on.** `timeit` warns when the thing
   it measures is too fast, which `mustBeStateVector` is. The warning is honest, but it was expected,
   and the project's own rule says a test that raises a warning on purpose turns it off for its own
   duration with an `onCleanup` restore. Left armed, it would have trained the reader to ignore the
   warning inventory - which is the one thing that inventory cannot survive.
6. **The namespace migration broke the version scanner, in exactly the way the migration itself
   predicts.** MATLAB builds a path from *separate* quoted arguments, `fullfile(root, 'toolbox',
   'gjVersion.m')`, so a bulk rename that rewrites dotted *names* rewrites those arguments too - and
   produced `fullfile(root, 'toolbox', 'gjToolbox.versionInfo.m')`, a path that is syntactically
   perfect and points at nothing. The one file allowed to carry a version literal stopped being
   excluded, so `buildtool check` and `tVersionInfo` both failed on `versionInfo.m` itself. The Python
   mirror had the same exemption written a second time, as a path, and *that* one was corrected during
   the migration - which is precisely why it passed while MATLAB failed. Two things now stop this
   recurring: `path_literal_lint` reports any `fullfile` literal chain that misspells a file which
   exists in the tree, and a test asserts that the MATLAB exemption and the mirror exemption resolve to
   the same file. Both are proven live by planting the defect that actually shipped.
7. **Nine shipped coefficients were silently corrupted by MATLAB's literal parsing**, and how it was
   found is the whole argument for D-29. The symptom was the smallest available: five one-ulp
   disagreements at order 14 between the stored double and the conversion of the stored rational. The
   numerators were 48-52 bits, well inside a double, so the CONVERSION could not be at fault - the
   rationals themselves differed. MATLAB parses a numeric literal as a double before `int64()` sees
   it, and the 54- to 59-bit numerators were rounding on the way in. Nothing else in this project could
   have caught it: the generator is exact, the reference is exact, the Adams-Moulton oracle passes and
   the row sums are exact, and the table still shipped wrong, because the corruption happened between
   the file and the workspace. It took a test comparing two representations of the same number, and
   that test exists only because the rationals are stored as DATA. A comment cannot be tested.
8. **The container tree was silently overwritten a THIRD time, mid-diagnosis, and it cost two wrong
   diagnoses.** While chasing a failing dense-output test, the authoring tree's
   `coeff_reference.py` acquired an edit nobody in the session made: the interpolation check's
   interval changed from `[0,1]` to `[top-1, top]`, and seven other files changed with it. The CI had
   run the COMMITTED code; the debugging ran against the altered one. On that basis the check was first
   declared **vacuous** - it was not - and then the diagnosis was reversed on a second misreading. Both
   claims were made to the reviewer before `git status` was consulted. **A tree is not evidence until
   it is compared with what was committed**, and the cheapest instrument in the project, `git status`,
   would have shown it in one command at any point. `git checkout -- .` restored it and the analysis
   closed in minutes.
9. **The container tree was silently overwritten twice** during authoring: `.m` files were replaced by
   a foreign implementation carrying a different UUID and different local-function names, and one of
   the intruding `buildfile.m` variants called `run_gjToolbox("Tags","all")` — an option that does not
   exist. It was caught only because the Python mirror asserts that the mirror's metadata literals
   appear in the MATLAB source. This is the same class of failure as a lossy zip transfer, and it is
   why D-23 exists. **A tree is not trusted because it looks right; it is trusted because it
   verifies.**

---

---

## 6. Progress tracker

**CONSOLIDATION STAGE (D-181, 2026-09-15).** A ☑ below for L1 to L7 means built and green, on CI and since D-132 on the local tier. It does NOT mean the level's ACCEPTANCE GATE was run and recorded with measured numbers: only L0's was (5a.1). Recording L1 to L10's gates, finalising L8 to L10 and the list in D-185 is the consolidation stage. **L8, L9 and L10 are finalised as of 2026-09-18**; what the stage still owes is §7's checklist, which is the acceptance evidence itself. L11 waits for it.

| Level | Name | Components | Status |
|---|---|---|---|
| **L0** | Foundation | 01, 02, 03, 04 | ☑ **DONE** · `run_gjToolbox` GREEN on R2026a/Linux, 2026-08-01: 101/101, 0 failed, 0 incomplete, 2.18 s, manifest and static checks clean, warning inventory empty · see §5a |
| **L1** | Coefficients | 05, 06, 07 | ☑ **BUILT and GREEN on CI 2026-09-11**, plus the four ORDINATE rows added 2026-09-11 for L8.2 (D-85); a ninth `coeffVerify` property covering them is owed · tCoeffGenerate 97/97, tCoeffTables 108/108, tCoeffVerify 41/41, tRat 26/26 |
| **L2** | Time | 08 | ☑ **BUILT and GREEN on CI 2026-09-11** · tGrid 34/34 · the open failure was a leap-second adjustment added in days (D-60) |
| **L3** | The dynamics interface | 09, 10, 11, 24 | ☑ **BUILT and GREEN on CI 2026-09-11, L3.4 included** · tGjDynamics 22/22 (withBudget added for L8.5, D-89), tReference 23/23, tVariational 12/12, tEncke 14/14 · the critical path is complete · decisions D-63 to D-66 |
| **L4** | Numerical kernels | 12, 13, 14, 15, 16, 17, 18 | ☑ **BUILT and GREEN on CI 2026-09-11** · tCompensated 6/6, tStartup 16/16, tStep 18/18, tInterpolant 20/20, tLte 8/8, tEvents 6/6, tReseed 6/6 |
| **L5** | Planning | 46 | ☑ **BUILT and GREEN on CI 2026-09-11** · tPlan 14/14, tGjOptions 9/9 |
| **L6** | Driver and results | 19, 20, 21, 22 | ☑ **BUILT and GREEN on CI 2026-09-11** · tGjPropagate 20/20, tSolution 9/9, tGjSelectStep 5/5, tExamples 10/10 |
| **L7** | Diagnostics | 27, 28, 29 | ☑ **BUILT and GREEN on CI 2026-09-11** · tInvariants 11/11, tFrames 9/9, tGjCompare 11/11 · decisions D-67 to D-75 · the C prototype in `csrc/` is measured and NOT shipped |
| **L8** | Alternative integrators | 23, 42, 41, 25, 26 | ☑ **L8.2 and L8.5 MERGED 2026-09-12** (green both CI tiers, 710 / 710 and 725 / 725; the local MATLAB verdict stays owed) · **L8.3 round A GREEN on CI 2026-09-13, both tiers: 724 / 724 default and 739 / 739 `Full`**, the Gauss-Legendre tableau: `gjToolbox.irkData`, `irkTables`, `irkStageRange`, tIrkTables 14 tests, derivation in `tools/python/irk_reference.py` · decisions D-87 to D-94 · **L8.3 round B BUILT 2026-09-13, MATLAB verdict OWED**: `gjToolbox.altIrkGauss` + tIrkGauss (24 tests), mirror `tools/python/gj_irk_mirror.py` 9/9 and the whole mirror suite 135/135, `gjToolbox.Solution` taught its third formulation · decisions D-96 to D-98 · **GREEN on CI 2026-09-13, default tier: `result : 747 / 747 passed, 0 failed, 0 incomplete`, `gate : GREEN`** on commit `a7b3d2e`, run 34780888267 - tIrkGauss 23/23, LOADED 34 of 34, WARNINGS none, MANIFEST OK, STATIC OK. **The count was predicted at 747 in writing before the run and came back 747.** The **`Full` tier's first dispatch (run 34781126758, same commit) was RED on one test** - the perf row's band compared arc totals where the claim it transcribed is per step, D-99; the integrator's cost measured exactly the 31 per step D-97 recorded - fixed, and the FIX ITSELF did not compile (D-100: an unbracketed two-literal `sprintf` format, caught by the load guard rather than by a total) - then a per-interval divisor where the claim is per step (D-101); the ratio now derives both step counts from `ForceEvals.byPhase` rather than from the fixture's N · **BOTH TIERS GREEN ON CI 2026-09-13 on commit `f690c0a`, and both reconciled with the prediction**: default `result : 747 / 747 passed, 0 failed, 0 incomplete`, `gate : GREEN`, 92.90 s, empty failure digest (run 34782335100); `Full` **763 / 763**, summed over the per-class table's 34 classes with every row at 0 failed and 0 incomplete, `tIrkGauss 24/24` in 3.70 s and `WARNING INVENTORY: none` (run 34782335694) · **the local MATLAB verdict stays owed, and with it the two bands D-98 leaves at the requirement rather than at the mirror's measurement** · **L8.1 BUILT 2026-09-16, decisions D-199 to D-201**: the owner cleared D-91's sourcing block, the RKN12(10)17M tableau was fetched from a cited BSD-2 source, verified against the order conditions in 60-digit decimals and shipped as the generated `gjToolbox.rknData` bound byte for byte to `tools/python/rkn_reference.py`; `gjToolbox.altRkn1210` steps adaptively and reports on the plan's grid, `Options` gained `RelTol` and `AbsTol`, `Solution` its fourth formulation; tRkn 22 tests. **D-200 corrects D-199 and the component text: the published tableau is a SPECIAL Runge-Kutta-Nystrom and a velocity-dependent model is refused, measured rather than assumed.** Order measured 11.77 / 11.93 / 12.03, one-day agreement with the summed kernel 2.3e-12 relative, and **the crossover measured in both directions** - GJ8 5.9x cheaper on a circular orbit, this method 3.3x cheaper at better accuracy on an e = 0.7 one · **GREEN on the local Tier-A default: `result : 851 / 851 passed, 0 failed, 0 incomplete`, `gate : GREEN`, 62.71 s, 36 of 36 classes, WARNINGS none, MANIFEST 233 files, STATIC OK. The count was predicted at 851 in writing before the run and came back 851.** · **GREEN ON CI 2026-09-16 on commit `0c71b90`, BOTH TIERS**: default `851 / 851`, `gate : GREEN`, 107.22 s (run 35052980565, with `TestRepository` 39 and the Python mirror 163); `Full` **869 / 869**, `gate : GREEN`, `tRkn 22/22` (run 35055035526) · **L8 IS COMPLETE 2026-09-18.** `altMcpi` ships and is exercised - tMcpi 10/10 - and every alternative is green in the same run: tIrkGauss 28/28, tRkn 23/23, tStormerCowell 22/22, tAlternatives 5/5. Example 13 measures all five against `referenceKepler` on one arc, and the doubly summed form is the cheapest AND the most accurate of them (D-230) |
| **L9** | Verification | 30, 31, 32, 33, 34, 35 | ☑ **COMPLETE, ACCEPTANCE GATE MEASURED 2026-09-17 (D-223): 94.53 % statements, 0 of 66 files unreached**, tPrecision 9/9, tRegression 5/5, tExternal 4/4, tPerformance 6/6, tContracts 12/12, tContents 3/3, tWorkPrecision 22/22 · still owed: the names of the 14 functions no test enters, and L9.5 items 6 and 7 · was ◐ **L9.5 work-precision GREEN on CI 2026-09-11 (677 / 677)** · `gjToolbox.workPrecision` + tWorkPrecision 21 tests, `buildtool bench` is live · decisions D-80, D-81 · the other five components need the alternative integrators they compare against |
| **L10** | Delivery | 36, 37, 45, 38, 39 | ☑ **COMPLETE 2026-09-18, D-231** · L10.1 `Contents.m` (D-225), `info.xml` generated from `versionInfo` and compared back both ways, `helptoc.xml` where `help_location` says, the units audit hand-classified (257 entries, 5 genuine gaps fixed) · L10.2 sixteen example pages, plain `.m` under D-228, every one run by `tExamples` on every gate run · L10.3 the capstone page and its eight tests · L10.4 theory.tex's thirteen topics, compiled by CI since D-232 · L10.5 `buildtool package` REMOVED per D-182, its replacement property asserted instead - which found a shipped public function reaching into `tools/` |
| **L11** | Deferred extensions | L11.1 to L11.5 | ☐ **not to be started before the consolidation stage is done** (D-181) · Solution.plot, invariant auto-selection, stm/sensitivity between nodes, the native binding's refused cases, events for the two alternatives |
| **0.2.0** | Release of L1 to L10 and #31 | - | ☑ **GREEN on CI 2026-11-07, run 42396561009 on `32e95ff` (MATLAB gate 966 / 966 as predicted, 49 of 49 classes, warnings none, gate wall 155.7 s, job 3.6 min; static gates, theory), merged as `3a97abf` (PR #85, 2026-11-07)** · local tier green 2026-11-07 · after the bump `run_gjToolbox` 966 / 966, 0 failed, 0 incomplete, manifest OK, GATE GREEN, as predicted (R2026a, Windows) · `versionInfo` 0.1.0 -> 0.2.0, ReleaseDate 2026-11-07; `info.xml` and the 70 reference pages regenerated by `buildtool doc`; manifest regenerated. Reason: 0.1.0 (2026-09-06, L0 only) was the only tag, so toolboxInstaller's release channel installed a gjToolbox without `DynamicsSource` or `csrc/gj_native.h`, and NonGravForces' integration tests and its rhs MEX failed against it (13 failures, measured 2026-11-07). Local tier before the bump, on `main` 977c650: `run_gjToolbox` 966 / 966, 0 failed, 0 incomplete, 49 of 49 classes, GATE GREEN (R2026a, Windows) |
| **0.2.1** | One build function for the native kernel, D-236 | - | ☑ **GREEN on CI 2026-11-08, run 42480636460 on `89eb53d` (MATLAB gate 967 / 967 as predicted, 49 of 49 classes, warnings none, gate wall 153.6 s, job 3.5 min; static gates, theory), merged as `8c7b10e` (PR #86, 2026-11-08)** · local tier green 2026-11-08 · `run_gjToolbox` 967 / 967, 0 failed, 0 incomplete, 49 of 49 classes, manifest OK, GATE GREEN, as predicted (R2026a, Windows) · `buildtool mex` and `gjToolboxBuild.buildMex` each built, loaded and evaluated the kernel · `gjToolboxBuild.buildMex` holds the build, `buildtool mex` calls it, toolboxInstaller calls it after install and update · `versionInfo` 0.2.0 -> 0.2.1, ReleaseDate 2026-11-08 · predicted 967 default, 994 `Full`, 49 classes |
| **0.4.0** | The variational columns natively, from a native gradient, D-238 | - | ☑ **GREEN on CI 2026-11-18, run 44308180741 on `4bcb012` (MATLAB gate 972 / 972 as predicted, static gates, theory), merged as `d575b0b` (PR #90, 2026-11-19)**; built on Tier B; consumed by orbitIntegration's P17 (its engine "native" with Phi, release 0.6.0) · predicted 972 default, 49 classes |
| **0.5.0** | The setup saves the path, unless told not to, D-240 | - | ☑ **GREEN on CI 2026-11-28, run 46165844256 on `d98fabe` (MATLAB gate 976 / 976 as predicted, 50 of 50 classes, warnings none, gate wall 164.5 s, job 3.7 min on A8; static gates, theory), merged as `3860f90` (PR #93, 2026-11-28)** · local tier green 2026-11-28 · `run_gjToolbox` 976 / 976, 0 failed, 0 incomplete, 50 of 50 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted (R2026a, Windows, after `buildtool mex`); Python mirror 169 run, OK, 12 skipped · `gjToolboxSetup(..., Save = true)` (default) calls `savepath`; a failure warns `gjToolbox:setup:savepath` · `tSetup` 4 tests, no test writes `pathdef.m` · CI passes `Save = false` · `versionInfo` 0.4.0 -> 0.5.0, ReleaseDate 2026-11-28 · predicted 976 default, 50 classes |
| **0.6.0** | The setup is the installation, and it builds the kernel, D-241 | - | ☑ **GREEN on CI 2026-11-28, run 46191956223 on `9f49d41` (MATLAB gate 989 / 989 as predicted, 51 of 51 classes, warnings none, gate wall 161.8 s, job 3.5 min on A8; static gates, theory), merged as `c1418d1` (PR #94, 2026-11-28)** · local tier green 2026-11-28 · `run_gjToolbox` 989 / 989, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted (R2026a, Windows; the gate session's own `gjToolboxSetup(RegisterDocs = false, Save = false)` found the kernel current, a fresh worktree's first setup built it with MinGW64 and the second reported it current); Python mirror 169 run, OK, 12 skipped; doc_sync OK · the first gate run was 987 / 989: two `tMexState` tests had joined the scratch root to an already absolute gateway path (test defect, fixed); the mirror's lint then caught the setup's H1 at 89 > 88 · without `MW_MINGW64_LOC` this machine's MEX has no compiler, so the bare setup warns `gjToolbox:setup:noCompiler` there, as designed · `versionInfo` 0.5.0 -> 0.6.0, ReleaseDate 2026-11-28 · predicted 989 default, 51 classes |
| **0.7.0** | The timing tier is called "speed", and a pull request gets 8 minutes, D-242 | - | ☑ **GREEN on CI 2026-11-29, run 46258662781 on `859fd9b` (MATLAB gate 989 / 989 as predicted, 51 of 51 classes, `speed` 27 points not in tier, warnings none, gate wall 182.5 s, job 4.1 min on A8, inside the 5-minute budget and the 8-minute stop; static gates, theory), merged as `a9431eb` (PR #95, 2026-11-29)** · local tier green 2026-11-29 · `run_gjToolbox` 989 / 989, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted, gate wall 117 s (R2026a, Windows); `run_gjToolbox("Full", true)` 1016 / 1016, GREEN, as predicted, `speed` 27 points judged · the first run stopped on the version scan: a "0.7.0" in a runner comment (D-10), replaced by "D-242" · Python mirror OK, doc_sync OK · `perf` -> `speed` in 16 classes, the registry and tRunner; CI input `full` -> `tier`; `timeout-minutes` 8 (20 for `speed`) · `versionInfo` 0.6.0 -> 0.7.0, ReleaseDate 2026-11-29 · predicted 989 default, 51 classes, 1016 Full |
| **0.7.1** | The MEX ceiling is printed only where it is measured, D-243 | - | ☑ **GREEN on CI 2026-11-29, run 46261435241 on `ccb0923` (MATLAB gate 990 / 990 as predicted, 51 of 51 classes, `speed` 27 points not in tier, warnings none, gate wall 162.0 s, job 3.4 min on A8, inside the 5-minute budget and the 8-minute stop; static gates, theory), merged as `6b1fe5b` (PR #98, 2026-11-29)** · local tier green 2026-11-29 · `run_gjToolbox` 990 / 990, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted, 147.7 s; `run_gjToolbox("Full", true)` 1017 / 1017, GREEN, as predicted, 111.5 s (R2026a Update 4, Windows); Python mirror OK, doc_sync OK · the Full table read `zero 19.62 us unbounded`, `two-body 18.78 us unbounded`, `synthetic 100 us 138.33 us 1.17x`, resolution 0.25 us drift, 1.18 us scatter · `tStep` [UNIT] +1 (`tMexCeilingIsUnboundedBelowResolution`), the speed table prints `unbounded` when `us - bare` is inside the measured resolution · closes the D-109 / D-133 item · `versionInfo` 0.7.0 -> 0.7.1, ReleaseDate 2026-11-29 · predicted 990 default, 51 classes, 1017 Full |
| **0.7.2** | A third machine: batched interpolation bitwise by construction, frozen answers held to measured roundoff bands, D-244 | - | ☑ **GREEN on CI 2026-11-30, run 46477222212 on `e1f5765` (MATLAB gate 990 / 990 as predicted, 51 of 51 classes, `speed` 27 points not in tier, warnings none, gate wall 163.3 s, job 3.6 min on A8; static gates, theory), merged as `a0513f6` (PR #100, 2026-11-30)** · **the third machine GREEN 2026-11-30: `run_gjToolbox` 990 / 990, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (282 files), static OK, warnings none, GATE GREEN, 68.3 s (R2026a Update 5, Windows) - the verdict this row existed for; every D-244 band held there** · local tier green 2026-11-30 · `run_gjToolbox` 990 / 990, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted, 183.5 s (R2026a Update 4, Windows); doc_sync OK · the third machine (Windows, R2026a Update 5) read 0.7.1 at `984 / 990` NOT GREEN, green on `A8` and locally: a different CPU, MKL kernels chosen per CPU · `coreInterpolant` contracts the window in a fixed elementwise order instead of `W * X` (tInterpolant/tManyQueriesAtOnce, 1 ulp) · `tPrecision` boundary test `<=` its budget, ulp-quantised ratios tie (exactly 3 vs 3) · `tRegression` six fixtures held to bands with both edges measured, amends D-220 · `versionInfo` 0.7.1 -> 0.7.2, ReleaseDate 2026-11-30 · predicted 990 default, 51 classes, 1017 Full |
| **0.8.0** | The interface review: names a user can guess, D-247..D-256 | - | ☑ **GREEN on CI 2026-12-02, run 46776310706 on `3489592` (MATLAB gate 997 / 997 as predicted, 51 classes, gate wall 162.5 s, job 3.6 min on A8; static gates + mirror, theory), merged as `ca59aa9` (PR #105, 2026-12-02)** · local tier green 2026-12-02 · `run_gjToolbox` 997 / 997, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (283 files), static OK, warnings none, GATE GREEN, as predicted, 84.0 s; `run_gjToolbox("Full", true)` 1024 / 1024, GREEN, as predicted, 74.9 s (R2026a Update 4, Windows); Python mirror 169 OK, doc_sync OK, the MATLAB generator and `make_doc_html.py` agree on 69 pages · the first run read 995 / 997: `tToolboxMetadata` x2, `info.xml` not regenerated after the version step (`gjToolboxBuild.writeInfoXml`), fixed · `Solution` RColumns / VColumns / ColumnMap / ClosedWindows; `Options` case-insensitive names, signature file, `"centered"`, no `Verbose`; `propagateBatch(..., Verbose =)`; `altIrkGauss(..., opts, Stages =)`, `altMcpi(..., opts, Degree =)`; `modelEncke` mu required, `selectStep` Mu warns when omitted; `propagate:tspan`; comments in present tense · D-256 (core kernels to `private/`) OWED · siblings: NonGravForces #167 (test-only) merged as `3b7797f`; orbitintegration #62 (its D-90, 4.0.1) CI quick tier 506 / 506 GREEN against `ca59aa9`, its full tier pending, its PDF job red on a tutorial record owed since its D-89 · `versionInfo` 0.7.2 -> 0.8.0, ReleaseDate 2026-12-02 · predicted 997 default, 51 classes, 1024 Full |
| **0.9.0** | The kernels are `gjToolbox.internal`; `Plan.preview` and `Plan.context` public, D-257, D-258 | - | ☑ **GREEN on CI 2026-12-02, run 46845606025 on `278133e` (MATLAB gate 1001 / 1001 as predicted, 51 classes, gate wall 162.7 s, job 3.6 min on A8; static gates + mirror, theory), merged as `f866114` (PR #107, 2026-12-02)** · local tier green 2026-12-02 · `run_gjToolbox` 1001 / 1001, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK, static OK, warnings none, GATE GREEN, as predicted, 82.9 s; `Full` 1028 / 1028 GREEN, as predicted, 73.0 s (R2026a Update 4, Windows); mirror 169 OK, doc_sync OK, 70 pages reproduced by `make_doc_html.py` · first run 1000 / 1001, a criterion defect in a new `tPlan` test (a 60 s step on a 1 rad/s mock), fixed · `units_audit.py` and the `doc_sync` self-test follow `+internal` · siblings: orbitintegration #64 (its D-92 `Plan.context`, D-93 `verbose` progress, 4.1.0) merged as `9ad60a5`, its full tier 508 / 508 GREEN against `f866114`; NonGravForces unchanged · discharges D-256 · `versionInfo` 0.8.0 -> 0.9.0 · predicted 1001 default, 51 classes, 1028 Full |
| **0.9.1** | The numerics review's critical findings: leap-second day, backward side binding, dense output across a restart, the velocity path tested, D-259..D-262 | - | ☑ **GREEN on CI 2026-12-03, run 47133966262 on `38512e3` (MATLAB gate 1006 / 1006 as predicted, 51 of 51 classes, warnings none, gate wall 164.9 s, job 3.7 min on A8; static gates + mirror, theory), merged as `b983630` (PR #109, 2026-12-03), released as `v0.9.1`** · local tier green 2026-12-03 · `run_gjToolbox` 1006 / 1006, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (285 files), static OK, warnings none, GATE GREEN, as predicted, 91.8 s (R2026a Update 4, Windows); mirror 169 OK, doc_sync OK · `Full` 1033 / 1033 GREEN, as predicted · every new test fault-injected (6 faulty trees) · `versionInfo` 0.9.0 -> 0.9.1 · predicted 1006 default, 51 classes, 1033 Full |
| **0.17.0** | The breakpoint kind `"kink"`: a change of slope is carried and corrected instead of restarted (D-334). The owner, 2026-12-31: "fix the integrator restarts in odeSuite too" | - | ☑ **GREEN on CI 2026-12-31**, run 52885081604 on `e37fc5d`, 1295 / 1295; local 1295 / 1295 |
| **0.16.1** | Speed: `propagate`'s `iCollect` keeps one struct element per span and `iJoin` joins them once; before, every span copied the whole history (128 of 365 s for one pair-day of degree-60 field partials, profiled 2026-12-28). The owner, 2026-12-28: "Fix the issue in other toolboxes as well. You are allowed to open PRs and merged if CI is green. Ensure no loss of precision." No arithmetic is touched, results bitwise. Predicted **1280** (unchanged). Measured on matthiaspc (scratch clone, 2026-12-29): 1280 / 1280, no warning identifier | - | ☐ CI on A8: the pull request's run |
| **0.16.0** | Messaging (ci-admin R8; the owner, 2026-12-21: "Adopt for all messaging in all repos the attached function for messaging. fileID and showOnScreen become Options in every function that prints messages on the screen"): the carried `gjToolbox.internal.logbook` and `tests/tLogbook.m`, `tOptionsConformance` 1.3.0; `FileID`, `ShowOnScreen` on `coeffVerify`, `propagateBatch` (file only on the client), `Budget.summary`, `Plan.summary`, `Solution.report`, `Comparison.report` (four new targets), `setup_odeSuite`, `runTest_odeSuite`; the `disp` methods of `Options` and `Rat` exempt. Predicted **1279** (1269 + 7 `tLogbook` + 3 conformance). **Measured on matthiaspc at `8b9796a`: 1273 / 1273, GREEN - 6 short of the prediction, a finding:** the base was wrong (1269 was the PASSED count of the run at `9521d80`, whose size was already 1273 with the 3 new conformance points; 4 of them failed there) and `tLogbook` ran 0 points - `runTest_odeSuite` selects classes by tag and lets only `tOptionsEngine` and `tOptionsConformance` run whole; `tLogbook` now joins them. Predicted **1280** (1273 + 7). **CI on A8 at `4269956`: 1280 / 1280 passed, as predicted; merged as #130 (`d59dcc3`)** | - | ☐ local tier · CI on A8 |
| **0.15.1** | The common entry helper `optionsEntry` 1.3.0 (ci-admin #69): a memo of small name-value pairs and of stamped structs given alone; `tests/tOptionsConformance.m` re-pinned; no result changes, the count unchanged | - | ☐ local tier green 2026-12-19 · `runTest_odeSuite()` **1269 / 1269 on `8cd7ee1`**, GATE GREEN, as predicted (matthiaspc, scratch clone, R2026a); the first 1.3.0 (`aa07cac`) failed 13 and left 10 incomplete on an empty string array (`MATLAB:string:CannotConvertMissingElementToChar`), fixed in ci-admin #69 before its merge · CI on A8: the pull request's run |
| **0.15.0** | Every name-value option through the common options engine (ci-admin options standard): the front `gjToolbox.optionSet`, 18 functions and methods converted, `Options` on the engine, exact names, D-332 | - | ☐ local tier green 2026-12-18 · `runTest_odeSuite()` 1265 / 1265 on `cd3178e` (1264 on `cbf4d3f` before the carried files moved), 54 of 54 classes, warnings none, GATE GREEN, as predicted (R2026a Update 4, Windows; main measured first at 1220) · CI on A8: the pull request's run |
| **0.14.2** | The common repository layout: `+gjToolbox/` at the root, `html/`, `mex/`, `HANDOVER.md`, D-331 | - | ☐ CI on A8: the pull request's run |
| **0.14.1** | `docs/DATA_POOL.md` sections 1 to 5: a bare file name on the MATLAB path, D-330 | - | ☐ CI on A8: the pull request's run |
| **0.14.0** | One setup and one test entry point, named after the repository: `setup_odeSuite`, `runTest_odeSuite(tier)` with tiers fast and deep, D-329 | - | ☑ **GREEN on CI 2026-12-11, run 48802987960 on `17fd101` (MATLAB gate 1220 / 1220 as predicted, 52 of 52 classes, tier fast, gate wall 218.1 s, job 6:07 on A8; static gates + mirror)**; not merged at the time of writing (PR #123) · local tier green 2026-12-11 · `runTest_odeSuite()` 1220 / 1220, 0 failed, 0 incomplete, 52 of 52 classes, manifest OK (296 files), static OK, warnings none, GATE GREEN, 127 s; `runTest_odeSuite("deep")` 1231 / 1231 GREEN, 113 s (R2026a Update 4, Windows); path restored and `pathdef.m` untouched after both; mirror 173 OK, doc_sync OK · both as predicted · `versionInfo` 0.13.0 -> 0.14.0, ReleaseDate 2026-12-11 · predicted 1220 fast, 52 classes, 1231 deep |
| **0.13.0** | The readability review: help that says what the code does, every EXAMPLE run by a test, names that do not collide, one identifier per condition, the long functions split, D-313..D-325 | - | ☑ **GREEN on CI 2026-12-04, run 47250345127 on `00783d9` - the head that was merged (MATLAB gate 1189 / 1189 as predicted, 52 of 52 classes, warnings none, gate wall 209.7 s on A8; static gates + mirror, theory), merged as `078696b` (PR #117), released as `v0.13.0`; the merge commit was checked to contain that head before this was written** · local tier green 2026-12-04 · `run_gjToolbox` 1189 / 1189, 0 failed, 0 incomplete, 52 of 52 classes, manifest OK (296 files), static OK, warnings none, GATE GREEN, 104.4 s; `Full` 1216 / 1216 GREEN, 90.7 s (R2026a Update 4, Windows); mirror 171 OK, doc_sync OK · both as predicted · `versionInfo` 0.12.0 -> 0.13.0 · predicted 1189 default, 52 classes, 1216 Full |
| **0.12.0** | The numerics review closed out: eval refuses Picard runs, sided fused gradients, LTE of the trajectory, RKN and MCPI at large offsets, event direction as ode45, Encke's conic in double-double, both siblings verified, D-303..D-310 | - | ☑ **GREEN on CI 2026-12-03, run 47199453064 on the merge of `196c473` - the head that was merged (MATLAB gate 1107 / 1107 as predicted, 51 of 51 classes, warnings none, gate wall 195.9 s, job 4.2 min on A8; static gates + mirror, theory), merged as `001a42f` (PR #114), released as `v0.12.0`; the merge commit was checked to contain that head before this was written** · owner's ruling D-311: the precision stays the default · local tier green 2026-12-03 · `run_gjToolbox` 1107 / 1107, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (287 files), static OK, warnings none, GATE GREEN, 97.1 s; `Full` 1134 / 1134 GREEN, 102.2 s (R2026a Update 4, Windows); mirror 171 OK, doc_sync OK · both as predicted · Encke 2.5x dearer per evaluation (D-308) · `versionInfo` 0.11.0 -> 0.12.0 · predicted 1107 default, 51 classes, 1134 Full |
| **0.11.0** | The owner's rulings on 0.10.0 and its loose ends: one J2 constant set, Encke default 0.05, restarts in the startup refused, MCPI dense output, the native restart side, D-296..D-302 | - | ☑ **GREEN on CI 2026-12-03, run 47175598163 on the merge of `484ab38` (MATLAB gate 1094 / 1094 as predicted for that commit, 51 of 51 classes, warnings none, gate wall 180.3 s, job 3.9 min on A8; static gates + mirror, theory), merged as `10121b3` (PR #113), released as `v0.11.0`; two earlier CI runs red, both recorded in 5a.3br** · local tier green 2026-12-03 · `run_gjToolbox` 1094 / 1094, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (286 files), static OK, warnings none, GATE GREEN, 89.5 s; `Full` 1121 / 1121 GREEN (R2026a Update 4, Windows); mirror 171 OK, doc_sync OK · first run 1092 / 1094, two alternatives' tests met D-299's refusal first, fixed · D-303 (eval on Picard runs) found and left to the owner · `versionInfo` 0.10.0 -> 0.11.0 · predicted 1094 default, 51 classes, 1121 Full |
| **0.10.0** | The rest of the numerics review: dense output, the oracles, the alternatives, Encke, planner and option guards, D-263..D-295 | - | ☑ **GREEN on CI 2026-12-03, run 47149767838 on `c0f32f3` (MATLAB gate 1089 / 1089 as corrected, 51 of 51 classes, warnings none, gate wall 176.6 s, job 3.8 min on A8; static gates + mirror, theory), merged as `db45e82` (PR #111, 2026-12-03), released as `v0.10.0`** · local tier green 2026-12-03 · `run_gjToolbox` 1089 / 1089, 0 failed, 0 incomplete, 51 of 51 classes, manifest OK (285 files), static OK, warnings none, GATE GREEN, 88.6 s; `Full` 1116 / 1116 GREEN (R2026a Update 4, Windows); mirror 170 OK, doc_sync OK · predicted 1091 and MISSED by two (a group's reported total, not its list), corrected to 1089 before the green run · first merged run 1088 / 1089, an Encke / `referenceKepler` interaction, reworked (D-278) · `versionInfo` 0.9.1 -> 0.10.0 · 1089 default, 51 classes, 1116 Full |
| **0.3.0** | The gradient check probes the caller's state, D-237 | - | ☑ **GREEN on CI 2026-11-18, run 44231062245 on `e761a4f` (MATLAB gate, static gates, theory), merged as `67c3488` (PR #89)**; first CI run 969/969 but NOT GREEN on 2 x `fdGradient` from the new size test's gradient-less source, fixed · `gjToolbox.Dynamics(..., ProbeState = [r; v])` · `versionInfo` 0.2.1 -> 0.3.0, ReleaseDate 2026-11-18 · predicted 969 default, 996 `Full`, 49 classes |
| **#31.4** | The native binding | - | ☑ **GREEN on BOTH CI tiers AND BOTH LOCAL TIERS 2026-09-14 on `371b0ac`, D-145 and D-147**: CI default `787 / 787` (run 34895623820) and `Full` `803 / 803` (run 34895661530); local default `787 / 787` and `Full` `803 / 803`; all four `gate : GREEN` and all four predicted exactly (D-144); 35 of 35 classes, 226 files · decisions D-132 to D-147 (§5a.3i) · `Binding = "native"` steps every span of a run in C, per run and never per span (D-134); the C step reports the predictor-corrector gap and the contraction factor (D-135); the budget is charged with what the kernel spent (D-136); `Plan.Engine` (D-137); Encke, variational, `OutputFcn`, `"auto"` and a finite `Budget` ceiling refused by name · `gjToolbox.coreStepNative`, `tests/nativeJ2Source.m`, `tNative` 9 -> 22 · every new check fault-injected, and the unbuilt branches run for the first time anywhere (D-143) · **the first local verdict since `c339f50`, on `main` `ec3b112` before the round: `773 / 773` and `789 / 789` (D-132)** · the ulp band from 8 to 2 on an association experiment, holding at 1.00 on both machines (D-141, D-147) · **`doc/theory.pdf` built through `buildtool doc` with a real `pdflatex` for the first time, D-105 discharged (D-146)** · **findings, not fixed here: `propagate` locates events only in the last step of each segment (D-142); `.gitignore` trailing comments disable six patterns (D-147); the mirror's Kepler round trip fails under Windows Python (D-144)** · still owed: the `tStep` MEX-ceiling column (D-109, five observations), the D-100 lint rule |
| **D-142** | Events over the whole arc | - | ☑ **GREEN on BOTH CI tiers AND BOTH LOCAL TIERS 2026-09-15 on `ddca67c`, D-156**: CI default `792 / 792` (run 34939669030) and `Full` `808 / 808` (run 34939727368); local default `792 / 792` and `Full` `808 / 808`; all four `gate : GREEN` and all four predicted exactly (D-155); 35 of 35 classes, 226 files · decisions D-152 to D-156 (§5a.3k), PR #39, **not yet merged** · `propagate` examines every interval of the reported arc - startup, stepped spans, restart stencils - once per node and identically for both engines (D-153); a terminal event ends the run at the node closing its step, the span stepped again and charged (D-154) · `coreEvents` scan form, `tEvents` 7 -> 12 · every new test fails on `main`, and eight planted defects each fire, one of them only after its test was strengthened (D-155) · events cost x1.03 on the MATLAB engine and x1.63 on the native one, one day at 60 s (D-155) |
| **#31.3** | The comparison instrument | - | ☑ **GREEN on BOTH CI tiers 2026-09-14 on `04237c0`, D-129, and again on `2f5678e` after the band moved, D-131**: default `773 / 773`, `Full` `789 / 789`, all four predicted exactly; merged as #36 · the gate reports the kernel and does not demand it (D-122); one J2 test model in `csrc/gj_model.h` (D-123); `gj_stepper('model')` returns the entry struct (D-124) and `'accel'` evaluates one (D-125); `gjToolbox.nativeState`, the one place the ring conventions meet (D-126); what the comparison may claim (D-127) · the first run counted 773 and was NOT green, on a leaked warning identifier (D-128) · **the two kernels agree to 1.00 ulp over 200 steps, and the band went from 64 to 8 (D-130)** · the local MATLAB verdict stayed owed until D-132 · *this row was missing from the tracker until round 4 added it* |
| **#31.2** | Native stepping core | - | ☑ **GREEN on BOTH CI tiers 2026-09-14 on `9e31bb0`, D-121**: default `767 / 767`, `Full` `783 / 783`, both `gate : GREEN`, both predicted exactly; 35 of 35 classes; **the MEX gateway compiled, linked and loaded on its first attempt anywhere** · the local MATLAB verdict stays owed · `gj_step` obeys a refusal and commits a step whole or not at all (D-116); `csrc/gj_arc.{h,c}` the arc driver in plain C, gated by the mirror with a bare compiler (D-118); `csrc/gj_stepper_mex.c` the gateway, the only blind code, type-checked against a stub `mex.h` (D-119); `gjToolbox.nativeStepper`, `buildtool mex`, and a CI step that builds it before the gate · 6 new mirror tests, 3 in the new `tNative` · **both kernel changes cost NO arithmetic, measured bitwise** · **the gate's policy for an unbuilt tree is deliberately unsettled, D-120** · **count predicted at 767 default (764 + 3) and 783 `Full` (780 + 3), 35 classes, mirror 148 (measured)** |
| **#31.1** | Native force-model contract | - | ☑ **GREEN on BOTH CI tiers 2026-09-14 on `8d9c5e8`, D-115**: default `764 / 764`, `Full` `780 / 780`, both `gate : GREEN`, both predicted exactly; merged as #34 · `csrc/gj_native.h` (the ABI: one versioned entry struct, status codes, one validation rule both halves compile, lifetime and `parfor`), `csrc/gj_conform.c` (a force model written against it, driven through `gj_step`, 5 mirror tests), `DynamicsSource.NativeEntry` + `NativeAbiVersion` + `checkNativeEntry`, `Binding = "native"` admitted and refused (6 tests in tGjDynamics) · decisions D-110 to D-114 · **the contract adds no arithmetic, measured BITWISE against `gj_check`** · `csrc/` now in the manifest, 214 files · **round 2 is the MEX stepper and CI can gate it: the self-hosted Windows runner has a `mex` compiler** · **count predicted at 764 default (758 + 6) and 780 `Full` (774 + 6), mirror 144 (139 + 5, measured)** |
| **ISS** | Open issues #22, #29, #30 | - | ☑ **BUILT 2026-09-14, GREEN on both CI tiers 2026-09-14 (D-109, below); the owed local verdicts were run on 2026-11-29 on `main` `78f6c48` (0.7.0)**: `run_gjToolbox("Full", true)` `result : 1016 / 1016 passed, 0 failed, 0 incomplete`, `gate : GREEN`, 115.3 s, 51 of 51 classes, `WARNING INVENTORY: none`, as predicted (R2026a Update 4, Windows); `doc/theory.tex` built with `pdflatex` (TeX Live 2025, WSL) by the CI job's loop: stable after pass 3, no undefined references, 15 pages, three overfull hboxes (10, 19 and 43 pt, at lines 442, 484 and 561) · #29 the gradient validator's noise floor (D-102, `Dynamics`, 4 mirror tests + 4 in tGjDynamics); #22 I5 `BreakpointKinds` (D-103, `DynamicsSource`, `corePlanLayout`, `FunctionHandleSource` and the two wrapping sources, 5 tests in tPlan and 1 in tVariational) and I1/I7/I9 as interface text (D-104) with one FALSE normative claim corrected and now asserted (1 test in tEvents); #30 recorded as D-106; the sister document renamed to `astrobayer/orbitintegration` at §9 and §5a · the theory PDF's one-pass build fixed (D-105) and OWED a build on a machine with `pdflatex` · **#31 deliberately not started, D-107** · **GREEN on BOTH CI tiers 2026-09-14 on commit `13b7c9c`, D-109**: default `result : 758 / 758 passed, 0 failed, 0 incomplete`, `gate : GREEN`, 96.32 s (run 34870276850); `Full` `result : 774 / 774 passed, 0 failed, 0 incomplete`, `gate : GREEN`, 98.83 s, `WARNING INVENTORY: none` (run 34870806442) - **both quoted from the verdict block, and both predictions exact**; the first run was red on one fixture asserting through a route no run takes (D-108) and reconciled at the predicted 757; mirror 139/139 - the local MATLAB verdict and the `pdflatex` build of the theory PDF (D-105) were owed until 2026-11-29, see the head of this row - a `tStep` perf diagnostic prints a meaningless 1.4e17 "MEX ceiling" at zero force cost, recorded in D-109 and owed; still printed on 2026-11-29 (`56607995516233448.00x` on the zero row, `54946167253733744.00x` on the two-body row), the fix was owed (D-133) and is D-243 in 0.7.1: the column now reads `unbounded` there |

**A level is ticked only when `run_gjToolbox` reports GREEN on the user's MATLAB** (§8 rule S1). Built-and-
self-consistent is not done: L0 sat in that state for a full round. Every ◐ above means exactly that -
the code exists, the Python mirror validates its numerics, and the MATLAB verdict is still owed.

**The first MATLAB verdict on the L1.3-L6 branch, 2026-09-10: 484 / 527 passed, 43 failed, 32
incomplete, one file did not load.** Three findings came out of it that no static check could have
produced; they are D-41, D-42 and D-43 in §5a.3b and they are why running is not optional.

**THE BRANCH IS GREEN, 2026-09-11: 612 / 612 passed, 0 failed, 0 incomplete, `gate : GREEN`.**
Run 34552356310 on commit `475e640`, both jobs — the static gate with the mirror, and the MATLAB
gate — after run 34551996700 on `0394009` first turned both green. All twenty-five classes loaded,
the manifest verified over 166 files, the static checks clean and the warning inventory empty.
The count was predicted at 612 in writing before the run and came back 612. Tier: CI only. This session had no MATLAB and could not run the gate locally, so
every claim below rests on the CI verdict and on `tools/python`, never on a local run.

Getting there took seven rounds and cost twenty-one defects, recorded as D-55 to D-62 in §5a.3c.
The two worth naming here, because neither is a tolerance and neither was visible to any static
check:

- **Dense output was extrapolating on every query that was not exactly on a node.** `eval`
  bracketed from below, so every time strictly between two nodes was read one step off the end of
  the stencil. The only symptom was a single leaked warning identifier in a run whose failure
  digest was empty — a run with nothing else wrong with it. D-62.
- **The startup iterated at the start of the arc while seeding from the breakpoint.** `coreStartup`
  evaluates the model in three places and only the fixed-point iteration had lost its base node,
  which was invisible for as long as every startup began at node 0. A restart at a discontinuity
  therefore rebuilt its table out of the OLD side of the jump: the one thing a restart exists not
  to do, costing a factor of 1e9 in the one test that measures it. D-57.

Three numbers that were asserted and are now measured, each reproduced in `tools/python` before
being trusted: symplecticity is the variational columns' TRUNCATION error and is `2.550e-08` at
order 8 and h = 60 against `1.931e-11` at h = 30, so the test asserts the ratio; the local-error
estimate matches the true local error to between 0.78 and 1.02 over three decades of h once the
fixture advances `sHalf` by the node it had been missing; and the compensated sum beats a
genuinely naive one by 394, not by the 6.5 a control that flushed every hundred steps reported.

**L3.4 `modelEncke` IS GREEN, 2026-09-11: 626 / 626 passed, 0 failed, 0 incomplete, `gate :
GREEN`.** Run 34570648164 on commit `e5cf537`, both jobs. All twenty-six classes loaded, the
manifest verified over 173 files, the static checks clean, the failure digest empty and the warning
inventory empty. The count was predicted at **626 = 612 + 14** in writing before the run and came
back 626. Tier: CI only — this session had no MATLAB and could not run the gate locally, so the
claim rests on the CI verdict and on `tools/python`.

Three rounds, and each cost one defect that no static check could see:
  - `tEncke` declared a static helper `run()`. matlab.unittest SEALS a method of that name, so the
    whole class failed to LOAD - and the runner reported 612 of 612 passed, zero failed, zero
    incomplete, `gate : NOT GREEN`. That is the sentence CLAUDE.md rule 3 exists for, and the
    load check is the only instrument that produced it.
  - `tEventsSeeTheTotalState` asked for a crossing the DRIVER never looks for. See the L6 finding
    below; the test's span now puts the crossing in the last step and says why.
  - The zero-perturbation fixture leaked `gjToolbox:dynamics:fdGradient` six times, twice per
    construction - once for the bare handle and once for the Encke wrapper above it. It declares
    its (zero) gradient now, which also turns the outer gradient validation on and so buys a check
    of the point-mass Jacobian on the "direct" path rather than merely silencing a warning.

What the next session could be wrong for not reading, all of it in §5a.3c: rectification is ANALYTIC and is not a breakpoint (D-63), so
nothing should be added to the planner for it; the 10x gain holds at order 4 with h = 120 s and
nowhere near order 7 (D-64), and the reason is that the answer is `r_ref + d`, which puts the
conic's own 3.2e-6 m per day into the total at full magnitude; the conic's epoch is ARC-relative
because `Grid.fromSpan` re-bases every run (D-65); and the Encke startup carries a roundoff floor
because its right-hand side is a difference (D-66). Tier B throughout: three tests in
`test_l0_mirror.TestEncke` and a byte-exact Python mirror of `exportHelpHtml`
(`tools/python/make_doc_html.py`) stand in for the MATLAB that was not available.

**AN L6 FINDING, OWED AND NOT FIXED HERE.** `gjToolbox.propagate` calls
`coreEvents` once per SEGMENT, and `coreEvents` refines inside the LAST STEP of
the state it is given. An arc without breakpoints is one segment, so a crossing
anywhere but in the final step is never looked for — `Options.Events` documents
the ODE convention, which a caller will read as "every crossing". It was found
by `tEncke.tEventsSeeTheTotalState`, whose span is now chosen to put the
crossing in the last step with that reason written into the test. Fixing it
belongs to L6: `coreEvents` would have to be driven per step, or per collected
block, and that is a second change in a review about the dynamics interface.

**Critical path to v3.0-minimal:** L0 → L1 → L2 → L3 → L4 → L5 → L6, with `stormerCowell` and
`rkn1210` pulled forward from L8 into L4. That is seven prompts to a correct, epoch-exact,
exactly-coefficiented, POD-capable propagator.

**Then:** L7 → L9 → L10 for a releasable toolbox; L8 when a real need for an alternative appears.

**Force modelling is a separate document.** Do not begin `OFM_ForceModel_Handover.md` until the
**L3 gate** has passed — it implements an interface that must be stable first.

**THE L9.5 ROUND IS GREEN, 2026-09-11: 677 / 677 passed, 0 failed, 0 incomplete, `gate : GREEN`,
80.80 s.** Run 34642649167 on commit `7e88778`, both jobs — the static gate with the mirror, and the
MATLAB gate on the self-hosted Windows runner. The failure digest is empty and the warning inventory
is empty. Tier: CI only. This session had no MATLAB and could not run the gate locally, so the claim
rests on the CI verdict and on `tools/python`.

**The prediction reconciles exactly.** Written before the run: `tWorkPrecision` adds 21 test points,
of which 20 are in the default tag set — 5 unit, 4 property, 8 contract, 3 precision, and 1 `perf`.
No class here is parameterised, so the declared count and the executed count agree without the
`TestParameter` correction §12.2 records; `scripts/count_tests.py` confirmed the declared 21 and the
split independently before the push. The two renamed `tCoeffTables` perf tests are one-for-one
replacements and changed no count. **Predicted 657 + 20 = 677; executed 677.** The first round
returned 676 / 677 with one failure and the same total, so the count was confirmed before the defect
was fixed.

One defect, and it is the kind only a contract test can see: `iRunCustom`'s contract errors were
swallowed by `iRun`'s try/catch, which made a documented identifier unreachable and let a broken
handed-in runner be filed as a failed configuration. D-82.

**THE ORDINATE-COEFFICIENT ROUND IS GREEN, 2026-09-11: 678 / 678 passed, 0 failed, 0 incomplete,
`gate : GREEN`, 85.32 s.** Run 34651293503 on commit `3f63ee1`, both jobs. Empty failure digest,
empty warning inventory. Tier: CI only.

**The prediction reconciles exactly.** Written before the run: one new test point,
`tCoeffGenerate.tOrdinateRowsAreTheClassicalAdamsRows`, unparameterised, in the `unit` tag, with
`scripts/count_tests.py` confirming the declared total moving 417 -> 418 and `unit` 127 -> 128 and
nothing else touched. **Predicted 677 + 1 = 678; executed 678.** The `perf` total is therefore
expected at 691 and has not been dispatched for this round - nothing here touches a `perf` test.

**It took two rounds, and the first failure was in the CHECK rather than the coefficients** - the
int64 ceiling of D-85, which this repository had already measured and recorded for the summed rows.

**And the `perf` tag is green too, 2026-09-11: 690 / 690, `gate : GREEN`.** Run 34643068646, a
`Full` dispatch on the same commit, tags `unit property contract precision regression perf`. It
carries the work-precision deliverable (D-84) and confirms D-79's three repairs (D-83).

### The L8.2 + L8.5 round: the count predicted before the run

Written before anything was dispatched, reconciled three ways. Two new classes, neither
parameterised, and one test added to an existing class:

| class | unit | property | contract | precision | perf | declared |
|---|---:|---:|---:|---:|---:|---:|
| `tStormerCowell` (new) | 5 | 5 | 8 | 1 | 1 | **20** |
| `tBatch` (new) | 3 | 2 | 7 | - | 1 | **13** |
| `tGjDynamics` (+1) | - | - | +1 | - | - | 20 -> **21** declared, 21 -> 22 executed |

`tGjDynamics` declares one fewer than it executes: `tBindingsAgreeBitForBit` is parameterised
over `binding = {scalar, vectorized}` and runs twice.

**Default tier (`unit property contract precision regression`): 678 + 19 + 12 + 1 = 710.**
**`Full` tier (the same plus `perf`): 691 + 20 + 13 + 1 = 725.**

The `Full` baseline is 691 and not the 690 that was measured, because the ordinate-coefficient
round added one `unit` test after that dispatch.

**First dispatch, 2026-09-12: 709 / 710, `gate : NOT GREEN`, 98.98 s.** Run 34696630304 on
commit `b858717`. **The prediction reconciled exactly - the executed total is 710** - and both
defects are in the tests rather than in the integrators:

1. `tStormerCowell.tRestartRefusesAnOrdinateSolution` asserted `T(end) = 7200` on a
   continuation whose `T` starts at zero. D-90; the toolbox is right and the assertion was
   wrong, for the second round running against a constraint this file already recorded.
2. **Six leaked `gjToolbox:dynamics:fdGradient` warnings - NOT GREEN on an empty baseline
   even with one failure fixed.** Five gradientless fixtures in `tStormerCowell` (three
   constant-field runs, the two coupling models) and the `mockDynamicsSource` behind the
   breakpoint refusal. Each now declares `FiniteDifferenceFallback = false`, which is R5's
   answer - the fixture says it wants no gradient - rather than `warning('off')` muting a
   statement that is correct wherever else it fires.

**D-95 THE ONE BAND I DID NOT MEASURE IS THE ONE THAT FAILED.** `tIrkTables`
carries six tolerances. Five were set from measured residuals on the shipped
doubles before the first dispatch. The sixth, on the antiderivative relation
`d/dsigma interpA = interpB`, was set at `AbsTol 1e-14` **by analogy with its
neighbours** - and it was the only test that failed, at index 6 of s = 8:
residual 2.842e-14 against a coefficient of -169.4.

The residual is a **relative** error of 1.68e-16. One ulp. Nothing was wrong
with the tableau.

What was wrong is that this is the only quantity in the file that is not
O(1): the Lagrange basis coefficients of eight interior nodes reach **2275**,
spanning three decades across s = 2..8, so an absolute band of 1e-14 sits below
the roundoff of its own operands. Measured worst relative residual, flat in s
exactly as one ulp should be:

| s | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| worst relative | 0 | 0 | 1.20e-16 | 1.71e-16 | 1.83e-16 | 2.17e-16 | 2.08e-16 |
| worst absolute | 0 | 0 | 4.44e-16 | 3.55e-15 | 1.42e-14 | 1.14e-13 | 2.27e-13 |
| largest coefficient | 1.4 | 3.3 | 10.5 | 33.6 | 130.9 | 533.8 | **2274.9** |

Now `RelTol 1e-14` with `AbsTol 1e-15` beside it for the leading coefficients,
which are exactly zero and which a relative comparison cannot admit.

**AND THE MEASUREMENT REPRODUCES THE FAILURE EXACTLY, which is what makes the
fix more than a guess.** The absolute residuals above cross 1e-14 at s = 6 and
stay above it at s = 7 and 8; below that they do not. CI failed at s = 6, 7 and
8 and passed at s = 2 to 5 - three stage counts, several assertions each,
inside the one test method the framework counted as one failure. The band was
wrong exactly where the arithmetic says it had to be.

**The other five were re-checked in the same pass and all hold**, 9x to 42x
clear of their measured worst: Gauss property 1.11e-16 / 1e-14, symmetry exactly
0 / 0, row sums 2.22e-16 / 1e-14, interpolant against the tableau 2.37e-13 /
1e-11, published tableaux 1.11e-16 / 1e-15.

This is R6 stated as a procedure rather than a principle: **measure the residual
before writing the band, every band, and never carry one across from a
neighbouring test** - the neighbour's quantity may not have the neighbour's
scale.

### The L8.3 round A count, predicted before any dispatch

One new class, unparameterised, and no existing test class touched
(`git diff origin/main -- tests/` names only `tIrkTables.m`):

| class | unit | property | contract | declared |
|---|---:|---:|---:|---:|
| `tIrkTables` (new) | 4 | 5 | 5 | **14** |

**Default tier 710 + 14 = 724. `Full` tier 725 + 14 = 739.**

**First dispatch, 2026-09-13: `gate : NOT GREEN`, ONE test failed.** Run 34777066826 on
`cf6c0c9`. The failing test is
`tIrkTables.tTheDensePositionIsTheAntiderivativeOfTheVelocity` and nothing else; the failure
was a tolerance, not a number, and D-95 records it.

**Second dispatch, 2026-09-13: 724 / 724 passed, 0 failed, 0 incomplete, `gate : GREEN`,
90.23 s.** Run 34777407284 on `ce34961`, both jobs. Empty failure digest, empty warning
inventory. **The prediction reconciled exactly: 724 written before the round, 724 executed.**
The first dispatch was therefore 723 / 724 - stated only now, and derived from a MEASURED
total on an identical test set (the fix changed one tolerance and no test count), rather than
from the prediction, which is what was refused an hour earlier.

**And the `perf` tier is green on the same commit: 739 / 739, `gate : GREEN`.** Run 34777677254,
a `Full` dispatch on `0fc3b5b`, tags `unit property contract precision regression perf`. Warning
inventory `none`, every class 0 failed and 0 incomplete, `tIrkTables 14/14` in 0.96 s. **739
predicted, 739 executed**, summed from the complete per-class table in the log - all
thirty-three classes - rather than inferred from the default tier plus a remembered perf count.

**Both tiers of L8.3 round A therefore reconcile exactly with the prediction written before the
round began.** The local MATLAB verdict stays owed; CI does not discharge it (O37). No `perf` row in the new
class, deliberately: the accessor's memoisation is asserted bitwise as a contract, and its
SPEED is the same `containers.Map` pattern `tCoeffTables` already measures.

**Second dispatch, 2026-09-12: 710 / 710 passed, 0 failed, 0 incomplete, `gate : GREEN`,
88.74 s.** Run 34697045467 on commit `ef3e117`, both jobs. Empty failure digest, empty warning
inventory. **Tier: CI only, and only the default tag set.** Two of this round's 33 new tests
are `perf` and were not in it; the `Full` tier is predicted at 725 and is owed, as is the
local MATLAB verdict, which CI does not discharge (O37).

**And the `perf` tier is green on the same commit: `gate : GREEN`, warning inventory `none`,
every class 0 failed and 0 incomplete.** Run 34697257842, a `Full` dispatch on `d771937`, tags
`unit property contract precision regression perf`. The per-class table sums to **725**, the
number predicted before the round began. `tStormerCowell` 20/20 in 2.46 s, `tBatch` 13/13,
`tGjDynamics` 22/22.

Both new `perf` budgets held on the first dispatch, and both are ratios by construction: the
ordinate stepper against the summed kernel, and the batch against K individual
`gjToolbox.propagate` calls. Neither reports a number unless it fails, which is the point - an
absolute figure on this runner would have been a measurement of the runner.

**The integrators were right on the first run.** Both defects the first dispatch found were in
the tests - a wrong assertion and six leaked warnings - and `gjToolbox.altStormerCowell` and
`gjToolbox.propagateBatch` themselves ran clean from the start, on numbers pre-checked against
the Python mirror. That is what the tier-B discipline is for; what it did NOT catch is the one
thing a mirror cannot, a claim about MATLAB semantics this repository had already recorded.

---

## 7. Final integration checklist

Before declaring v3.0 complete:

**Numerics**
- [ ] `gjToolbox.coeffVerify("all")` passes for orders 2–14; order 8 matches Berry & Healy bit-for-bit
- [ ] Order of convergence measured and correct for orders 4, 6, 8, 10, 12
- [ ] Polynomial exactness to 1e-14 for degree ≤ order−1
- [ ] Epoch invariance: 0 vs 7.5e8 s agree to the roundoff floor
- [ ] 5-day Kepler energy drift < 1e-13 and statistically non-secular
- [ ] STM verified against finite differences to 5 digits; symplectic to integration accuracy
- [ ] Time reversibility to the roundoff floor
- [x] Koblick GJ8 cross-validation reproduced against analytic truth *(run once 2026-09-17; measured figures in 5a.3an, D-220)*

**Interface**
- [ ] One entry point (`gjToolbox.propagate`); the public surface is exactly the eight documented functions
- [ ] Every error identifier documented and fired by a test, in both directions
- [ ] `gjToolbox.Options` and `gjToolbox.Solution` immutable
- [ ] Alternatives are drop-in substitutable
- [ ] `restart()` reproduces a single long run bit-for-bit

**Performance**
- [ ] Force-eval counts exact and asserted for every phase
- [ ] Interpreter overhead per step measured and recorded (the MEX decision number)
- [ ] `m = 13` costs < 2× `m = 1`
- [ ] Batch parallel efficiency measured, with the documented crossover

**Robustness**
- [ ] Smoothness monitor fires on undeclared discontinuities
- [ ] Declared breakpoints restore full order
- [ ] Startup non-convergence errors rather than exiting silently
- [ ] Budget exceedance errors with a phase breakdown

**Delivery**
- [ ] `buildtool package` green from a clean tree
- [ ] `.mltbx` installs, `doc` integration works, smoke test passes, uninstall clean
- [ ] Nine example live scripts run end to end
- [ ] Theory PDF, CHANGELOG and generated benchmarks present and consistent
- [ ] No hard-coded version literal outside `gjToolbox.versionInfo` *(mechanised at L0: `gjToolboxBuild.scanHardcodedVersions`, run by `buildtool check` and by every `run_gjToolbox`)*
- [ ] `run_gjToolbox()` reports GREEN from a clean tree, with the ship manifest verified
- [ ] Coverage ≥ 90 % statements, 100 % of public functions

---

## 8. STANDING PROJECT RULES *(added 2026-07-31; these bind every later level)*

These are process rules, not code rules. §2 governs how a file is written; this section governs how a
round is run. Every one of them was learned from a failure that produced a *green-looking* result.

### S1 — One runner, one output file

`runTest_odeSuite.m`, in the repository root, is the only entry point for running tests (it was
`tests/run_gjToolbox.m` until D-329, 2026-12-11), and `tests/last_run.txt` is the only
artefact a review reads. A level is judged from that file and nothing else.

* `runTest_odeSuite(tier)` runs one of two tiers, `"fast"` (default) or `"deep"`; `Suite`, `Name`
  and `Tag` narrow **the same run**.
  There is deliberately no second engine that could drift from it. `buildtool test` and
  `buildtool testDeep` call the runner rather than constructing suites of their own.
* It calls `runtests` **once per file**. `runtests` over a folder silently omits a file that fails to
  load: the remaining files still report green while an entire class never ran. A load failure is
  counted as a failure, attributed to one file by name, and listed explicitly.
* It runs the **static half of the gate too** — the version scan, the help-conformance scan and
  `codeIssues` at error severity — so that one uploaded file answers the whole acceptance gate rather
  than half of it while reading like the whole.
* It writes the log **before** printing the console summary, and every step that merely *observes* the
  run - arming warnings, reading the environment, scanning the sources - runs through a guard that
  records a failure and steps over it. **Instrumentation may cost its own output, never the record.**
  A `.setupErrors` entry turns the gate red, so nothing is swallowed; the round simply is not lost.
* **GREEN** means all of: manifest verified; static checks clean; no instrumentation step threw; at least one class discovered; every
  discovered class loaded; zero failed; zero incomplete; no warning identifier outside the baseline.
  The pass count alone is not the gate.
* **One log file, and the log says who wrote it.** `buildtool test`, `buildtool testDeep` and a bare
  `runTest_odeSuite()` all land in `tests/last_run.txt`, on purpose: a reviewer must never have to work out
  which of several files is current. The cost showed itself the moment L0 went green - the header was
  identical whichever invocation produced it, so the file could not answer "is this the build or a hand
  run?". It answers now, on an `invoked` line: the build tasks pass their own name, a direct call is
  derived from the stack. A run worth keeping goes to its own file with `LogFile`.
* **The fast tier is every deterministic tag** of the registry in `iKnownTags` (D-212) and the deep tier adds only `speed` (D-32, D-242, D-329). The split is determinism, not weight. A category outside the default is a category outside the gate, and that has to be a decision rather than an inheritance.
* The warning **baseline is empty**, and adding to it is a handover-level decision, not a way to quiet
  a noisy test. A test that raises a warning on purpose turns it off for the duration with an
  `onCleanup` restore.
* Test classes are **discovered**, never registered: `tests/t*.m` that are `classdef` files. A file
  matching the glob that is not a class is reported as skipped, so a fixture left behind by a crashed
  run announces itself instead of turning into a mysterious load error.

### S2 — The tree ships with a manifest, and the runner checks it first

`docs_src/MANIFEST.txt` lists every text file with its LF-normalised line count, a cheap two-part
checksum and a SHA-256 prefix. `tools/python/make_manifest.py` generates it; `run_gjToolbox` verifies it
**before discovering a single suite**, because if files went missing the class list is already wrong
and every number below it describes a tree that is not the one that was shipped.

Base MATLAB has no SHA, so the *cheap* checksum is the one MATLAB verifies:
`s1 = mod(sum(b), 65521)`, `s2 = mod(sum(b .* (n:-1:1)), 2147483647)`. It catches truncation,
substitution and reordering — the whole of the transfer-loss failure mode — and is not proof against a
crafted collision, which nothing here needs. Line endings are normalised on both sides first, so a zip
round trip through a Windows tool does not report the entire tree as altered; a check that cries wolf
is worse than no check.

**Regenerate the manifest after every edit**, before building the zip:
`python3 tools/python/make_manifest.py`.

It lists only what git does not ignore, so `.gitignore` is what keeps a build
output out of it. For the same reason it runs only at the top of a clone, and
refuses anywhere else. Verifying a zip in MATLAB needs neither (D-157).

### S3 — The round protocol

1. A level is delivered as **one zip** containing the whole repository, this handover updated, and a
   regenerated manifest.
2. In a fresh MATLAB, from the repository root:
   ```matlab
   setup_odeSuite();           % path, saved; kernel; Help-browser index
   runTest_odeSuite();         % tier "fast"; writes tests/last_run.txt
   ```
3. Upload **`tests/last_run.txt`**. Nothing else is needed, and no screenshot substitutes for it. A
   second run overwrites it, so give a run you want to keep its own file:
   `runTest_odeSuite("deep", "LogFile", "deep_run.txt")`.
4. The next round starts from that file: every defect it shows is fixed before any new level begins.

### S4 — MATLAB availability is stated, never assumed

The authoring sandbox has **no MATLAB and no Octave**, and there is no MATLAB MCP connector. Every
numerical or behavioural claim about MATLAB is therefore marked **UNVERIFIED** until a `run_gjToolbox` log
says otherwise, and each level ships a **Python mirror** that reproduces the decision logic and runs
the repository scanners against the real `.m` files. A mirror pass is evidence about the *logic*; it
is not evidence that the *MATLAB syntax* runs. This is the §1 preamble's last paragraph, made
operational.

### S5 — Provenance, and the absence of version numbers

Every file carries `Generated <date> <HH:MM> UTC by Claude <model> (Anthropic).` and **no version
number** — the version lives only in `gjToolbox.versionInfo` (D-10). The structural lint enforces the footer; the
version scan enforces the absence.

### S6 — Documentation is generated where it can be

Per-function reference HTML is rendered from the help blocks by `gjToolboxBuild.exportHelpHtml`, so
layer-2 documentation cannot drift from layer 1. Only the ten *topic* pages of §3.2 are authored by
hand, as `.mlx`, at L10.

**That MATLAB function is the only generator, and a Tier-B session does not write those pages by
hand.** It cannot run the generator, and a careful transcription that survives becomes a second
generator with no tests - which is exactly what happened here and is recorded as D-25. The route is:
CI runs the generator after the gate and uploads its output as an artefact; a session downloads it and
commits only the files its change touched; **CI never commits**. Enumerate any further gate whose
subject is a generated artefact *before* the tier goes away, not during the outage - the outage is
when a shortcut looks reasonable.

### S7 — Trust the verification, not the tree

Twice during L0 the working tree was silently replaced by files this project did not write. Assume a
tree can be wrong for reasons nobody intended. This is why the manifest exists (S2), why the mirror
asserts that its own literals appear in the MATLAB source, and why every round ends at your machine
rather than in the sandbox.

---

## 9. WHAT L1 INHERITS *(added 2026-07-31)*

Paste §1 + §2 + §4.1 + the L1 fenced prompt into the next chat, as §0 rule 2 says. This section is the
short list of what already exists, so that the L1 chat neither re-invents it nor works around it.

**Callable from L1, with these exact signatures:**

```matlab
v  = gjToolbox.versionInfo()                       % struct; also "string" and "check"
gjToolbox.mustBeOrder(k)                 % integer, 2 <= k <= 14, message names int64 capacity
[kMin, kMax] = gjToolbox.orderRange()    % the 2 and the 14, single point of access
gjToolbox.mustBeStepSize(h)              % finite, nonzero, real, scalar DOUBLE; sign free
gjToolbox.mustBeStateVector(x)           % real, finite, nonempty, vector
gjToolbox.mustBeStateMatrix(Y)           % real, finite, n-by-m, n >= 1, m >= 1
gjToolbox.mustBeMonotonicTime(t)         % real, finite, strictly monotonic, either direction
gjToolbox.mustBeDynamics(d)              % degrades gracefully until gjToolbox.Dynamics exists (L3)
gjToolbox.mustBeFiniteHandle(f, nIn)     % function_handle, arity checked, nargout > 0
s  = gjToolbox.valueSummary(x)           % bounded-length value renderer for error messages
b  = gjToolbox.Budget(maxEvals)          % b.count(phase), b.count(phase, k), .total, .byPhase,
                                       % .reset(), .summary(); gjToolbox.Phase is the enumeration
```

**Notes that bear directly on L1:**

* **`gjToolbox.Rat` does not exist yet.** It is L1.1's first deliverable, and it belongs in
  `+gjToolbox/` beside the validators. `gjToolbox.mustBeOrder` already refuses orders outside 2–14 with a
  message naming int64 capacity, so `Rat`'s `gjToolbox:rat:overflow` is the *second* line of defence, not the
  first.
* **`orderRange` is where 2 and 14 live.** If L1's measured bit budget ever moves the ceiling, change
  it there; `mustBeOrder` keeps the limits as literals for speed and a `[PROPERTY]` test asserts the
  two agree, so a change in one place fails loudly rather than drifting.
* **The `coeff` build task already exists** and currently prints `SKIP` because `gjToolbox.coeffGenerate` is
  absent. It will start enforcing R2 — regenerate and diff against the committed data file — the
  moment L1 lands, without any edit to `buildfile.m`.
* **`tests/tRat.m`, `tests/tCoeffGenerate.m`, `tests/tCoeffTables.m`, `tests/tCoeffVerify.m` are
  discovered automatically.** They need no registration anywhere; they need only to be `classdef`
  files whose name starts with `t` (S1).
* **Every new file must carry the help template of §2.1 and the provenance footer of S5**, or
  `buildtool check` and `run_gjToolbox` both fail on it. That is deliberate: it is cheaper to write the help
  than to add it later.
* **The exact-rational coefficients are the highest-value artefact in the project.** The Python
  mirror already has the pattern to verify them independently: `fractions.Fraction` reproduces the
  generator's arithmetic without int64 limits, so a disagreement between the mirror and `gjToolbox.coeffData`
  is a real defect rather than a tolerance question. Use it.

**Nothing from L0 is open.** D-16 closed on a measured 0.062 us/call; D-19 closed as MIT, copyright Matthias Weigelt. L1 can start.

**One obligation that is NOT L1's, and it is now discharged as far as this document can discharge it:** the sister force-model specification was called `OFM_ForceModel_Handover.md` here and was written against `gj.DynamicsSource` and `gjDynamics`, which §10 renamed. **The sister document exists, and it is `HANDOVER.md` in `astrobayer/orbitintegration`**, whose `Source` class is built against `gjToolbox.DynamicsSource` as `main` defines it (issue #22, re-scoped 2026-09-14). What was owed in THIS document was the name, and the name is corrected here and at §9. What the sister repository's own text says is not this document's to assert.

---

---

## 10. NAMESPACE MIGRATION - WHAT MOVED, AND THE TWO THINGS THAT COULD NOT *(2026-08-01)*

Decision D-24 flattened `+gj/+util`, `+coeff`, `+core`, `+model`, `+alt` into one namespace,
`gjToolbox`, and moved the loose `toolbox/gjXxx.m` entry points inside it. Sections 0 to 7 above have
been rewritten throughout to the new names; this section is the map, so no later chat has to guess.

| was | is |
|---|---|
| `gjVersion` | `gjToolbox.versionInfo` |
| `gjPropagate`, `gjPropagateBatch` | `gjToolbox.propagate`, `gjToolbox.propagateBatch` |
| `gjOptions`, `gjDynamics` | `gjToolbox.Options`, `gjToolbox.Dynamics` |
| `gjSelectStep`, `gjCompare`, `gjInvariants` | `gjToolbox.selectStep`, `.compare`, `.invariants` |
| `gj.Solution`, `gj.Grid`, `gj.Plan` | `gjToolbox.Solution`, `.Grid`, `.Plan` |
| `gj.DynamicsSource`, `gj.FunctionHandleSource` | `gjToolbox.DynamicsSource`, `.FunctionHandleSource` |
| `gj.util.X` | `gjToolbox.X` - names were already unambiguous |
| `gj.coeff.generate`, `.tables`, `.verify`, `.data` | `gjToolbox.coeffGenerate`, `.coeffTables`, `.coeffVerify`, `.coeffData` |
| `gj.core.startup`, `.step`, `.interpolant`, `.lte`, `.events`, `.reseed`, `.plan` | `gjToolbox.coreStartup`, `.coreStep`, `.coreInterpolant`, `.coreLte`, `.coreEvents`, `.coreReseed`, `.corePlan` |
| `gj.model.variational`, `.encke` | `gjToolbox.modelVariational`, `.modelEncke` |
| `gj.alt.stormerCowell`, `.rkn1210`, `.mcpi`, `.irkGauss` | `gjToolbox.altStormerCowell`, `.altRkn1210`, `.altMcpi`, `.altIrkGauss` |
| `gj.reference.twoBody`, `.oscillator`, `.j2` | `gjToolbox.referenceTwoBody`, `.referenceOscillator`, `.referenceJ2` |
| `gj:...` identifiers | `gjToolbox:...` |
| `gjVersion:matlabTooOld` | `gjToolbox:version:matlabTooOld` |
| `gjbuild.*`, `gjbuild:*` | `gjToolboxBuild.*`, `gjToolboxBuild:*` |
| `run_gjt`, `gjt_setup` | `run_gjToolbox`, `gjToolboxSetup` |

**The prefix rule is not decoration.** Inside a package folder, a member is reachable from every other
member by its *short* name. A flat `gjToolbox.step` would therefore shadow `step` for the whole
toolbox, `gjToolbox.data` would shadow `data`, and `gjToolbox.version` would shadow `version` - which
`versionInfo` itself calls. The former sub-namespace, carried as a prefix, both prevents that and
keeps the layer visible in the name, which is what `+core` and `+coeff` were actually doing.

### The two things that could not move

1. **`toolbox/` stays.** It is not a namespace; it is the packaging root.
   `matlab.addons.toolbox.ToolboxOptions` takes a *folder*, and everything beneath it ships. `toolbox/`
   is what keeps `tests/`, `tools/`, `docs_src/` and this document out of the `.mltbx`. Moving the
   package to the repository root would ship the test suite and the build scripts to every user, or
   force an explicit per-file packaging list that would then need its own drift check. The folder is on
   the path and never appears in a name, so it costs nothing.
2. **A namespace needs a `+` folder.** "One level higher" and "in a namespace" are mutually exclusive
   for the same file: loose files in the ship root are global functions with a prefix, and a namespace
   is a folder literally named `+gjToolbox`. What moved one level higher is the *sub*-namespace level:
   `toolbox/+gj/+util/Budget.m` was three levels deep and `toolbox/+gjToolbox/Budget.m` is two.

### What this obliges elsewhere

The force-model side of the **frozen interface** is specified in `HANDOVER.md` of
`astrobayer/orbitintegration` - the document this handover used to call `OFM_ForceModel_Handover.md`,
written when it did not yet exist. The pre-D-24 names `gj.DynamicsSource` and `gjDynamics` that the
old reference carried are retired by §10; the consuming repository builds against
`gjToolbox.DynamicsSource` and `gjToolbox.Dynamics`. Nothing in this project depends on the old
names, and nothing here is owed a rename any more (issue #22).

---

---

## 11. L1 DERIVATION RECORD - the mathematics, settled *(2026-08-20)*

The coefficients are the highest-value artefact in the project, so the derivation was
established and verified before any MATLAB was written. This section records the result, because a
later chat must not have to re-derive it, and because **two statements in the L1.1 prompt turn out to
be wrong** and the corrections matter.

### 11.1 The derivation

With `f_n(a) = sum_k b[n,k] a(k)` and `q_n(a) = sum_k A[n,k] a(k)`, the two summed recursions of the
prompt force

    f_n - f_{n-1} = int_{n-1}^n a - (a(n-1) + a(n))/2                    (1)
    q_n - q_{n-1} = f_{n-1} + int_{n-1}^n int_{n-1}^u a - a(n-1)/2       (2)

Equation (1) is the trapezoid defect: known exactly, for any polynomial. These fix only the
DIFFERENCES of the rows.

What fixes the rows themselves is **shift invariance**, and it does so uniquely. Because `s` and `S`
are global sequences, a node's correction may not depend on which window it currently sits in, so
`f_n = g o E^n` and `q_n = p o E^n` for single functionals `g`, `p`. Substituting into (1) and (2)
turns each into one functional equation for one unknown. The operator `I - E^{-1}` is **injective** on
the dual of the polynomials of degree <= order - a shift-invariant functional there is identically
zero, by induction on the monomials - so each equation has exactly one solution.

**There is therefore no free anchor row.** The L1.1 prompt speaks of "the remaining degrees of freedom
(the anchor rows)" being fixed by shift invariance "plus one gauge condition absorbed by the S_0
seed". Measured: after shift invariance there is nothing left to fix. The gauge is not a second
condition; it is the *seeding* of `s_0` and `S_0` at startup, which is an L4 concern and not a
coefficient. v1.8's hard-coded anchor rows were a symptom of solving a system that was underdetermined
only because shift invariance had not been imposed.

The moments come out as the Euler-Maclaurin constants, which is the first sign the derivation is
right:

    g(u^d) : m = [0, -1/12, 0, 1/120, 0, -1/252, 0, 1/240, ...]   = -B_{2k}/(2k), odd d only
    q(u^d) : p = [1/12, 0, -1/120, 0, 1/252, 0, -1/240, ...]      even d only

and the row is then the functional evaluated on the Lagrange basis, `row_k = Phi(L_k)`, with no linear
solve at all.

### 11.2 What was verified, and how

| Check | Result |
|---|---|
| Scheme exact on every monomial 0..order, orders 2-14, even AND odd, at every stencil node and the one-sided predictor node | **exact, zero residual in rationals** |
| Two independent derivations - Gaussian elimination on the monomial system, and Lagrange evaluation of the functional - agree | **exact rational equality, orders 2-16** |
| Row sums: `sum_k b[n,k] = 0`, `sum_k A[n,k] = 1/12`, every row, every order | **exact** |
| Moment parity (`m` odd-only, `p` even-only), which is what makes the b rows antisymmetric and the a rows symmetric | **exact** |
| Correctly rounded rational -> double against an exact oracle | **0 mismatches** on every coefficient and 200,000 random 62-bit pairs |

### 11.3 The bit budget is worse than the prompt states, and the ceiling is firmer

The L1.1 prompt gives a measured table and asks for it to be re-derived. Re-derived, it does not
reproduce. Measured peak intermediate width, exact Gaussian elimination on the monomial system:

| order | prompt | measured (elimination) | measured (Lagrange) |
|---|---|---|---|
| 4 | 11 | 16 | 16 |
| 6 | 20 | 22 | 22 |
| 8 | 28 | 30 | 28 |
| 10 | 36 | 46 | 42 |
| 12 | 51 | 53 | 47 |
| 14 | 56 | 62 | **59** |
| 16 | 70 | 78 | 71 |

At order 14 the headroom to 63 bits is **4 bits, not 7** - and by the elimination route the prompt
prescribes, only **1 bit**.

**But the important correction runs the other way.** The peak intermediate turns out to EQUAL the peak
of the final coefficients: 59 bits at order 14, 65 at order 15. The limit is therefore not an artefact
of the elimination strategy at all - *the coefficients themselves do not fit*. No cleverer algorithm,
no better pivoting and no different basis can raise the ceiling. Decision Q6's range of 2..14 is
correct, and it now rests on a property of the answer rather than on a property of one method, which
is a considerably stronger footing. Order 15 must error for the same reason order 16 must.

### 11.4 Two consequences for the implementation

1. **The primary derivation path is Lagrange evaluation, not Gaussian elimination.** It produces the
   identical exact result, needs no linear solve at all, and leaves 4 bits of headroom where the
   elimination leaves 1. The elimination is kept as the cross-check demanded by requirement 2 - as is
   the requirement's own Newton backward-difference suggestion where it fits in int64. Flagged as a
   deviation from the prompt's prescribed method; the prompt's own instruction to defend the limit by
   measurement is what motivates it.
2. **`double(Num)/double(Den)` is not good enough.** At 59 bits both parts are past the 53 a double
   holds exactly, so that expression rounds both operands and then divides two wrong numbers - on
   random 62-bit pairs it returns the wrong double about **6%** of the time (measured). The conversion
   is done by integer long division with a round bit, a sticky bit and round-half-to-even.

### 11.5 Status of L1

`gjToolbox.Rat` and `tests/tRat.m` are delivered. `coeffGenerate`, `coeffData`, `coeffTables` and
`coeffVerify` are **not yet written**: this round bought the mathematics and the arithmetic
foundation, which is where L1's whole correctness lives. Deferring is a deviation from the rule that a
level ships whole (section 0), and it is flagged here rather than taken silently.

The Python mirror carries the full derivation (`derive.py`, `lagrange.py`, `bits.py`,
`roundeddiv.py`), so the generator has an exact reference to be tested against, and
`coeffData.m` will ship generated by that mirror with `buildtool coeff` regenerating it
byte-identically as the acceptance gate - a genuinely strong check, since any disagreement between the
MATLAB generator and the verified reference shows up as a diff.

---

---

## 12. CONTINUOUS INTEGRATION *(2026-08-23)*

The repository is **astrobayer/odeSuite**, public. `.github/workflows/ci.yml` is
modelled on `matweigelt/geomapper` (14-Aug-2026), which follows the shAnalysis CI: cheap static gates
before any runtime provisioning, a tight step-level cap on the MATLAB setup step, and repo-layout
assertions before the suite so a wrong working directory fails loudly instead of running nothing.


**Since 2026-11-22 (D-239): the MATLAB job is the organisation's shared local workflow.**
`ci.yml`'s `matlab` job became a call of `astrobayer/ci-actions/.github/workflows/matlab-local.yml@v1.5.0`
(ci-admin `docs/CI_GUIDE.md`, stage 2): the gate job, the MATLAB probe, the checkout, the upload and
the printing of `tests/last_run.txt` into the job log live there, and the kernel build, the gate, the
reference pages and the opt-in base64 dump are ONE MATLAB session in the order they had as steps.
The required check `MATLAB gate` became **`local / MATLAB local`**. `if: always()` after `static`
stays (D-25's escape hatch); the gate's error is rethrown after the pages are regenerated, so a red
gate still regenerates them. The full-log print replaces the PowerShell failure digest (the shared
workflow prints the whole file). The table below describes the jobs before that change.
Since 2026-11-30 (D-245) the call is pinned to `v1.6.0`, which passes `DATAPOOL`.
### 12.1 Shape

| job | needs | licence | what it judges |
|---|---|---|---|
| `static` | - | no | ship manifest, its fault-injection self-test, the repository checks, then the full Python mirror |
| `matlab` | `static` | free (public repo) | `run_gjToolbox("Strict", true, "Label", "CI")` - the whole gate |

Triggers are `push` on `main` plus `pull_request` plus `workflow_dispatch`. Not `push` on every
branch: that pairing runs everything twice the moment a pull request exists. **A branch without a pull
request therefore gets no runs at all** - the draft PR is what buys the verdict (`WORKFLOW_GUIDE`
Part 5).

CI calls the **gate**, never a bare runner: `run_gjToolbox` already carries the manifest check, the
static half (version-literal scan, help conformance, code analyzer), per-file `runtests` so a load
failure is attributable, the warning inventory and the green judgement, and errors under `Strict`.
`buildtool test` delegates to the same runner, so there is exactly one definition of "the suite" (R1).

The Tier-B artefact route of `WORKFLOW_GUIDE` Part 6 is wired: after the gate, CI regenerates
`toolbox/doc/html` and uploads it as an artefact. **CI never commits.** A session downloads the
artefact and commits only the files its change touched.

### 12.2 First verdict

**Green on CI, MCP debt open** - in those words, never as "green" (`WORKFLOW_GUIDE` Part 6).

Run [32651149246](https://github.com/astrobayer/odeSuite/actions/runs/32651149246), branch
`ci/github-actions`, 2026-08-23. MATLAB R2026a Update 4 on `ubuntu-latest`, no Parallel Computing
Toolbox. Both jobs green: manifest verified over 59 files, version literals none outside
`versionInfo.m`, help conformance clean, code analyzer available and silent, **129 / 129 test points,
0 failed, 0 incomplete, 10.73 s**, warning inventory empty.

Note the release: the runner is **Update 4** where the last MCP run was Update 3. That is the CI/MCP
split doing its job, and it is why both tiers are reported separately.

**Prediction reconciliation, and a correction to the method.** Predicted 117; executed 129. The
prediction is a finding even when the suite is green, and this one was wrong for a reason worth
keeping: the grep counted test-function *declarations*, and MATLAB expands a parameterised test into
one point per parameter value. `tBudget` carries a six-valued `phaseName` (+5) and `tValidators` an
eight-valued `order` (+7). 117 + 5 + 7 = 129, exactly. Per class the executed counts also match the
last MCP run where the classes are unchanged - `tRunner` 35 -> 37 is the two label tests added with
the invocation-provenance change, and `tRat` 26 is new. **A declared-versus-executed reconciliation in
this project must add the cardinality of every `TestParameter` property, or it under-counts by
construction.**

### 12.3 Debts opened by this round

| debt | why | discharged by |
|---|---|---|
| **MATLAB MCP unavailable.** The bridge is down, so no verdict from the local machine. | Development continues against CI per O37; the row carries the reason, not just the word. | An MCP run of `run_gjToolbox()`. CI green does NOT discharge it: the tiers cover different ground on purpose - CI is a hosted Linux runner without the Parallel Computing Toolbox, and it is now also a different MATLAB update than the local machine. |
| **Branch protection on `main` is NOT set.** | The token lacks `Administration`; the endpoint returns 403. `WORKFLOW_GUIDE` Part 3 calls that the safer default. | Matthias, in the web UI: require the `static` and `matlab` checks, and require branches to be up to date. **Until then CI is a reporting system, not a gate** - anyone, including a future session, can merge red. |
| **The `csuites` job does not exist.** | ~~There is no native layer yet~~ - `csrc/` landed 2026-09-11 as a PROTOTYPE (D-73). It is already built and run in CI: `test_l0_mirror.TestNativeKernel` compiles it with `-Wall -Wextra -Werror` and checks it against the mirror, inside the existing `static` job. | A dedicated job is no longer urgent, and adding one is a WORKFLOW-ONLY change that may not be mixed with anything else (rule S6). Owed if and when the prototype becomes a shipped MEX layer. |
| ~~**`perf` is not gated in CI.**~~ **ROUTE OPENED 2026-09-11, decision D-77.** | perf stays OUT of the default tag set, and the reason is unchanged: a busy desktop would turn a pull request red for something that is not the code. What was missing was a way to READ the numbers without MATLAB. | `workflow_dispatch` gained a `full` input: the gate runs with `Full` true and the whole log is printed into the job. Exercised on run 34640098920, which produced the MEX figures of D-78 and found the three defects of D-79 on the tag's first execution anywhere. |

### 12.4 Findings raised, NOT fixed in this round

`WORKFLOW_GUIDE` Part 6b: a change that touches the workflow itself is never mixed with anything,
because the loop is what judges every other change and a round that alters it and something else has
no unmoved reference. These are therefore recorded and left:

1. ~~**`toolbox/doc/html` has TWO generators, and they already disagree.**~~ **CLOSED 2026-08-23,
   decision D-25.** Measured on the first CI run: fifteen content pages byte-identical,
   `gjToolbox.css` differing on four lines, because the MATLAB writer wraps its rules at a narrower
   column. Cosmetic on the day it was found - and the copy nobody reads is the one that rots, so it
   was not going to stay cosmetic. The Python renderer is deleted, a test asserts it has not
   reappeared, and the committed pages now come from the CI artefact.
2. ~~**There is no documentation sync gate at all.**~~ **CLOSED 2026-08-23, decision D-26.** It found
   two defect classes on its first run, neither of which reading had found in full: nineteen retired
   `GJ.UTIL.*` and `GJBUILD.*` names left by the namespace migration in uppercase See-also lines, and
   - separately, by hand - a **stale bit budget in shipped help text**. `mustBeOrder` and `orderRange`
   both stated 56 bits at order 14 with seven bits of headroom, taken from the specification's own
   table, which §11.3 measured as 59 bits and four. One of the two was in an ERROR MESSAGE, so the
   wrong number was being told to users. Corrected in the same round; the proper R1 fix - one
   authority for the bit budget, in code - lands with `coeffGenerate` at L1.1, where the measurement
   will live.
3. **Evidence and status share one file.** `DOCUMENTATION_GUIDE` Part 4 wants them separated: a records
   file holds evidence and never status, the handover holds status and points at the evidence.
   Sections 5a and 11 here hold both.
4. **No `codeAnalyzerConfiguration.json`.** `CODING_GUIDE` Part 1 recommends adopting the MathWorks
   MATLAB Coding Guidelines as a machine-enforced base layer. `run_gjToolbox` already runs
   `codeIssues`, but against the default configuration rather than that one.
5. **Category coverage is not counted.** `VALIDATION_GUIDE` Part 1 wants seven categories counted
   mechanically per public function, with exemptions that are claims of impossibility. This project
   uses the handover's six tags and counts nothing. An audit that asked this question for the first
   time in another project found 46 of 81 functions short after nine green runs.

---

*Revision P, 2026-08-24 · Claude Opus 5 (Anthropic). §0–§7 verbatim from revision A, with the §6
tracker updated for L0; §5a, §8 and §9 new.*
