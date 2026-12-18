% Gauss-Jackson Toolbox
%
% A doubly-summed Gauss-Jackson integrator for precise orbit
% determination, with the alternatives it is cross-checked against.
%
% THIS FILE IS WHAT "help gjToolbox" PRINTS, which is why it sits in
% the namespace folder rather than beside it: a Contents.m one level up
% describes a folder MATLAB does not associate with the namespace, and
% v1.8 put it somewhere "help" could not find at all.
%
% IT IS CHECKED, NOT MAINTAINED BY HAND. tContents asserts that every
% shipped function appears here exactly once and that each summary is
% the function's own H1 line, so this file cannot drift from the
% namespace it describes (decision D-225).
%
% Propagation - the entry point and the planner. The kernels it calls are
% gjToolbox.internal ("help gjToolbox.internal"): callable, tested, and
% without a compatibility promise (decision D-257).
%   Budget           Count and limit force-model evaluations.
%   compensated      Neumaier-compensated summation for the running sums.
%   Grid             Two-part time grid: an epoch, a step, an integer node index.
%   nativeState      Convert a kernel state between the MATLAB and native layouts.
%   nativeStepper    Call the native stepping kernel, or say why it is not there.
%   Options          The validated, immutable option set. An odeset analogue, typed.
%   optionSet        The options of any function: complete, checked and stamped.
%   Phase            Enumerate the force-evaluation phases counted by gjToolbox.Budget.
%   Plan             Everything decided before the first force evaluation.
%   propagate        Propagate an orbit with the doubly summed Gauss-Jackson method.
%   propagateBatch   K independent arcs from one model, in parallel where a pool exists.
%   selectStep       Pre-flight step-size and order selection, from a short probe.
%   Solution         The immutable result of a propagation, and everything about it.
%
% Dynamics - the force-model interface and the reference models
%   Dynamics                  The adapter between a DynamicsSource and the kernels.
%   DynamicsSource            The frozen interface between integrator and force models.
%   EnckeSource               Deviation from an osculating conic, as a dynamics source.
%   FunctionHandleSource      Wrap a plain @(t,r,v) acceleration in the interface.
%   modelEncke                Integrate the deviation from an osculating conic.
%   modelVariational          Extend a dynamics with its state transition matrix.
%   referenceInvariants       Exact constants of two-body motion, for drift tests.
%   referenceJ2               Point-mass gravity plus the J2 zonal term.
%   referenceJ2Secular        First-order secular rates of the J2 problem.
%   referenceKepler           Exact two-body motion by universal variables. THE ORACLE.
%   referenceOscillator       The harmonic oscillator, exactly solvable.
%   referenceTruthOscillator  The exact solution of the harmonic oscillator.
%   referenceTwoBody          Point-mass gravity, r'' = -mu*r/|r|^3.
%   VariationalSource         Trajectory plus partials, as one second-order system.
%
% Diagnostics - what a run reports, and how two runs compare
%   coeffVerify    Check the SHIPPED coefficient tables against their defining laws.
%   compare        Two arcs on a common grid, differenced in a frame people read.
%   Comparison     The difference between two arcs, in the frame orbit people read.
%   frames         Radial / along-track / cross-track geometry, for DIAGNOSTICS only.
%   invariants     Conserved quantities along an arc, and whether drift is SECULAR.
%   workPrecision  Accuracy against cost, for this integrator and its competitors.
%
% Alternatives - other integrators, for cross-checking
%   altIrkGauss       s-stage Gauss-Legendre collocation. THE SYMPLECTIC CROSS-CHECK.
%   altMcpi           Modified Chebyshev-Picard iteration. THE PARALLELISABLE ONE.
%   altRkn1210        Adaptive Runge-Kutta-Nystrom 12(10). A ONE-STEP CROSS-CHECK.
%   altStormerCowell  The non-summed ordinate form. NOT FOR PRODUCTION USE.
%   irkData           Gauss-Legendre collocation tableaux. GENERATED - DO NOT EDIT.
%   irkStageRange     The supported Gauss-Legendre stage counts, in ONE place.
%   irkTables         Cached Gauss-Legendre tableau, ready for the stepper to multiply.
%   mcpiTables        The Chebyshev-Picard operators for N+1 nodes, built not stored.
%   rknData           The Runge-Kutta-Nystrom 12(10) tableau. GENERATED - DO NOT EDIT.
%
% Utilities - the coefficient tables and the validators
%   coeffData            Exact Gauss-Jackson coefficients. GENERATED - DO NOT EDIT.
%   coeffGenerate        Derive the Gauss-Jackson coefficients in EXACT arithmetic.
%   coeffTables          Cached, hot-path access to the constant coefficient tables.
%   mustBeDynamics       Validate a scalar gjToolbox.Dynamics.
%   mustBeFiniteHandle   Validate a resolvable function handle of a given arity.
%   mustBeMonotonicTime  Validate a strictly monotonic vector of time offsets.
%   mustBeOrder          Validate a Gauss-Jackson integration order.
%   mustBeStateMatrix    Validate the n-by-m integrated state matrix.
%   mustBeStateVector    Validate a single state or position/velocity vector.
%   mustBeStepSize       Validate a Gauss-Jackson step size.
%   orderRange           Return the supported Gauss-Jackson order range.
%   Rat                  Exact rational number on two int64, with overflow DETECTION.
%   valueSummary         Render a value compactly for a validator error message.
%   versionInfo          Return version and provenance metadata for this toolbox.
%
% See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.OPTIONS, GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 15:00 UTC by Claude (Anthropic).
