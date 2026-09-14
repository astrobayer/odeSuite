function edyn = modelEncke(dyn, mu, options)
%MODELENCKE Wrap a dynamics in the Encke formulation.
%   Returns a gjToolbox.Dynamics that integrates the deviation from an
%   osculating two-body reference instead of the state itself (handover
%   L3.4). Same force-evaluation count as Cowell; on near-Keplerian arcs the
%   truncation error scales with the deviation rather than with |r|, which
%   buys one to three digits at the same step (measured in tEncke on a J2
%   LEO day, section 5c). The wrapper is transparent to the integrator: it
%   sees a normal gjToolbox.Dynamics whose columns are deviations; the
%   driver adds the reference back through the source's total() so that a
%   Solution returns TOTAL r and v, never deviations.
%
%   RECTIFICATION is the one real cost: when |d| / |r_ref| exceeds Threshold
%   the source reports needsRestart, the driver calls rectify (the
%   reference moves to the current state, the deviation resets to zero) and
%   the difference table restarts there with gjToolbox.coreReseed
%   "restart". It is not hidden, because it interacts with the planner.
%
%   SYNTAX
%     edyn = gjToolbox.modelEncke(dyn, mu)
%     edyn = gjToolbox.modelEncke(dyn, mu, Threshold = 1e-3, FdFloor = 1e6)
%
%   INPUTS
%     dyn  gjToolbox.Dynamics [1 x 1]  The TOTAL dynamics (two-body plus
%                                    perturbations), unprepared or prepared.
%     mu   double  [1 x 1]           GM of the reference conic, m^3/s^2.
%                                    Must be the mu inside dyn, or the
%                                    "perturbation" carries the difference.
%
%   OPTIONS
%     Threshold  double  [1 x 1]  |d| / |r_ref| that triggers rectification.
%                                Default 1e-3 (the L3.4 prompt).
%     FdFloor    double  [1 x 1]  The outer adapter's finite-difference
%                                floor, m and m/s. Default 1e6: the
%                                deviation is small by design, so a probe
%                                check with a step scaled by its norm is
%                                roundoff (measured 1.2e-4 relative at d =
%                                0); the reference orbit's scale is the
%                                right one (D-58).
%
%   OUTPUTS
%     edyn  gjToolbox.Dynamics [1 x 1]  Wraps a gjToolbox.EnckeSource;
%                                     shares dyn's Budget. Before the first
%                                     accel the driver must set the
%                                     reference: edyn.swapSource(
%                                     edyn.Source.osculate(t0, r0, v0)).
%
%   ERRORS
%     (none beyond the arguments block: mu and Threshold must be positive;
%     the source raises gjToolbox:encke:noReference before osculate)
%
%   ALGORITHM
%     See gjToolbox.EnckeSource.
%
%   EXAMPLE
%     dyn  = gjToolbox.Dynamics(gjToolbox.referenceJ2());
%     edyn = gjToolbox.modelEncke(dyn, gjToolbox.ReferenceProblem.constants().mu);
%     g = gjToolbox.Grid(0, 5, 100);
%     edyn.prepare(gjToolbox.DynamicsSource.context(g, StateSize = 3));
%     edyn.swapSource(edyn.Source.osculate(0, [7e6; 0; 0], [0; 7.5e3; 0]));
%     a = edyn.accel(0, zeros(3, 1), zeros(3, 1));   % the J2 term alone
%
%   See also GJTOOLBOX.ENCKESOURCE, GJTOOLBOX.MODELVARIATIONAL,
%   GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:30 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    mu (1, 1) double {mustBePositive}
    options.Threshold (1, 1) double {mustBePositive} = 1e-3
    options.FdFloor (1, 1) double {mustBePositive} = 1e6
end
src = gjToolbox.EnckeSource(dyn, mu, Threshold = options.Threshold);
edyn = gjToolbox.Dynamics(src, Budget = dyn.Budget, FdFloor = options.FdFloor);
end
