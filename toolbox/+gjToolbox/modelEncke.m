function edyn = modelEncke(dyn, mu, opt)
%MODELENCKE Integrate the deviation from an osculating conic, not the orbit.
%   The best accuracy-per-line item in the toolbox when the arc is
%   near-Keplerian AND the integrator's own error is the thing that limits
%   it: the same force-evaluation count buys a smaller truncation error,
%   because what the kernel carries is the small deviation d = r - r_ref(t)
%   rather than the trajectory itself. gjToolbox.EnckeSource carries the
%   theory and the cancellation-free form.
%
%   MEASURED, AND NOT THE HEADLINE THE LITERATURE PROMISES. One LEO day
%   with gjToolbox.referenceJ2, against a Cowell run of the same model at
%   order 12, h = 5 s; final-position error, RMS over twelve orbits
%   (decision D-278):
%
%       order  h      Cowell      Encke, default    Encke, never
%                                 Tolerance         rectified
%         2    60 s   71 m        160 m             13 m
%         4    60 s   2.3 m       0.62 m            0.12 m
%         8   240 s   51 m        19 m              20 m
%         8   120 s   0.042 m     0.033 m           0.014 m
%         8    60 s   2.5e-5 m    2.5e-5 m          1.1e-5 m
%        10    60 s   6.4e-7 m    1.7e-6 m          2.4e-6 m
%        12    30 s   5.8e-7 m    1.7e-6 m          2.3e-6 m
%
%   The gain is real where the METHOD's truncation error dominates - low
%   order, or a step long for the order - and it is absent, or inverted,
%   at order 10 and above on a short step, where Encke is 2.7 to 4 times
%   LESS accurate than Cowell with or without rectification. The earlier
%   text put that down to the conic's own evaluation error, and that does
%   not hold up: the universal-variable conic agrees with itself
%   re-osculated 1260 s into the day to 4.1e-7 m at its end, a quarter or
%   less of the Encke errors in the last two rows (review finding N-008
%   measured the conic at 3.3e-7 m). The cause there is not established.
%
%   RECTIFICATION COSTS ACCURACY, and the table says how much: at order 8
%   and above, within a factor 2.4 of the arc never rectified; at order 4
%   a factor 5, and at order 2 it gives back the whole gain and more. At
%   order 4 the arc never rectified beat every Tolerance measured - 0.12 m
%   against 0.83 m at 1e-2, 0.62 m at 1e-3 and 0.24 m at 1e-4 - on this
%   one-day arc, over which a Tolerance of 0.5 never fires.
%
%   SO THE RULE FOR CHOOSING IT: Encke pays when the step is long for the
%   order, when the order is low, or when the perturbation is small against
%   the central term and the arc is long; Cowell at order 10 or 12 on a
%   short step was the more accurate here and has nothing to gain from
%   it. Decision D-64 records this against the original specification,
%   which asked for a factor of ten and did not survive measurement.
%
%   THE RESULT IS TRANSPARENT. gjToolbox.propagate converts the initial
%   state to a deviation on entry and adds the conic back to every reported
%   node, so r0 and v0 are given, and the Solution returns, the TOTAL state.
%   Nothing downstream - eval, events, restart, the report - sees a
%   deviation.
%
%   SYNTAX
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0)
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0, Epoch = t0)
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0, ...
%                Tolerance = 1e-3, Perturbation = "direct")
%
%   INPUTS
%     dyn   gjToolbox.Dynamics | gjToolbox.DynamicsSource | function_handle
%           The model. A bare @(t, r, v) is wrapped with no ceremony.
%     mu    double [1 x 1]  Gravitational parameter of the reference conic,
%                           m^3/s^2. REQUIRED, like R0 and V0: the conic
%                           must be the central body's of DYN, which this
%                           function cannot read, so it is never assumed
%                           to be Earth's (decision D-253).
%     R0    double [3 x 1]  Position the conic osculates, m. REQUIRED; it
%                           defaults to empty rather than to r0 so that
%                           omitting it is refused instead of guessed.
%     V0    double [3 x 1]  Velocity the conic osculates, m/s. REQUIRED.
%     Epoch double [1 x 1]  Time, s, at which R0 and V0 hold, on the axis
%                           of opts.Epoch - the axis tspan is written on and
%                           the one the model's accel() is given (D-159).
%                           Default 0: right for an arc whose tspan starts
%                           at zero; an arc starting elsewhere passes its
%                           own tspan(1).
%     Tolerance double [1 x 1]  Rectification threshold on |d|/|r_ref|.
%                           Default 1e-3. Rectification is analytic and
%                           costs no force evaluation (decision D-63); it
%                           does cost accuracy, by the table above
%                           (decision D-278).
%     Perturbation string [1 x 1]  "derived" (default) - DYN returns the
%                           TOTAL acceleration and the point-mass term is
%                           removed inside; "direct" - DYN returns the
%                           perturbing acceleration alone, which is exact
%                           and is what a force-model toolbox able to split
%                           the central term should use.
%
%   OUTPUTS
%     edyn  gjToolbox.Dynamics [1 x 1]  The deviation system. Hand it to
%           gjToolbox.propagate exactly as the original.
%
%   ERRORS
%     gjToolbox:encke:osculating  MU, R0 or V0 was omitted, or R0 or V0
%                                 is not a 3-vector. There is no sensible
%                                 default for any of the three:
%                                 a conic through a guessed state is a
%                                 conic the deviation is large against, and
%                                 the method would silently lose the
%                                 accuracy it exists for.
%     gjToolbox:encke:dimension   Raised by gjToolbox.EnckeSource when the
%                                 dynamics is not three-dimensional.
%     gjToolbox:dynamics:source   DYN is neither a handle, a source nor a
%                                 dynamics.
%
%   ALGORITHM
%     Wrap DYN in gjToolbox.EnckeSource and that in a gjToolbox.Dynamics
%     with CountMode = "none", so the INNER adapter does the counting: the
%     conic is analytic and evaluating it is not a force evaluation. The
%     binding is vectorised because the Encke right-hand side is written for
%     an n-by-m block.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     edyn = gjToolbox.modelEncke(gjToolbox.referenceJ2(), mu, ...
%         R0 = r0, V0 = v0);
%     sol = gjToolbox.propagate(edyn, [0 86400], r0, v0, ...
%         gjToolbox.Options(Order = 8, Step = 120));
%     sol.report();
%
%   LIMITATIONS
%     The conic costs one Kepler solve per acceleration evaluation. Against
%     a spherical-harmonic field that is invisible; against
%     gjToolbox.referenceJ2 it roughly doubles the wall time per step, which
%     is why the accuracy gain above is quoted per STEP and not per second.
%
%   REFERENCES
%     Battin, R. H. (1999). An Introduction to the Mathematics and Methods
%     of Astrodynamics, revised ed., section 11.4.
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 4.2.
%
%   See also GJTOOLBOX.ENCKESOURCE, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.MODELVARIATIONAL, GJTOOLBOX.REFERENCEKEPLER.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 06:10 UTC by Claude (Anthropic).

arguments
    dyn
    mu double {mustBeScalarOrEmpty, mustBePositive, mustBeFinite} = []
    opt.R0 (:, 1) double = []
    opt.V0 (:, 1) double = []
    opt.Epoch (1, 1) double {mustBeFinite} = 0
    opt.Tolerance (1, 1) double {mustBePositive, mustBeFinite} = 1e-3
    opt.Perturbation (1, 1) string {mustBeMember(opt.Perturbation, ...
        ["derived", "direct"])} = "derived"
end

if isempty(mu)
    error('gjToolbox:encke:osculating', ...
        ['MU, the gravitational parameter of the reference conic, is ' ...
         'required: modelEncke(dyn, mu, R0 = r0, V0 = v0). The conic must ' ...
         'be the central body of the dynamics, which cannot be read from ' ...
         'it, so it is not assumed to be Earth''s (decision D-253).']);
end
if numel(opt.R0) ~= 3 || numel(opt.V0) ~= 3
    error('gjToolbox:encke:osculating', ...
        ['R0 and V0 give the state the reference conic osculates and ' ...
         'both are required; got %d and %d elements. They default to ' ...
         'empty rather than to the arc''s own initial state so that ' ...
         'omitting them is REFUSED: a conic through a guessed state is a ' ...
         'conic the deviation is immediately large against, and the ' ...
         'method would lose the accuracy it exists for without saying ' ...
         'so.'], numel(opt.R0), numel(opt.V0));
end
if ~all(isfinite([opt.R0; opt.V0]))
    error('gjToolbox:encke:osculating', ...
        'R0 and V0 must be finite; got %s and %s.', ...
        gjToolbox.valueSummary(opt.R0), gjToolbox.valueSummary(opt.V0));
end

if ~isa(dyn, 'gjToolbox.Dynamics')
    dyn = gjToolbox.Dynamics(dyn);
end

src = gjToolbox.EnckeSource(dyn, mu, opt.Epoch, opt.R0, opt.V0, ...
    opt.Tolerance, opt.Perturbation);
edyn = gjToolbox.Dynamics(src, Binding = "vectorized", ...
    Budget = dyn.Budget, CountMode = "none", ...
    FiniteDifferenceFallback = true, Phase = dyn.Phase);
end
