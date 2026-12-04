function edyn = modelEncke(dyn, mu, opt)
%MODELENCKE Integrate the deviation from an osculating conic, not the orbit.
%   The best accuracy-per-line item in the toolbox when the arc is
%   near-Keplerian AND the integrator's own error is the thing that limits
%   it: the same force-evaluation count buys a smaller truncation error,
%   because what the kernel carries is the small deviation d = r - r_ref(t)
%   rather than the trajectory itself. gjToolbox.EnckeSource carries the
%   theory and the cancellation-free form.
%
%   MEASURED, AND NOT THE HEADLINE THE LITERATURE PROMISES. Twelve LEO
%   orbits with gjToolbox.referenceJ2, the D-278 set, against a Cowell run
%   of the same model at order 12, h = 5 s; final-position error, RMS over
%   the twelve, after 1, 7 and 30 days (decisions D-278, D-298, D-308):
%
%     order  h      arc    Cowell     Encke,      Encke, 1e-3   Encke,
%                                     default     (before       never
%                                     (0.05)      D-298)        rectified
%       2    60 s   1 d    71 m       26 m        160 m         14 m
%                   7 d    21 km      1.2 km      8.0 km        4.2 km
%                  30 d    440 km     22 km       150 km        310 km
%       4    60 s   1 d    2.3 m      0.12 m      0.62 m        0.12 m
%                   7 d    87 m       2.9 m       30 m          15 m
%                  30 d    1.6 km     50 m        540 m         1.1 km
%       8   240 s   1 d    51 m       16 m        19 m          20 m
%                   7 d    2.2 km     270 m       260 m         1.5 km
%                  30 d    40 km      5.6 km      4.7 km        47 km
%       8   120 s   1 d    0.042 m    0.012 m     0.033 m       0.014 m
%                   7 d    1.8 m      0.13 m      1.5 m         0.54 m
%                  30 d    33 m       1.7 m       27 m          26 m
%       8    60 s   1 d    2.5e-5 m   1.0e-5 m    2.5e-5 m      1.1e-5 m
%                   7 d    1.0e-3 m   1.3e-4 m    1.1e-3 m      2.4e-4 m
%                  30 d    0.018 m    1.8e-3 m    0.020 m       0.013 m
%      10    60 s   1 d    4.8e-7 m   4.6e-7 m    4.2e-7 m      4.6e-7 m
%                   7 d    5.7e-6 m   3.7e-6 m    9.7e-6 m      5.0e-6 m
%                  30 d    8.9e-5 m   3.7e-5 m    1.9e-4 m      8.4e-5 m
%      12    30 s   1 d    4.3e-7 m   4.4e-7 m    4.6e-7 m      4.3e-7 m
%                   7 d    3.7e-6 m   3.5e-6 m    3.7e-6 m      3.7e-6 m
%                  30 d    3.0e-5 m   1.9e-5 m    2.1e-5 m      4.7e-5 m
%
%   The reference agrees with h = 2.5 s to 7.8e-7 m, 4.2e-6 m and 2.3e-6 m
%   at the three arc lengths, so the one-day and one-week cells at orders 10
%   and 12 sit on its floor and say only that the formulations tie there.
%
%   The gain is largest where the METHOD's truncation error dominates - low
%   order, or a step long for the order - and there it GROWS with the arc:
%   a factor 2.5 to 20 against Cowell over a day, 7 to 30 over a month. At
%   order 10 and 12 on a short step it is a factor 1.6 to 2.4 over a month
%   at the default Tolerance, and a tie where the reference cannot tell.
%   Before decision D-308 those two rows read the other way, Cowell ahead
%   by 2 to 5 over a week or a month at every Tolerance (1.6e-4 and
%   1.4e-4 m at the default, 4.8e-3 m never rectified, after 30 days). The
%   cause was not the method: the right-hand side depends on time through
%   the conic, so an error in any term built from it is a force about the
%   CONIC's position, which once the deviation is large does work on the
%   orbit - never rectified, energy drifted 2.7e-13 relative in 30 days.
%   Two such errors were found, both about 1e-16 relative: the conic's own
%   evaluation (up to 1.3e-15 of the radius) and a sub-ulp bias of the
%   double |r_ref|^3 in the central difference. gjToolbox.referenceKepler
%   now finishes a closed conic in double-double and gjToolbox.EnckeSource
%   forms the difference in double-double; the rows of order 8 and below,
%   whose errors are the method's, moved by no more than the last digit
%   shown. gjToolbox.EnckeSource carries the mechanism.
%
%   WHY THE DEFAULT IS 0.05 (decision D-298). Rectification exists for the
%   long arc: never rectified, the deviation grows until it is as large as
%   the orbit, and after a month the rows from order 8 up lose a factor 2.3
%   to 7 against the default. Rectified too often, each re-osculation
%   freezes the two conics' evaluations into the trajectory: at 1e-3, the
%   default before D-298, about 65 rectifications a day cost up to a factor
%   16 against 0.05, and at least 1.6 over a week or a month in every row
%   but two - 8 / 240 s, a step far too long for the order, where 0.05 is
%   1.2 worse, and 12 / 30 s, where since D-308 the two tie within 1.1.
%   Swept over eleven values from 1e-3 to never in the five rows from
%   order 4 up (D-298), 0.05 landed within a factor 2.4 of the best value
%   of every cell; swept again after D-308 over 1e-3, 0.01, 0.02, 0.05,
%   0.1, 0.2 and never in the rows 8 / 60 s, 10 / 60 s and 12 / 30 s, the
%   30-day optimum is flat from 0.02 to 0.2 and 0.05 is within a factor 1.4
%   of the best (0.1, 0.1 and 0.2 there). Low orders would take a larger
%   value, by less than that, so one default serves. On the single probe
%   orbit of the tests the ranking is noisier - where the rectifications
%   land moves one arc by a factor of several - so the choice rests on the
%   twelve. It is also cheaper: about 2.4 rectifications a day against 65,
%   and, measured at D-298, 28 % less wall time over a month at order 4,
%   h = 60 s.
%
%   SO THE RULE FOR CHOOSING IT: Encke pays most when the step is long for
%   the order, when the order is low, or when the perturbation is small
%   against the central term and the arc is long; at order 10 or 12 on a
%   short step it buys a factor of about two over a month and costs about
%   nine times Cowell's wall time against gjToolbox.referenceJ2 (see
%   LIMITATIONS). Decision D-64 records this against the original
%   specification, which asked for a factor of ten and did not survive
%   measurement.
%
%   THE RESULT IS TRANSPARENT. gjToolbox.propagate converts the initial
%   state to a deviation on entry and adds the conic back to every reported
%   node, so r0 and v0 are given, and the Solution returns, the TOTAL state.
%   Nothing downstream - eval, events, restart, the report - sees a
%   deviation.
%
%   SYNTAX
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0)
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0, ConicTime = t0)
%     edyn = gjToolbox.modelEncke(dyn, mu, R0 = r0, V0 = v0, ...
%                Tolerance = 0.05, Perturbation = "direct")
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
%     ConicTime double [1 x 1]  Time, s, at which R0 and V0 hold: an
%                           OFFSET on the axis of opts.Epoch - the axis
%                           tspan is written on and the one the model's
%                           accel() is given (D-159) - not a datetime.
%                           Default 0: right for an arc whose tspan starts
%                           at zero; an arc starting elsewhere passes its
%                           own tspan(1).
%     Epoch double [1 x 1]  DEPRECATED name of ConicTime (D-315). Still
%                           accepted, with a warning, and used as
%                           ConicTime when given.
%     Tolerance double [1 x 1]  Rectification threshold on |d|/|r_ref|.
%                           Default 0.05, which is
%                           gjToolbox.EnckeSource.DefaultTolerance and was
%                           chosen by the table above (decision D-298; it
%                           was 1e-3 before). Rectification is analytic
%                           and costs no force evaluation (decision D-63);
%                           each one costs a little accuracy, which is
%                           why firing it less often is better on every
%                           arc measured, until the deviation is left to
%                           grow unchecked (decision D-278).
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
%   WARNINGS
%     gjToolbox:modelEncke:epochDeprecated  The deprecated option Epoch was
%                                 given; it is used as ConicTime (D-315).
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
%     The conic costs one Kepler solve per acceleration evaluation, which
%     since decision D-308 is finished in double-double. MEASURED (R2026a,
%     Windows, median of seven): one Encke evaluation 33 us, of which the
%     conic is 23 us, against 0.5 us for gjToolbox.referenceJ2 itself (13
%     and 8.6 us before D-308); the 30-day probe orbit at order 12,
%     h = 30 s, default Tolerance, 9.3 s against Cowell's 1.0 s (4.3 s
%     before). Against a spherical-harmonic field of useful degree the
%     conic is a small share; against gjToolbox.referenceJ2 it dominates,
%     which is why the accuracy gain above is quoted per STEP and not per
%     second.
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
    opt.ConicTime (1, 1) double {mustBeFinite} = 0
    opt.Epoch double {mustBeScalarOrEmpty, mustBeFinite} = []
    opt.Tolerance (1, 1) double {mustBePositive, mustBeFinite} = ...
        gjToolbox.EnckeSource.DefaultTolerance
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

conicTime = opt.ConicTime;
if ~isempty(opt.Epoch)
    % THE OLD NAME, FOR ONE RELEASE (D-315). Every other Epoch in the
    % toolbox is a datetime; this one was an offset in seconds.
    warning('gjToolbox:modelEncke:epochDeprecated', ...
        ['modelEncke''s Epoch option is deprecated: it is an offset in ' ...
         'seconds, not a datetime, and is now called ConicTime. Write ' ...
         'ConicTime = %.17g.'], opt.Epoch);
    conicTime = opt.Epoch;
end

src = gjToolbox.EnckeSource(dyn, mu, conicTime, opt.R0, opt.V0, ...
    opt.Tolerance, opt.Perturbation);
edyn = gjToolbox.Dynamics(src, Binding = "vectorized", ...
    Budget = dyn.Budget, CountMode = "none", ...
    FiniteDifferenceFallback = true, Phase = dyn.Phase);
end
