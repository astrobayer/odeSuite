function [C, drift, stats] = invariants(varargin)
%INVARIANTS Conserved quantities along an arc, and whether their drift is SECULAR.
%   Generalises the predecessor toolbox's conserved(): it keeps that
%   function's zero-baseline rule, drops its per-row loop, and adds what a
%   plot alone cannot give - a NUMBER saying whether the drift is bounded
%   or growing.
%
%   WHY THE SECULAR ANALYSIS IS THE POINT. A conserved quantity that
%   oscillates by 1e-13 and comes back is healthy: that is the integrator
%   breathing over an orbit. The same quantity drifting by 1e-13 and STAYING
%   there is a different animal - it says the formulation or the step is
%   wrong, and over a thirty-day arc it will be 1e-11. The two look
%   identical in a plot of a two-day arc, and they are told apart by fitting
%   a line.
%
%   TWO NUMBERS, BECAUSE THEY ANSWER DIFFERENT QUESTIONS, and reporting only
%   the first is how this diagnostic gets misread:
%
%     SecularPValue asks IS THERE A TREND AT ALL. It is the two-sided
%     p-value of the usual t statistic on the fitted slope. On a long,
%     smooth, deterministic drift it will almost always be tiny - not
%     because the integrator is bad but because a real trend of any size is
%     detectable with a thousand samples, and because the residuals of a
%     line through a smooth curve are nothing like independent. Its honest
%     use is the OTHER direction: a p-value that is NOT small is strong
%     evidence there is no trend.
%
%     SecularFraction asks DOES THE TREND DOMINATE, which is the question an
%     analyst actually has. It is |slope| * span / max|drift|: the rise of
%     the fitted line over the span, against the largest excursion from the
%     first sample. Near 0 the drift is bounded oscillation; near 1 or above
%     it is essentially all trend. It is a RATIO AND NOT A SHARE, so it can
%     exceed 1: when the first sample sits off the fitted line - an
%     oscillation on top of the trend, caught away from its mean at t0 -
%     the line rises further than the drift measured from that sample ever
%     reaches. The EXAMPLE below reads 1.59 for the energy of a one-day
%     arc. Measured on the Python mirror: 0.0005 for trendless noise, 0.07
%     for a pure bounded oscillation, 0.47 when a ramp of the same size as
%     the oscillation is added, 1.00 for a pure ramp.
%
%   SYNTAX
%     [C, drift, stats] = gjToolbox.invariants(sol)
%     [C, drift, stats] = gjToolbox.invariants(sol, fcn)
%     [C, drift, stats] = gjToolbox.invariants(fcn, T, R, V)
%     [...] = gjToolbox.invariants(..., Mu = mu, Omega = w, Names = names)
%     [...] = gjToolbox.invariants(..., Scale = s, Vectorized = tf)
%
%   INPUTS
%     sol    gjToolbox.Solution [1 x 1]  An arc. With no FCN the built-in
%                            two-body quantities are used.
%     fcn    function_handle  A user quantity, c = f(t, r, v). When
%                            Vectorized is true (the default) it is called
%                            ONCE as f(t [1 x N], r [3 x N], v [3 x N]) -
%                            COLUMNS ARE SAMPLES, whatever orientation the
%                            history was given in - and returns [N x q] or
%                            [q x N]. Otherwise it is called once per
%                            sample as f(t [1 x 1], r [3 x 1], v [3 x 1])
%                            and returns q values.
%     T      double [N x 1] or [1 x N]  Times, s, for the standalone form.
%     R, V   double [N x 3] or [3 x N]  Position and velocity history.
%     Mu     double [1 x 1]  Gravitational parameter, m^3/s^2. Defaults to
%                            EMPTY, not to Earth: omitting it uses
%                            3.986004418e14 and WARNS, because a drift
%                            computed against the wrong central body is a
%                            statement about the assumption rather than
%                            about the integration. Decision D-70.
%     Omega  double [3 x 1]  Rotation rate of a rotating frame, rad/s. When
%                            given, the Jacobi constant is added to the
%                            built-ins. Default empty - nothing in this
%                            toolbox declares a rotating frame, so there is
%                            nothing to infer it from.
%     Names  string [1 x q]  Column names for a user quantity. Default
%                            "c1".."cq".
%     Vectorized logical [1 x 1]  Whether FCN accepts matrix arguments.
%                            Default true.
%     Scale  double [1 x q] or [1 x 1]  What each column's drift is
%                            relative to; positive and finite. Default:
%                            for the built-ins, the PHYSICAL scale of each
%                            quantity (below); for a user quantity, the
%                            magnitude of its own first sample. PASS IT FOR
%                            A VECTOR-VALUED USER QUANTITY - its norm - since
%                            a component that starts near zero is rounding
%                            noise, and noise is no scale (decision D-292).
%
%   OUTPUTS
%     C      double [N x q]  The quantity at every node.
%     drift  double [N x q]  Change from the first sample, RELATIVE to the
%                            column's scale, or ABSOLUTE in any column whose
%                            scale is exactly zero. The zero-baseline rule: a
%                            quantity with no size has no relative change to
%                            report, and dividing by zero turns a healthy
%                            diagnostic into Inf. THE BUILT-INS ARE SCALED
%                            PHYSICALLY (decision D-292): Energy by |E(1)|;
%                            |h| and every component of h by |h(1)|; every
%                            component of the Laplace-Runge-Lenz vector A by
%                            MU, so that its drift is the drift of the
%                            eccentricity vector; Jacobi by its own first
%                            sample. Scaling a component by ITSELF made a
%                            near-equatorial orbit's hx, which starts at
%                            rounding noise, drift by 19 on an arc exact to
%                            1e-15, and a near-circular orbit's Ax by 31.
%     stats  struct [1 x 1]  Fields, each 1-by-q:
%              .MaxDrift        max |drift|
%              .RmsDrift        root mean square of drift
%              .SecularSlope    fitted slope of drift against time, per s
%              .SecularPValue   two-sided p of that slope against zero
%              .SecularFraction |slope| * span / max|drift|
%              .Names           string, what each column is
%              .Relative        logical, false where the column is absolute
%
%   ERRORS
%     gjToolbox:invariants:input    The argument forms do not match any of
%                                   the three documented syntaxes (an
%                                   unknown option, a missing or extra
%                                   argument; MATLAB's own message
%                                   follows), MU is not one real number,
%                                   OMEGA is not real and numeric,
%                                   VECTORIZED is not a truth value, or
%                                   SCALE is not positive, finite and one
%                                   per column (decision D-320).
%     gjToolbox:invariants:size     T, R and V disagree in length, or R and
%                                   V are not 3-wide.
%     gjToolbox:invariants:fcnSize  FCN returned a different width at
%                                   different samples, or a width that does
%                                   not divide the history: an
%                                   inconsistent user function otherwise
%                                   produces a silently ragged history.
%     gjToolbox:invariants:samples  Fewer than three samples, or every
%                                   sample at one time, so no slope and no
%                                   significance exist.
%     gjToolbox:invariants:betaInc  The continued fraction behind the
%                                   p-value did not converge in 300 terms
%                                   (decision D-316). A guard: no history
%                                   measured reaches it (N = 1e3 to 1e6,
%                                   t statistic 1 to 3). The message names
%                                   a, b and x.
%
%   WARNINGS
%     gjToolbox:invariants:assumedMu  MU was omitted and Earth's value was
%                                   used. A reference source captures mu in
%                                   a closure, so a Solution genuinely
%                                   cannot report it (decision D-70).
%
%   ALGORITHM
%     The built-ins come from gjToolbox.referenceInvariants, which is the
%     one authority for the two-body constants; the Laplace-Runge-Lenz
%     vector is mu times the eccentricity vector that function already
%     forms, rather than a second derivation of the same expression.
%
%     The p-value needs Student's t, and the Statistics Toolbox is NOT a
%     dependency of this project - the Parallel Computing Toolbox is the
%     only optional one - so tcdf() does not exist here. It is computed from
%     the regularized incomplete beta function by its continued fraction,
%     and checked in tInvariants against the two closed forms that owe it
%     nothing: 1 - (2/pi) atan(t) at one degree of freedom and
%     1 - t/sqrt(2+t^2) at two, which it matches to 1e-15.
%
%   EXAMPLE
%     sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
%         [0 86400], [6878e3; 0; 0], [0; 7.613e3; 0]);
%     [~, ~, s] = gjToolbox.invariants(sol, Mu = 3.986004418e14);
%     fprintf('energy drift %.3g, secular fraction %.2f\n', ...
%         s.MaxDrift(1), s.SecularFraction(1));
%
%   REFERENCES
%     Press, W. H. et al. (2007). Numerical Recipes, 3rd ed., section 6.4,
%     for the incomplete beta continued fraction.
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 2.1.
%
%   See also GJTOOLBOX.REFERENCEINVARIANTS, GJTOOLBOX.COMPARE,
%   GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 15:55 UTC by Claude (Anthropic).

[T, R, V, fcn, opt] = iParse(varargin);

if numel(T) < 3
    error('gjToolbox:invariants:samples', ...
        ['A slope and its significance need at least three samples; the ' ...
         'history has %d. An arc this short has drift but no trend, and ' ...
         'reporting one would be an artefact of the fit.'], numel(T));
end

if isempty(fcn)
    [C, names, opt] = iBuiltins(R, V, opt);
else
    [C, names] = iUserQuantity(fcn, T, R, V, opt);
end

scale = iScale(C, opt, isempty(fcn));
[drift, relative] = iDrift(C, scale);
stats = iStats(T, drift, names, relative);
end

% =========================================================================
function [T, R, V, fcn, opt] = iParse(args)
%IPARSE The three documented forms, each validated by its own ARGUMENTS
%   block (decision D-320). The public signature stays VARARGIN because the
%   forms differ in the CLASS of the first argument - a Solution, or a
%   function handle followed by a history - and one arguments block cannot
%   say that. So this dispatches on that class, and iSolutionForm and
%   iStandaloneForm each state their form. A mismatch MATLAB's validation
%   reports (an unknown option name, a missing or extra positional) keeps
%   this function's identifier, gjToolbox:invariants:input, with MATLAB's
%   own message after it.
if isempty(args)
    error('gjToolbox:invariants:input', ...
        'INVARIANTS needs a solution or a function and a history.');
end

first = args{1};
if isa(first, 'gjToolbox.Solution')
    form = @iSolutionForm;
elseif isa(first, 'function_handle')
    if numel(args) < 4
        error('gjToolbox:invariants:input', ...
            ['The standalone form is INVARIANTS(FCN, T, R, V); got %d ' ...
             'argument(s) before the options.'], numel(args));
    end
    form = @iStandaloneForm;
else
    error('gjToolbox:invariants:input', ...
        ['The first argument must be a gjToolbox.Solution or a ' ...
         'function handle; got %s.'], gjToolbox.valueSummary(first));
end

try
    [T, R, V, fcn, opt] = form(args{:});
catch cause
    if ~startsWith(cause.identifier, 'MATLAB:')
        rethrow(cause);
    end
    error('gjToolbox:invariants:input', ...
        ['The arguments match none of the documented forms of ' ...
         'INVARIANTS: %s'], cause.message);
end

[R, V] = iOrient(R, V, numel(T));
end

% =========================================================================
function [T, R, V, fcn, opt] = iSolutionForm(sol, fcn, opt)
%ISOLUTIONFORM invariants(sol) and invariants(sol, fcn), with the options.
%   The validators refuse only what failed further down or gave a wrong
%   answer: a Mu that is not one real number, an Omega or Scale that is not
%   numeric, a Vectorized that is not a truth value. Their sizes are
%   checked where they are read, with the identifiers ERRORS names.
arguments
    sol (1, 1) gjToolbox.Solution
    fcn function_handle {mustBeScalarOrEmpty} = function_handle.empty
    opt.Mu {mustBeNumeric, mustBeReal, mustBeScalarOrEmpty} = []
    opt.Omega {mustBeNumeric, mustBeReal} = []
    opt.Names = strings(1, 0)
    opt.Vectorized {mustBeNumericOrLogical} = true
    opt.Scale = []
end
T = sol.T(:);
R = sol.R;
V = sol.V;
end

% =========================================================================
function [T, R, V, fcn, opt] = iStandaloneForm(fcn, T, R, V, opt)
%ISTANDALONEFORM invariants(fcn, T, R, V), with the options. T, R and V are
%   checked by iOrient, which names the size that does not fit.
arguments
    fcn (1, 1) function_handle
    T
    R
    V
    opt.Mu {mustBeNumeric, mustBeReal, mustBeScalarOrEmpty} = []
    opt.Omega {mustBeNumeric, mustBeReal} = []
    opt.Names = strings(1, 0)
    opt.Vectorized {mustBeNumericOrLogical} = true
    opt.Scale = []
end
T = T(:);
end

% =========================================================================
function [R, V] = iOrient(R, V, n)
%IORIENT Accept N-by-3 or 3-by-N, and return 3-by-N.
R = iOrientOne(R, n, 'R');
V = iOrientOne(V, n, 'V');
end

% =========================================================================
function X = iOrientOne(X, n, name)
%IORIENTONE One history, oriented 3-by-N, or a refusal that says which.
if ~isnumeric(X) || ~ismatrix(X)
    error('gjToolbox:invariants:size', ...
        '%s must be a numeric matrix; got %s.', name, ...
        gjToolbox.valueSummary(X));
end
if size(X, 1) == n && size(X, 2) == 3 && n ~= 3
    X = X.';
elseif size(X, 1) == 3 && size(X, 2) == n
    % already oriented
elseif n == 3 && isequal(size(X), [3 3])
    % AMBIGUOUS AND RESOLVED ONE WAY ON PURPOSE. A three-sample history of
    % three-vectors is square, so orientation cannot be inferred. The
    % toolbox stores histories as N-by-3 everywhere a user sees them, so
    % that is what this reads, and the help says so.
    X = X.';
else
    error('gjToolbox:invariants:size', ...
        ['%s must be %d-by-3 or 3-by-%d to match the %d time samples; ' ...
         'got %s.'], name, n, n, n, mat2str(size(X)));
end
X = double(X);
end

% =========================================================================
function [C, names, opt] = iBuiltins(R, V, opt)
%IBUILTINS The two-body constants, from the one authority that owns them.
mu = opt.Mu;
if isempty(mu)
    mu = gjToolbox.internal.earthConstants().Mu;
    warning('gjToolbox:invariants:assumedMu', ...
        ['MU was not given, so Earth''s 3.986004418e14 m^3/s^2 was ' ...
         'assumed. A reference source captures mu inside its own ' ...
         'closure, so a Solution cannot report it and this cannot be ' ...
         'inferred. Pass Mu = ... to state it; the drift of a conserved ' ...
         'quantity computed against the wrong central body describes the ' ...
         'assumption rather than the integration.']);
end

% The mu used goes back out: it is the scale of A (decision D-292).
opt.Mu = mu;
inv = gjToolbox.referenceInvariants(R, V, mu);
% THE LAPLACE-RUNGE-LENZ VECTOR IS MU TIMES THE ECCENTRICITY VECTOR, and
% referenceInvariants already forms the second. Re-deriving it here would
% put the same expression in two files, which is how they drift apart.
lrl = mu * inv.EccentricityVector;

C = [inv.Energy.', vecnorm(inv.AngularMomentum).', ...
    inv.AngularMomentum.', lrl.'];
names = ["Energy", "|h|", "hx", "hy", "hz", "Ax", "Ay", "Az"];

if ~isempty(opt.Omega)
    w = opt.Omega(:);
    if numel(w) ~= 3
        error('gjToolbox:invariants:size', ...
            'OMEGA must be a 3-vector rotation rate; got %d element(s).', ...
            numel(w));
    end
    % Jacobi: C_J = 2 U - |v_rot|^2, with the rotating-frame velocity
    % v_rot = v - w x r. Reported as the conserved combination itself.
    vrot = V - cross(repmat(w, 1, size(R, 2)), R);
    jacobi = 2 * mu ./ vecnorm(R) + vecnorm(cross(repmat(w, 1, ...
        size(R, 2)), R)) .^ 2 - sum(vrot .^ 2, 1);
    C = [C, jacobi.'];
    names = [names, "Jacobi"];
end
end

% =========================================================================
function [C, names] = iUserQuantity(fcn, T, R, V, opt)
%IUSERQUANTITY One vectorised call, or one per sample, and a width check.
n = numel(T);
if opt.Vectorized
    raw = fcn(T.', R, V);
    C = iShape(raw, n, 'the vectorized call');
else
    first = fcn(T(1), R(:, 1), V(:, 1));
    q = numel(first);
    C = zeros(n, q);
    C(1, :) = first(:).';
    for k = 2:n
        ck = fcn(T(k), R(:, k), V(:, k));
        if numel(ck) ~= q
            error('gjToolbox:invariants:fcnSize', ...
                ['FCN returned %d value(s) at sample %d and %d at ' ...
                 'sample 1. A quantity whose width changes along the ' ...
                 'arc is not a conserved quantity, and accepting it ' ...
                 'would produce a ragged history with nothing to say ' ...
                 'where it went wrong.'], numel(ck), k, q);
        end
        C(k, :) = ck(:).';
    end
end

names = string(opt.Names);
if isempty(names)
    names = "c" + string(1:size(C, 2));
elseif numel(names) ~= size(C, 2)
    error('gjToolbox:invariants:fcnSize', ...
        'NAMES has %d entries and FCN returns %d column(s).', ...
        numel(names), size(C, 2));
end
names = reshape(names, 1, []);
end

% =========================================================================
function C = iShape(raw, n, what)
%ISHAPE Put a vectorised return into N-by-q, or refuse.
if ~isnumeric(raw)
    error('gjToolbox:invariants:fcnSize', ...
        'FCN returned %s from %s; a numeric array was expected.', ...
        gjToolbox.valueSummary(raw), what);
end
if size(raw, 1) == n
    C = double(raw);
elseif size(raw, 2) == n
    C = double(raw).';
else
    error('gjToolbox:invariants:fcnSize', ...
        ['FCN returned %s from %s, which has no side of length %d. A ' ...
         'vectorized quantity must return one row or one column per ' ...
         'sample; pass Vectorized = false if it cannot.'], ...
        mat2str(size(raw)), what, n);
end
end

% =========================================================================
function scale = iScale(C, opt, builtin)
%ISCALE What each column's drift is relative to (decision D-292).
%   A COMPONENT IS NOT ITS OWN SCALE. Dividing the change of hx by hx(1)
%   turns rounding noise in a near-zero first sample into a drift of order
%   one; the scale of a vector's component is the vector's size. For the
%   built-ins that is |h(1)| for h and mu for A = mu e, both known here; for
%   a user quantity only the caller knows, hence Scale.
q = size(C, 2);
if ~isempty(opt.Scale)
    s = opt.Scale;
    if ~(isnumeric(s) && isreal(s) && all(isfinite(s(:))) && ...
            all(s(:) > 0) && (isscalar(s) || numel(s) == q))
        error('gjToolbox:invariants:input', ...
            ['SCALE must be one positive finite number or one per ' ...
             'column (%d); got %s.'], q, gjToolbox.valueSummary(s));
    end
    scale = double(reshape(s, 1, [])) .* ones(1, q);
    return
end
scale = abs(C(1, :));
if builtin
    % Columns: Energy, |h|, hx, hy, hz, Ax, Ay, Az, and Jacobi if asked.
    scale(3:5) = abs(C(1, 2));
    scale(6:8) = opt.Mu;
end
end

% =========================================================================
function [drift, relative] = iDrift(C, scale)
%IDRIFT Relative drift, absolute where the scale is zero.
c0 = C(1, :);
relative = scale ~= 0;
drift = C - c0;
% THE GUARD IS NOT DEFENSIVE, IT IS NECESSARY. With one column whose first
% sample is zero, RELATIVE is the logical scalar false: drift(:, false) is
% N-by-0 while c0(false) is 0-by-0, and dividing them raises
% MATLAB:sizeDimensionsMustMatch rather than doing nothing. The zero-baseline
% case is the one this branch exists for, so it is also the one it must not
% fall over on.
if any(relative)
    drift(:, relative) = drift(:, relative) ./ scale(relative);
end
end

% =========================================================================
function stats = iStats(T, drift, names, relative)
%ISTATS The summary, and the two secular numbers.
q = size(drift, 2);
stats = struct('MaxDrift', zeros(1, q), 'RmsDrift', zeros(1, q), ...
    'SecularSlope', zeros(1, q), 'SecularPValue', zeros(1, q), ...
    'SecularFraction', zeros(1, q), 'Names', names, ...
    'Relative', relative);
span = T(end) - T(1);
for k = 1:q
    d = drift(:, k);
    stats.MaxDrift(k) = max(abs(d));
    stats.RmsDrift(k) = sqrt(mean(d .^ 2));
    [slope, p] = iSlope(T, d);
    stats.SecularSlope(k) = slope;
    stats.SecularPValue(k) = p;
    if stats.MaxDrift(k) > 0
        stats.SecularFraction(k) = abs(slope) * abs(span) / ...
            stats.MaxDrift(k);
    end
end
end

% =========================================================================
function [slope, p] = iSlope(t, d)
%ISLOPE Least-squares slope and the two-sided p of its t statistic.
n = numel(t);
tbar = mean(t);
stt = sum((t - tbar) .^ 2);
if stt == 0
    error('gjToolbox:invariants:samples', ...
        'Every sample is at the same time; there is no slope to fit.');
end
slope = sum((t - tbar) .* (d - mean(d))) / stt;
resid = d - (mean(d) + slope * (t - tbar));
sse = sum(resid .^ 2);
if sse == 0
    % AN EXACT FIT has no residual to doubt the slope with.
    p = double(slope == 0);
    return
end
se = sqrt(sse / (n - 2) / stt);
p = iStudentT(abs(slope / se), n - 2);
end

% =========================================================================
function p = iStudentT(t, df)
%ISTUDENTT P(|T| > t). NO STATISTICS TOOLBOX: see the ALGORITHM note.
p = iBetaInc(df / 2, 0.5, df / (df + t ^ 2));
end

% =========================================================================
function y = iBetaInc(a, b, x)
%IBETAINC The regularized incomplete beta I_x(a, b).
if x <= 0
    y = 0;
    return
end
if x >= 1
    y = 1;
    return
end
front = exp(gammaln(a + b) - gammaln(a) - gammaln(b) + ...
    a * log(x) + b * log1p(-x));
% THE REFLECTION IS NOT AN OPTIMISATION. The continued fraction converges
% quickly only for x below (a+1)/(a+b+2); without it the other half needs
% hundreds of terms and hits the iteration cap on ordinary inputs.
if x < (a + 1) / (a + b + 2)
    y = front * iBetaCf(a, b, x) / a;
else
    y = 1 - front * iBetaCf(b, a, 1 - x) / b;
end
end

% =========================================================================
function h = iBetaCf(a, b, x)
%IBETACF The continued fraction, by modified Lentz.
tiny = 1e-300;
tol = 3e-16;
maxIter = 300;
qab = a + b;
qap = a + 1;
qam = a - 1;
c = 1;
d = 1 - qab * x / qap;
if abs(d) < tiny
    d = tiny;
end
d = 1 / d;
h = d;
for m = 1:maxIter
    m2 = 2 * m;
    aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    [c, d] = iLentz(c, d, aa, tiny);
    h = h * d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    [c, d] = iLentz(c, d, aa, tiny);
    delta = d * c;
    h = h * delta;
    if abs(delta - 1) < tol
        return
    end
end
error('gjToolbox:invariants:betaInc', ...
    ['The incomplete beta did not converge for a = %g, b = %g, x = %g ' ...
     'after %d terms.'], a, b, x, maxIter);
end

% =========================================================================
function [c, d] = iLentz(c, d, aa, tiny)
%ILENTZ One modified-Lentz update, guarded against a zero denominator.
d = 1 + aa * d;
if abs(d) < tiny
    d = tiny;
end
c = 1 + aa / c;
if abs(c) < tiny
    c = tiny;
end
d = 1 / d;
end
