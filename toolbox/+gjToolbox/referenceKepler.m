function [r, v, info] = referenceKepler(r0, v0, dt, mu, opt)
%REFERENCEKEPLER Exact two-body motion by universal variables. THE ORACLE.
%   The truth function every long-arc accuracy claim in this toolbox is
%   measured against. An oracle wrong at 1e-10 silently caps every
%   measurement at 1e-10 and nothing downstream says so, because the tests
%   would simply agree with each other - so this one is checked against
%   quantities it never uses: the specific energy and the angular momentum
%   are exact constants of the motion and the solver touches neither.
%
%   MEASURED ACCURACY, in MATLAB, against truths it does not share code
%   with (decisions D-266 to D-270):
%     110-digit states from two independent formulations: 8.3e-16
%     relative over seven states and arcs up to ten days, 2.2e-15 at
%     e = 0.999 run backwards;
%     a 35-digit integration of the one-day 6878 km circular LEO arc:
%     2.0e-9 m at the end, 3e-16 of the radius;
%     energy conserved to 2.6e-15 relative and angular momentum to
%     3.4e-15 over five days for e from 0 to 1.5.
%   A round trip (dt, then -dt from the rounded result) closes to 4e-13 of
%   the radius for e <= 1 and 1.3e-11 at e = 1.5. That is the conditioning
%   of the return leg, which starts from a state rounded to double, and not
%   an error of either leg.
%
%   UNIVERSAL VARIABLES, NOT KEPLER'S EQUATION, and the reason is coverage
%   rather than elegance: one formulation serves circular, elliptic,
%   parabolic and hyperbolic motion, so the degenerate cases the robustness
%   tests need are not special cases of the code.
%
%   SYNTAX
%     [r, v] = gjToolbox.referenceKepler(r0, v0, dt)
%     [r, v] = gjToolbox.referenceKepler(r0, v0, dt, mu)
%     [r, v, info] = gjToolbox.referenceKepler(r0, v0, dt, mu, Tol = 1e-14)
%
%   INPUTS
%     r0   double  [3 x 1]  Position at t = 0, m, in any inertial frame.
%     v0   double  [3 x 1]  Velocity at t = 0, m/s, same frame.
%     dt   double  [1 x K]  Elapsed times, s. May be negative.
%     mu   double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                           3.986004418e14.
%     Tol  double  [1 x 1]  Relative convergence tolerance on the universal
%                           anomaly. Default 1e-14.
%     MaxIter double [1x1]  Iteration cap. Default 60.
%
%   OUTPUTS
%     r     double  [3 x K]  Position at each time, m.
%     v     double  [3 x K]  Velocity, m/s.
%     info  struct  [1 x 1]  Fields:
%             .Iterations double [1 x K]  Newton steps used per time
%             .Chi        double [1 x K]  the converged universal anomaly
%             .Alpha      double [1 x 1]  1/a, negative for a hyperbola
%             .Revolutions double [1 x K] whole revolutions removed by the
%                                         argument reduction, the nearest
%                                         whole number, so negative for a
%                                         negative dt
%
%   ERRORS
%     gjToolbox:reference:size          R0 or V0 is not 3-by-1.
%     gjToolbox:reference:mu            MU is not a positive finite scalar.
%     gjToolbox:reference:degenerate    |r0| is zero, or the state is not
%                                       finite. There is no orbit through
%                                       the centre of attraction.
%     gjToolbox:reference:noConvergence The Newton iteration did not reach
%                                       Tol within MaxIter. Reports the
%                                       achieved residual - an oracle that
%                                       returned an unconverged answer
%                                       would corrupt every measurement
%                                       taken against it.
%
%   ALGORITHM
%     Solve sqrt(mu) dt = chi^2 C(z) sigma0 + (1 - alpha r0n) chi^3 S(z)
%     + r0n chi for chi, with z = alpha chi^2, alpha = 2/r0n - v0^2/mu and
%     sigma0 = r0.v0/sqrt(mu), then form the Lagrange coefficients
%       f  = 1 - chi^2 C/r0n,
%       g  = (sigma0 chi^2 C + r0n chi (1 - z S))/sqrt(mu)
%       fd = sqrt(mu) chi (z S - 1)/(r0n |r|),  gd = 1 - chi^2 C/|r|
%
%     THREE THINGS MAKE IT ACCURATE RATHER THAN MERELY CORRECT.
%
%     ALPHA AND THE PERIOD IN DOUBLE-DOUBLE. alpha fixes the mean motion,
%     so its rounding is a phase error that grows with the arc: in plain
%     double it put the one-day LEO state 2.6e-7 m off, more than a
%     Gauss-Jackson run's own error there. Both are formed from the exact
%     double inputs to about 1e-31 relative by error-free products and sums,
%     and the reduction subtracts k periods in the same precision; the
%     solve inside the reduced revolution, whose error does not grow, stays
%     in double (decision D-270).
%
%     The Stumpff functions C(z) = (1 - cos sqrt z)/z and
%     S(z) = (sqrt z - sin sqrt z)/z^1.5 both cancel catastrophically near
%     z = 0: at z = 1e-8 the closed form for C has already lost eight
%     digits to 1 - cos. Below |z| = 0.1 they are evaluated by their series,
%     eight terms, which is 1e-19 relative there - below the roundoff of
%     everything they feed.
%
%     ARGUMENT REDUCTION on a closed orbit. Without it a 5-day arc drives
%     chi past 1e5 and Newton starts a whole revolution from the answer; the
%     NEAREST whole number of periods is removed first, so the reduced time
%     never passes half a period either way. The nearest, not the one below: FLOOR
%     sent a small negative dt nearly a whole period round, where the
%     textbook g = dt - chi^3 S/sqrt(mu) cancels two terms of size P and
%     energy drifted 1.4e-12 at e = 0.9 (decision D-266).
%     The reduction is exact in the sense that matters: the period is a
%     function of alpha alone, and alpha is a constant of the motion
%     computed once.
%
%     NEWTON INSIDE A BRACKET. The residual is strictly increasing in chi
%     (its derivative is |r|), so the root is unique and every evaluation
%     narrows an interval known to hold it; a Newton step that leaves the
%     interval is replaced by bisection. Unguarded Newton cycled at high
%     eccentricity and refused 27 of 301 times at e = 0.99 (decision
%     D-267). Measured over 1204 times within 3e6 s, from periapsis and
%     from a point 1234.5 s past it: at most 4 steps at e = 0.1, 9 at
%     e = 0.9, 10 at e = 0.99, 13 at e = 0.999 and 14 at e = 0.9999.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     [r, v] = gjToolbox.referenceKepler(r0, v0, 0:60:86400);
%
%   REFERENCES
%     Bate, R. R., Mueller, D. D. and White, J. E. (1971). Fundamentals of
%     Astrodynamics, chapter 4, for the universal formulation.
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and Applications,
%     4th ed., algorithm 8, and section 2.2 for the Stumpff functions.
%
%   See also GJTOOLBOX.REFERENCETWOBODY, GJTOOLBOX.REFERENCEINVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    r0 (:, 1) double
    v0 (:, 1) double
    dt (1, :) double
    mu (1, 1) double = 3.986004418e14
    opt.Tol (1, 1) double {mustBePositive} = 1e-14
    opt.MaxIter (1, 1) double {mustBePositive} = 60
end

if numel(r0) ~= 3 || numel(v0) ~= 3
    error('gjToolbox:reference:size', ...
        ['Kepler motion is three-dimensional: R0 and V0 must be 3-by-1; ' ...
         'got %d and %d elements.'], numel(r0), numel(v0));
end
% MU IS CHECKED LIKE REFERENCETWOBODY CHECKS IT (decision D-269). A
% negative mu returned a finite, real and meaningless state without a word,
% and zero or NaN surfaced as noConvergence, which blames the iteration for
% an input that has no orbit at all.
if ~(isfinite(mu) && isreal(mu) && mu > 0)
    error('gjToolbox:reference:mu', ...
        'MU must be a positive finite scalar in m^3/s^2; got %s.', ...
        gjToolbox.valueSummary(mu));
end
if ~all(isfinite([r0; v0])) || ~all(isfinite(dt))
    error('gjToolbox:reference:degenerate', ...
        'The state and the times must be finite.');
end

r0n = norm(r0);
if r0n == 0
    error('gjToolbox:reference:degenerate', ...
        ['|r0| is zero: there is no orbit through the centre of ' ...
         'attraction, and the acceleration is undefined there.']);
end

% ALPHA AND THE PERIOD IN DOUBLE-DOUBLE, because they are the two numbers
% whose rounding GROWS with the arc. alpha = 1/a fixes the mean motion,
% and a relative error d in it is a phase error 1.5 d n t: the plain
% double alpha is a few ulp out, which on the one-day 6878 km LEO arc is
% 2.6e-7 m - more than a Gauss-Jackson order 12 run's own error there
% (6.6e-8 m against 35-digit truth), so the oracle, not the integrator,
% set the floor of every study run against it. The period has the same
% defect through the reduction, which removes k whole periods and so k
% times the period's rounding. Carried to about 1e-32 relative, both
% contribute nothing; what remains is the solve within one reduced
% revolution, which is bounded and does not grow (decision D-270).
sqmu = sqrt(mu);
[r2, r2Lo] = iDdDot(r0, r0);
[r0n, r0nLo] = iDdSqrt(r2, r2Lo);
[twoOverR, twoOverRLo] = iDdDiv(2, 0, r0n, r0nLo);
[v2, v2Lo] = iDdDot(v0, v0);
[v2OverMu, v2OverMuLo] = iDdDiv(v2, v2Lo, mu, 0);
[alpha, alphaLo] = iDdAdd(twoOverR, twoOverRLo, -v2OverMu, -v2OverMuLo);
sigma0 = (r0.' * v0) / sqmu;

K = numel(dt);
r = zeros(3, K);
v = zeros(3, K);
iterations = zeros(1, K);
chiOut = zeros(1, K);
revolutions = zeros(1, K);

% WHICH CONIC THIS IS, DECIDED ON A DIMENSIONLESS NUMBER. alpha carries
% units of 1/length, so "alpha > 0" is a comparison against a scale the
% problem never supplied; alpha*r0n is the shape itself. A parabola has
% alpha = 0 in the algebra and something near 1e-24 in a double, and the
% closed branch then computes a period of 1e30 s and an initial guess of
% essentially zero - which is how a parabolic round trip came back 4e5
% relative out while every other eccentricity sat at 1e-13. Decision D-59.
%
% ONE PERIOD, COMPUTED ONCE. alpha is a constant of the motion, so the
% reduction below costs nothing per query.
nearParabolic = 1e-8;
shape = alpha * r0n;
closed = shape > nearParabolic;
parabolic = abs(shape) <= nearParabolic;
if closed
    % P = 2 pi / (sqrt(mu) alpha sqrt(alpha)), every factor double-double;
    % 2 pi itself is 2.4e-16 short in a double, which alone is 2.5e-8 m at
    % one LEO day.
    [sqmuHi, sqmuLo] = iDdSqrt(mu, 0);
    [sa, saLo] = iDdSqrt(alpha, alphaLo);
    [den, denLo] = iDdMul(sqmuHi, sqmuLo, alpha, alphaLo);
    [den, denLo] = iDdMul(den, denLo, sa, saLo);
    [period, periodLo] = iDdDiv(2 * pi, 2.4492935982947064e-16, den, denLo);
end

for q = 1:K
    tq = dt(q);
    if tq == 0
        r(:, q) = r0;
        v(:, q) = v0;
        continue
    end
    if closed
        % TO THE NEAREST WHOLE PERIOD, NOT THE ONE BELOW. FLOOR sent a
        % small negative dt almost a full revolution round, so tRed sat
        % near P and the Lagrange g below was a difference of two numbers
        % of size P: energy drifted 1.4e-12 at e = 0.9 and 4.4e-12
        % relative at e = 0.999 (decision D-266). ROUND keeps |tRed| <=
        % P/2, so chi never passes half a revolution either way.
        revolutions(q) = round(tq / period);
        % k*P is formed exactly as p + pe; tq - p is exact by Sterbenz's
        % lemma once k ~= 0, since then tq and p agree to within P/2.
        [p, pe] = iTwoProd(revolutions(q), period);
        tRed = ((tq - p) - pe) - revolutions(q) * periodLo;
    else
        tRed = tq;
    end

    % A BRACKET, KEPT FOR THE WHOLE ITERATION. F(chi) below is strictly
    % increasing - its derivative is |r| > 0 - so its root is unique, and
    % a Newton step that leaves the interval known to hold it is replaced
    % by bisection. Unguarded, Newton cycled at high eccentricity and the
    % oracle refused 27 of 301 elliptic times at e = 0.99 (decision
    % D-267). On a closed orbit chi = +-2 pi/sqrt(alpha) is exactly one
    % revolution, where F = sqrt(mu) (+-P - tRed), and |tRed| <= P/2 puts
    % the root strictly between the two. On an open one F(0) =
    % -sqrt(mu) tRed, so the root has the sign of tRed.
    if closed
        lo = -2 * pi / sqrt(alpha);
        hi = -lo;
    elseif tRed > 0
        lo = 0;
        hi = Inf;
    else
        lo = -Inf;
        hi = 0;
    end
    chi = iInitialGuess(r0n, sigma0, alpha, tRed, sqmu, closed, ...
        parabolic);
    if ~(chi > lo && chi < hi)
        chi = sqmu * tRed / r0n;
    end
    converged = false;
    prev = Inf;
    rel = Inf;
    for it = 1:opt.MaxIter
        z = alpha * chi * chi;
        [c, s] = iStumpff(z);
        f = chi * chi * c * sigma0 + (1 - alpha * r0n) * chi ^ 3 * s + ...
            r0n * chi - sqmu * tRed;
        fp = chi * chi * c + sigma0 * chi * (1 - z * s) + ...
            r0n * (1 - z * c);
        if f < 0
            lo = chi;
        elseif f > 0
            hi = chi;
        end
        next = chi - f / fp;
        if ~(next >= lo && next <= hi)
            % Newton left the bracket. Both ends are finite here: a step
            % from f < 0 moves up and can only pass a finite hi, one from
            % f > 0 has just made hi finite and moves down past lo. The
            % ends are INCLUDED: at convergence a step below one ulp leaves
            % chi where it is, which is the bracket end the noisy sign of f
            % just put there, and treating that as an exit bisected a
            % converged chi back across the bracket for twenty steps.
            next = 0.5 * (lo + hi);
        end
        step = chi - next;
        chi = next;
        iterations(q) = it;
        rel = abs(step) / max(1, abs(chi));
        if rel <= opt.Tol
            converged = true;
            break
        end
        % STAGNATION IS CONVERGENCE, ONCE THE STEP IS ALREADY SMALL. The
        % residual is a difference of terms of size sqrt(mu)*dt, so how
        % finely chi can be resolved depends on the conditioning of that
        % cancellation - and on a hyperbolic arc run backwards it settles
        % about three ulp of chi above the requested 1e-14, where Newton
        % stops making progress and the iteration ran to the cap and
        % refused an answer it already had. Demanding more is demanding
        % what the arithmetic does not hold. The stall floor keeps this
        % from accepting a transient non-monotone step far from the root,
        % which Newton does take on a near-parabolic orbit. Decision D-59.
        stall = 1e-10;
        if it >= 3 && abs(step) >= prev && rel <= stall
            converged = true;
            break
        end
        prev = abs(step);
    end
    if ~converged
        error('gjToolbox:reference:noConvergence', ...
            ['The universal anomaly did not converge at dt = %.17g s: ' ...
             'last RELATIVE Newton step %.3g against a tolerance of ' ...
             '%.3g after %d iterations. An oracle that returned an ' ...
             'unconverged answer would corrupt every measurement taken ' ...
             'against it, so it refuses instead.'], tq, rel, opt.Tol, ...
            opt.MaxIter);
    end

    z = alpha * chi * chi;
    [c, ~, w] = iStumpff(z);
    fLag = 1 - chi * chi * c / r0n;
    % g WITHOUT THE SUBTRACTION. The textbook g = tRed - chi^3 S/sqrt(mu)
    % cancels two terms of size tRed whenever g is small against tRed, which
    % a highly eccentric arc reaches near apoapsis. Substituting Kepler's
    % equation for sqrt(mu) tRed removes the chi^3 S term exactly
    % (decision D-266). The factor 1 - z S that remains is itself formed
    % without cancellation, as sin(sqrt z)/sqrt z (ISTUMPFF's W): 1 - z S
    % cancels to zero at half a revolution, which the nearest-period
    % reduction reaches (decision D-270).
    gLag = (sigma0 * chi * chi * c + r0n * chi * w) / sqmu;
    rq = fLag * r0 + gLag * v0;
    rqn = norm(rq);
    fDot = -sqmu * chi * w / (r0n * rqn);
    gDot = 1 - chi * chi * c / rqn;
    r(:, q) = rq;
    v(:, q) = fDot * r0 + gDot * v0;
    chiOut(q) = chi;
end

info = struct('Iterations', iterations, 'Chi', chiOut, 'Alpha', alpha, ...
    'Revolutions', revolutions);
end

% =========================================================================
function [c, s, w] = iStumpff(z)
%ISTUMPFF C(z) and S(z), by series where the closed forms cancel.
%   W = 1 - z S as well, which is sin(sqrt z)/sqrt z (sinh for z < 0)
%   in closed form and is taken from there rather than by subtraction.
%   The cutoff is |z| = 0.1. Eight series terms give 1e-19 relative there,
%   which is below the roundoff of everything they feed; the closed form at
%   z = 1e-8 has already lost eight digits in 1 - cos.
if abs(z) < 0.1
    c = 0;
    s = 0;
    for k = 7:-1:0
        c = c + (-z) ^ k / iFactorial(2 * k + 2);
        s = s + (-z) ^ k / iFactorial(2 * k + 3);
    end
    w = 1 - z * s;
elseif z > 0
    sz = sqrt(z);
    c = (1 - cos(sz)) / z;
    s = (sz - sin(sz)) / sz ^ 3;
    w = sin(sz) / sz;
else
    sz = sqrt(-z);
    c = (cosh(sz) - 1) / (-z);
    s = (sinh(sz) - sz) / sz ^ 3;
    w = sinh(sz) / sz;
end
end

% =========================================================================
function f = iFactorial(n)
%IFACTORIAL Exact for n <= 17, which is all this file asks for.
f = 1;
for k = 2:n
    f = f * k;
end
end

% =========================================================================
function chi = iInitialGuess(r0n, sigma0, alpha, tRed, sqmu, closed, ...
    parabolic)
%IINITIALGUESS A starter good enough that Newton never wanders.
if closed
    chi = sqmu * alpha * tRed;
    return
end
if parabolic
    % Parabolic: no scale to work with but the radius itself. The test is
    % PARABOLIC, not "alpha == 0", because a parabola reaches the caller
    % as alpha near 1e-24 and never as alpha exactly zero - and Battin's
    % starter below divides by sqrt(-1/alpha), which at that magnitude is
    % 1e12 and sends Newton somewhere it takes thirty iterations to come
    % back from, if it comes back (decision D-59).
    chi = sqmu * tRed / r0n;
    return
end
% Hyperbolic, Battin's starter. The logarithm's argument is clamped away
% from zero rather than allowed to produce -Inf: a bad starter costs
% iterations, an -Inf costs the answer.
sgn = sign(tRed);
if sgn == 0
    sgn = 1;
end
% Vallado's form is chi = sgn sqrt(-a) ln(-2 mu alpha dt / (r0.v0 +
% sgn sqrt(-mu a) (1 - r0n alpha))), numerator and denominator both in
% m^2/s. Both are divided by sqrt(mu) here, which leaves them in m^(1/2):
% the r0.v0 term becomes sigma0, NOT sigma0*sqrt(mu). The latter added
% m^2/s to m^(1/2), so off periapsis the starter was meaningless, Newton
% took 20 to 55 steps and refused at |dt| >= 1e6 s (decision D-268).
a = 1 / alpha;
num = -2 * alpha * tRed * sqmu;
den = sigma0 + sgn * sqrt(-a) * (1 - r0n * alpha);
if den == 0 || ~isfinite(num / den)
    chi = sqmu * tRed / r0n;
    return
end
chi = sgn * sqrt(-a) * log(max(num / den, 1e-12));
end

% =========================================================================
% DOUBLE-DOUBLE ARITHMETIC (decision D-270). A value is an unevaluated sum
% hi + lo with |lo| <= ulp(hi)/2, about 32 significant digits. Only what
% alpha and the period need is here: Dekker's exact product and Knuth's
% exact sum, and from them +, *, / and sqrt each to about 1e-31 relative.
% No FMA is assumed; the splitting constant 2^27 + 1 needs |x| < 1e300.
function [s, e] = iTwoSum(a, b)
%ITWOSUM s + e = a + b exactly (Knuth).
s = a + b;
bb = s - a;
e = (a - (s - bb)) + (b - bb);
end

% =========================================================================
function [s, e] = iFastTwoSum(a, b)
%IFASTTWOSUM s + e = a + b exactly, for |a| >= |b|.
s = a + b;
e = b - (s - a);
end

% =========================================================================
function [p, e] = iTwoProd(a, b)
%ITWOPROD p + e = a * b exactly (Dekker), by halving each mantissa.
p = a * b;
[ah, al] = iSplit(a);
[bh, bl] = iSplit(b);
e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
end

% =========================================================================
function [hi, lo] = iSplit(a)
%ISPLIT hi + lo = a, each with at most 26 significant bits.
c = 134217729 * a;
hi = c - (c - a);
lo = a - hi;
end

% =========================================================================
function [hi, lo] = iDdAdd(xh, xl, yh, yl)
%IDDADD (xh + xl) + (yh + yl).
[s, e] = iTwoSum(xh, yh);
[hi, lo] = iFastTwoSum(s, e + (xl + yl));
end

% =========================================================================
function [hi, lo] = iDdMul(xh, xl, yh, yl)
%IDDMUL (xh + xl) * (yh + yl).
[p, e] = iTwoProd(xh, yh);
[hi, lo] = iFastTwoSum(p, e + (xh * yl + xl * yh));
end

% =========================================================================
function [hi, lo] = iDdDiv(xh, xl, yh, yl)
%IDDDIV (xh + xl) / (yh + yl), one correction of the double quotient.
q = xh / yh;
[p, e] = iTwoProd(q, yh);
resid = (((xh - p) - e) + xl) - q * yl;
[hi, lo] = iFastTwoSum(q, resid / yh);
end

% =========================================================================
function [hi, lo] = iDdSqrt(xh, xl)
%IDDSQRT sqrt(xh + xl), one Newton correction of the double root.
s = sqrt(xh);
[p, e] = iTwoProd(s, s);
[hi, lo] = iFastTwoSum(s, (((xh - p) - e) + xl) / (2 * s));
end

% =========================================================================
function [hi, lo] = iDdDot(a, b)
%IDDDOT a.' * b for two 3-vectors, every product and sum exact until the
%   last renormalisation.
hi = 0;
lo = 0;
for k = 1:numel(a)
    [p, pe] = iTwoProd(a(k), b(k));
    [hi, e] = iTwoSum(hi, p);
    lo = lo + (e + pe);
end
[hi, lo] = iFastTwoSum(hi, lo);
end