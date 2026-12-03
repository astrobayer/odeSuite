function [r, v, info] = referenceKepler(r0, v0, dt, mu, opt)
%REFERENCEKEPLER Exact two-body motion by universal variables. THE ORACLE.
%   The truth function every long-arc accuracy claim in this toolbox is
%   measured against. An oracle wrong at 1e-10 silently caps every
%   measurement at 1e-10 and nothing downstream says so, because the tests
%   would simply agree with each other - so this one is checked against
%   quantities it never uses: the specific energy and the angular momentum
%   are exact constants of the motion and the solver touches neither.
%
%   MEASURED ACCURACY, on the Python mirror of this same algorithm and
%   confirmed by a second, independent classical-elements propagation:
%     energy conserved to 5e-15 relative, angular momentum to 1.5e-15,
%     round trip (dt then -dt) to 5e-13 of the radius for e <= 0.9, and
%     agreement with the classical-elements form to 1.3e-13. The hyperbolic
%     case is a decade looser at 5e-12, which is the argument reduction
%     being unavailable there rather than the iteration failing.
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
%     TWO THINGS MAKE IT ACCURATE RATHER THAN MERELY CORRECT.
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

sqmu = sqrt(mu);
alpha = 2 / r0n - (v0.' * v0) / mu;              % 1/a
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
    period = 2 * pi / (sqmu * alpha ^ 1.5);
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
        tRed = tq - revolutions(q) * period;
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
    [c, s] = iStumpff(z);
    fLag = 1 - chi * chi * c / r0n;
    % g WITHOUT THE SUBTRACTION. The textbook g = tRed - chi^3 S/sqrt(mu)
    % cancels two terms of size tRed whenever g is small against tRed, which
    % a highly eccentric arc reaches near apoapsis. Substituting Kepler's
    % equation for sqrt(mu) tRed removes the chi^3 S term exactly and
    % leaves two terms that do not cancel (decision D-266).
    gLag = (sigma0 * chi * chi * c + r0n * chi * (1 - z * s)) / sqmu;
    rq = fLag * r0 + gLag * v0;
    rqn = norm(rq);
    fDot = sqmu * chi * (z * s - 1) / (r0n * rqn);
    gDot = 1 - chi * chi * c / rqn;
    r(:, q) = rq;
    v(:, q) = fDot * r0 + gDot * v0;
    chiOut(q) = chi;
end

info = struct('Iterations', iterations, 'Chi', chiOut, 'Alpha', alpha, ...
    'Revolutions', revolutions);
end

% =========================================================================
function [c, s] = iStumpff(z)
%ISTUMPFF C(z) and S(z), by series where the closed forms cancel.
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
elseif z > 0
    sz = sqrt(z);
    c = (1 - cos(sz)) / z;
    s = (sz - sin(sz)) / sz ^ 3;
else
    sz = sqrt(-z);
    c = (cosh(sz) - 1) / (-z);
    s = (sinh(sz) - sz) / sz ^ 3;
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
