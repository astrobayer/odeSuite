function [r, v, info] = referenceKepler(r0, v0, dt, varargin)
%REFERENCEKEPLER Exact two-body motion by universal variables. THE ORACLE.
%   The truth function every long-arc accuracy claim in this toolbox is
%   measured against. An oracle wrong at 1e-10 silently caps every
%   measurement at 1e-10 and nothing downstream says so, because the tests
%   would simply agree with each other - so this one is checked against
%   quantities it never uses: the specific energy and the angular momentum
%   are exact constants of the motion and the solver touches neither.
%
%   MEASURED ACCURACY, in MATLAB, against truths it does not share code
%   with (decisions D-266 to D-270, D-308):
%     a CLOSED conic is the 45-digit state rounded to double: equal in every
%     component on four LEO conics at 12343 times each over 30 days, and
%     on the two 110-digit states at e = 0.999 run backwards;
%     a 35-digit integration of the one-day 6878 km circular LEO arc is
%     3.5e-9 m from it at the end - the integration's own distance from
%     the closed form, which two 45-digit formulations agree on;
%     an OPEN conic: 8.3e-16 relative against 110-digit states, from the
%     double finish;
%     from periapsis of a 6878 km orbit, every 60 s over five days, energy
%     is conserved to 7.7e-15 relative for e <= 0.9 and 5.1e-14 at
%     e = 0.99, and angular momentum to 4.2e-16 on every closed conic and
%     6.7e-14 at e = 1.2 and 1.5 (gjToolbox.referenceInvariants).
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
%     [r, v, info] = gjToolbox.referenceKepler(..., MaxIter = 60)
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
%     r     double  [3 x K]  Position at each time, m, one COLUMN per time.
%     v     double  [3 x K]  Velocity, m/s, one column per time.
%     info  struct  [1 x 1]  Fields:
%             .Iterations double [1 x K]  Newton steps used per time
%             .Chi        double [1 x K]  the converged universal anomaly,
%                                         m^(1/2)
%             .Alpha      double [1 x 1]  1/a, 1/m, negative for a
%                                         hyperbola
%             .Revolutions double [1 x K] whole revolutions removed by the
%                                         argument reduction, the nearest
%                                         whole number, so negative for a
%                                         negative dt
%   The histories are 3-by-K, one column per time; gjToolbox.Solution.eval
%   returns K-by-3, so transpose one of the two before comparing.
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
%     and the reduction subtracts k periods in the same precision
%     (decision D-270).
%
%     A CLOSED CONIC IS FINISHED IN DOUBLE-DOUBLE TOO (decision D-308).
%     Newton runs in double; then the residual of the universal Kepler
%     equation at that chi, every term double-double, gives one more
%     correction, and the Lagrange coefficients and the state are formed
%     from the corrected chi in double-double and rounded once. The
%     Stumpff functions are their sixteen-term series there, which the
%     reduction to |z| <= pi^2 keeps to below 1e-24. MEASURED: on four LEO
%     conics, 12343 times each over 30 days, every component equals the
%     45-digit state rounded to double. A double solve is accurate enough
%     for an oracle; it is not for gjToolbox.EnckeSource, where the conic's
%     evaluation error acts as a force about the conic's position and does
%     work on the orbit once the deviation is large. Open conics keep the
%     double finish and the accuracy quoted above. The cost, measured
%     (median of seven): 23 us for one time per call, and 0.85 us per time
%     in a call over many times, where the finish runs on all times at
%     once.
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
%     Dekker, T. J. (1971). A floating-point technique for extending the
%     available precision. Numer. Math. 18, 224-242, and Knuth, D. E.
%     (1997). The Art of Computer Programming, vol. 2, section 4.2, for
%     the double-double arithmetic.
%
%   See also GJTOOLBOX.REFERENCETWOBODY, GJTOOLBOX.REFERENCEINVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    r0 (:, 1) double
    v0 (:, 1) double
    dt (1, :) double
end
arguments (Repeating)
    varargin
end
[opt, ~, leading] = gjToolbox.internal.optionsEntry("referenceKepler", ...
    string.empty, varargin, 1);
mu = leadingArguments(leading{:});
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
dd = [];
tRedHi = zeros(1, K);
tRedLo = zeros(1, K);
slope = zeros(1, K);
polish = false(1, K);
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
    % The constants of the double-double polish below (decision D-308).
    dd = iPolishConstants(r0, v0, r0n, r0nLo, alpha, alphaLo, sqmuHi, ...
        sqmuLo);
end

for q = 1:K
    tq = dt(q);
    if tq == 0
        r(:, q) = r0;
        v(:, q) = v0;
        continue
    end
    if closed
        [tRed, revolutions(q), tRedHi(q), tRedLo(q)] = iReduceTime(tq, ...
            period, periodLo);
    else
        tRed = tq;
    end
    [chi, fp, iterations(q)] = iSolveChi(r0n, sigma0, alpha, tRed, sqmu, ...
        closed, parabolic, tq, opt.Tol, opt.MaxIter);

    if closed
        % THE CLOSED CONIC IS FINISHED IN DOUBLE-DOUBLE (decision D-308),
        % for every time at once after this loop: one Newton correction of
        % chi from the residual in double-double, then the Lagrange
        % coefficients in double-double, rounded once.
        chiOut(q) = chi;
        slope(q) = fp;
        polish(q) = true;
        continue
    end
    [r(:, q), v(:, q)] = iOpenConicState(chi, alpha, r0, v0, r0n, sigma0, sqmu);
    chiOut(q) = chi;
end

if any(polish)
    [r(:, polish), v(:, polish), chiOut(polish)] = iPolish(dd, ...
        chiOut(polish), slope(polish), tRedHi(polish), tRedLo(polish));
end

info = struct('Iterations', iterations, 'Chi', chiOut, 'Alpha', alpha, ...
    'Revolutions', revolutions);
end

% =========================================================================
function [tRed, k, tHi, tLo] = iReduceTime(tq, period, periodLo)
%IREDUCETIME A time on a closed orbit, less the nearest whole number of periods.
%   K is that number; TRED the reduced time in double, THI + TLO the same
%   time in double-double for the polish.
% TO THE NEAREST WHOLE PERIOD, NOT THE ONE BELOW. FLOOR sent a small
% negative dt almost a full revolution round, so tRed sat near P and the
% Lagrange g was a difference of two numbers of size P: energy drifted
% 1.4e-12 at e = 0.9 and 4.4e-12 relative at e = 0.999 (decision D-266).
% ROUND keeps |tRed| <= P/2, so chi never passes half a revolution either
% way.
k = round(tq / period);
% k*P is formed exactly as p + pe; tq - p is exact by Sterbenz's
% lemma once k ~= 0, since then tq and p agree to within P/2.
[p, pe] = iTwoProd(k, period);
tRed = ((tq - p) - pe) - k * periodLo;
% ...and kept to double-double for the polish (decision D-308).
[tHi, tLo] = iTwoSum(tq - p, -(pe + k * periodLo));
end

% =========================================================================
function [chi, fp, iters] = iSolveChi(r0n, sigma0, alpha, tRed, sqmu, ...
    closed, parabolic, tq, tol, maxIter)
%ISOLVECHI The universal anomaly at one reduced time, by bracketed Newton.
%   ITERS is the number of steps taken; FP the slope dF/dchi at the last
%   one, which the double-double polish reuses. Refuses rather than return
%   an unconverged chi.
iters = 0;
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
for it = 1:maxIter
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
    iters = it;
    rel = abs(step) / max(1, abs(chi));
    if rel <= tol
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
         'against it, so it refuses instead.'], tq, rel, tol, ...
        maxIter);
end
end

% =========================================================================
function [r, v] = iOpenConicState(chi, alpha, r0, v0, r0n, sigma0, sqmu)
%IOPENCONICSTATE The state on an open conic from the converged chi, in double.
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
r = rq;
v = fDot * r0 + gDot * v0;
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
function dd = iPolishConstants(r0, v0, r0n, r0nLo, alpha, alphaLo, ...
    sqmuHi, sqmuLo)
%IPOLISHCONSTANTS The conic's constants in double-double, formed once.
[rv, rvLo] = iDdDot(r0, v0);
[sg, sgLo] = iDdDiv(rv, rvLo, sqmuHi, sqmuLo);
[ar, arLo] = iDdMul(alpha, alphaLo, r0n, r0nLo);
[om, omLo] = iDdAdd(1, 0, -ar, -arLo);
dd = struct('r0', r0, 'v0', v0, 'r0n', [r0n r0nLo], 'alpha', ...
    [alpha alphaLo], 'sqmu', [sqmuHi sqmuLo], 'sigma0', [sg sgLo], ...
    'oneMinusAR', [om omLo]);
end

% =========================================================================
function [r, v, chiHi] = iPolish(dd, chi, fp, tRedHi, tRedLo)
%IPOLISH The closed conic at reduced times (rows), to about 1e-30 relative.
%   WHY (decision D-308). The double solve is right to about 1e-15 of the
%   radius, and that was enough for an oracle. It is not enough for the
%   reference conic of gjToolbox.EnckeSource: there the conic's evaluation
%   error enters the force as a pull towards the CONIC's position, not the
%   orbit's, and once the deviation is a sizeable fraction of the radius it
%   does work on the orbit. Never-rectified Encke drifted in energy by
%   2.7e-13 relative over 30 days and lost 3e-3 m against Cowell through
%   it. So the closed branch, whose |z| <= pi^2 after the nearest-period
%   reduction, finishes in double-double: the residual of Kepler's
%   equation at the double chi gives one Newton correction, and the
%   Lagrange coefficients are formed from the corrected chi, every term
%   double-double, rounded once at the end.
ah = dd.alpha(1); al = dd.alpha(2);
[c2, c2l] = iTwoProd(chi, chi);
[z, zl] = iDdMul(ah, al, c2, c2l);
[C, Cl, S, Sl] = iStumpffDd(z, zl);
% F = chi^2 C sigma0 + (1 - alpha r0n) chi^3 S + r0n chi - sqrt(mu) tRed
[t1, t1l] = iDdMul(c2, c2l, C, Cl);
[t1, t1l] = iDdMul(t1, t1l, dd.sigma0(1), dd.sigma0(2));
[c3, c3l] = iDdMul(c2, c2l, chi, 0);
[t2, t2l] = iDdMul(c3, c3l, S, Sl);
[t2, t2l] = iDdMul(t2, t2l, dd.oneMinusAR(1), dd.oneMinusAR(2));
[t3, t3l] = iDdMul(dd.r0n(1), dd.r0n(2), chi, 0);
[t4, t4l] = iDdMul(dd.sqmu(1), dd.sqmu(2), tRedHi, tRedLo);
[F, Fl] = iDdAdd(t1, t1l, t2, t2l);
[F, Fl] = iDdAdd(F, Fl, t3, t3l);
[F, ~] = iDdAdd(F, Fl, -t4, -t4l);
delta = -F ./ fp;
[chiHi, chiLo] = iFastTwoSum(chi, delta);
% C, S and W = 1 - z S at the corrected chi. dz is about 1e-16 of z, so
% the first-order term with a double derivative is exact to 1e-32.
dz = 2 * ah * chi .* delta;
[dC, dS] = iStumpffSlope(z);
[C, Cl] = iDdAdd(C, Cl, dC .* dz, 0);
[S, Sl] = iDdAdd(S, Sl, dS .* dz, 0);
[z, zl] = iDdAdd(z, zl, dz, 0);
[W, Wl] = iDdMul(z, zl, S, Sl);
[W, Wl] = iDdAdd(1, 0, -W, -Wl);
[c2, c2l] = iDdMul(chiHi, chiLo, chiHi, chiLo);
[c2C, c2Cl] = iDdMul(c2, c2l, C, Cl);
% f = 1 - chi^2 C / r0n,  g = (sigma0 chi^2 C + r0n chi W) / sqrt(mu)
[f, fl] = iDdDiv(c2C, c2Cl, dd.r0n(1), dd.r0n(2));
[f, fl] = iDdAdd(1, 0, -f, -fl);
[g1, g1l] = iDdMul(dd.sigma0(1), dd.sigma0(2), c2C, c2Cl);
[cW, cWl] = iDdMul(chiHi, chiLo, W, Wl);
[g2, g2l] = iDdMul(dd.r0n(1), dd.r0n(2), cW, cWl);
[g, gl] = iDdAdd(g1, g1l, g2, g2l);
[g, gl] = iDdDiv(g, gl, dd.sqmu(1), dd.sqmu(2));
[r, rl] = iDdCombine(f, fl, g, gl, dd.r0, dd.v0);
[rr, rrl] = iDdNorm2(r, rl);
[rn, rnl] = iDdSqrt(rr, rrl);
% fd = -sqrt(mu) chi W / (r0n |r|),  gd = 1 - chi^2 C / |r|
[den, denl] = iDdMul(dd.r0n(1), dd.r0n(2), rn, rnl);
[fd, fdl] = iDdMul(dd.sqmu(1), dd.sqmu(2), cW, cWl);
[fd, fdl] = iDdDiv(-fd, -fdl, den, denl);
[gd, gdl] = iDdDiv(c2C, c2Cl, rn, rnl);
[gd, gdl] = iDdAdd(1, 0, -gd, -gdl);
[v, vl] = iDdCombine(fd, fdl, gd, gdl, dd.r0, dd.v0);
r = r + rl;
v = v + vl;
end

% =========================================================================
function [C, Cl, S, Sl] = iStumpffDd(z, zl)
%ISTUMPFFDD C(z) and S(z) in double-double by their series, |z| <= pi^2.
%   Horner in x = -z, sixteen terms: the first one dropped is below
%   pi^32/35! = 8e-25 of the sum, under the 1e-17 this exists for.
persistent invF
if isempty(invF)
    invF = zeros(40, 2);                 % row n + 1 holds 1/n!
    invF(1, :) = [1 0];
    for n = 1:39
        [invF(n + 1, 1), invF(n + 1, 2)] = iDdDiv(invF(n, 1), ...
            invF(n, 2), n, 0);
    end
end
N = 16;
x = -z;
xl = -zl;
C = invF(2 * N + 3, 1); Cl = invF(2 * N + 3, 2);
S = invF(2 * N + 4, 1); Sl = invF(2 * N + 4, 2);
for k = N - 1:-1:0
    [C, Cl] = iDdMul(C, Cl, x, xl);
    [C, Cl] = iDdAdd(C, Cl, invF(2 * k + 3, 1), invF(2 * k + 3, 2));
    [S, Sl] = iDdMul(S, Sl, x, xl);
    [S, Sl] = iDdAdd(S, Sl, invF(2 * k + 4, 1), invF(2 * k + 4, 2));
end
end

% =========================================================================
function [dC, dS] = iStumpffSlope(z)
%ISTUMPFFSLOPE dC/dz and dS/dz in double; they only scale a 1e-16 step.
dC = -1 / 24 + z / 360 - z .^ 2 / 13440;
dS = -1 / 120 + z / 2520 - z .^ 2 / 120960;
for k = find(abs(z) >= 0.1)
    [c, s] = iStumpff(z(k));
    dC(k) = (1 - z(k) * s - 2 * c) / (2 * z(k));
    dS(k) = (c - 3 * s) / (2 * z(k));
end
end

% =========================================================================
function [r, rl] = iDdCombine(f, fl, g, gl, a, b)
%IDDCOMBINE f a + g b for double 3-vectors a, b and rows f, g; 3-by-K.
[p, pl] = iDdMul(f, fl, a, 0);
[s, sl] = iDdMul(g, gl, b, 0);
[r, rl] = iDdAdd(p, pl, s, sl);
end

% =========================================================================
function [hi, lo] = iDdNorm2(x, xl)
%IDDNORM2 |x|^2 of each column of a double-double 3-by-K array.
hi = 0;
lo = 0;
for k = 1:3
    [p, pl] = iDdMul(x(k, :), xl(k, :), x(k, :), xl(k, :));
    [hi, lo] = iDdAdd(hi, lo, p, pl);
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
% DOUBLE-DOUBLE ARITHMETIC (decisions D-270, D-308). A value is an
% unevaluated sum hi + lo with |lo| <= ulp(hi)/2, about 32 significant
% digits. What alpha, the period and the closed-conic polish (iPolish,
% iStumpffDd) need is here: Dekker's exact product and Knuth's exact sum,
% and from them +, *, / and sqrt each to about 1e-31 relative. No FMA is
% assumed; the splitting constant 2^27 + 1 needs |x| < 1e300.
%   Knuth, D. E. (1997). The Art of Computer Programming, vol. 2, 3rd ed.,
%   section 4.2, theorem B (TwoSum).
%   Dekker, T. J. (1971). A floating-point technique for extending the
%   available precision. Numer. Math. 18, 224-242 (TwoProd and the split).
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
p = a .* b;
[ah, al] = iSplit(a);
[bh, bl] = iSplit(b);
e = ((ah .* bh - p) + ah .* bl + al .* bh) + al .* bl;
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
%IDDADD (xh + xl) + (yh + yl). ITWOSUM and IFASTTWOSUM written out: this
%   and IDDMUL are the inner loop of the double-double polish, and the
%   calls cost more than the arithmetic (decision D-308).
s = xh + yh;
bb = s - xh;
t = ((xh - (s - bb)) + (yh - bb)) + (xl + yl);
hi = s + t;
lo = t - (hi - s);
end

% =========================================================================
function [hi, lo] = iDdMul(xh, xl, yh, yl)
%IDDMUL (xh + xl) * (yh + yl), elementwise. ITWOPROD, ISPLIT and
%   IFASTTWOSUM written out, for the reason given at IDDADD.
p = xh .* yh;
c = 134217729 * xh;
ah = c - (c - xh);
al = xh - ah;
c = 134217729 * yh;
bh = c - (c - yh);
bl = yh - bh;
t = (((ah .* bh - p) + ah .* bl + al .* bh) + al .* bl) + ...
    (xh .* yl + xl .* yh);
hi = p + t;
lo = t - (hi - p);
end

% =========================================================================
function [hi, lo] = iDdDiv(xh, xl, yh, yl)
%IDDDIV (xh + xl) / (yh + yl), one correction of the double quotient.
q = xh ./ yh;
[p, e] = iTwoProd(q, yh);
resid = (((xh - p) - e) + xl) - q .* yl;
[hi, lo] = iFastTwoSum(q, resid ./ yh);
end

% =========================================================================
function [hi, lo] = iDdSqrt(xh, xl)
%IDDSQRT sqrt(xh + xl), one Newton correction of the double root.
s = sqrt(xh);
[p, e] = iTwoProd(s, s);
[hi, lo] = iFastTwoSum(s, (((xh - p) - e) + xl) ./ (2 * s));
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

function mu = leadingArguments(mu)
% The optional positional arguments, as the arguments block declared them.
arguments
    mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
end
end
