function rates = referenceJ2Secular(sma, e, inc, mu, Re, J2)
%REFERENCEJ2SECULAR First-order secular rates of the J2 problem.
%   A WEAK TRUTH, and it says so. The J2 problem has no closed-form
%   solution, so the long-arc property tests need something to compare a
%   trajectory's mean elements against. These first-order rates are it, and
%   their accuracy depends on WHICH ELEMENTS GO IN (decision D-271).
%   Measured against the nodal rate fitted to a converged one-day J2 arc
%   (order 10, h = 20 s), 6878 km circular and 7078 km at e = 0.01:
%     MEAN elements (here the day-averaged osculating a, e, i): the node
%     rate to 5e-4 to 1e-3 relative at 51.6, 89 and 98 degrees;
%     OSCULATING elements at the start, as the EXAMPLE below and
%     examples/gjExample07J2.m pass them: 4.2e-3 to 4.7e-3, because the
%     osculating a sits 6 to 10 km above the mean one and the rate goes
%     as a^-3.5.
%   The apsidal rate is far weaker: on a 7078 km, e = 0.01 orbit a one-day
%   fit of the argument of perigee is 1.1e-2 to 1.7e-2 off with osculating
%   inputs and 7e-3 to 2.1e-2 with day-averaged ones, because the
%   short-period motion of the eccentricity vector is a large fraction of
%   so small an e. The mean-anomaly correction is not measured.
%   That is enough to catch a wrong sign, a wrong factor or a wrong frame,
%   and nowhere near enough to serve as an accuracy tolerance. Using them
%   as one would be the mistake this paragraph exists to prevent.
%
%   SYNTAX
%     rates = gjToolbox.referenceJ2Secular(sma, e, inc)
%     rates = gjToolbox.referenceJ2Secular(sma, e, inc, mu, Re, J2)
%
%   INPUTS
%     sma  double  [1 x 1]  Semi-major axis, m.
%     e    double  [1 x 1]  Eccentricity, dimensionless, 0 <= e < 1.
%     inc  double  [1 x 1]  Inclination, rad.
%     mu   double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                           3.986004418e14.
%     Re   double  [1 x 1]  Reference radius, m. Default 6378136.6.
%     J2   double  [1 x 1]  Unnormalised J2. Default 1.0826359e-3.
%
%   OUTPUTS
%     rates  struct  [1 x 1]  Fields, all rad/s:
%       .RaanDot        double [1x1]  nodal regression, negative for a
%                                     prograde orbit
%       .ArgPerigeeDot  double [1x1]  apsidal rotation, zero at the critical
%                                     inclination 63.4349 deg
%       .MeanAnomalyDot double [1x1]  the J2 correction to the mean motion,
%                                     NOT including the Keplerian n
%       .MeanMotion     double [1x1]  the Keplerian n = sqrt(mu/sma^3)
%
%   ERRORS
%     gjToolbox:reference:elements  A is not positive, or E is outside
%                                   [0, 1).
%
%   ALGORITHM
%     With n = sqrt(mu/sma^3) and p = sma(1 - e^2),
%       dRAAN/dt = -1.5 n J2 (Re/p)^2 cos(i)
%       dw/dt    =  0.75 n J2 (Re/p)^2 (5 cos^2 i - 1)
%       dM/dt    =  0.75 n J2 (Re/p)^2 sqrt(1 - e^2) (3 cos^2 i - 1)
%     first order in J2, mean elements. Second-order terms are O(J2^2) =
%     1e-6 relative; the dominant neglected effect is the short-period
%     variation - between the elements passed in and the mean ones, and
%     within the arc a rate is fitted to - not the second-order secular one.
%
%   EXAMPLE
%     rates = gjToolbox.referenceJ2Secular(6878e3, 0.001, deg2rad(89));
%     rad2deg(rates.RaanDot) * 86400        % degrees per day
%
%   REFERENCES
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and Applications,
%     4th ed., section 9.4, equations 9-38 to 9-40.
%
%   See also GJTOOLBOX.REFERENCEJ2, GJTOOLBOX.REFERENCEINVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    sma (1, 1) double
    e (1, 1) double
    inc (1, 1) double
    mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
    Re (1, 1) double = gjToolbox.internal.earthConstants().Re
    J2 (1, 1) double = gjToolbox.internal.earthConstants().J2
end

if ~(isfinite(sma) && sma > 0) || ~(isfinite(e) && e >= 0 && e < 1)
    error('gjToolbox:reference:elements', ...
        ['SMA must be a positive finite semi-major axis and E must lie in ' ...
         '[0, 1); got sma = %s, e = %s.'], gjToolbox.valueSummary(sma), ...
        gjToolbox.valueSummary(e));
end

n = sqrt(mu / sma ^ 3);
p = sma * (1 - e ^ 2);
factor = 1.5 * n * J2 * (Re / p) ^ 2;
ci = cos(inc);

rates = struct( ...
    'RaanDot', -factor * ci, ...
    'ArgPerigeeDot', 0.5 * factor * (5 * ci ^ 2 - 1), ...
    'MeanAnomalyDot', 0.5 * factor * sqrt(1 - e ^ 2) * (3 * ci ^ 2 - 1), ...
    'MeanMotion', n);
end
