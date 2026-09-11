function rates = referenceJ2Secular(a, e, inc, mu, Re, J2)
%REFERENCEJ2SECULAR First-order secular rates of the J2 problem.
%   A WEAK TRUTH, and it says so. The J2 problem has no closed-form
%   solution, so the long-arc property tests need something to compare a
%   trajectory's mean elements against. These first-order rates are it: they
%   are correct to about 1e-3 relative over a day for a LEO orbit, which is
%   enough to catch a wrong sign, a wrong factor or a wrong frame, and
%   nowhere near enough to serve as an accuracy tolerance. Using them as one
%   would be the mistake this paragraph exists to prevent.
%
%   SYNTAX
%     rates = gjToolbox.referenceJ2Secular(a, e, inc)
%     rates = gjToolbox.referenceJ2Secular(a, e, inc, mu, Re, J2)
%
%   INPUTS
%     a    double  [1 x 1]  Semi-major axis, m.
%     e    double  [1 x 1]  Eccentricity, dimensionless, 0 <= e < 1.
%     inc  double  [1 x 1]  Inclination, rad.
%     mu   double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                           3.986004418e14.
%     Re   double  [1 x 1]  Reference radius, m. Default 6378136.3.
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
%       .MeanMotion     double [1x1]  the Keplerian n = sqrt(mu/a^3)
%
%   ERRORS
%     gjToolbox:reference:elements  A is not positive, or E is outside
%                                   [0, 1).
%
%   ALGORITHM
%     With n = sqrt(mu/a^3) and p = a(1 - e^2),
%       dRAAN/dt = -1.5 n J2 (Re/p)^2 cos(i)
%       dw/dt    =  0.75 n J2 (Re/p)^2 (5 cos^2 i - 1)
%       dM/dt    =  0.75 n J2 (Re/p)^2 sqrt(1 - e^2) (3 cos^2 i - 1)
%     first order in J2, mean elements. Second-order terms are O(J2^2) =
%     1e-6 relative, which is why the stated accuracy is 1e-3 and not
%     better: the dominant neglected effect is the short-period variation,
%     not the second-order secular one.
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
    a (1, 1) double
    e (1, 1) double
    inc (1, 1) double
    mu (1, 1) double = 3.986004418e14
    Re (1, 1) double = 6378136.3
    J2 (1, 1) double = 1.0826359e-3
end

if ~(isfinite(a) && a > 0) || ~(isfinite(e) && e >= 0 && e < 1)
    error('gjToolbox:reference:elements', ...
        ['A must be a positive finite semi-major axis and E must lie in ' ...
         '[0, 1); got a = %s, e = %s.'], gjToolbox.valueSummary(a), ...
        gjToolbox.valueSummary(e));
end

n = sqrt(mu / a ^ 3);
p = a * (1 - e ^ 2);
factor = 1.5 * n * J2 * (Re / p) ^ 2;
ci = cos(inc);

rates = struct( ...
    'RaanDot', -factor * ci, ...
    'ArgPerigeeDot', 0.5 * factor * (5 * ci ^ 2 - 1), ...
    'MeanAnomalyDot', 0.5 * factor * sqrt(1 - e ^ 2) * (3 * ci ^ 2 - 1), ...
    'MeanMotion', n);
end
