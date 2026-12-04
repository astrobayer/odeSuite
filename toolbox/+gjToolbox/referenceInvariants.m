function inv = referenceInvariants(r, v, mu)
%REFERENCEINVARIANTS Exact constants of two-body motion, for drift tests.
%   Specific energy and specific angular momentum. Both are exactly
%   conserved by the true motion and neither is used by any propagator in
%   this toolbox, which is what makes their drift EVIDENCE rather than a
%   restatement of the integration.
%
%   READ THE DRIFT, NOT THE VALUE. The useful quantity is always the
%   relative change from the initial value over an arc; the absolute energy
%   of a LEO orbit is about -2.9e7 J/kg and says nothing on its own.
%
%   SYNTAX
%     inv = gjToolbox.referenceInvariants(r, v)
%     inv = gjToolbox.referenceInvariants(r, v, mu)
%
%   INPUTS
%     r   double  [3 x K]  Position history, m, one COLUMN per time.
%     v   double  [3 x K]  Velocity history, m/s, one column per time.
%   The histories are 3-by-K, as gjToolbox.referenceKepler returns them;
%   gjToolbox.Solution.eval returns K-by-3, so pass its output transposed.
%     mu  double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                          3.986004418e14.
%
%   OUTPUTS
%     inv  struct  [1 x 1]  Fields:
%       .Energy         double [1 x K]  specific energy v^2/2 - mu/|r|,
%                                       J/kg
%       .AngularMomentum double [3 x K] r x v, m^2/s
%       .EnergyDrift    double [1 x K]  (E - E(1))/|E(1)|, dimensionless
%       .MomentumDrift  double [1 x K]  |h - h(1)|/|h(1)|, dimensionless
%       .SemiMajorAxis  double [1 x K]  -mu/(2E), m; Inf for a parabola
%       .Eccentricity   double [1 x K]  from the eccentricity vector
%       .EccentricityVector double [3 x K]  e = ((v^2 - mu/|r|) r -
%                                       (r.v) v)/mu, the direction of
%                                       perigee. Exposed because
%                                       gjToolbox.invariants reports the
%                                       Laplace-Runge-Lenz vector mu*e as a
%                                       conserved quantity, and deriving
%                                       the same expression twice is how
%                                       two copies of it drift apart.
%
%   ERRORS
%     gjToolbox:reference:size  R and V are not 3-by-K with the same K.
%
%   ALGORITHM
%     Nothing subtle, with one exception: the eccentricity comes from the
%     VECTOR e = ((v^2 - mu/|r|) r - (r.v) v)/mu rather than from
%     sqrt(1 + 2 E h^2/mu^2). The second form differences two nearly equal
%     numbers for a near-circular orbit and returns a few digits of noise
%     exactly where a POD arc lives.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     [r, v] = gjToolbox.referenceKepler(r0, v0, 0:60:86400);
%     inv = gjToolbox.referenceInvariants(r, v);
%     max(abs(inv.EnergyDrift))
%
%   REFERENCES
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and Applications,
%     4th ed., section 1.3 and algorithm 9.
%
%   See also GJTOOLBOX.REFERENCEKEPLER, GJTOOLBOX.REFERENCETWOBODY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    r (3, :) double
    v (3, :) double
    mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
end

if size(r, 2) ~= size(v, 2)
    error('gjToolbox:reference:size', ...
        ['R and V must have the same number of columns; got %d and %d.'], ...
        size(r, 2), size(v, 2));
end

rn = vecnorm(r);
v2 = sum(v .^ 2, 1);
energy = v2 / 2 - mu ./ rn;
h = cross(r, v, 1);
hn = vecnorm(h);

% THE ECCENTRICITY VECTOR, not the energy-momentum form. The latter
% differences two nearly equal numbers for a near-circular orbit, which is
% where every POD arc in this project's motivating use case sits.
rdotv = sum(r .* v, 1);
ev = ((v2 - mu ./ rn) .* r - rdotv .* v) / mu;

inv = struct( ...
    'Energy', energy, ...
    'AngularMomentum', h, ...
    'EnergyDrift', (energy - energy(1)) ./ max(abs(energy(1)), realmin), ...
    'MomentumDrift', vecnorm(h - h(:, 1)) ./ max(hn(1), realmin), ...
    'SemiMajorAxis', -mu ./ (2 * energy), ...
    'Eccentricity', vecnorm(ev), ...
    'EccentricityVector', ev);
end
