function src = referenceTwoBody(mu)
%REFERENCETWOBODY Point-mass gravity, r'' = -mu*r/|r|^3.
%   A TEST FIXTURE, NOT A FORCE MODEL (design rule R9). It is the problem
%   the long-arc tests live on: energy and angular momentum are exact
%   invariants, gjToolbox.referenceKepler gives the trajectory in closed
%   form, and the scales are those of a real LEO arc, so a measured drift
%   here means what it would mean in a product.
%
%   ANALYTIC GRADIENT, and it is not decorative. Gr = mu*(3 r r'/|r|^5 -
%   I/|r|^3) is exact, so the state-transition-matrix tolerances downstream
%   are 1e-12 rather than the 1e-6 a finite-differenced gradient would force
%   (project decision Q2). Gv is exactly zero: point-mass gravity does not
%   depend on velocity, and saying so is what lets the variational columns
%   drop a term rather than multiply by a zero matrix.
%
%   SYNTAX
%     src = gjToolbox.referenceTwoBody(mu)
%     src = gjToolbox.referenceTwoBody()          % Earth
%
%   INPUTS
%     mu  double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                          3.986004418e14, the EGM2008/IERS value for the
%                          Earth including its atmosphere.
%
%   OUTPUTS
%     src  gjToolbox.FunctionHandleSource [1 x 1]  Vectorised over n-by-m,
%                                          with an analytic gradient.
%
%   ERRORS
%     gjToolbox:reference:mu  MU is not a positive finite scalar.
%
%   ALGORITHM
%     a = -mu r / |r|^3, column-wise. The norm is formed with VECNORM rather
%     than SQRT(SUM(R.^2)) so that a column whose components differ by many
%     orders of magnitude does not overflow the intermediate - which is the
%     only numerical subtlety in the whole function.
%
%   EXAMPLE
%     src = gjToolbox.referenceTwoBody();
%     dyn = gjToolbox.Dynamics(src);
%     dyn = dyn.prepare(struct('MaxColumns', 1));
%     a = dyn.accel(0, [6878e3; 0; 0], [0; 7.613e3; 0]);
%
%   REFERENCES
%     Petit, G. and Luzum, B., eds. (2010). IERS Conventions (2010), IERS
%     Technical Note 36, table 1.1, for GM = 3.986004418e14 m^3/s^2.
%
%   See also GJTOOLBOX.REFERENCEKEPLER, GJTOOLBOX.REFERENCEJ2,
%   GJTOOLBOX.REFERENCEINVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
end

if ~(isfinite(mu) && isreal(mu) && mu > 0)
    error('gjToolbox:reference:mu', ...
        'MU must be a positive finite scalar in m^3/s^2; got %s.', ...
        gjToolbox.valueSummary(mu));
end

src = gjToolbox.FunctionHandleSource( ...
    @(t, R, V) iAccel(mu, R), ...
    StateSize = 3, ...
    Vectorized = "on", ...
    Gradient = @(t, r, v) iGradient(mu, r));
end

% =========================================================================
function A = iAccel(mu, R)
%IACCEL Point-mass gravity for every column.
A = -mu .* R ./ vecnorm(R) .^ 3;
end

% =========================================================================
function [Gr, Gv] = iGradient(mu, r)
%IGRADIENT The exact partials at one state.
%   Gr = mu (3 r r' / |r|^5 - I / |r|^3). Written with the outer product
%   formed once, because the alternative - three separate divisions - loses
%   the symmetry to roundoff and the symplecticity test at 1e-12 can see it.
rn = norm(r);
Gr = mu * (3 * (r * r.') / rn ^ 5 - eye(numel(r)) / rn ^ 3);
Gr = (Gr + Gr.') / 2;
Gv = zeros(numel(r), numel(r));
end
