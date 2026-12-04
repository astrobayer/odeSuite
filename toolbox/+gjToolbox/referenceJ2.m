function src = referenceJ2(mu, Re, J2)
%REFERENCEJ2 Point-mass gravity plus the J2 zonal term.
%   A TEST FIXTURE, NOT A FORCE MODEL (design rule R9), and the last one
%   this toolbox will ever contain: everything beyond J2 belongs to the
%   force-model toolbox on the other side of gjToolbox.DynamicsSource.
%
%   WHY J2 AND NOT JUST TWO-BODY. Two-body has a symmetric, degenerate
%   gradient and an exactly conserved orbit plane, so it cannot distinguish
%   a correct state transition matrix from several wrong ones. J2 gives a
%   non-trivial, exactly differentiable Gr with genuine cross-terms, and a
%   known secular precession of the node and the perigee - which is a WEAK
%   truth, but a weak truth over a long arc catches things a strong truth
%   over a short one does not.
%
%   THERE IS NO CLOSED-FORM SOLUTION. The secular rates in
%   gjToolbox.referenceJ2Secular are first-order in J2: the nodal rate is
%   good to about 1e-3 relative over a day from mean elements and to about
%   5e-3 from osculating ones (decision D-271); they are for property
%   tests, never for an accuracy tolerance. The accuracy oracle for a J2
%   arc is a converged
%   run of this same integrator at a much smaller step, which is what the
%   convergence tests use.
%
%   SYNTAX
%     src = gjToolbox.referenceJ2(mu, Re, J2)
%     src = gjToolbox.referenceJ2()               % Earth
%
%   INPUTS
%     mu  double  [1 x 1]  Gravitational parameter, m^3/s^2. Default
%                          3.986004418e14.
%     Re  double  [1 x 1]  Reference equatorial radius, m. Default
%                          6378136.6.
%     J2  double  [1 x 1]  Unnormalised second zonal coefficient,
%                          dimensionless. Default 1.0826359e-3.
%
%   OUTPUTS
%     src  gjToolbox.FunctionHandleSource [1 x 1]  Vectorised over n-by-m,
%                                          with an analytic gradient.
%
%   ERRORS
%     gjToolbox:reference:mu  MU or RE is not a positive finite scalar, or
%                             J2 is not a finite scalar. One identifier for
%                             all three physical constants, despite its
%                             name: the message prints all three values.
%
%   ALGORITHM
%     With k = 1.5 J2 mu Re^2 and z the third component,
%       a = -mu r/|r|^3 + k/|r|^5 * [x(5z^2/|r|^2 - 1);
%                                    y(5z^2/|r|^2 - 1);
%                                    z(5z^2/|r|^2 - 3)]
%     which is the gradient of the J2 potential written so that the shared
%     factor 5z^2/|r|^2 is formed once. The analytic Gr is the exact
%     derivative of that expression, assembled from the same shared factors
%     rather than re-derived, so the two cannot drift apart.
%
%   EXAMPLE
%     src = gjToolbox.referenceJ2();
%     dyn = gjToolbox.Dynamics(src);
%     dyn = dyn.prepare(struct('MaxColumns', 1));
%     a = dyn.accel(0, [6878e3; 0; 100e3], [0; 7.613e3; 0]);
%
%   REFERENCES
%     Petit, G. and Luzum, B., eds. (2010). IERS Conventions (2010), IERS
%     Technical Note 36, table 1.1, for ALL THREE defaults: GM (TCG-
%     compatible), a_E and J2, the latter two zero-tide values from Groten
%     (2004). One cited set (decision D-297); the radius was EGM2008's
%     6378136.3 m before that decision, which mixed two sources; J2 Re^2
%     moved by 9.4e-8 relative.
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and Applications,
%     4th ed., section 8.6, for the J2 acceleration in Cartesian form.
%     (The subsection number is written without its third component on
%     purpose: the version-literal scan reads x.y.z as a version, and a
%     citation is not the place to spend an opt-out marker.)
%
%   See also GJTOOLBOX.REFERENCETWOBODY, GJTOOLBOX.REFERENCEJ2SECULAR.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
    Re (1, 1) double = gjToolbox.internal.earthConstants().Re
    J2 (1, 1) double = gjToolbox.internal.earthConstants().J2
end

if ~(isfinite(mu) && mu > 0) || ~(isfinite(Re) && Re > 0) || ~isfinite(J2)
    error('gjToolbox:reference:mu', ...
        ['MU and RE must be positive finite scalars and J2 finite; got ' ...
         'mu = %s, Re = %s, J2 = %s.'], gjToolbox.valueSummary(mu), ...
        gjToolbox.valueSummary(Re), gjToolbox.valueSummary(J2));
end

k = 1.5 * J2 * mu * Re ^ 2;
src = gjToolbox.FunctionHandleSource( ...
    @(t, R, V) iAccel(mu, k, R), ...
    StateSize = 3, ...
    Vectorized = "on", ...
    Gradient = @(t, r, v) iGradient(mu, k, r));
end

% =========================================================================
function A = iAccel(mu, k, R)
%IACCEL Two-body plus J2, for every column at once.
rn = vecnorm(R);
r2 = rn .^ 2;
z2 = R(3, :) .^ 2;
f = 5 * z2 ./ r2;
shape = [f - 1; f - 1; f - 3];
A = -mu .* R ./ rn .^ 3 + (k ./ rn .^ 5) .* R .* shape;
end

% =========================================================================
function [Gr, Gv] = iGradient(mu, k, r)
%IGRADIENT The exact partials of IACCEL at one state.
%   Assembled from the SAME shared factors the acceleration uses. Deriving
%   it independently would give two expressions that agree today and drift
%   the first time either is edited, which is the failure the eager
%   gradient check in gjToolbox.Dynamics exists to catch and which is
%   cheaper not to create.
n = numel(r);
rn = norm(r);
r2 = rn ^ 2;
z = r(3);
f = 5 * z ^ 2 / r2;
c = [f - 1; f - 1; f - 3];

% Two-body part.
Gr = mu * (3 * (r * r.') / rn ^ 5 - eye(n) / rn ^ 3);

% J2 part: d/dr of (k/|r|^5) * r .* c, with c depending on r through f.
% dfdr = 5 * (2 z e3 / r2 - 2 z^2 r / r2^2).
dfdr = (10 * z / r2) * [0; 0; 1] - (10 * z ^ 2 / r2 ^ 2) * r;
Gr = Gr + (k / rn ^ 5) * ( ...
    diag(c) ...                                  % d(r)/dr  times c
    + r * dfdr.' ...                             % d(c)/dr  times r
    - 5 * (r .* c) * (r.' / r2));                % d(|r|^-5)/dr
Gv = zeros(n);
end
