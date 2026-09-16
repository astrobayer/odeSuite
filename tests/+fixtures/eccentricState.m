function s = eccentricState()
%ECCENTRICSTATE The e = 0.7 GTO-like state, for step-size stress.
%   a = 24000 km, e = 0.7, equatorial, starting at PERIGEE - which is where
%   the curvature is highest and where a fixed step is most expensive, so it
%   is the arc that separates an adaptive integrator from a fixed-step one.
%
%   EXTRACTED, NOT INVENTED: tRkn and tMcpi each carried these constants,
%   and gjToolbox.altRkn1210's whole crossover claim is measured on this
%   orbit (decisions D-201, D-209).
%
%   SYNTAX
%     s = fixtures.eccentricState()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .Mu            double [1 x 1]  3.986004418e14 m^3/s^2
%       .A             double [1 x 1]  24.0e6 m, the semi-major axis
%       .Eccentricity  double [1 x 1]  0.7
%       .Perigee       double [1 x 1]  A (1 - e) m
%       .R0            double [3 x 1]  at perigee, m
%       .V0            double [3 x 1]  at perigee, m/s
%       .Period        double [1 x 1]  2 pi sqrt(A^3 / Mu) s
%
%   ERRORS
%     (none) This function takes no input and returns constants.
%
%   ACCURACY
%     Exact at perigee by construction: r = a(1-e) and the vis-viva speed
%     there, computed from a, e and mu rather than written down.
%
%   ALGORITHM
%     r0 = [a(1-e); 0; 0], v0 = [0; sqrt(mu (1+e) / (a(1-e))); 0].
%
%   EXAMPLE
%     s = fixtures.eccentricState();
%     opts = gjToolbox.Options(Step = s.Period / 16, RelTol = 1e-11);
%     sol = gjToolbox.altRkn1210(gjToolbox.referenceTwoBody(s.Mu), ...
%         [0 s.Period], s.R0, s.V0, opts);
%     sol.Diagnostics.Steps           % the step ranges over about 30x
%
%   LIMITATIONS
%     Equatorial, so it stresses the STEP and not the geometry. An inclined
%     problem is fixtures.leoState.
%
%   See also FIXTURES.CIRCULAR, FIXTURES.LEOSTATE, GJTOOLBOX.ALTRKN1210.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

mu = 3.986004418e14;
a = 24.0e6;
e = 0.7;
rp = a * (1 - e);

s = struct( ...
    'Mu', mu, ...
    'A', a, ...
    'Eccentricity', e, ...
    'Perigee', rp, ...
    'R0', [rp; 0; 0], ...
    'V0', [0; sqrt(mu * (1 + e) / rp); 0], ...
    'Period', 2 * pi * sqrt(a ^ 3 / mu));
end
