function s = leoState()
%LEOSTATE The canonical GRACE-like state L9.1 specifies. FOR NEW WORK.
%   a = 6878 km, i = 89 degrees, e = 0.001, epoch 2026-01-01 TAI.
%
%   IT IS NOT fixtures.circular AND MUST NOT BE SUBSTITUTED FOR IT. Every
%   test written before L9.1 uses a circular EQUATORIAL state, and every band
%   in those tests was measured against that problem. This orbit is inclined
%   and slightly eccentric: it is a different problem, and swapping it in
%   would invalidate measurements rather than consolidate them (decision
%   D-209). New work uses this one; fixtures.circular exists so that the
%   twenty-one classes that already hard-coded the old one can stop.
%
%   WHY INCLINED AND SLIGHTLY ECCENTRIC IS THE RIGHT DEFAULT for new work.
%   An equatorial circular orbit hides whole classes of defect: a sign error
%   in the out-of-plane component never shows, because the component is zero;
%   an eccentricity-dependent term is never exercised; and the true anomaly,
%   the mean anomaly and the argument of latitude all coincide, so a
%   confusion between them is invisible. GRACE flies at i = 89 degrees, so
%   this is also the problem the toolbox exists for.
%
%   SYNTAX
%     s = fixtures.leoState()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .Mu           double   [1 x 1]  3.986004418e14 m^3/s^2
%       .A            double   [1 x 1]  6.878e6 m, the semi-major axis
%       .Inclination  double   [1 x 1]  89 degrees, in DEGREES
%       .Eccentricity double   [1 x 1]  0.001
%       .R0           double   [3 x 1]  position at perigee, m
%       .V0           double   [3 x 1]  velocity at perigee, m/s
%       .Period       double   [1 x 1]  2 pi sqrt(A^3 / Mu) s
%       .Epoch        datetime [1 x 1]  2026-01-01, UNZONED, understood as
%                                       TAI - the toolbox's convention, since
%                                       MATLAB has no TAI zone (decision Q5)
%
%   ERRORS
%     (none) This function takes no input and returns constants.
%
%   ACCURACY
%     The state is EXACT at perigee by construction: r = a(1-e) along the
%     line of nodes rotated into the orbit plane, and the speed is the vis-
%     viva speed there, computed rather than written down so that it cannot
%     disagree with a, e and mu.
%
%   ALGORITHM
%     Perigee lies on the x axis of the orbit plane, and the plane is the
%     equatorial one rotated about x by the inclination. So
%       r0 = [a(1-e); 0; 0]
%       v0 = v_p [0; cos i; sin i],   v_p = sqrt(mu (1+e) / (a(1-e)))
%     which puts the whole inclination into the velocity and leaves perigee
%     on a coordinate axis, where a reader can check it by eye.
%
%   EXAMPLE
%     s = fixtures.leoState();
%     opts = gjToolbox.Options(Step = 60, Epoch = s.Epoch);
%     sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
%         [0 s.Period], s.R0, s.V0, opts);
%
%   LIMITATIONS
%     Two-body only: it is a state, not a force model. The inclination has
%     no dynamical effect under a point mass and is there so that a test
%     which SHOULD be sensitive to it can be.
%
%   See also FIXTURES.CIRCULAR, FIXTURES.ECCENTRICSTATE, FIXTURES.TOLERANCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

mu = 3.986004418e14;
a = 6.878e6;
e = 0.001;
inc = 89;

rp = a * (1 - e);
vp = sqrt(mu * (1 + e) / rp);
c = cosd(inc);
sn = sind(inc);

s = struct( ...
    'Mu', mu, ...
    'A', a, ...
    'Inclination', inc, ...
    'Eccentricity', e, ...
    'R0', [rp; 0; 0], ...
    'V0', vp * [0; c; sn], ...
    'Period', 2 * pi * sqrt(a ^ 3 / mu), ...
    'Epoch', datetime(2026, 1, 1));
end
