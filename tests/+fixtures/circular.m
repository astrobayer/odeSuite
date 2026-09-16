function s = circular()
%CIRCULAR The circular equatorial LEO state the suite already uses.
%   EXTRACTED, NOT INVENTED. Twenty-one test classes defined
%   Mu = 3.986004418e14 and seventeen defined R0 = [6.878e6; 0; 0], and
%   three of those classes were written in the same session that noticed
%   (decision D-209). Every value here is exactly what they held, so
%   converting a class to this fixture changes no number and the gate must
%   return the same counts and the same green - which is what makes the
%   conversion verifiable rather than hopeful.
%
%   THIS IS NOT fixtures.leoState. That one is the canonical GRACE-like
%   orbit L9.1 specifies - inclined 89 degrees, e = 0.001 - and it is a
%   DIFFERENT PROBLEM. Substituting it here would change what every measured
%   band in the suite was measured against.
%
%   SYNTAX
%     s = fixtures.circular()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .Mu      double [1 x 1]  3.986004418e14 m^3/s^2, WGS-84's GM
%       .A       double [1 x 1]  6.878e6 m, the orbit radius
%       .R0      double [3 x 1]  [A; 0; 0] m
%       .V0      double [3 x 1]  [0; sqrt(Mu/A); 0] m/s, circular speed
%       .Period  double [1 x 1]  2 pi sqrt(A^3 / Mu) s, about 5676.8 s
%       .N       double [1 x 1]  the mean motion, sqrt(Mu / A^3) rad/s
%
%   ERRORS
%     (none) This function takes no input and returns constants.
%
%   ACCURACY
%     Exact: these are definitions, not measurements. The one derived
%     quantity, V0, is the circular speed at A and is computed rather than
%     written down so that it cannot disagree with Mu and A.
%
%   ALGORITHM
%     None. A struct of constants and the two quantities derived from them.
%
%   EXAMPLE
%     s = fixtures.circular();
%     sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
%         [0 s.Period], s.R0, s.V0, gjToolbox.Options(Step = 60));
%
%   LIMITATIONS
%     An equatorial circular orbit exercises no inclination and no
%     eccentricity, which is why it is not the canonical fixture: see
%     fixtures.leoState for the one L9.1 asks new work to use.
%
%     EDITING A FIXTURE NEEDS "clear classes" BEFORE THE NEXT RUN, and this
%     bit within minutes of the fixtures being written. A test class reads
%     these values into properties (Constant), which MATLAB evaluates ONCE
%     when the class is first loaded and caches for the session - so after a
%     fixture changes, a cached constant and a freshly called static method
%     can disagree, and the arc a test integrates is then not the arc it
%     compares against. The symptom is one test failing in a full run and
%     passing on its own. CI never sees it, because every job starts a fresh
%     MATLAB; an interactive session does (decision D-210).
%
%   See also FIXTURES.LEOSTATE, FIXTURES.ECCENTRICSTATE,
%   FIXTURES.OSCILLATOR, FIXTURES.TOLERANCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

mu = 3.986004418e14;
a = 6.878e6;
s = struct( ...
    'Mu', mu, ...
    'A', a, ...
    'R0', [a; 0; 0], ...
    'V0', [0; sqrt(mu / a); 0], ...
    'Period', 2 * pi * sqrt(a ^ 3 / mu), ...
    'N', sqrt(mu / a ^ 3));
end
