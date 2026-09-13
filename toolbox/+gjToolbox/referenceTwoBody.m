function src = referenceTwoBody(mu)
%REFERENCETWOBODY The two-body reference problem, r'' = -mu r / |r|^3.
%   A test fixture with a universal-variable Kepler truth accurate to
%   ~1e-13 relative (gjToolbox.ReferenceProblem "twoBody"). Use it for
%   long-arc energy drift, POD-realistic scales, benchmarks and the external
%   cross-validation. Not a force model (rule R9).
%
%   SYNTAX
%     src = gjToolbox.referenceTwoBody()
%     src = gjToolbox.referenceTwoBody(mu)
%
%   INPUTS
%     mu  double  [1 x 1]  GM, m^3/s^2, positive. Default
%                          gjToolbox.ReferenceProblem.constants().mu,
%                          3.986004418e14 (IERS 2010 Table 1.1).
%
%   OUTPUTS
%     src  gjToolbox.ReferenceProblem [1 x 1]  With truth, energy and
%                                            angularMomentum.
%
%   ERRORS
%     (none beyond the arguments block: mu must be positive)
%
%   ALGORITHM
%     Delegates to gjToolbox.ReferenceProblem("twoBody", Mu = mu).
%
%   EXAMPLE
%     src = gjToolbox.referenceTwoBody();
%     [R, V] = src.truth(86400, [7e6; 0; 0], [0; 7.5e3; 0]);
%
%   See also GJTOOLBOX.REFERENCEPROBLEM, GJTOOLBOX.REFERENCEOSCILLATOR,
%   GJTOOLBOX.REFERENCEJ2.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 10:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    mu (1, 1) double {mustBePositive} = gjToolbox.ReferenceProblem.constants().mu
end
src = gjToolbox.ReferenceProblem("twoBody", Mu = mu);
end
