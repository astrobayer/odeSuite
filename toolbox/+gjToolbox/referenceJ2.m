function src = referenceJ2(mu, Re, J2)
%REFERENCEJ2 The two-body plus J2 reference problem.
%   A test fixture with a non-trivial, exactly differentiable gradient and
%   no closed-form truth (gjToolbox.ReferenceProblem "j2"): the analytic
%   secular rates of Omega, omega and M are its weak truth. Use it for
%   gradient, STM and symplecticity tests. Not a force model (rule R9).
%
%   SYNTAX
%     src = gjToolbox.referenceJ2()
%     src = gjToolbox.referenceJ2(mu, Re, J2)
%
%   INPUTS
%     mu  double  [1 x 1]  GM, m^3/s^2. Default 3.986004418e14.
%     Re  double  [1 x 1]  Equatorial radius, m. Default 6378136.3.
%     J2  double  [1 x 1]  Zonal coefficient. Default 1.0826359e-3.
%                          All three from gjToolbox.ReferenceProblem.constants.
%
%   OUTPUTS
%     src  gjToolbox.ReferenceProblem [1 x 1]  With energy, angularMomentum
%                                            and secularRates.
%
%   ERRORS
%     (none beyond the arguments block)
%
%   ALGORITHM
%     Delegates to gjToolbox.ReferenceProblem("j2", Mu = mu, Re = Re, J2 = J2).
%
%   EXAMPLE
%     src = gjToolbox.referenceJ2();
%     rates = src.secularRates([7e6; 0; 0], [0; 6.5e3; 3.8e3]);
%     rates.OmegaDot * 86400 * 180 / pi        % deg/day
%
%   See also GJTOOLBOX.REFERENCEPROBLEM, GJTOOLBOX.REFERENCEOSCILLATOR,
%   GJTOOLBOX.REFERENCETWOBODY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 10:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    mu (1, 1) double {mustBePositive} = gjToolbox.ReferenceProblem.constants().mu
    Re (1, 1) double {mustBePositive} = gjToolbox.ReferenceProblem.constants().Re
    J2 (1, 1) double = gjToolbox.ReferenceProblem.constants().J2
end
src = gjToolbox.ReferenceProblem("j2", Mu = mu, Re = Re, J2 = J2);
end
