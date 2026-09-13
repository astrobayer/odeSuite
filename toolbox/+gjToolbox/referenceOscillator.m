function src = referenceOscillator(omega)
%REFERENCEOSCILLATOR The harmonic-oscillator reference problem, r'' = -omega.^2 .* r.
%   A test fixture with an exact closed-form truth (gjToolbox.ReferenceProblem
%   "oscillator"). Use it for coefficient exactness, order of convergence
%   and cheap unit tests. Not a force model (rule R9).
%
%   SYNTAX
%     src = gjToolbox.referenceOscillator()
%     src = gjToolbox.referenceOscillator(omega)
%
%   INPUTS
%     omega  double  [1 x 1] or [1 x 3]  Angular frequency per component,
%                                        rad/s, positive. Default 1.
%
%   OUTPUTS
%     src  gjToolbox.ReferenceProblem [1 x 1]  With truth, energy and
%                                            angularMomentum.
%
%   ERRORS
%     (none beyond the arguments block: omega must be positive)
%
%   ALGORITHM
%     Delegates to gjToolbox.ReferenceProblem("oscillator", Omega = omega).
%
%   EXAMPLE
%     src = gjToolbox.referenceOscillator(2 * pi / 5400);
%     [R, V] = src.truth(0:60:5400, [1; 0; 0], [0; 1; 0]);
%
%   See also GJTOOLBOX.REFERENCEPROBLEM, GJTOOLBOX.REFERENCETWOBODY,
%   GJTOOLBOX.REFERENCEJ2.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 10:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    omega (1, :) double {mustBePositive} = 1
end
src = gjToolbox.ReferenceProblem("oscillator", Omega = omega);
end
