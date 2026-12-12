function [r, v, a] = referenceTruthOscillator(omega, r0, v0, t)
%REFERENCETRUTHOSCILLATOR The exact solution of the harmonic oscillator.
%   The oracle for every convergence and exactness test that uses
%   gjToolbox.referenceOscillator. Closed form, so the only error in it is
%   the roundoff of a cosine.
%
%   SYNTAX
%     [r, v, a] = gjToolbox.referenceTruthOscillator(omega, r0, v0, t)
%
%   INPUTS
%     omega  double  [n x 1] or [1 x 1]  Angular frequency, rad/s. A scalar
%                                        is expanded to every component
%                                        of R0 (gjToolbox.referenceOscillator
%                                        expands a scalar to three).
%     r0     double  [n x 1]             Position at t = 0, m.
%     v0     double  [n x 1]             Velocity at t = 0, m/s.
%     t      double  [1 x K]             Times, s.
%
%   OUTPUTS
%     r  double  [n x K]  Position at each time, m, one COLUMN per time.
%     v  double  [n x K]  Velocity, m/s.
%     a  double  [n x K]  Acceleration, -omega.^2 .* r, m/s^2.
%   The histories are n-by-K; gjToolbox.Solution.eval returns K-by-n, so
%   transpose one of the two before comparing.
%
%   ERRORS
%     gjToolbox:reference:size  R0 and V0 are not the same length, or do
%                               not match OMEGA.
%
%   ALGORITHM
%     r = r0 cos(wt) + (v0/w) sin(wt), v = -r0 w sin(wt) + v0 cos(wt). A
%     zero frequency is handled by its limit, r = r0 + v0 t, rather than by
%     dividing by zero - the free particle is a legitimate member of this
%     family and a useful degenerate case for the robustness tests.
%
%   EXAMPLE
%     [r, v] = gjToolbox.referenceTruthOscillator(1, [1;0;0], [0;1;0], ...
%         linspace(0, 10, 101));
%
%   REFERENCES
%     (none) Closed form.
%
%   See also GJTOOLBOX.REFERENCEOSCILLATOR.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    omega (:, 1) double
    r0 (:, 1) double
    v0 (:, 1) double
    t (1, :) double
end

if isscalar(omega)
    omega = repmat(omega, numel(r0), 1);
end
if numel(r0) ~= numel(v0) || numel(r0) ~= numel(omega)
    error('gjToolbox:reference:size', ...
        ['OMEGA, R0 and V0 must have the same length; got %d, %d and ' ...
         '%d.'], numel(omega), numel(r0), numel(v0));
end

wt = omega * t;
c = cos(wt);
s = sin(wt);
% THE FREE PARTICLE IS THE LIMIT, NOT A DIVISION BY ZERO. sin(wt)/w tends
% to t, and cos to 1, so omega = 0 gives r = r0 + v0 t exactly.
sOverW = s ./ omega;
zero = omega == 0;
sOverW(zero, :) = repmat(t, nnz(zero), 1);

r = r0 .* c + v0 .* sOverW;
v = -r0 .* (omega .* s) + v0 .* c;
a = -(omega .^ 2) .* r;
end
