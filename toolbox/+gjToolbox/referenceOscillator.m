function src = referenceOscillator(omega)
%REFERENCEOSCILLATOR The harmonic oscillator, exactly solvable.
%   A TEST FIXTURE, NOT A FORCE MODEL (design rule R9). It exists because
%   coefficient exactness, order of convergence and startup accuracy all
%   need a problem whose answer is known to the last bit, and because a
%   cheap dynamics is what makes an interpreter-overhead measurement mean
%   anything: with a 30 microsecond force model the stepping loop's own cost
%   is invisible.
%
%   The truth is closed form: r(t) = r0 cos(wt) + (v0/w) sin(wt), and each
%   component may carry its own frequency, which turns one scalar problem
%   into an n-dimensional one with n independent exact solutions.
%
%   SYNTAX
%     src = gjToolbox.referenceOscillator(omega)
%     [r, v, a] = gjToolbox.referenceOscillator.truth(omega, r0, v0, t)
%
%   INPUTS
%     omega  double  [n x 1] or [1 x 1]  Angular frequency per component,
%                                        rad/s. A scalar is expanded to
%                                        three components.
%
%   OUTPUTS
%     src  gjToolbox.FunctionHandleSource [1 x 1]  A prepared-capable source
%                                        with an ANALYTIC gradient:
%                                        Gr = -diag(omega.^2), Gv = 0.
%
%   ERRORS
%     gjToolbox:reference:omega  OMEGA is empty, non-finite, or not real.
%
%   ALGORITHM
%     a = -omega.^2 .* r, applied column-wise, so the source is vectorised
%     over n-by-m by construction rather than by a loop. That also makes it
%     the pattern a force-model author should copy for Binding =
%     "vectorized".
%
%   EXAMPLE
%     src = gjToolbox.referenceOscillator(1);
%     dyn = gjToolbox.Dynamics(src);
%     [r, v] = gjToolbox.referenceTruthOscillator(1, [1;0;0], ...
%         [0;1;0], 2.5);
%
%   REFERENCES
%     (none) The harmonic oscillator needs no citation; the closed form is
%     the definition.
%
%   See also GJTOOLBOX.REFERENCETWOBODY, GJTOOLBOX.REFERENCEJ2,
%   GJTOOLBOX.REFERENCETRUTHOSCILLATOR.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    omega (:, 1) double
end

if isempty(omega) || ~all(isfinite(omega)) || ~isreal(omega)
    error('gjToolbox:reference:omega', ...
        ['OMEGA must be a nonempty, finite, real vector of angular ' ...
         'frequencies; got %s.'], gjToolbox.valueSummary(omega));
end
if isscalar(omega)
    omega = repmat(omega, 3, 1);
end

w2 = omega .^ 2;
n = numel(omega);
src = gjToolbox.FunctionHandleSource( ...
    @(t, R, V) -w2 .* R, ...
    StateSize = n, ...
    Vectorized = "on", ...
    Gradient = @(t, r, v) iGradient(w2, n));
end

% =========================================================================
function [Gr, Gv] = iGradient(w2, n)
%IGRADIENT Constant partials. Exact, and independent of the state.
Gr = -diag(w2);
Gv = zeros(n);
end
