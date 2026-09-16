function s = polynomial(degree)
%POLYNOMIAL The exactness problem: a(t) = t^degree, solved in closed form.
%   THE ONLY PROBLEM WHOSE ANSWER A TEST CAN KNOW WITHOUT AN ORACLE. An
%   integrator of order p reproduces polynomial motion of degree p EXACTLY,
%   to roundoff, so this is what separates "accurate" from "exact" - and a
%   coefficient error that a Kepler arc hides behind its own truncation
%   shows here at full size.
%
%   THE ACCELERATION DOES NOT DEPEND ON r OR v, which is the point: the
%   answer is a double integral of a known function, so it can be written
%   down rather than integrated. It also means the problem is linear in the
%   worst way - a method that is exact on it has shown one thing and not
%   everything.
%
%   SYNTAX
%     s = fixtures.polynomial(degree)
%
%   INPUTS
%     degree  double [1 x 1]  A non-negative integer, at most 20. Above that
%                             t^degree overflows double precision on any arc
%                             a test would use.
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .Degree  double [1 x 1]  as given
%       .R0      double [3 x 1]  zeros, so the closed form is one term
%       .V0      double [3 x 1]  zeros
%       .Source  gjToolbox.DynamicsSource [1 x 1]  a(t, r, v) = t^degree on
%                                every component, ignoring r and v
%       .Truth   function_handle  [r, v] = Truth(t), the closed form
%
%   ERRORS
%     fixtures:polynomial:degree  degree is not an integer in [0, 20].
%
%   ACCURACY
%     EXACT. With r0 = v0 = 0 the solution of r'' = t^d is
%       v(t) = t^(d+1) / (d+1),  r(t) = t^(d+2) / ((d+1)(d+2)),
%     so the truth is two divisions and a power, and the only error in a
%     comparison is the integrator's.
%
%   ALGORITHM
%     The source is a bare handle that ignores its state arguments, wrapped
%     with no gradient: the Jacobian of a state-independent acceleration is
%     zero, and declaring it saves every test on this fixture the
%     finite-difference fallback's warning and its 4n evaluations per step.
%
%   EXAMPLE
%     s = fixtures.polynomial(4);
%     sol = gjToolbox.propagate(s.Source, [0 10], s.R0, s.V0, ...
%         gjToolbox.Options(Order = 8, Step = 1));
%     [r, ~] = s.Truth(10);
%     max(abs(sol.R(end, :).' - r))        % exact, to roundoff
%
%   LIMITATIONS
%     State-independent, so it exercises the quadrature and nothing else.
%     An integrator can be exact here and wrong on any real force model.
%
%   See also FIXTURES.OSCILLATOR, FIXTURES.CIRCULAR, GJTOOLBOX.COEFFVERIFY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

arguments
    degree (1, 1) double
end

if ~(isfinite(degree) && degree == fix(degree) && degree >= 0 && degree <= 20)
    error('fixtures:polynomial:degree', ...
        ['degree must be an integer in [0, 20]; got %s. Above 20, ' ...
         't^degree overflows on any arc a test would use, so the ' ...
         'comparison would be against Inf.'], ...
        gjToolbox.valueSummary(degree));
end

s = struct( ...
    'Degree', degree, ...
    'R0', zeros(3, 1), ...
    'V0', zeros(3, 1), ...
    'Source', gjToolbox.FunctionHandleSource( ...
        @(t, r, v) repmat(t .^ degree, size(r, 1), size(r, 2)), ...
        StateSize = 3, Gradient = @(t, r, v) deal(zeros(3), zeros(3))), ...
    'Truth', @(t) iTruth(degree, t));
end

% =========================================================================
function varargout = iTruth(degree, t)
%ITRUTH The closed form for r0 = v0 = 0.
v = t .^ (degree + 1) / (degree + 1);
r = t .^ (degree + 2) / ((degree + 1) * (degree + 2));
varargout = {repmat(r, 3, 1), repmat(v, 3, 1)};
end
