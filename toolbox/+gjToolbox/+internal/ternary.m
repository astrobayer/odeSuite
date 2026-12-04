function out = ternary(condition, a, b)
%TERNARY Choose between two values by a logical scalar, for message text.
%   A readable inline choice for building error and report text, such as
%   "it" or "them". It is not for arithmetic: both branches are evaluated
%   by the caller before the choice is made. Five files carried their own
%   copy of this function; this is the one copy (decision D-323).
%
%   SYNTAX
%     out = gjToolbox.internal.ternary(condition, a, b)
%
%   INPUTS
%     condition  logical [1 x 1]  Which value to return.
%     a          any              Returned when CONDITION is true.
%     b          any              Returned when CONDITION is false.
%
%   OUTPUTS
%     out        any              A or B, unchanged.
%
%   ERRORS
%     (none) MATLAB's own if-statement rules apply to CONDITION.
%
%   ALGORITHM
%     if condition, out = a; else, out = b; end
%
%   EXAMPLE
%     n = 2;
%     word = gjToolbox.internal.ternary(n == 1, "it", "them")   % "them"
%
%   See also GJTOOLBOX.VALUESUMMARY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-04 10:00 UTC by Claude Opus 5.5 (Anthropic).

if condition
    out = a;
else
    out = b;
end
end
