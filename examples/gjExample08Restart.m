%% Exact continuation: restart() is not a second startup
% The compensated running sums are stored in the Solution, so continuing an
% arc resumes the same integration instead of beginning a new one with a
% new startup error. The result is BIT-IDENTICAL to one long run.
%
% Gauss-Jackson Toolbox example 8 of 10.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];
opts = gjToolbox.Options(Order = 8, Step = 60);

%% One arc of two hours
long = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 7200], ...
    r0, v0, opts);

%% The same two hours, in two pieces
first = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 3600], ...
    r0, v0, opts);
second = first.restart(gjToolbox.Dynamics( ...
    gjToolbox.referenceTwoBody(mu)), [3600 7200]);

difference = norm(second.R(end, :) - long.R(end, :));
fprintf('one long run vs restart: %.3g m\n', difference);
if difference == 0
    fprintf('bit-for-bit identical, which is what the stored sums are for\n');
end

%% Cost: the continuation pays no second startup
fprintf('long run   : %d force evaluations\n', ...
    long.Diagnostics.ForceEvals.total);
fprintf('two pieces : %d + %d = %d\n', ...
    first.Diagnostics.ForceEvals.total, ...
    second.Diagnostics.ForceEvals.total, ...
    first.Diagnostics.ForceEvals.total + ...
    second.Diagnostics.ForceEvals.total);
