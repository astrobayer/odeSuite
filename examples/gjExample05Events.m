%% Events, located on the integrator's own interpolant
% The located state is CONSISTENT - r and v come from the same polynomial -
% and the refinement converges on the fractional step, which is
% dimensionless, rather than on absolute time.
%
% Gauss-Jackson Toolbox example 5 of 12.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
rp = 6878e3;
e = 0.3;
r0 = [rp; 0; 0];
v0 = [0; sqrt(mu / rp * (1 + e)); 0];

a = rp / (1 - e);
period = 2 * pi * sqrt(a ^ 3 / mu);

%% Apogee is where r.v changes sign
apogee = @(t, r, v) deal(dot(r, v), 0, -1);
opts = gjToolbox.Options(Order = 8, Step = 20, Events = apogee);
N = round(period / 20);
sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
    [0 N * 20], r0, v0, opts);

fprintf('events located: %d\n', numel(sol.Events.T));
if ~isempty(sol.Events.T)
    fprintf('apogee at %.6f s; half a period is %.6f s; difference %.3g s\n', ...
        sol.Events.T(1), period / 2, sol.Events.T(1) - period / 2);
    fprintf('r.v at the located state: %.3e (normalised)\n', ...
        dot(sol.Events.R(:, :, 1), sol.Events.V(:, :, 1)) / ...
        (norm(sol.Events.R(:, :, 1)) * norm(sol.Events.V(:, :, 1))));
end

%% A terminal event ends the run at the node that closes the event's step
% The trajectory up to that node, and the sums restart() continues from, are
% those of a run whose span ended there. The steps of the span are taken a
% second time to get them, and Diagnostics.ForceEvals says so.
terminal = @(t, r, v) deal(dot(r, v), 1, -1);
stopped = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
    [0 N * 20], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 20, Events = terminal));
fprintf('terminal run stopped after %d nodes of %d\n', ...
    numel(stopped.T), N);
