%% Accuracy: the order of convergence is order+2, and here is the measurement
% The most important thing to know about this toolbox's Order option is
% that it does NOT name the convergence exponent. It names the DEGREE the
% coefficients are exact for; the global position error falls as
% h^(order+2).
%
% Gauss-Jackson Toolbox example 2 of 10.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];        % e = 0.1
T = 3600;
truth = gjToolbox.referenceKepler(r0, v0, T, mu);

%% Halve the step and watch the error fall
order = 8;
steps = [120 90 60];
errors = zeros(size(steps));
for k = 1:numel(steps)
    N = round(T / steps(k));
    h = T / N;
    opts = gjToolbox.Options(Order = order, Step = h, ...
        OutputSelection = "final");
    sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 T], ...
        r0, v0, opts);
    errors(k) = norm(sol.R(end, :).' - truth);
    fprintf('h = %6.2f s   error = %.3e m\n', h, errors(k));
end

slope = mean(log(errors(1:end - 1) ./ errors(2:end)) ./ ...
    log(steps(1:end - 1) ./ steps(2:end)));
fprintf('\nmeasured slope %.2f, expected order+2 = %d\n', slope, order + 2);

%% Energy drift over five days
% Energy is an exact invariant of the true motion and the integrator never
% uses it, so its drift is independent evidence. At order 12 and h = 60 s
% the relative drift stays below 1e-12 over five days.
opts = gjToolbox.Options(Order = 12, Step = 60);
long = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
    [0 5 * 86400], r0, v0, opts);
inv = long.invariants(mu);
fprintf('five-day energy drift: max %.3e relative\n', ...
    max(abs(inv.EnergyDrift)));

%% The secular part is what matters, not the statistical significance
% With 7200 samples whose scatter is at roundoff, ANY systematic slope is
% "significant". The question worth asking is whether extrapolating it over
% the arc you actually intend to run stays inside your tolerance.
p = polyfit(long.T, inv.EnergyDrift(:), 1);
fprintf('secular slope %.2e /s, extrapolated over 30 days: %.2e\n', ...
    p(1), abs(p(1)) * 30 * 86400);
