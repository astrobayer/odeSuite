%% Choosing the step before committing to a long run
% selectStep probes a short piece of the arc, reads the local error, and
% extrapolates what each (order, step) pair would cost and achieve. It is
% an ESTIMATE: a long-arc validation run is still the final word.
%
% Gauss-Jackson Toolbox example 6 of 16.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];

%% Ask for one centimetre over a day
rec = gjToolbox.selectStep(gjToolbox.referenceTwoBody(mu), [0 86400], ...
    r0, v0, 1e-2, Mu = mu, Orders = [6 8 10 12]);
disp(rec(1:min(8, height(rec)), :));

chosen = rec(rec.Recommended, :);
fprintf('\nrecommended: order %d at h = %.4g s, %d force evaluations\n', ...
    chosen.Order, chosen.Step, chosen.ForceEvals);

%% The probe's own cost is reported, not assumed
info = rec.Properties.UserData;
fprintf('probe cost %d evaluations over %.1f%% of the arc\n', ...
    info.ProbeForceEvals, 100 * info.ProbeFraction);

%% Inspect the plan before starting
% A Plan is pure: it evaluates no forces. summary() prints the node count,
% the breakpoints by origin, the columns carried, the predicted force
% evaluations and the predicted peak memory.
opts = gjToolbox.Options(Order = chosen.Order, Step = chosen.Step);
N = round(86400 / chosen.Step);
plan = gjToolbox.Plan.preview(gjToolbox.Dynamics( ...
    gjToolbox.referenceTwoBody(mu)), [0 N * chosen.Step], opts);
plan.summary();
