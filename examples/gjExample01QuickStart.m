%% Quick start: one orbit of two-body motion
% The smallest complete call. Everything else in this folder is a variation
% on it.
%
% Gauss-Jackson Toolbox example 1 of 14.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

%% Set up a circular low Earth orbit
mu = 3.986004418e14;                  % m^3/s^2, IERS Conventions (2010)
r0 = [6878e3; 0; 0];                  % 500 km altitude, m
v0 = [0; sqrt(mu / 6878e3); 0];       % circular speed, m/s

%% Propagate one orbital period
% The dynamics is one of the three analytic test problems the toolbox
% ships. A real force model lives in a separate toolbox and plugs in
% through the same interface.
period = 2 * pi * sqrt(6878e3 ^ 3 / mu);
opts = gjToolbox.Options(Order = 8, Step = 30);
tspan = [0, round(period / 30) * 30];   % a WHOLE number of steps

sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), tspan, r0, v0, ...
    opts);

%% Read the health report before reading the numbers
% One call that says whether to trust the run: force evaluations by phase,
% the local error estimate, the corrector contraction, and any warnings.
sol.report();

%% Check the answer against the closed-form solution
truth = gjToolbox.referenceKepler(r0, v0, sol.T(end), mu);
fprintf('position error after one orbit: %.3g m\n', ...
    norm(sol.R(end, :).' - truth));

%% The output is a trajectory AND its two derivatives
% Position, velocity and acceleration at every node, always.
fprintf('nodes: %d, columns: position %d, velocity %d, acceleration %d\n', ...
    numel(sol.T), size(sol.R, 2), size(sol.V, 2), size(sol.A, 2));

%% One idea to carry forward: a force model has three phases
% Nothing above needed it, and that is the point. But a model is CONSTRUCTED
% once, PREPARED once per run, and EVALUATED many times per step - where the
% odeXX family has only the third. The split is what lets an expensive model
% be built once and reused across arcs and workers, and it is the one
% concept that is genuinely new on arrival from ode45.
%
% Example 10 is the full treatment, including the three mistakes that ODE
% habits make natural. Example 9 covers writing a source of your own.
fprintf(['\nforce model phases: construct (shareable) -> prepare (per run) ' ...
    '-> evaluate (per step)\n']);
fprintf('   the full treatment: gjExample10DynamicsLifecycle\n');
