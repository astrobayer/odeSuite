%% Writing your own force model
% This toolbox contains NO force modelling. A real model lives in a
% separate toolbox and plugs in through gjToolbox.DynamicsSource, which is
% a frozen interface. This is the whole of what it takes.
%
% The three-phase lifecycle is the part most easily got wrong: CONSTRUCT is
% shareable across runs, PREPARE happens once per run and is where anything
% that depends on the arc is built, and EVALUATE is physics only and must
% allocate nothing.
%
% Gauss-Jackson Toolbox example 9 of 16.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

%% The shortest possible model: a plain handle
% For a model with no state and no parameters, no class is needed at all.
mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];

warning('off', 'gjToolbox:dynamics:fdGradient');
restore = onCleanup(@() warning('on', 'gjToolbox:dynamics:fdGradient'));

sol = gjToolbox.propagate(@(t, r, v) -mu .* r ./ norm(r) .^ 3, ...
    [0 600], r0, v0, gjToolbox.Options(Order = 8, Step = 60));
fprintf('bare handle: %d force evaluations, %.3g m local error\n', ...
    sol.Diagnostics.ForceEvals.total, sol.Diagnostics.LteMax);

%% With an analytic gradient, which is the primary path
% Analytic gradients make the state transition matrix accurate to 1e-12
% instead of the 1e-8 a finite-differenced one allows. The adapter CHECKS
% the gradient you supply against central differences at prepare time, and
% names a sign error or a transpose by name.
gradient = @(t, r, v) deal( ...
    mu * (3 * (r * r.') / norm(r) ^ 5 - eye(3) / norm(r) ^ 3), zeros(3));
src = gjToolbox.FunctionHandleSource( ...
    @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
    StateSize = 3, Vectorized = "on", Gradient = gradient);

withStm = gjToolbox.propagate(src, [0 600], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 60, Variational = "stm"));
fprintf('with gradient: %d columns carried, %d force evaluations\n', ...
    withStm.ColumnMap.Columns, withStm.Diagnostics.ForceEvals.total);

%% A full source: see the conformance harness
% For a model with data, parameters or breakpoints, subclass
% gjToolbox.DynamicsSource. tests/mockDynamicsSource.m is a complete
% worked example, and tGjDynamics.conformance(yourSource) is the check to
% run against your own subclass: empty means the integrator will accept it.
%
% The five rules of the interface, in one line each:
%   1 parameter VALUES never cross it;
%   2 the integrator never interprets parameter identity;
%   3 hasGradient() must be honest - zeros are not a gradient;
%   4 breakpoints are the source's responsibility;
%   5 sources must be parfor-safe: value semantics throughout.
help gjToolbox.DynamicsSource
