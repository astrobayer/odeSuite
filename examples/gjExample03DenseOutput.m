%% Dense output: r and v from ONE polynomial, so they are consistent
% The interpolated velocity is exactly the derivative of the interpolated
% position. That matters for any observable built from both - range-rate,
% KBR - and it is why this toolbox does not fit the two histories
% separately.
%
% Gauss-Jackson Toolbox example 3 of 10.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];

opts = gjToolbox.Options(Order = 8, Step = 60);
sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 3600], ...
    r0, v0, opts);

%% Ask for the solution anywhere, not just at the nodes
tq = linspace(0, 3600, 361);          % every ten seconds
[r, v] = sol.eval(tq);

truth = gjToolbox.referenceKepler(r0, v0, tq, mu);
err = vecnorm(r.' - truth);
fprintf('dense-output error: max %.3e m, mean %.3e m\n', max(err), ...
    mean(err));

%% Consistency: v really is dr/dt
% Differenced numerically, the agreement is limited by the differencing and
% not by the interpolant, which is exact by construction.
dt = 1e-3;
[rp, ~] = sol.eval(1800 + dt);
[rm, ~] = sol.eval(1800 - dt);
[~, vm] = sol.eval(1800);
fprintf('consistency residual: %.3e relative\n', ...
    norm((rp - rm).' / (2 * dt) - vm.') / norm(vm));

%% At a node, the interpolant IS the node
% No snapping, no tolerance scaled by absolute time. That tolerance, scaled
% by abs(t0), is what cost the previous version of this code up to 375 m.
[rn, ~] = sol.eval(sol.T(20));
fprintf('node reproduction: %.3g m\n', norm(rn.' - sol.R(20, :).'));
