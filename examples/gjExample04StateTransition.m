%% The state transition matrix, integrated by the same kernel
% Phi is not a separate integration. The variational equations are second
% order in the same form as the trajectory, so they ride along as extra
% columns of the state on the same grid, with one gradient evaluation per
% step shared by all of them.
%
% Gauss-Jackson Toolbox example 4 of 14.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];

opts = gjToolbox.Options(Order = 8, Step = 60, Variational = "stm");
sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 2400], ...
    r0, v0, opts);

fprintf('columns carried: %d (1 trajectory + 2n transition)\n', ...
    sol.Columns.Columns);
fprintf('force evaluations: %d - the extra columns cost NONE\n', ...
    sol.Diagnostics.ForceEvals.total);

%% Phi(t, t) is the identity, and Phi composes
Phi20 = sol.stm(0, 2400);
Phi10 = sol.stm(0, 1200);
Phi21 = sol.stm(1200, 2400);
fprintf('Phi(t,t) - I:            %.3e\n', norm(sol.stm(1200, 1200) - eye(6)));
fprintf('Phi21*Phi10 - Phi20:     %.3e relative\n', ...
    norm(Phi21 * Phi10 - Phi20) / norm(Phi20));

%% Symplecticity is the strongest single check
% Phi'*J*Phi = J holds for the true flow of any Hamiltonian system and is
% preserved by no accident of implementation. With ANALYTIC gradients the
% tolerance is 1e-12 and not 1e-6.
J = [zeros(3), eye(3); -eye(3), zeros(3)];
fprintf('symplecticity residual:  %.3e relative\n', ...
    norm(Phi20.' * J * Phi20 - J, 'fro') / norm(J, 'fro'));

%% And it agrees with finite differences of the propagated trajectory
step = 1e-2;
dr = [step; 0; 0];
plus = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 2400], ...
    r0 + dr, v0, gjToolbox.Options(Order = 8, Step = 60, ...
    OutputSelection = "final"));
minus = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 2400], ...
    r0 - dr, v0, gjToolbox.Options(Order = 8, Step = 60, ...
    OutputSelection = "final"));
column = (plus.R(end, :).' - minus.R(end, :).') / (2 * step);
fprintf('d r(T)/d x0, analytic vs differenced: %.3e relative\n', ...
    norm(column - Phi20(1:3, 1)) / norm(column));
