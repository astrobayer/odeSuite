%% The state transition matrix, and a covariance carried by it
% Phi is not a separate integration. The variational equations are second
% order in the same form as the trajectory, so they ride along as extra
% columns of the state on the same grid, with one gradient evaluation per
% step shared by all of them.
%
% THIS IS THE PAGE THAT CLAIMS THE TOOLBOX IS POD-CAPABLE ON ITS OWN. The
% arc is gjToolbox.referenceJ2 - no gravity field, no ephemeris, no
% external toolbox of any kind (rule R9) - and it goes all the way to a
% covariance mapped forward and an error ellipse in the orbital frame.
%
% Gauss-Jackson Toolbox example 4 of 16.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).
%   Covariance mapping and the RTN ellipse added 2026-09-18 by Claude
%   (Anthropic), completing L10.2's flagship requirement (decision D-231).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3 * 1.1); 0];
span = [0 5400];

opts = gjToolbox.Options(Order = 8, Step = 60, Variational = "stm");
sol = gjToolbox.propagate(gjToolbox.referenceJ2(), span, r0, v0, opts);
plain = gjToolbox.propagate(gjToolbox.referenceJ2(), span, r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 60));

fprintf('columns carried: %d (1 trajectory + 2n transition)\n', ...
    sol.ColumnMap.Columns);
fprintf('force evaluations: %d with Phi, %d without - MEASURED, not\n', ...
    sol.Diagnostics.ForceEvals.total, ...
    plain.Diagnostics.ForceEvals.total);
fprintf('assumed: the analytic gradient rides inside the same call.\n');

%% Phi(t, t) is the identity, and Phi composes
Phi20 = sol.stm(0, span(2));
Phi10 = sol.stm(0, span(2) / 2);
Phi21 = sol.stm(span(2) / 2, span(2));
fprintf('Phi(t,t) - I:            %.3e\n', ...
    norm(sol.stm(1200, 1200) - eye(6)));
fprintf('Phi21*Phi10 - Phi20:     %.3e relative\n', ...
    norm(Phi21 * Phi10 - Phi20) / norm(Phi20));

%% Symplecticity is the strongest single check, and its floor is cond(Phi)
% Phi'*J*Phi = J holds for the true flow of any Hamiltonian system and is
% preserved by no accident of implementation.
%
% WHAT THE RESIDUAL CAN BE, AND WHY IT IS NOT 1e-12. Forming Phi'*J*Phi
% multiplies by Phi twice, so the answer carries eps*cond(Phi). Over this
% arc cond(Phi) is about 5e8, which puts the floor near 1e-7 - and the
% measurement below sits on it. An earlier version of this page claimed a
% 1e-12 tolerance "with analytic gradients"; that was never achievable at
% this conditioning and the gradient is not what limits it (decision
% D-231). Asserting against eps*cond(Phi) states which error dominates,
% which a constant cannot (rule R6).
J = [zeros(3), eye(3); -eye(3), zeros(3)];
symplectic = norm(Phi20.' * J * Phi20 - J, 'fro') / norm(J, 'fro');
condPhi = cond(Phi20);
fprintf('symplecticity residual:  %.3e relative\n', symplectic);
fprintf('cond(Phi) = %.3e, so the floor is eps*cond = %.3e\n', ...
    condPhi, eps * condPhi);

%% And it agrees with finite differences of the propagated trajectory
step = 1e-2;
dr = [step; 0; 0];
plus = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
    r0 + dr, v0, gjToolbox.Options(Order = 8, Step = 60, ...
    OutputSelection = "final"));
minus = gjToolbox.propagate(gjToolbox.referenceJ2(), span, ...
    r0 - dr, v0, gjToolbox.Options(Order = 8, Step = 60, ...
    OutputSelection = "final"));
column = (plus.R(end, :).' - minus.R(end, :).') / (2 * step);
fdAgreement = norm(column - Phi20(1:3, 1)) / norm(column);
fprintf('d r(T)/d x0, analytic vs differenced: %.3e relative\n', ...
    fdAgreement);

%% What Phi is FOR: carrying a covariance forward
% P(t) = Phi(t,t0) * P0 * Phi(t,t0)'. This is the whole of linear
% uncertainty propagation, and it is why an orbit determination needs a
% transition matrix at all rather than just a trajectory.
%
% A plausible post-fit covariance: 1 m in each position component, 1 mm/s
% in each velocity component, uncorrelated at the epoch.
sigmaR0 = 1.0;                                   % m
sigmaV0 = 1.0e-3;                                % m/s
P0 = diag([sigmaR0 ^ 2 * ones(1, 3), sigmaV0 ^ 2 * ones(1, 3)]);
P = Phi20 * P0 * Phi20.';
P = (P + P.') / 2;                               % symmetrise the roundoff

fprintf('\nCOVARIANCE MAPPED FORWARD OVER %g s\n', span(2));
fprintf('   epoch    position sigma %.3f m, velocity sigma %.4f mm/s\n', ...
    sigmaR0, sigmaV0 * 1e3);
fprintf('   %g s     position sigma %.3f m, velocity sigma %.4f mm/s\n', ...
    span(2), sqrt(trace(P(1:3, 1:3)) / 3), ...
    sqrt(trace(P(4:6, 4:6)) / 3) * 1e3);
fprintf('   P stays symmetric positive definite : %s\n', ...
    string(all(eig(P) > 0)));

%% The error ellipse, in the frame where it means something
% An ellipse in xyz says nothing an operator can act on. Rotated into RTN -
% radial, along-track, cross-track - the answer is the one every orbit
% analyst expects: the uncertainty is overwhelmingly ALONG TRACK, because a
% small error in energy is a small error in period, and a period error
% integrates into a growing timing error.
rT = sol.R(end, :).';
vT = sol.V(end, :).';
radial = rT / norm(rT);
crossTrack = cross(rT, vT) / norm(cross(rT, vT));
alongTrack = cross(crossTrack, radial);
Q = [radial, alongTrack, crossTrack].';          % xyz -> RTN

Prtn = Q * P(1:3, 1:3) * Q.';
sigmaRtn = sqrt(diag(Prtn));
[axes3, lambda] = eig((Prtn + Prtn.') / 2);
semiAxes = sqrt(max(diag(lambda), 0));
[semiAxes, order] = sort(semiAxes, 'descend');
axes3 = axes3(:, order);

fprintf('\nTHE 1-SIGMA POSITION ELLIPSE IN RTN\n');
fprintf('   radial      %8.3f m\n', sigmaRtn(1));
fprintf('   along-track %8.3f m\n', sigmaRtn(2));
fprintf('   cross-track %8.3f m\n', sigmaRtn(3));
fprintf('   ellipse semi-axes %.3f / %.3f / %.3f m\n', semiAxes);
fprintf('   the major axis points [%.3f %.3f %.3f] in RTN, i.e. %.1f%%\n', ...
    axes3(:, 1), 100 * abs(axes3(2, 1)));
fprintf('   along-track. Cross-track is %.3f m and stays small because\n', ...
    sigmaRtn(3));
fprintf('   J2 does not couple the in-plane error out of the plane.\n');

%% Verification
% Computed from the run above, so the page cannot drift from behaviour.
fprintf('\nVERIFICATION\n');
fprintf('   the STM cost no extra force evaluations : %s\n', ...
    string(sol.Diagnostics.ForceEvals.total == ...
    plain.Diagnostics.ForceEvals.total));
fprintf('   Phi composes across the midpoint        : %s\n', ...
    string(norm(Phi21 * Phi10 - Phi20) / norm(Phi20) < 1e-12));
fprintf('   Phi is symplectic to its cond(Phi) floor: %s\n', ...
    string(symplectic < 100 * eps * condPhi));
fprintf('   Phi agrees with finite differences      : %s\n', ...
    string(fdAgreement < 1e-7));
fprintf('   the mapped covariance stays positive    : %s\n', ...
    string(all(eig(P) > 0)));
fprintf('   the ellipse is dominated by along-track : %s\n', ...
    string(abs(axes3(2, 1)) > 0.9));
