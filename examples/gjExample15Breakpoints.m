%% Breakpoints: declare them, or lose the order without being told twice
% A multistep method builds each step from a stencil of previous
% accelerations. If the acceleration is DISCONTINUOUS somewhere inside that
% stencil, the difference table is fitting a polynomial through a corner,
% and the whole order is gone.
%
% THE WRONG RESULT IS SHOWN FIRST AND MEASURED, because teaching the
% limitation is worth more than hiding it. The toolbox does warn - it
% refuses to degrade silently - but the warning is the only thing standing
% between a thruster firing and an answer 24 m wrong.
%
% Gauss-Jackson Toolbox example 15 of 16.
%
%   Generated 2026-09-18 13:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];
tSwitch = 1800;                   % node-aligned, as breakpoints must be
tEnd = 3600;
thrust = [0; 0; 1e-3];            % m/s^2, switched on at tSwitch

% The model: two-body, plus a thruster that turns on halfway through. The
% acceleration JUMPS at tSwitch - it is not merely steep there.
accel = @(t, r, v) -mu .* r ./ norm(r) .^ 3 + (t >= tSwitch) .* thrust;

% Two warnings are deliberately provoked below, and a shipped example must
% leave the gate's warning inventory empty (see example 11), so both are
% silenced here and restored on the way out. The clear comes first: see the
% note in example 10 about onCleanup destroying a previous run's guard.
clear restore
warning('off', 'gjToolbox:dynamics:fdGradient');
warning('off', 'gjToolbox:propagate:discontinuity');
restore = onCleanup(@() cellfun(@(id) warning('on', id), ...
    {'gjToolbox:dynamics:fdGradient', 'gjToolbox:propagate:discontinuity'}));

%% 1. The reference: the same physics, integrated as two smooth pieces
% Neither piece contains the jump, so each is integrated at full order and
% the join is exact. This is the answer both runs below are measured
% against - not a finer version of the same mistake.
reference = @(h) gjExample15TwoPieces(mu, r0, v0, thrust, tSwitch, tEnd, h);

%% 2. The wrong result, and the way it fails
% Undeclared, the error does not merely grow - it falls by a factor of TWO
% when the step is halved. That is first-order convergence from a
% tenth-order method: the order is not degraded, it is gone.
fprintf('1. DECLARED vs UNDECLARED, AGAINST THE TWO-PIECE REFERENCE\n');
fprintf('   %-6s %14s %14s %10s\n', 'h(s)', 'declared(m)', ...
    'undeclared(m)', 'flagged');
undeclaredErr = zeros(1, 3);
declaredErr = zeros(1, 3);
steps = [60 30 15];
for k = 1:numel(steps)
    h = steps(k);
    o = gjToolbox.Options(Order = 8, Step = h);
    ref = reference(h);

    src = gjToolbox.FunctionHandleSource(accel, StateSize = 3, ...
        Breakpoints = tSwitch, BreakpointKinds = "restart");
    declared = gjToolbox.propagate(src, [0 tEnd], r0, v0, o);
    undeclared = gjToolbox.propagate(accel, [0 tEnd], r0, v0, o);

    declaredErr(k) = norm(declared.R(end, :).' - ref);
    undeclaredErr(k) = norm(undeclared.R(end, :).' - ref);
    fprintf('   %-6g %14.3e %14.3e %10d\n', h, declaredErr(k), ...
        undeclaredErr(k), undeclared.Diagnostics.DiscontinuitiesFlagged);
end
fprintf('\n   undeclared error ratios per halving: %.2f, %.2f\n', ...
    undeclaredErr(1) / undeclaredErr(2), ...
    undeclaredErr(2) / undeclaredErr(3));
fprintf('   that is 2, i.e. O(h). Order 8 doubly summed is O(h^10),\n');
fprintf('   which would be a ratio of 1024. THE ORDER IS NOT REDUCED,\n');
fprintf('   IT IS ABSENT - one bad stencil costs all of it.\n');

%% 3. The monitor says so, at the right time and in the right words
% The toolbox does not let this pass in silence: the smoothness monitor
% flags the step and names the epoch. That warning is a real R4 refusal to
% degrade quietly, and it is the only signal a user gets.
o = gjToolbox.Options(Order = 8, Step = 60);
undeclared = gjToolbox.propagate(accel, [0 tEnd], r0, v0, o);
fprintf('\n2. WHAT THE MONITOR SAW\n');
fprintf('   flags raised : %d\n', ...
    undeclared.Diagnostics.DiscontinuitiesFlagged);
fprintf('   flagged at   : %s s (the switch is at %g s)\n', ...
    mat2str(undeclared.Diagnostics.DiscontinuityTimes), tSwitch);
fprintf('   identifier   : gjToolbox:propagate:discontinuity\n');
fprintf('   the monitor locates it WITHOUT being told it exists, which\n');
fprintf('   is what makes the warning trustworthy.\n');

%% 4. What declaring it costs
% A "restart" breakpoint re-runs the startup on the far side, so it costs
% one startup's force evaluations. That is the honest price, and it buys
% back eight orders of magnitude.
src = gjToolbox.FunctionHandleSource(accel, StateSize = 3, ...
    Breakpoints = tSwitch, BreakpointKinds = "restart");
declared = gjToolbox.propagate(src, [0 tEnd], r0, v0, o);
fprintf('\n3. THE PRICE OF DECLARING IT\n');
fprintf('   undeclared : %d force evaluations, %.3e m error\n', ...
    undeclared.Diagnostics.ForceEvals.total, undeclaredErr(1));
fprintf('   declared   : %d force evaluations, %.3e m error\n', ...
    declared.Diagnostics.ForceEvals.total, declaredErr(1));
fprintf('   %+d evaluations (%.0f%%) for %.0e times less error.\n', ...
    declared.Diagnostics.ForceEvals.total - ...
    undeclared.Diagnostics.ForceEvals.total, ...
    100 * (declared.Diagnostics.ForceEvals.total / ...
    undeclared.Diagnostics.ForceEvals.total - 1), ...
    undeclaredErr(1) / declaredErr(1));

%% 5. "restart" and "interpolate" are not interchangeable
% Only the SOURCE knows which it is, so the integrator refuses to guess.
%   restart      the acceleration itself jumps - a thruster, a data gap, a
%                model switch. The startup re-runs; it costs evaluations.
%   interpolate  the acceleration is CONTINUOUS and only the tabulation
%                changes - a new 3-hour epoch, a new coefficient set that
%                agrees across the join. The stencil is rebuilt from the
%                integrator's own interpolant, and costs nothing.
% Declaring "interpolate" for a genuine jump reintroduces exactly the error
% measured in section 1, which is why the default for an undeclared kind is
% the conservative one.
fprintf('\n4. THE TWO KINDS\n');
fprintf('   restart      the acceleration jumps; startup re-runs\n');
fprintf('   interpolate  only the tabulation changes; costs nothing\n');
fprintf('   omitting the kind means "restart" for every breakpoint, so\n');
fprintf('   omission is distinguishable from choice and the safe\n');
fprintf('   reading is the one a source gets for free.\n');

%% Verification
fprintf('\nVERIFICATION\n');
fprintf('   declaring the breakpoint keeps the order : %s\n', ...
    string(declaredErr(1) < 1e-5));
fprintf('   not declaring it costs the whole order   : %s\n', ...
    string(undeclaredErr(1) > 1));
fprintf('   the undeclared error is O(h), ratio ~2   : %s\n', ...
    string(abs(undeclaredErr(1) / undeclaredErr(2) - 2) < 0.3));
fprintf('   the monitor flagged it at the switch     : %s\n', ...
    string(undeclared.Diagnostics.DiscontinuitiesFlagged == 1 && ...
    undeclared.Diagnostics.DiscontinuityTimes(1) == tSwitch));
fprintf('   declaring it costs a second startup      : %s\n', ...
    string(declared.Diagnostics.ForceEvals.total > ...
    undeclared.Diagnostics.ForceEvals.total));

% ----------------------------------------------------------------------
function rEnd = gjExample15TwoPieces(mu, r0, v0, thrust, tSwitch, tEnd, h)
%GJEXAMPLE15TWOPIECES The reference: two arcs, neither containing the jump.
%   THIS IS NOT A FINER VERSION OF THE SAME RUN. Each piece has a smooth
%   acceleration over its whole span and its own stencil, so each is
%   integrated at full order; the discontinuity falls exactly on the join
%   and is never inside a stencil. That is what makes it an oracle here
%   rather than a second opinion.
o = gjToolbox.Options(Order = 8, Step = h);
before = gjToolbox.propagate(@(t, r, v) -mu .* r ./ norm(r) .^ 3, ...
    [0 tSwitch], r0, v0, o);
after = gjToolbox.propagate( ...
    @(t, r, v) -mu .* r ./ norm(r) .^ 3 + thrust, ...
    [tSwitch tEnd], before.R(end, :).', before.V(end, :).', o);
rEnd = after.R(end, :).';
end
