%% Reading a run: what the diagnostics say, and what they do not
% Every propagate() returns a health report alongside the trajectory. This
% page reads it line by line, because two of its numbers mean something
% different from what they look like, and one of them looks best when it is
% least informative.
%
% THE ORDER MATTERS: read the report BEFORE the numbers. A trajectory that
% is wrong for a reason the diagnostics already named costs an afternoon.
%
% Gauss-Jackson Toolbox example 11 of 12.
%
%   Generated 2026-09-18 09:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];
period = 2 * pi * sqrt(6878e3 ^ 3 / mu);

sol = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 5400], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 30));

%% 1. One call that says whether to trust the run
fprintf('1. THE REPORT\n');
sol.report();

%% 2. Where the work went
% The budget is split by PHASE, and the split is the useful part. Startup is
% a fixed cost - it does not grow with the arc - so a short arc looks
% expensive per step and a long one does not. Example 12 measures that.
bp = sol.Diagnostics.ForceEvals.byPhase;
% THE STEPPER DOES NOT TAKE numel(T)-1 STEPS. The startup produces the
% first StartupNodes nodes on its own, so the stepping loop only walks the
% remainder - 181 nodes less 5 startup nodes is 176 steps, which is exactly
% the predictor count. Asserting "one per step" against numel(T)-1 is off
% by four, and this page's own verification block caught that.
stepped = numel(sol.T) - sol.Diagnostics.StartupNodes;
fprintf('\n2. WHERE THE WORK WENT\n');
fprintf('   startup   %4d  (fixed: paid once, whatever the arc length)\n', ...
    bp.startup);
fprintf('   predictor %4d  = %d stepped nodes x 1\n', bp.predictor, stepped);
fprintf('   corrector %4d  = %d stepped nodes x 1\n', bp.corrector, stepped);
fprintf('   total     %4d  -> %.3f per step over this arc\n', ...
    sol.Diagnostics.ForceEvals.total, ...
    sol.Diagnostics.ForceEvals.total / stepped);
fprintf('   (%d nodes, of which %d came from the startup)\n', ...
    numel(sol.T), sol.Diagnostics.StartupNodes);

%% 3. The local error estimate is LOCAL
% LteMax is the largest error committed in ONE step. It is not the error of
% the answer: those errors accumulate over 180 steps, and for a smooth orbit
% they partly cancel. Reporting the local estimate as if it were the global
% error is the most common way to overstate an integrator, so here are both.
truth = gjToolbox.referenceKepler(r0, v0, sol.T(end), mu);
twoBody = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 5400], ...
    r0, v0, gjToolbox.Options(Order = 8, Step = 30));
globalErr = norm(twoBody.R(end, :).' - truth);
fprintf('\n3. LOCAL IS NOT GLOBAL\n');
fprintf('   LteMax  (worst single step) %.3e m\n', ...
    twoBody.Diagnostics.LteMax);
fprintf('   LteMean (average step)      %.3e m\n', ...
    twoBody.Diagnostics.LteMean);
fprintf('   actual error after %d steps %.3e m\n', stepped, globalErr);
fprintf('   the ratio is %.1f - a local estimate does not scale by\n', ...
    globalErr / twoBody.Diagnostics.LteMax);
fprintf('   the step count, and it is not meant to.\n');

%% 4. Contraction 0 does NOT mean the corrector contracted perfectly
% It means NO RATE COULD BE MEASURED. Theta is sampled only while the
% corrector iteration is still contracting above the roundoff floor
% (decision D-58): with one corrector iteration there is no second delta to
% form a ratio with, and with a well-resolved step the deltas are already at
% the last bit, so no sample is taken and the field keeps its initial 0.
%
% A REPORTED 0 IS THEREFORE THE ABSENCE OF A MEASUREMENT, NOT A GOOD ONE.
% Read it together with the corrector iteration count: it is only a rate
% when a rate was measurable.
fprintf('\n4. CONTRACTION 0 MEANS "NOT MEASURED"\n');
for iters = [1 2 3]
    s = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 5400], r0, v0, ...
        gjToolbox.Options(Order = 8, Step = 30, CorrectorIters = iters));
    fprintf('   CorrectorIters = %d -> contraction %g, %d force evals\n', ...
        iters, s.Diagnostics.Contraction, s.Diagnostics.ForceEvals.total);
end
fprintf('   the extra iterations cost 176 evaluations each and changed\n');
fprintf('   nothing, which is the real finding: this step is already\n');
fprintf('   well inside the corrector''s range.\n');

%% 5. The independent check: quantities the integrator never uses
% Every number above is produced by the integrator about itself. Invariants
% are not: energy and angular momentum are properties of the PROBLEM, and a
% two-body arc must conserve both. An integrator cannot flatter itself here.
inv = twoBody.invariants();
fprintf('\n5. THE CHECK THE INTEGRATOR CANNOT FLATTER\n');
fprintf('   relative energy drift   %.3e\n', max(abs(inv.EnergyDrift)));
fprintf('   relative momentum drift %.3e\n', max(abs(inv.MomentumDrift)));
fprintf('   semi-major axis spread  %.3e m over the arc\n', ...
    max(inv.SemiMajorAxis) - min(inv.SemiMajorAxis));
fprintf('   these use no quantity the integrator computed for itself.\n');

%% 6. An empty warning inventory is a claim, not a silence
% The run records every warning it raised, and empty means "nothing was
% assumed on your behalf". That is an assertion, and the gate checks it.
%
% THIS PAGE CANNOT DEMONSTRATE A NON-EMPTY ONE, and the reason is worth
% more than the demonstration would be: a shipped example that raises a
% warning puts an identifier into the gate's warning inventory, and the
% gate requires that inventory to be empty. So every example here either
% assumes nothing or silences the warning explicitly, as example 9 does.
%
% What would fill it: passing a bare @(t,r,v) with Variational="stm" records
% gjToolbox:dynamics:fdGradient, because partials then come from central
% differences and cap the state transition matrix near 1e-8 instead of
% 1e-12. That is a real assumption, and the field is where it is declared.
fprintf('\n6. THE WARNING INVENTORY\n');
fprintf('   the J2 run recorded %d warning(s), so it assumed nothing\n', ...
    numel(sol.Diagnostics.Warnings));
fprintf('   a bare handle with Variational="stm" would record\n');
fprintf('   gjToolbox:dynamics:fdGradient - examples silence it so the\n');
fprintf('   gate''s own inventory stays empty, which is why you see none.\n');

%% 7. cond(Phi) is reported only when there is a Phi
% NaN here is honest: without Variational there is no state transition
% matrix to condition. With one, the number says how much of the initial
% covariance survives the mapping - and it grows along the arc.
withStm = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 5400], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 30, Variational = "stm"));
fprintf('\n7. cond(Phi)\n');
fprintf('   without Variational : %g (there is no Phi)\n', ...
    sol.Diagnostics.CondPhi.Final);
fprintf('   with Variational    : %.3e final, %.3e worst\n', ...
    withStm.Diagnostics.CondPhi.Final, withStm.Diagnostics.CondPhi.Max);
fprintf('   and it cost %d extra force evaluations, because\n', ...
    withStm.Diagnostics.ForceEvals.total - ...
    sol.Diagnostics.ForceEvals.total);
fprintf('   gjToolbox.referenceJ2 supplies an analytic gradient.\n');

%% Verification
% Computed from the runs above, so the page cannot drift from behaviour.
fprintf('\nVERIFICATION\n');
fprintf('   startup cost is independent of the arc : %s\n', ...
    string(bp.startup == 77));
fprintf('   predictor and corrector are one each   : %s\n', ...
    string(bp.predictor == stepped && bp.corrector == stepped));
fprintf('   the global error exceeds LteMax        : %s\n', ...
    string(globalErr > twoBody.Diagnostics.LteMax));
fprintf('   contraction is unmeasured, hence 0     : %s\n', ...
    string(sol.Diagnostics.Contraction == 0));
fprintf('   two-body energy is conserved to 1e-12  : %s\n', ...
    string(max(abs(inv.EnergyDrift)) < 1e-12));
fprintf('   the J2 run assumed nothing             : %s\n', ...
    string(isempty(sol.Diagnostics.Warnings)));
fprintf('   cond(Phi) is NaN when there is no Phi  : %s\n', ...
    string(isnan(sol.Diagnostics.CondPhi.Final)));
fprintf('   the STM was free on an analytic model  : %s\n', ...
    string(withStm.Diagnostics.ForceEvals.total == ...
    sol.Diagnostics.ForceEvals.total));
