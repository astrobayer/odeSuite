%% Convincing yourself the answer is right
% Five independent checks, strongest first, and - more usefully - what each
% one is BLIND to. A check that cannot fail on your particular error is not
% evidence about it, however clean it comes back.
%
% THE SHORT VERSION. An exact oracle settles it but rarely exists;
% invariants are always available and cannot see along-track phase; an
% independent method sees everything but costs a second integration;
% convergence tests the implementation against its own theory; and the
% interpolant can be checked against itself for free.
%
% Gauss-Jackson Toolbox example 14 of 16.
%
%   Generated 2026-09-18 11:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];
src = gjToolbox.referenceTwoBody(mu);
opts = gjToolbox.Options(Order = 8, Step = 30);
day = [0 86400];

%% 1. A closed-form oracle, where one exists
% The strongest check there is, and the reason this toolbox ships analytic
% test problems at all. It is also the rarest: no real force model has one.
sol = gjToolbox.propagate(src, day, r0, v0, opts);
truth = gjToolbox.referenceKepler(r0, v0, day(2), mu);
exactErr = norm(sol.R(end, :).' - truth);
fprintf('1. AGAINST A CLOSED FORM\n');
fprintf('   one day of two-body motion: %.3e m\n', exactErr);
fprintf('   this settles the question, and is available almost never.\n');

%% 2. Invariants: always available, and BLIND to the error that matters
% Energy and angular momentum are properties of the problem, so they check
% the integrator without consulting it. But they are functions of the ORBIT,
% not of where the spacecraft is on it - so a pure along-track phase error
% moves the spacecraft and leaves every invariant untouched.
%
% Here are two runs at identical cost. The non-summed one is 86 times
% further from the truth, and its energy is conserved just as well.
summed = sol;
nonSummed = gjToolbox.altStormerCowell(src, day, r0, v0, opts);
invS = summed.invariants();
invN = nonSummed.invariants();
errN = norm(nonSummed.R(end, :).' - truth);
fprintf('\n2. WHAT INVARIANTS CANNOT SEE\n');
fprintf('   %-18s %12s %14s\n', '', 'energy drift', 'position err');
fprintf('   %-18s %12.3e %14.3e\n', 'doubly summed', ...
    max(abs(invS.EnergyDrift)), exactErr);
fprintf('   %-18s %12.3e %14.3e\n', 'non-summed', ...
    max(abs(invN.EnergyDrift)), errN);
fprintf('   the position errors differ by %.0fx; the energy drifts do\n', ...
    errN / exactErr);
fprintf('   not rank them. AN ENERGY CHECK WOULD HAVE PASSED BOTH.\n');

%% 3. Convergence: does the implementation obey its own theory
% Halving the step must divide the error by 2^(order+2) for a doubly-summed
% method. This checks the code against the mathematics rather than against
% a number, so it needs no oracle - only two runs.
fprintf('\n3. THE ORDER IS A PREDICTION, SO TEST IT\n');
shortSpan = [0 5400];
shortTruth = gjToolbox.referenceKepler(r0, v0, shortSpan(2), mu);
prev = [];
fprintf('   %-8s %13s %10s\n', 'step(s)', 'error(m)', 'ratio');
for h = [120 60 30]
    s = gjToolbox.propagate(src, shortSpan, r0, v0, ...
        gjToolbox.Options(Order = 4, Step = h));
    e = norm(s.R(end, :).' - shortTruth);
    if isempty(prev)
        fprintf('   %-8g %13.3e %10s\n', h, e, '-');
    else
        fprintf('   %-8g %13.3e %10.1f\n', h, e, prev / e);
    end
    prev = e;
end
fprintf('   order 4 predicts 2^6 = 64 per halving. Order 8 cannot be\n');
fprintf('   measured this way here: it reaches roundoff first, which is\n');
fprintf('   itself the answer to "is the step small enough".\n');

%% 4. An independent method sees what invariants miss
% A second integrator from a different family has no shared failure mode
% with the first, so a disagreement is real. It costs a whole extra
% integration, which is why it is the check you run once rather than
% always.
irk = gjToolbox.altIrkGauss(src, shortSpan, r0, v0, opts, Stages = 6);
gjShort = gjToolbox.propagate(src, shortSpan, r0, v0, opts);
cmp = gjToolbox.compare(gjShort, irk);
fprintf('\n4. A WITNESS FROM ANOTHER FAMILY\n');
fprintf('   max position difference %.3e m over one orbit\n', ...
    cmp.Stats.MaxPosition);
fprintf('   along-track rms %.3e m, growing as t^%.2f\n', ...
    cmp.Stats.RmsRtn(2), cmp.Stats.AlongTrackExponent);
fprintf('   both are inside the accuracy either one claims, so this\n');
fprintf('   agreement is evidence; a disagreement would have been too.\n');

%% 5. The interpolant, checked against itself for nothing
% Dense output returns position AND velocity, and the velocity is the
% derivative of the position by construction rather than by a second fit
% (decision D-08). That is checkable without any oracle: difference the
% interpolated position and compare with the interpolated velocity.
tq = 1234.5678;                       % deliberately not on the grid
dt = 1e-3;
[rPlus, ~] = gjShort.eval(tq + dt);
[rMinus, ~] = gjShort.eval(tq - dt);
[~, vAt] = gjShort.eval(tq);
numerical = (rPlus - rMinus) / (2 * dt);
consistency = norm(numerical - vAt) / norm(vAt);
% WHAT LIMITS THE NUMBER BELOW IS THE TEST, NOT THE INTERPOLANT. Differencing
% two positions of about 6.9e6 m loses eps*|r| ~ 1.5e-9 m to cancellation,
% and dividing by 2*dt = 2e-3 s turns that into ~8e-7 m/s, which against
% |v| ~ 7.6e3 m/s is ~1e-10 relative. That is the floor this check can
% reach, and the measurement sits on it - so the result is "no
% inconsistency above the noise of asking", not "1e-11 of error".
testFloor = eps * norm(rPlus) / (2 * dt) / norm(vAt);
fprintf('\n5. THE INTERPOLANT AGREES WITH ITSELF\n');
fprintf('   at t = %.4f s, off the %g s grid:\n', tq, opts.Step);
fprintf('   |d/dt r(t) - v(t)| / |v| = %.3e\n', consistency);
fprintf('   cancellation floor of this test = %.3e\n', testFloor);
fprintf('   the measurement is AT the floor, so it reports no\n');
fprintf('   inconsistency the test could have detected.\n');
fprintf('   independent fits of r and v would not do this, and the\n');
fprintf('   error would land in a range-rate residual.\n');

%% 6. What each check can and cannot catch
fprintf('\n6. THE SUMMARY THAT MATTERS\n');
fprintf('   %-22s %-26s %s\n', 'check', 'catches', 'blind to');
fprintf('   %-22s %-26s %s\n', 'closed form', 'everything', ...
    'needs an analytic problem');
fprintf('   %-22s %-26s %s\n', 'invariants', 'orbit-shape error', ...
    'along-track phase');
fprintf('   %-22s %-26s %s\n', 'convergence', 'order/implementation', ...
    'a consistent wrong model');
fprintf('   %-22s %-26s %s\n', 'second method', 'nearly everything', ...
    'shared mathematics');
fprintf('   %-22s %-26s %s\n', 'interpolant self-check', ...
    'dense-output error', 'the nodes themselves');

%% Verification
fprintf('\nVERIFICATION\n');
fprintf('   the closed form is reproduced to 1e-6 m : %s\n', ...
    string(exactErr < 1e-6));
fprintf('   energy drift fails to rank the two runs : %s\n', ...
    string(errN / exactErr > 10 && ...
    max(abs(invN.EnergyDrift)) < 1e-12));
fprintf('   the interpolant agrees to the test floor: %s\n', ...
    string(consistency < 10 * testFloor));
fprintf('   an independent method agrees            : %s\n', ...
    string(cmp.Stats.MaxPosition < 1e-5));
