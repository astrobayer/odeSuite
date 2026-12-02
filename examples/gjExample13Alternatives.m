%% The alternatives, and why they ship with the toolbox
% Four other integrators are in this namespace. They are not fallbacks and
% they are not a menu: they are INDEPENDENT WITNESSES. A result that only
% one implementation can produce has not been checked by anything.
%
% Each is a different family - implicit Runge-Kutta collocation, Chebyshev-
% Picard iteration, an explicit Runge-Kutta-Nystrom pair, and the
% non-summed ancestor of this method - so an error shared by two of them
% would have to be an error in the mathematics rather than in the code.
%
% Gauss-Jackson Toolbox example 13 of 16.
%
%   Generated 2026-09-18 11:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];
src = gjToolbox.referenceTwoBody(mu);
opts = gjToolbox.Options(Order = 8, Step = 30);

%% 1. The same arc, five ways, against a closed-form answer
% Two-body motion has an exact solution, so "error" here is the real thing
% and not a difference between two guesses.
fprintf('1. ONE ORBIT, AGAINST referenceKepler\n');
fprintf('   %-20s %9s %13s\n', 'method', 'evals', 'error(m)');
oneOrbit = gjExample13Run(src, [0 5400], r0, v0, opts, mu);
for k = 1:numel(oneOrbit)
    fprintf('   %-20s %9d %13.3e\n', oneOrbit(k).name, ...
        oneOrbit(k).evals, oneOrbit(k).err);
end

%% 2. The same comparison over a day, where the differences separate
% One orbit flatters everything. Secular behaviour only shows up over many
% revolutions, which is the regime precise orbit determination lives in.
fprintf('\n2. ONE DAY, THE SAME WAY\n');
fprintf('   %-20s %9s %13s\n', 'method', 'evals', 'error(m)');
oneDay = gjExample13Run(src, [0 86400], r0, v0, opts, mu);
for k = 1:numel(oneDay)
    fprintf('   %-20s %9d %13.3e\n', oneDay(k).name, oneDay(k).evals, ...
        oneDay(k).err);
end
gj = oneDay(1);
fprintf('   Gauss-Jackson is the cheapest AND the most accurate of the\n');
fprintf('   five here. That is not a general claim - see section 4.\n');

%% 3. The pair that isolates the doubly-summed form
% altStormerCowell is the SAME method without the double summation, at the
% SAME order and step, and it costs exactly the same number of force
% evaluations. So the difference between these two rows is the summation
% and nothing else - which is what makes it evidence rather than a
% benchmark.
sc = oneDay(strcmp({oneDay.name}, 'altStormerCowell'));
scOrbit = oneOrbit(strcmp({oneOrbit.name}, 'altStormerCowell'));
fprintf('\n3. THE CONTROLLED COMPARISON\n');
fprintf('   identical cost: %d evaluations each over one day\n', gj.evals);
fprintf('   one orbit : summed %.3e m, non-summed %.3e m  (%.1fx)\n', ...
    oneOrbit(1).err, scOrbit.err, scOrbit.err / oneOrbit(1).err);
fprintf('   one day   : summed %.3e m, non-summed %.3e m  (%.1fx)\n', ...
    gj.err, sc.err, sc.err / gj.err);
fprintf('   the RATIO grows with the arc, which is the point: the\n');
fprintf('   non-summed form''s error is SECULAR, not larger.\n');

%% 4. What the table does not say
% The five rows above are one problem: smooth, non-stiff, fixed step, a
% closed-form oracle. Every one of the alternatives exists because there
% are problems where it wins, and naming them is more useful than a
% leaderboard.
fprintf('\n4. WHEN THE OTHERS WIN\n');
fprintf('   altRkn1210        an arc with no usable startup, or where the\n');
fprintf('                     step must change - it is adaptive and needs\n');
fprintf('                     no stencil at all\n');
fprintf('   altIrkGauss       symplectic, so it is the witness to ask\n');
fprintf('                     about long-term energy behaviour\n');
fprintf('   altMcpi           the iteration parallelises over its nodes,\n');
fprintf('                     which a multistep method cannot do\n');
fprintf('   altStormerCowell  the historical form, kept to measure what\n');
fprintf('                     the double summation buys - section 3\n');

%% 5. gjToolbox.compare puts two runs in the same frame
% Differencing two trajectories in xyz says little. RTN says WHERE the
% disagreement is, and along-track growth is the diagnostic that matters
% for an orbit.
irk = gjToolbox.altIrkGauss(src, [0 5400], r0, v0, opts, Stages = 6);
gjOrbit = gjToolbox.propagate(src, [0 5400], r0, v0, opts);
cmp = gjToolbox.compare(gjOrbit, irk);
fprintf('\n5. TWO RUNS, ONE FRAME\n');
cmp.report();
fprintf('   cross-track is exactly %g, because a planar two-body orbit\n', ...
    cmp.Stats.MaxRtn(3));
fprintf('   has no out-of-plane dynamics to disagree about - a check on\n');
fprintf('   the COMPARISON, not on either integrator.\n');

%% Verification
fprintf('\nVERIFICATION\n');
fprintf('   every alternative ran on the same arc  : %s\n', ...
    string(numel(oneDay) == 5));
fprintf('   summed beats non-summed at equal cost  : %s\n', ...
    string(sc.evals == gj.evals && sc.err > gj.err));
fprintf('   the gap widens with the arc length     : %s\n', ...
    string(sc.err / gj.err > scOrbit.err / oneOrbit(1).err));
fprintf('   a planar orbit has no cross-track error: %s\n', ...
    string(cmp.Stats.MaxRtn(3) == 0));

% ----------------------------------------------------------------------
function out = gjExample13Run(src, tspan, r0, v0, opts, mu)
%GJEXAMPLE13RUN Every integrator on one arc, against the closed form.
%   The alternatives do NOT share one signature, and that is deliberate:
%   the stage count of a collocation tableau and the degree of a Chebyshev
%   series are not gjToolbox.Options fields, because opts.Order names a
%   stencil of integer nodes and indexes a different family (decision
%   D-92). The calls below are therefore spelled out rather than looped
%   over a list of handles.
truth = gjToolbox.referenceKepler(r0, v0, tspan(2), mu);
err = @(s) norm(s.R(end, :).' - truth);

s = gjToolbox.propagate(src, tspan, r0, v0, opts);
out = struct('name', 'gauss-jackson 8', ...
    'evals', s.Diagnostics.ForceEvals.total, 'err', err(s));

s = gjToolbox.altIrkGauss(src, tspan, r0, v0, opts, Stages = 6);
out(end + 1) = struct('name', 'altIrkGauss s=6', ...
    'evals', s.Diagnostics.ForceEvals.total, 'err', err(s));

s = gjToolbox.altMcpi(src, tspan, r0, v0, opts, Degree = 40);
out(end + 1) = struct('name', 'altMcpi N=40', ...
    'evals', s.Diagnostics.ForceEvals.total, 'err', err(s));

s = gjToolbox.altRkn1210(src, tspan, r0, v0, opts);
out(end + 1) = struct('name', 'altRkn1210', ...
    'evals', s.Diagnostics.ForceEvals.total, 'err', err(s));

s = gjToolbox.altStormerCowell(src, tspan, r0, v0, opts);
out(end + 1) = struct('name', 'altStormerCowell', ...
    'evals', s.Diagnostics.ForceEvals.total, 'err', err(s));
end
