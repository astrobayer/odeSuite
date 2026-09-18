%% Cost: force evaluations first, seconds second
% A Gauss-Jackson step costs TWO force evaluations, and for a real force
% model the force evaluations ARE the run. So this page counts them, and
% reports wall clock only where it is the thing being asked about.
%
% WHY NOT tic/toc. Section 4.2 makes wall clock the secondary metric because
% it varies with the machine, the session and the load - this project has
% measured the same tight loop at 0.103 and 9.86 microseconds per call on
% one machine on one day (decision D-227). A force-evaluation count is the
% same number everywhere, which is what makes it a budget.
%
% Gauss-Jackson Toolbox example 12 of 14.
%
%   Generated 2026-09-18 09:00 UTC by Claude (Anthropic).

mu = 3.986004418e14;
r0 = [6878e3; 0; 0];
v0 = [0; sqrt(mu / 6878e3); 0];

%% 1. The startup is a fixed cost, so "per step" depends on the arc
% A multistep method pays once to fill its stencil and then never again.
% Quoting a cost per step without the arc length is therefore meaningless:
% the SAME configuration ranges from 5.0 to 2.0 evaluations per step here.
fprintf('1. STARTUP IS FIXED, SO PER-STEP COST IS NOT A CONSTANT\n');
fprintf('   %-10s %7s %8s %7s %10s\n', 'span(s)', 'nodes', 'startup', ...
    'total', 'per step');
for span = [900 5400 43200 86400]
    s = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 span], r0, v0, ...
        gjToolbox.Options(Order = 8, Step = 30));
    stepped = numel(s.T) - s.Diagnostics.StartupNodes;
    fprintf('   %-10d %7d %8d %7d %10.3f\n', span, numel(s.T), ...
        s.Diagnostics.ForceEvals.byPhase.startup, ...
        s.Diagnostics.ForceEvals.total, ...
        s.Diagnostics.ForceEvals.total / stepped);
end
fprintf('   the asymptote is 2.000 - one predictor, one corrector - and\n');
fprintf('   that is the whole reason to use a multistep method.\n');

%% 2. Order is nearly free; step size is not
% Raising the order adds stencil width, which costs a few more startup
% evaluations and NOTHING per step. Over one orbit, order 4 to order 12 is
% a few per cent more work for five decades of accuracy.
truth = gjToolbox.referenceKepler(r0, v0, 5400, mu);
fprintf('\n2. WHAT AN ORDER COSTS, AND WHAT IT BUYS\n');
fprintf('   %-6s %7s %12s\n', 'order', 'evals', 'error(m)');
base = [];
for ord = [4 6 8 10 12]
    s = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), [0 5400], ...
        r0, v0, gjToolbox.Options(Order = ord, Step = 30));
    err = norm(s.R(end, :).' - truth);
    if isempty(base)
        base = [s.Diagnostics.ForceEvals.total, err];
    end
    fprintf('   %-6d %7d %12.3e\n', ord, ...
        s.Diagnostics.ForceEvals.total, err);
    if ord == 12
        fprintf(['   order 4 -> 12: %+.1f%% evaluations, error smaller ' ...
            'by %.0fx\n'], ...
            100 * (s.Diagnostics.ForceEvals.total / base(1) - 1), ...
            base(2) / err);
    end
end
fprintf('   above order 10 the gain stops: that is roundoff, not the\n');
fprintf('   method, and no order will buy past it.\n');

%% 3. The lifecycle in seconds, which is where the split earns its keep
% CONSTRUCT is paid once per model. PREPARE is paid once per ARC. EVALUATE
% is paid two or three times per STEP. Reporting them together hides the
% only thing worth knowing - that construction can be expensive because it
% is amortised over every arc that follows.
fprintf('\n3. THE THREE PHASES, TIMED SEPARATELY\n');
tC = tic;
gjExample12Model('construct');
constructSecs = toc(tC);

tP = tic;
gjExample12Model('prepare', [-600 90600]);
prepareSecs = toc(tP);

opts = gjToolbox.Options(Order = 8, Step = 30);
tE = tic;
s = gjToolbox.propagate(@(t, r, v) gjExample12Model(t, r, v), ...
    [0 86400], r0, v0, opts);
evaluateSecs = toc(tE);
evals = s.Diagnostics.ForceEvals.total;

fprintf('   construct  %8.1f ms   once per MODEL\n', constructSecs * 1e3);
fprintf('   prepare    %8.1f ms   once per ARC\n', prepareSecs * 1e3);
fprintf('   evaluate   %8.1f ms   %d evaluations over one day\n', ...
    evaluateSecs * 1e3, evals);
fprintf('   construction is %.0f%% of a single one-day arc - and 0%% of\n', ...
    100 * constructSecs / (constructSecs + evaluateSecs));
fprintf('   the second one, which is the point of the split.\n');

%% 4. Where that split pays: many arcs, one model
% propagateBatch constructs once and prepares per member. With K members the
% construction is paid once instead of K times, and the saving is the
% construction cost times K-1 - exactly the number printed above.
members = 8;
states = repmat(r0, 1, members) .* (1 + 1e-3 * (0:members - 1));
tB = tic;
[~, summary] = gjToolbox.propagateBatch(gjToolbox.referenceJ2(), ...
    [0 5400], states, repmat(v0, 1, members), opts);
batchSecs = toc(tB);
fprintf('\n4. ONE MODEL, %d ARCS\n', members);
fprintf('   %d members, %d succeeded, %d force evaluations, %.2f s\n', ...
    summary.Members, summary.Succeeded, summary.ForceEvals, batchSecs);
fprintf('   parallel: %d (workers %d) - the pool is the caller''s to\n', ...
    summary.Parallel, summary.Workers);
fprintf('   start; this function detects one and never creates one.\n');
fprintf('   constructing per member instead would have added %.0f ms.\n', ...
    (members - 1) * constructSecs * 1e3);

%% 5. The state transition matrix can be free
% With an analytic gradient the variational equations ride along inside the
% same force evaluation. Without one they are central differences, and the
% cost is real. This is the strongest argument for writing a gradient.
plain = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 5400], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 30));
stm = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 5400], r0, v0, ...
    gjToolbox.Options(Order = 8, Step = 30, Variational = "stm"));
fprintf('\n5. THE STM ON AN ANALYTIC MODEL\n');
fprintf('   without Variational : %d force evaluations\n', ...
    plain.Diagnostics.ForceEvals.total);
fprintf('   with Variational    : %d force evaluations\n', ...
    stm.Diagnostics.ForceEvals.total);
fprintf('   difference          : %d\n', ...
    stm.Diagnostics.ForceEvals.total - plain.Diagnostics.ForceEvals.total);
fprintf('   an analytic gradient makes the STM a by-product; central\n');
fprintf('   differences would make it the dominant cost.\n');

%% Verification
% Every number is computed above, so the page cannot drift from behaviour.
fprintf('\nVERIFICATION\n');
fprintf('   per-step cost approaches 2 on a long arc : %s\n', ...
    string(abs(evals / (numel(s.T) - s.Diagnostics.StartupNodes) - 2) ...
    < 0.05));
fprintf('   the STM cost no extra force evaluations  : %s\n', ...
    string(stm.Diagnostics.ForceEvals.total == ...
    plain.Diagnostics.ForceEvals.total));
fprintf('   every batch member returned an arc       : %s\n', ...
    string(summary.Succeeded == members));
fprintf('   construct is measurably dearer than one  : %s\n', ...
    string(constructSecs > prepareSecs));

% ----------------------------------------------------------------------
function out = gjExample12Model(varargin)
%GJEXAMPLE12MODEL A model whose construct is deliberately the expensive part.
%   The three phases are three branches, as in example 10. Construction
%   builds a large table so that the phase split is VISIBLE in milliseconds
%   rather than argued for in prose - which is what this page has to show.
persistent s
switch varargin{1}
    case 'construct'
        % ---- CONSTRUCT: expensive, run-independent, shareable. Stands in
        %      for parsing a spherical-harmonic or atmosphere file.
        % Stands in for parsing a coefficient file: a few million terms
        % summed once. A real spherical-harmonic model to degree 120 is
        % this order of work, and it is why construction is worth doing
        % once rather than per arc.
        n = 3000000;
        grid = linspace(-86400, 2 * 86400, n);
        s = struct();
        s.scale = ones(1, n);
        for k = 1:6
            s.scale = s.scale + (0.2 / k) * sin(grid / (8000 / k)) ...
                + (0.05 / k) * cos(grid / (1300 * k));
        end
        % The arc only ever needs a coarse view of it, so the table the
        % interpolant is built from is subsampled here, not in prepare.
        s.times = grid(1:200:end);
        s.scale = s.scale(1:200:end);
        s.validSpan = [grid(1), grid(end)];
        s.density = [];
        out = [];
    case 'prepare'
        % ---- PREPARE: once per arc. Cheap beside construction, and the
        %      only phase that knows which arc this is.
        span = varargin{2};
        if span(1) < s.validSpan(1) || span(2) > s.validSpan(2)
            error('gjExample12:model:spanUnavailable', ...
                'table covers [%g %g] s; the arc needs [%g %g] s', ...
                s.validSpan(1), s.validSpan(2), span(1), span(2));
        end
        keep = s.times >= span(1) & s.times <= span(2);
        s.density = griddedInterpolant(s.times(keep), s.scale(keep), ...
            'linear', 'none');
        out = [];
    otherwise
        % ---- EVALUATE: 2-3x per step. Physics only, no allocation.
        [t, R, ~] = varargin{1:3};
        rho = 6.0e-13 * s.density(t);
        out = -3.986004418e14 .* R ./ norm(R) .^ 3 - rho .* R;
end
end
