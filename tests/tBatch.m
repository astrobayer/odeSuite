classdef tBatch < matlab.unittest.TestCase
%TBATCH Tests for gjToolbox.propagateBatch and the two options it made real.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THIS FILE IS REALLY CHECKING. A batch runner is easy to write and
%   easy to write WRONGLY in ways that are invisible on a green run:
%     the members share one gjToolbox.Budget, so every member reports the
%       running total of the members before it - and only in the serial
%       path, so the defect hides wherever it could be debugged;
%     a member's failure takes the batch down, so one bad initial state
%       costs the other K-1 arcs;
%     "parallel" is asked for, no pool exists, and the run takes four times
%       as long in silence.
%   Each has a test below, and each was a live possibility rather than a
%   hypothetical: opts.Parallel was accepted by gjToolbox.Options and read
%   by NOTHING until this component, which is the R4 violation the round
%   closed.
%
%   THE POOL IS NOT ASSUMED EITHER WAY. CI runs base MATLAB with no Parallel
%   Computing Toolbox and a developer machine may have a pool open, so the
%   pool tests read what the batch REPORTS and assert the matching
%   behaviour, rather than asserting one machine's configuration.
%
%   SYNTAX
%     results = runtests('tBatch')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     Every equality against a single gjToolbox.propagate call is asserted
%     BITWISE, with no tolerance. A batch member is the same code on the
%     same inputs; anything less than bitwise would mean the batch had
%     changed the arithmetic, and a tolerance would be the place that
%     change hid.
%
%   EXAMPLE
%     runtests('tBatch', 'Tag', 'contract')
%
%   See also GJTOOLBOX.PROPAGATEBATCH, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-12 09:40 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        A = 6.878e6;
        Span = [0 600];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tEveryMemberMatchesItsOwnPropagateCallExactly(tc)
            % [UNIT] K = 8, BITWISE. This is the whole contract: a batch is
            % K independent arcs and nothing else. If it were only equal to
            % a tolerance, the batch would have changed the arithmetic and
            % the tolerance would be where that hid.
            [R0, V0] = tBatch.members(8);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            sols = gjToolbox.propagateBatch(tBatch.model(), tBatch.Span, ...
                R0, V0, opts);
            tc.verifyEqual(numel(sols), 8);
            for k = 1:8
                ref = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                    R0(:, k), V0(:, k), opts);
                tc.verifyEqual(sols{k}.R, ref.R, sprintf('member %d R', k));
                tc.verifyEqual(sols{k}.V, ref.V, sprintf('member %d V', k));
                tc.verifyEqual(sols{k}.T, ref.T, sprintf('member %d T', k));
            end
        end

        function tAPerMemberOptionsArrayIsHonoured(tc)
            % [UNIT] A constellation is not one step size. The array form
            % is what makes three different configurations one call, and
            % each member must get ITS options and not the first member's.
            [R0, V0] = tBatch.members(3);
            each = [gjToolbox.Options(Order = 4, Step = 60), ...
                    gjToolbox.Options(Order = 8, Step = 60), ...
                    gjToolbox.Options(Order = 12, Step = 30)];
            sols = gjToolbox.propagateBatch(tBatch.model(), tBatch.Span, ...
                R0, V0, each);
            for k = 1:3
                ref = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                    R0(:, k), V0(:, k), each(k));
                tc.verifyEqual(sols{k}.R, ref.R, sprintf('member %d', k));
                tc.verifyEqual(sols{k}.Coefficients.Order, ...
                    each(k).Order, sprintf('member %d order', k));
            end
        end

        function tTheStepSizeShorthandIsTheSameAsAnOptionsObject(tc)
            % [UNIT] The fifth argument in its two accepted forms, matching
            % gjToolbox.propagate's shorthand so a caller does not have to
            % remember which entry point takes which.
            [R0, V0] = tBatch.members(2);
            a = gjToolbox.propagateBatch(tBatch.model(), tBatch.Span, ...
                R0, V0, 60);
            b = gjToolbox.propagateBatch(tBatch.model(), tBatch.Span, ...
                R0, V0, gjToolbox.Options(Step = 60));
            tc.verifyEqual(a{1}.R, b{1}.R);
            tc.verifyEqual(a{2}.R, b{2}.R);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tMembersDoNotShareACounter(tc)
            % [PROPERTY] THE DEFECT THAT ONLY APPEARS SERIALLY.
            % gjToolbox.Budget is a handle, so a batch that passed the same
            % dynamics to every member would have member k report the
            % running total of members 1..k - correct under parfor, where
            % the workers are separate processes, and wrong in the serial
            % path. Each member's count must equal the SAME member's count
            % when run alone, which is also what makes summary.ForceEvals
            % an honest total rather than a triangular number.
            [R0, V0] = tBatch.members(4);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            [sols, s] = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts);
            alone = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                R0(:, 1), V0(:, 1), opts);
            n = alone.Diagnostics.ForceEvals.total;
            for k = 1:4
                tc.verifyEqual(sols{k}.Diagnostics.ForceEvals.total, n, ...
                    sprintf('member %d counted %d, alone it is %d', k, ...
                        sols{k}.Diagnostics.ForceEvals.total, n));
            end
            tc.verifyEqual(s.ForceEvals, 4 * n);
        end

        function tAddingAMemberDoesNotChangeTheOthers(tc)
            % [PROPERTY] METAMORPHIC, and it is the cheapest statement of
            % independence there is: the members share a model and a span
            % and nothing else, so extending the batch must leave every
            % earlier member bit for bit where it was.
            [R0, V0] = tBatch.members(4);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            three = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0(:, 1:3), V0(:, 1:3), opts);
            four = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts);
            for k = 1:3
                tc.verifyEqual(four{k}.R, three{k}.R, sprintf('member %d', k));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tAFailingMemberIsIsolatedAndReported(tc)
            % [CONTRACT] ONE BAD INITIAL STATE MUST NOT COST THE OTHER
            % ARCS. Member 3 starts at the origin, where the point-mass
            % acceleration is not finite, and gjToolbox.Dynamics refuses it
            % at the source. Its slot holds the MException; the others hold
            % Solutions; and the batch says once that it happened, because
            % a caller who reads only sols{1} must still find out.
            [R0, V0] = tBatch.members(4);
            R0(:, 3) = 0;
            opts = gjToolbox.Options(Order = 8, Step = 60);
            w = warning('off', 'gjToolbox:propagateBatch:memberFailed');
            restore = onCleanup(@() warning(w));
            [sols, s] = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts);
            tc.verifyClass(sols{3}, 'MException');
            tc.verifyEqual(sols{3}.identifier, 'gjToolbox:dynamics:nonFinite');
            for k = [1 2 4]
                tc.verifyClass(sols{k}, 'gjToolbox.Solution', ...
                    sprintf('member %d', k));
            end
            tc.verifyEqual(s.Failed, 3);
            tc.verifyEqual(s.Succeeded, 3);
            tc.verifyEqual(s.Members, 4);
            % And it is a WARNING and not silence. Re-armed deliberately:
            % the run above had it off so the assertions could be read.
            warning(w);
            tc.verifyWarning(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts), ...
                'gjToolbox:propagateBatch:memberFailed');
        end

        function tAMemberKeepsTheBudgetCeilingOfTheDynamics(tc)
            % [CONTRACT] A ceiling set on the dynamics holds for each arc.
            %   Each member counts into a budget of its own (D-89), and that
            %   budget used to be a fresh one with no ceiling: a dynamics
            %   limited to 150 evaluations refused a single propagate and
            %   let every batch member spend 198 (D-169). Below one arc's
            %   cost every member fails by name; above it every member runs,
            %   counts its own arc, and leaves the caller's counter alone.
            [R0, V0] = tBatch.members(2);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            alone = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                R0(:, 1), V0(:, 1), opts).Diagnostics.ForceEvals.total;

            tight = gjToolbox.Dynamics(tBatch.model(), ...
                Budget = gjToolbox.Budget(alone - 1));
            [sols, s] = tc.verifyWarning(@() gjToolbox.propagateBatch( ...
                tight, tBatch.Span, R0, V0, opts), ...
                'gjToolbox:propagateBatch:memberFailed');
            tc.verifyEqual(s.Failed, [1 2]);
            for k = 1:2
                tc.verifyClass(sols{k}, 'MException', sprintf('member %d', k));
                tc.verifyEqual(sols{k}.identifier, 'gjToolbox:budget:exceeded');
            end

            ample = gjToolbox.Dynamics(tBatch.model(), ...
                Budget = gjToolbox.Budget(alone));
            [sols, s] = gjToolbox.propagateBatch(ample, tBatch.Span, R0, ...
                V0, opts);
            tc.verifyEmpty(s.Failed);
            for k = 1:2
                tc.verifyEqual(sols{k}.Diagnostics.ForceEvals.total, alone, ...
                    sprintf('member %d', k));
            end
            tc.verifyEqual(ample.Budget.total, 0, ...
                'a member charged the caller''s own counter');
        end

        function tTheSummaryIsReadFromTheMembersAndNotDeclared(tc)
            % [CONTRACT] R3. Every number in the summary must be derivable
            % from the returned members, because a summary that was
            % predicted at plan time would agree with the members exactly
            % until the day it did not.
            [R0, V0] = tBatch.members(5);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            [sols, s] = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts);
            total = 0;
            worst = 0;
            for k = 1:5
                total = total + sols{k}.Diagnostics.ForceEvals.total;
                worst = max(worst, sols{k}.Diagnostics.LteMax);
            end
            tc.verifyEqual(s.ForceEvals, total);
            tc.verifyEqual(s.WorstLte, worst);
            tc.verifyEqual(s.Succeeded, 5);
            tc.verifyEmpty(s.Failed);
            tc.verifyGreaterThan(s.WallTime, 0);
        end

        function tAMemberCountMismatchIsRefused(tc)
            % [CONTRACT] One COLUMN per member, and an empty batch is
            % almost always a filter that matched nothing - worth hearing
            % about rather than returning an empty cell for.
            id = 'gjToolbox:propagateBatch:members';
            [R0, V0] = tBatch.members(3);
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0(:, 1:2), 60), id, 'width');
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, zeros(3, 0), zeros(3, 0), 60), id, 'empty');
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0(1:2, :), V0(1:2, :), 60), id, 'rows');
        end

        function tARowStateIsOneMemberAsInPropagate(tc)
            % [CONTRACT] A 1-by-3 R0 for a 3-D model is ONE member, read as
            %   gjToolbox.propagate reads a row (decision D-289). ORACLE: the
            %   single propagate call with the same row, bit for bit.
            %   MEASURED before the fix: the row was read as three 1-D
            %   members - member 1 a one-column radial fall, members 2 and 3
            %   failed in the startup with only a memberFailed warning.
            %   Matching propagate rather than refusing keeps one rule for
            %   a state across the two entry points.
            [R0, V0] = tBatch.members(1);
            [sols, s] = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0.', V0.', 60);
            one = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                R0.', V0.', 60);
            tc.verifyEqual(s.Members, 1);
            tc.verifyEmpty(s.Failed);
            tc.verifyEqual(sols{1}.R, one.R, 'AbsTol', 0);
            tc.verifyEqual(sols{1}.V, one.V, 'AbsTol', 0);
        end

        function tABadOptionsArgumentIsRefused(tc)
            % [CONTRACT] Both documented shapes of the same identifier: the
            % wrong TYPE, and an array of the wrong LENGTH. The second is
            % the one that would otherwise run and silently give K-1
            % members somebody else's configuration.
            id = 'gjToolbox:propagateBatch:options';
            [R0, V0] = tBatch.members(3);
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, "Step"), id, 'type');
            two = [gjToolbox.Options(Step = 60), gjToolbox.Options(Step = 60)];
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, two), id, 'length');
            % AND THE BATCH-LEVEL SETTING MUST AGREE. Parallel describes how
            % the K arcs are dispatched; taking member 1's and ignoring the
            % rest is the silent resolution this identifier exists to refuse.
            mixed = [gjToolbox.Options(Step = 60, Parallel = "off"), ...
                     gjToolbox.Options(Step = 60, Parallel = "batch"), ...
                     gjToolbox.Options(Step = 60, Parallel = "off")];
            tc.verifyError(@() gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, mixed), id, 'mixed Parallel');
        end

        function tVerboseIsTheBatchsOwnArgument(tc)
            % [CONTRACT] Verbose is a name-value argument of the batch, not
            %   an option of an arc (decision D-251): one line per member
            %   when asked for, nothing otherwise, and the same Solutions
            %   either way.
            [R0, V0] = tBatch.members(3);
            opts = gjToolbox.Options(Step = 60);
            sols = {};
            said = {};
            quiet = evalc(['sols = gjToolbox.propagateBatch(' ...
                'tBatch.model(), tBatch.Span, R0, V0, opts);']);
            loud = evalc(['said = gjToolbox.propagateBatch(' ...
                'tBatch.model(), tBatch.Span, R0, V0, opts, ' ...
                'Verbose = true);']);
            tc.verifyEmpty(quiet, 'the default batch printed');
            tc.verifyEqual(count(string(loud), "member "), 3, loud);
            for k = 1:3
                tc.verifyEqual(said{k}.R, sols{k}.R, 'AbsTol', 0);
            end
        end

        function tAnAbsentPoolIsSaidOutLoudAndNeverStarted(tc)
            % [CONTRACT] THE SILENCE THIS CLOSES. Asking for "batch" on a
            % machine with no pool used to be accepted and ignored; a run
            % budgeted for four workers then took four times as long with
            % nothing to point at. This function never STARTS a pool
            % either - the caller owns its size, its profile and the
            % seconds it costs - so both outcomes are legitimate and the
            % test asserts the one the machine is actually in.
            [R0, V0] = tBatch.members(2);
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Parallel = "batch");
            w = warning('off', 'gjToolbox:propagateBatch:noPool');
            restore = onCleanup(@() warning(w));
            [~, s] = gjToolbox.propagateBatch(tBatch.model(), ...
                tBatch.Span, R0, V0, opts);
            if s.Parallel
                tc.verifyGreaterThanOrEqual(s.Workers, 1);
            else
                tc.verifyEqual(s.Workers, 0);
                warning(w);
                tc.verifyWarning(@() gjToolbox.propagateBatch( ...
                    tBatch.model(), tBatch.Span, R0, V0, opts), ...
                    'gjToolbox:propagateBatch:noPool');
            end
        end

        function tAMemberNeverInheritsTheBatchsParallelSetting(tc)
            % [CONTRACT] A member is ONE ARC, which is sequential by
            % construction. Leaving Parallel = "batch" on it would make
            % gjToolbox.propagate warn - correctly - once per member, which
            % is how a correct warning becomes noise nobody reads.
            [R0, V0] = tBatch.members(2);
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Parallel = "batch");
            w = warning('off', 'gjToolbox:propagateBatch:noPool');
            restore = onCleanup(@() warning(w));
            sols = gjToolbox.propagateBatch(tBatch.model(), tBatch.Span, ...
                R0, V0, opts);
            for k = 1:2
                tc.verifyEqual(sols{k}.Options.Parallel, "off");
                tc.verifyEmpty(sols{k}.Diagnostics.Warnings);
            end
        end

        function tASingleArcSaysItCannotUseParallel(tc)
            % [CONTRACT] The other half of the same R4 fix. The option is
            % real now, and it is real for BATCHES; a single arc still
            % cannot honour it, and the difference between "ignored" and
            % "not applicable here" is the entire content of the warning.
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                Parallel = "batch");
            [R0, V0] = tBatch.members(1);
            tc.verifyWarning(@() gjToolbox.propagate(tBatch.model(), ...
                tBatch.Span, R0, V0, opts), ...
                'gjToolbox:propagate:parallelIgnored');
            % AND IT IS RECORDED, not only issued: a non-interactive run
            % leaves a record in Diagnostics.Warnings, which is the rule
            % gjToolbox.propagate already follows for the smoothness flag.
            w = warning('off', 'gjToolbox:propagate:parallelIgnored');
            restore = onCleanup(@() warning(w));
            sol = gjToolbox.propagate(tBatch.model(), tBatch.Span, ...
                R0, V0, opts);
            tc.verifyNotEmpty(sol.Diagnostics.Warnings);
            tc.verifySubstring(sol.Diagnostics.Warnings(1), "SINGLE ARC");
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'speed'})

        function tTheBatchCostsLittleMoreThanTheMembersDo(tc)
            % [SPEED] A RATIO, both sides timed inside one repeat. The
            % component prompt asks for > 3x with four workers, which
            % neither CI nor a pool-less machine can supply, so what is
            % asserted here is the half that IS machine-independent: the
            % batch's own bookkeeping must be small against the arcs. K
            % members through the batch against K individual calls, budget
            % 1.5x - three times the 1.15x the serial path should cost.
            [R0, V0] = tBatch.members(6);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            ratios = zeros(1, 5);
            for rep = 1:5
                t1 = tic;
                for k = 1:6
                    gjToolbox.propagate(tBatch.model(), [0 3600], ...
                        R0(:, k), V0(:, k), opts);
                end
                a = toc(t1);
                t2 = tic;
                gjToolbox.propagateBatch(tBatch.model(), [0 3600], ...
                    R0, V0, opts);
                b = toc(t2);
                ratios(rep) = b / a;
            end
            r = median(ratios);
            tc.verifyLessThan(r, 1.5, sprintf( ...
                'batch/serial wall-clock ratio %.2f over 5 repeats', r));
        end
    end

    % =====================================================================
    methods (Static)

        function src = model()
            %MODEL The shared force model, constructed once per call site.
            src = gjToolbox.referenceTwoBody(tBatch.Mu);
        end

        function [R0, V0] = members(K)
            %MEMBERS K along-track-separated members of one circular orbit.
            %   Separated ALONG TRACK rather than radially so that every
            %   member has the same period and the same step is right for
            %   all of them - a batch whose members needed different steps
            %   would be testing the options array, not the batch.
            speed = sqrt(tBatch.Mu / tBatch.A);
            R0 = zeros(3, K);
            V0 = zeros(3, K);
            for k = 1:K
                th = (k - 1) * 1e-3;
                R0(:, k) = tBatch.A * [cos(th); sin(th); 0];
                V0(:, k) = speed * [-sin(th); cos(th); 0];
            end
        end
    end
end
