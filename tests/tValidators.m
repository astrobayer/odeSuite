classdef tValidators < matlab.unittest.TestCase
%TVALIDATORS Tests for the gjToolbox.mustBe* argument validators.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%     [REGRESSION]  frozen fixture comparison
%
%   Every validator gets: one accepted case, at least three rejected cases,
%   and the documented identifier on each rejection.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        % Orders spanning the supported range, even and odd (decision Q6).
        order = num2cell([2 3 4 7 8 11 13 14]);
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Test, TestTags = {'unit'})

        % ---- mustBeStepSize ------------------------------------------------
        function tStepSizeAcceptsForwardAndBackward(tc)
            % [UNIT] A finite nonzero double is accepted in either direction.
            tc.verifyWarningFree(@() gjToolbox.mustBeStepSize(60));
            tc.verifyWarningFree(@() gjToolbox.mustBeStepSize(-5));
            tc.verifyWarningFree(@() gjToolbox.mustBeStepSize(1e-6));
        end

        function tStepSizeRejectsBadValues(tc)
            % [UNIT] Zero, nonfinite, nonscalar and non-double are rejected.
            id = 'gjToolbox:validator:stepSize';
            tc.verifyError(@() gjToolbox.mustBeStepSize(0), id);
            tc.verifyError(@() gjToolbox.mustBeStepSize(Inf), id);
            tc.verifyError(@() gjToolbox.mustBeStepSize(NaN), id);
            tc.verifyError(@() gjToolbox.mustBeStepSize([5 5]), id);
            tc.verifyError(@() gjToolbox.mustBeStepSize(int32(5)), id);
            tc.verifyError(@() gjToolbox.mustBeStepSize(1 + 2i), id);
        end

        function tStepSizeMessageNamesTheValue(tc)
            % [UNIT] The message states what was wrong, not just that it was.
            try
                gjToolbox.mustBeStepSize(Inf);
                tc.verifyFail('Expected an error.');
            catch ME
                tc.verifySubstring(ME.message, 'Inf');
                tc.verifySubstring(lower(ME.message), 'nonzero');
            end
        end

        % ---- mustBeOrder ---------------------------------------------------
        function tOrderAcceptsSupported(tc, order)
            % [UNIT] Every supported order, even and odd, is accepted.
            tc.verifyWarningFree(@() gjToolbox.mustBeOrder(order));
        end

        function tOrderRejectsBadValues(tc)
            % [UNIT] Out of range, non-integer, nonscalar and NaN are rejected.
            id = 'gjToolbox:validator:order';
            tc.verifyError(@() gjToolbox.mustBeOrder(1), id);
            tc.verifyError(@() gjToolbox.mustBeOrder(15), id);
            tc.verifyError(@() gjToolbox.mustBeOrder(16), id);
            tc.verifyError(@() gjToolbox.mustBeOrder(8.5), id);
            tc.verifyError(@() gjToolbox.mustBeOrder(NaN), id);
            tc.verifyError(@() gjToolbox.mustBeOrder([8 8]), id);
        end

        function tOrderMessageExplainsTheCeiling(tc)
            % [UNIT] The ceiling is exact-arithmetic capacity and says so.
            try
                gjToolbox.mustBeOrder(16);
                tc.verifyFail('Expected an error.');
            catch ME
                tc.verifySubstring(lower(ME.message), 'int64');
                tc.verifySubstring(ME.message, '14');
            end
        end

        % ---- mustBeStateVector ---------------------------------------------
        function tStateVectorAcceptsRowAndColumn(tc)
            % [UNIT] Orientation is the caller's business; both are valid.
            tc.verifyWarningFree(@() gjToolbox.mustBeStateVector([6878e3; 0; 0]));
            tc.verifyWarningFree(@() gjToolbox.mustBeStateVector([0 7.6e3 0]));
        end

        function tStateVectorRejectsBadValues(tc)
            % [UNIT] Empty, matrix, complex and nonfinite are rejected.
            id = 'gjToolbox:validator:stateVector';
            tc.verifyError(@() gjToolbox.mustBeStateVector([]), id);
            tc.verifyError(@() gjToolbox.mustBeStateVector(zeros(3, 3)), id);
            tc.verifyError(@() gjToolbox.mustBeStateVector([1; NaN; 3]), id);
            tc.verifyError(@() gjToolbox.mustBeStateVector([1; Inf; 3]), id);
            tc.verifyError(@() gjToolbox.mustBeStateVector([1; 2i; 3]), id);
        end

        % ---- mustBeStateMatrix ---------------------------------------------
        function tStateMatrixAcceptsAnyColumnCount(tc)
            % [UNIT] R4: the kernel is column-agnostic, so m is unconstrained.
            tc.verifyWarningFree(@() gjToolbox.mustBeStateMatrix(zeros(6, 1)));
            tc.verifyWarningFree(@() gjToolbox.mustBeStateMatrix(zeros(6, 7)));
            tc.verifyWarningFree(@() gjToolbox.mustBeStateMatrix(zeros(3000, 2)));
        end

        function tStateMatrixRejectsBadValues(tc)
            % [UNIT] Empty, N-D, complex and nonfinite are rejected.
            id = 'gjToolbox:validator:stateMatrix';
            tc.verifyError(@() gjToolbox.mustBeStateMatrix([]), id);
            tc.verifyError(@() gjToolbox.mustBeStateMatrix(zeros(3, 3, 3)), id);
            tc.verifyError(@() gjToolbox.mustBeStateMatrix([1 NaN; 2 3]), id);
            tc.verifyError(@() gjToolbox.mustBeStateMatrix([1 1i; 2 3]), id);
        end

        % ---- mustBeMonotonicTime -------------------------------------------
        function tMonotonicTimeAcceptsBothDirections(tc)
            % [UNIT] A decreasing vector is a backward arc, not an error.
            tc.verifyWarningFree(@() gjToolbox.mustBeMonotonicTime([0 60 120]));
            tc.verifyWarningFree(@() gjToolbox.mustBeMonotonicTime([0 -60 -120]));
            tc.verifyWarningFree(@() gjToolbox.mustBeMonotonicTime(7.5e8));
        end

        function tMonotonicTimeRejectsBadValues(tc)
            % [UNIT] Repeats, reversals, nonfinite and empty are rejected.
            id = 'gjToolbox:validator:monotonicTime';
            tc.verifyError(@() gjToolbox.mustBeMonotonicTime([0 60 60]), id);
            tc.verifyError(@() gjToolbox.mustBeMonotonicTime([0 60 30 90]), id);
            tc.verifyError(@() gjToolbox.mustBeMonotonicTime([0 NaN 120]), id);
            tc.verifyError(@() gjToolbox.mustBeMonotonicTime([]), id);
        end

        function tMonotonicTimeSurvivesLargeEpochOffsets(tc)
            % [UNIT] Offsets of order 1e9 s (a TAI epoch decades out) are fine.
            t = 7.5e8 + (0:60:600);
            tc.verifyWarningFree(@() gjToolbox.mustBeMonotonicTime(t));
        end

        % ---- mustBeDynamics -------------------------------------------------
        function tDynamicsRefusesABareHandle(tc)
            % [UNIT] D-324: only a scalar gjToolbox.Dynamics passes; the L0
            %   "degraded branch" that accepted a handle while the class
            %   did not exist yet is gone, because the class ships beside
            %   the validator. Oracle: the identifier, and a real Dynamics.
            f = @(t, r, v) -3.986004418e14 * r / norm(r)^3;
            tc.verifyError(@() gjToolbox.mustBeDynamics(f), ...
                'gjToolbox:validator:dynamics');
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            tc.verifyWarningFree(@() gjToolbox.mustBeDynamics(dyn));
        end

        function tDynamicsRejectsPlainData(tc)
            % [UNIT] Numbers, text and empties are never dynamics.
            id = 'gjToolbox:validator:dynamics';
            tc.verifyError(@() gjToolbox.mustBeDynamics(42), id);
            tc.verifyError(@() gjToolbox.mustBeDynamics("kepler"), id);
            tc.verifyError(@() gjToolbox.mustBeDynamics([]), id);
        end

        % ---- mustBeFiniteHandle ---------------------------------------------
        function tFiniteHandleAcceptsCorrectArity(tc)
            % [UNIT] The @(t, r, v) convention of decision Q1 is accepted.
            tc.verifyWarningFree(@() gjToolbox.mustBeFiniteHandle(@(t, r, v) r));
            tc.verifyWarningFree(@() gjToolbox.mustBeFiniteHandle(@(a, b) a, 2));
            tc.verifyWarningFree(@() gjToolbox.mustBeFiniteHandle(@(varargin) 1));
        end

        function tFiniteHandleRejectsBadValues(tc)
            % [UNIT] Non-handles and wrong arity are rejected.
            id = 'gjToolbox:validator:finiteHandle';
            tc.verifyError(@() gjToolbox.mustBeFiniteHandle(42), id);
            tc.verifyError(@() gjToolbox.mustBeFiniteHandle("f"), id);
            tc.verifyError(@() gjToolbox.mustBeFiniteHandle(@(t) t), id);
            tc.verifyError(@() gjToolbox.mustBeFiniteHandle(@(t, r, v) r, 2), id);
            tc.verifyError(@() gjToolbox.mustBeFiniteHandle( ...
                @gjNoSuchFunctionAnywhere), id);
        end

        % ---- valueSummary ----------------------------------------------------
        function tValueSummaryStaysShort(tc)
            % [UNIT] Message rendering never dumps a 3000-element state.
            s = gjToolbox.valueSummary(rand(3000, 7));
            tc.verifyLessThan(strlength(string(s)), 60);
            tc.verifySubstring(s, '3000x7');
            tc.verifyEqual(strtrim(gjToolbox.valueSummary(Inf)), 'Inf');
        end

    end

    methods (Test, TestTags = {'property'})

        function tOrderValidatorAgreesWithOrderRange(tc)
            % [PROPERTY] gjToolbox.orderRange is the single source of truth: the
            % validator's hard-coded limits must reproduce it exactly. The
            % literals exist only so that no function call happens inside an
            % arguments block.
            [kMin, kMax] = gjToolbox.orderRange();
            for k = (kMin - 1):(kMax + 1)
                if k >= kMin && k <= kMax
                    tc.verifyWarningFree(@() gjToolbox.mustBeOrder(k), ...
                        sprintf('order %d should be accepted', k));
                else
                    tc.verifyError(@() gjToolbox.mustBeOrder(k), ...
                        'gjToolbox:validator:order', ...
                        sprintf('order %d should be rejected', k));
                end
            end
        end

        function tOrderRangeSingleAndDualOutputAgree(tc)
            % [PROPERTY] The one- and two-output forms return the same limits.
            lim = gjToolbox.orderRange();
            [kMin, kMax] = gjToolbox.orderRange();
            tc.verifyEqual(lim, [kMin kMax]);
        end

    end

    methods (Test, TestTags = {'contract'})

        function tEveryValidatorUsesItsDocumentedIdentifier(tc)
            % [CONTRACT] Identifier scheme gjToolbox:validator:<name>, and every
            % identifier thrown in the file appears in its ERRORS section.
            root = fileparts(fileparts(mfilename('fullpath')));
            files = gjToolboxBuild.listSourceFiles( ...
                string(fullfile(root, 'toolbox', '+gjToolbox')), root);
            files = files(contains(files, "mustBe"));
            tc.assertNotEmpty(files);

            for i = 1:numel(files)
                lines = readlines(files(i));
                [~, ~, block] = gjToolboxBuild.helpBlock(files(i));
                pat = 'gjToolbox:validator:[a-zA-Z]\w*';
                documented = unique(string(regexp(strjoin(block, newline), ...
                    pat, 'match')));
                isComment = startsWith(strtrim(lines), "%");
                thrown = unique(string(regexp( ...
                    strjoin(lines(~isComment), newline), pat, 'match')));
                tc.verifyEqual(sort(documented(:)), sort(thrown(:)), ...
                    sprintf('identifier mismatch in %s', files(i)));
            end
        end

    end

    methods (Test, TestTags = {'speed'})

        function tValidatingASixElementVectorIsFast(tc)
            % [SPEED] Requirement from the L0 specification: a 6-element state
            % must validate in under 5 microseconds. Tolerance origin: the
            % component specification, not a measurement.
            %
            % TIMEIT WARNS WHEN THE THING IT MEASURES IS TOO FAST, and this
            % validator is. The warning is honest - the measurement carries
            % real overhead at this scale - but it is EXPECTED here, and the
            % project rule is that a test which raises a warning on purpose
            % turns it off for its own duration and restores the caller's
            % state with ONCLEANUP. Leaving it armed made the whole speed run
            % report NOT GREEN for a warning nobody needed to act on, which
            % is how a warning inventory stops being read.
            state = warning('off', 'MATLAB:timeit:HighOverhead');
            restore = onCleanup(@() warning(state));              %#ok<NASGU>

            x = [6878e3; 0; 0; 0; 7.6e3; 0];
            t = timeit(@() gjToolbox.mustBeStateVector(x));
            tc.verifyLessThan(t, 5e-6, ...
                sprintf('mustBeStateVector took %.3g s per call', t));
            fprintf('    gjToolbox.mustBeStateVector: %.3f microseconds per call\n', ...
                t * 1e6);
        end

    end

    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tValidatorsAreNotOnAPerStepPath(tc)
            % [COST] Confirms the claim in the specification: validators run
            % per construction, never per step. gjToolbox.Budget - the object
            % that IS on the per-step path - must not call any of them.
            root = fileparts(fileparts(mfilename('fullpath')));
            src = string(fileread(fullfile(root, 'toolbox', '+gjToolbox', ...
                'Budget.m')));
            lines = splitlines(src);
            code = lines(~startsWith(strtrim(lines), "%"));
            hot = code(contains(code, "function count(") | ...
                       contains(code, "obj.Counts(idx)"));
            tc.verifyFalse(any(contains(hot, "mustBe")), ...
                'A validator is being called from the counting hot path.');
        end
    end
end
