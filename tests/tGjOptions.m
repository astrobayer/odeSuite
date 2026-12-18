classdef tGjOptions < matlab.unittest.TestCase
%TGJOPTIONS Tests for the validated, immutable option set.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE DEFAULTS HAVE ONE AUTHORITY and this class reads it rather than
%   restating it. A test that spelled out "Order defaults to 8" would be a
%   second place where the default lives, and the two would disagree the
%   first time one changed.
%
%   SYNTAX
%     results = runtests('tGjOptions')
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
%     None beyond the framework.
%
%   EXAMPLE
%     runtests('tGjOptions', 'Tag', 'contract')
%
%   See also GJTOOLBOX.OPTIONS, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 08:00 UTC by Claude Opus 5 (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fileparts(here)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tDefaultsComeFromOneAuthority(tc)
            % [UNIT] Every property matches gjToolbox.Options.defaults.
            opt = gjToolbox.Options();
            d = gjToolbox.Options.defaults();
            for f = string(fieldnames(d)).'
                tc.verifyEqual(opt.(f), d.(f), sprintf( ...
                    'the constructor and defaults() disagree about %s', f));
            end
        end

        function tCopyWithModification(tc)
            % [UNIT] A template plus an override, and the template intact.
            base = gjToolbox.Options(Order = 10, Step = 5);
            derived = gjToolbox.Options(base, Order = 12);
            tc.verifyEqual(derived.Order, 12);
            tc.verifyEqual(derived.Step, 5, 'AbsTol', 0, ...
                'the template''s other values were not carried');
            tc.verifyEqual(base.Order, 10, ...
                'the template was mutated, so Options is not a value class');
        end

        function tEpochForms(tc)
            % [UNIT] datetime, scalar MJD, two-part MJD and none.
            none = gjToolbox.Options();
            tc.verifyTrue(isnat(none.epochDatetime()));
            fromMjd = gjToolbox.Options(Epoch = 61070.25);
            tc.verifyEqual(hour(fromMjd.epochDatetime()), 6);
            twoPart = gjToolbox.Options(Epoch = [61070, 0.25]);
            tc.verifyEqual(twoPart.epochDatetime(), ...
                fromMjd.epochDatetime(), ...
                'AbsTol', seconds(1e-6));
        end

        function tCorrectorEstimateIsOneForAuto(tc)
            % [UNIT] Predicting the CAP would overstate every budget by
            %   four. With analytic gradients the LEO contraction is about
            %   1e-3 at h = 60 s and "auto" settles on a single pass.
            tc.verifyEqual(gjToolbox.Options( ...
                CorrectorIters = "auto").correctorEstimate(), 1);
            tc.verifyEqual(gjToolbox.Options( ...
                CorrectorIters = 3).correctorEstimate(), 3);
        end

        function tDispShowsOnlyNonDefaults(tc)
            % [UNIT] An option set that says what is unusual about it.
            text = evalc('disp(gjToolbox.Options())');
            tc.verifyTrue(contains(text, 'all defaults'));
            text = evalc('disp(gjToolbox.Options(Order = 12))');
            tc.verifyTrue(contains(text, 'Order'));
            tc.verifyFalse(contains(text, 'Step'), ...
                'a default value was printed');
        end

        function tNamesAreExact(tc)
            % [UNIT] Since D-332 the options come through the common options
            %   engine: a name is matched exactly, and a misspelt one is
            %   refused with the nearest option named (supersedes D-247's
            %   case-insensitive matching). Oracle: the engine's contract.
            ME = tc.caught(@() gjToolbox.Options(order = 10));
            tc.verifyEqual(string(ME.identifier), "gjToolbox:options:unknownName");
            tc.verifySubstring(ME.message, 'Order');
            tc.verifyEqual(gjToolbox.Options(Order = 10, Step = 5).Order, 10);
        end

        function tCenteredIsStoredAsCentred(tc)
            % [UNIT] Both spellings are accepted; one is stored, so every
            %   reader compares against "centred" alone (decision D-249).
            tc.verifyEqual(gjToolbox.Options(Startup = "centered").Startup, ...
                "centred");
            tc.verifyEqual(gjToolbox.Options(Startup = 'Centered').Startup, ...
                "centred");
            tc.verifyEqual(gjToolbox.Options(Startup = "centered"), ...
                gjToolbox.Options(Startup = "centred"));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryDocumentedRefusal(tc)
            % [CONTRACT] Each identifier, fired by its own bad value.
            tc.verifyError(@() gjToolbox.Options(Order = 1), ...
                'gjToolbox:options:order');
            tc.verifyError(@() gjToolbox.Options(Order = 15), ...
                'gjToolbox:options:order');
            tc.verifyError(@() gjToolbox.Options(Order = 8.5), ...
                'gjToolbox:options:order');
            tc.verifyError(@() gjToolbox.Options(Step = 0), ...
                'gjToolbox:options:step');
            tc.verifyError(@() gjToolbox.Options(Step = Inf), ...
                'gjToolbox:options:step');
            tc.verifyError(@() gjToolbox.Options(Startup = "warm"), ...
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(Variational = "phi"), ...
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(Parallel = "inside"), ...
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(CorrectorIters = 0), ...
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(OutputSelection = "some"), ...
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(Nonexistent = 1), ...
                'gjToolbox:options:unknownName');
            tc.verifyError(@() gjToolbox.Options(Events = @(t) t), ...
                'gjToolbox:options:handle');
        end

        function tVerboseIsRefused(tc)
            % [CONTRACT] Verbose belongs to gjToolbox.propagateBatch, and an
            %   option set that accepted it would promise output that a
            %   single arc never prints (decision D-251). Since D-332 it is
            %   refused as any unknown name is (the redirecting message of
            %   D-251 went with the case-insensitive parser).
            tc.verifyError(@() gjToolbox.Options(Verbose = true), ...
                'gjToolbox:options:unknownName');
        end

        function tTheSignatureFileNamesEveryOption(tc)
            % [CONTRACT] Tab completion reads functionSignatures.json, a
            %   second list of the option names. It is compared with
            %   defaults(), the one authority, in both directions (rule R1,
            %   decision D-247), and MATLAB's own validator must accept it.
            file = fullfile(fileparts(fileparts(which('gjToolbox.Options'))), ...
                'resources', 'functionSignatures.json');
            tc.assertTrue(isfile(file), file);
            sig = jsondecode(fileread(file));
            inputs = sig.("gjToolbox_Options").inputs;
            if ~iscell(inputs)
                inputs = num2cell(inputs);
            end
            kinds = cellfun(@(x) string(x.kind), inputs);
            names = cellfun(@(x) string(x.name), inputs);
            listed = sort(names(kinds == "namevalue"));
            known = sort(string(fieldnames(gjToolbox.Options.defaults())));
            tc.verifyEqual(listed(:), known(:), ...
                'functionSignatures.json and Options.defaults disagree');
            messages = validateFunctionSignaturesJSON(file);
            tc.verifyEmpty(messages, 'MATLAB rejects functionSignatures.json');
        end

        function tAStepIsOneStepSize(tc)
            % [CONTRACT] One step size, by the owner's ruling (D-175): a
            %   multi-row or multi-column Step is an error. Each of these
            %   used to be accepted as an [S x 2] schedule, and the run went
            %   at its first step without a word.
            bad = {
                [60 30]                  % a row
                [60; 30]                 % a column
                [60 3600; 30 7200]       % a schedule
                [60 Inf]                 % an open one-row schedule
                zeros(1, 0)              % no step at all
                };
            for c = 1:numel(bad)
                tc.verifyError(@() gjToolbox.Options(Step = bad{c}), ...
                    'gjToolbox:options:step', mat2str(bad{c}));
            end
            for good = [60, -60, 0.5]
                tc.verifyEqual(gjToolbox.Options(Step = good).Step, good);
            end
        end

        function tABadlyShapedOutputIndexIsRefused(tc)
            % [CONTRACT] An index vector names grid nodes: non-negative
            %   integers, strictly increasing, at least one (D-178). Any
            %   numeric array used to be accepted, and then crashed the
            %   planner in MATLAB's own badSwitchExpression.
            bad = {
                zeros(1, 0)        % no node at all
                [0 30 30]          % a repeated node
                [30 0]             % out of order
                [0 1.5]            % not a node
                [-1 0]             % before the arc
                [0 NaN]            % not a number
                [0 30; 60 90]      % not a vector
                };
            for c = 1:numel(bad)
                tc.verifyError(@() gjToolbox.Options( ...
                    OutputSelection = bad{c}), 'gjToolbox:options:value', ...
                    mat2str(bad{c}));
            end
            for good = {[0 30 60], 60, [0; 30; 60]}
                tc.verifyEqual(gjToolbox.Options( ...
                    OutputSelection = good{1}).OutputSelection, good{1});
            end
        end

        function tCorrectorAndBudgetOptionsAreValidated(tc)
            % [CONTRACT] CorrectorTol, MaxCorrectorIters and MaxForceEvals
            %   are refused outside their documented domains (decision
            %   D-286). ORACLE: the help - a positive finite tolerance, a
            %   finite integer cap >= 1, an integer ceiling >= 0 or Inf.
            %   MEASURED before the fix: each value below was accepted;
            %   CorrectorTol = Inf ran one Newton pass in altIrkGauss, 57.5 m
            %   off after an hour; MaxCorrectorIters = 0.5 under "auto" ran
            %   no corrector and reported LteMax = 0; MaxForceEvals = NaN
            %   switched the ceiling off. No tolerance: a refusal is exact.
            for tol = {Inf, 0, -1, NaN, [1e-15 1e-15]}
                tc.verifyError(@() gjToolbox.Options(CorrectorTol = tol{1}), ...
                    'gjToolbox:options:tolerance', ...
                    gjToolbox.valueSummary(tol{1}));
            end
            for m = {0, -1, 0.5, 1.5, NaN, Inf, [2 3]}
                tc.verifyError(@() gjToolbox.Options( ...
                    CorrectorIters = "auto", MaxCorrectorIters = m{1}), ...
                    'gjToolbox:options:value', gjToolbox.valueSummary(m{1}));
            end
            for m = {NaN, -1, 1.5, -Inf, [1 2]}
                tc.verifyError(@() gjToolbox.Options(MaxForceEvals = m{1}), ...
                    'gjToolbox:options:value', gjToolbox.valueSummary(m{1}));
            end
            % A complex or text value is of another class: the engine refuses it
            % before the class's own check (D-332).
            for bad = {{"CorrectorTol", 1e-9i}, {"CorrectorTol", "x"}, ...
                    {"MaxCorrectorIters", 2i}, {"MaxForceEvals", "x"}, ...
                    {"MaxForceEvals", 5i}}
                tc.verifyError(@() gjToolbox.Options(bad{1}{:}), ...
                    'gjToolbox:options:badType', bad{1}{1});
            end
            % The documented good values, the defaults among them.
            tc.verifyEqual(gjToolbox.Options(CorrectorTol = 1e-12) ...
                .CorrectorTol, 1e-12);
            tc.verifyEqual(gjToolbox.Options(MaxCorrectorIters = 1) ...
                .MaxCorrectorIters, 1);
            for m = [0, 10, Inf]
                tc.verifyEqual(gjToolbox.Options(MaxForceEvals = m) ...
                    .MaxForceEvals, m);
            end
        end

        function tOrderItersAndOutputTimesAreRealAndFinite(tc)
            % [CONTRACT] Order and CorrectorIters are real doubles, the
            %   iteration count finite; OutputTimes are finite real times
            %   (decision D-291). ORACLE: the documented domains. MEASURED
            %   before the fix: Order = 8+1i and int8(8), CorrectorIters =
            %   Inf and 2+1i were accepted and failed later inside the run
            %   under foreign identifiers; OutputTimes = NaN or Inf came back
            %   from gjToolbox.propagate as an all-NaN output row. No
            %   tolerance: a refusal is exact.
            for k = {Inf, NaN}
                tc.verifyError(@() gjToolbox.Options(CorrectorIters = k{1}), ...
                    'gjToolbox:options:value', gjToolbox.valueSummary(k{1}));
            end
            for t = {NaN, Inf, -Inf, [0 NaN 60], [10 20; 30 40]}
                tc.verifyError(@() gjToolbox.Options(OutputTimes = t{1}), ...
                    'gjToolbox:options:value', gjToolbox.valueSummary(t{1}));
            end
            % Since D-332 the engine does the class: a complex number or text is
            % gjToolbox:options:badType, and an integer of another numeric class
            % that converts EXACTLY becomes the double (D-291's int8(8) and
            % single(8) no longer reach the run under another class).
            for bad = {{"Order", 8 + 1i}, {"CorrectorIters", 2 + 1i}, ...
                    {"OutputTimes", [10 20i]}, {"OutputTimes", "x"}}
                tc.verifyError(@() gjToolbox.Options(bad{1}{:}), ...
                    'gjToolbox:options:badType', bad{1}{1});
            end
            for k = {int8(8), single(8)}
                o = gjToolbox.Options(Order = k{1});
                tc.verifyClass(o.Order, 'double');
                tc.verifyEqual(o.Order, 8);
            end
            tc.verifyEqual(gjToolbox.Options(CorrectorIters = int8(2)) ...
                .CorrectorIters, 2);
            % The documented good values.
            tc.verifyEqual(gjToolbox.Options(Order = 12).Order, 12);
            tc.verifyEqual(gjToolbox.Options(CorrectorIters = 2) ...
                .CorrectorIters, 2);
            for t = {[], [0 30 60], [0; 30; 60], -45}
                tc.verifyEqual(gjToolbox.Options(OutputTimes = t{1}) ...
                    .OutputTimes, t{1});
            end
        end

        function tZonedEpochIsRefused(tc)
            % [CONTRACT] MATLAB has no TAI zone; a zone means a civil scale.
            tc.verifyError(@() gjToolbox.Options( ...
                Epoch = datetime(2026, 3, 1, 'TimeZone', 'UTC')), ...
                'gjToolbox:options:epoch');
        end

        function tImmutability(tc)
            % [CONTRACT] A Solution stores the options that produced it.
            opt = gjToolbox.Options();
            tc.verifyError(@() setOrder(opt), ...
                'MATLAB:class:SetProhibited');

            function setOrder(o)
                o.Order = 12;
            end
        end
    end

    methods (Access = private)
        function ME = caught(tc, f)
            % The exception F throws; the test fails when it throws none.
            ME = MException('tGjOptions:none', 'nothing was thrown');
            try
                f();
            catch ME
            end
            tc.verifyNotEqual(string(ME.identifier), "tGjOptions:none", ...
                "nothing was thrown");
        end
    end
end
