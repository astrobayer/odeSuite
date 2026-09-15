classdef tGjOptions < matlab.unittest.TestCase
%TGJOPTIONS Tests for the validated, immutable option set.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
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
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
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

        function tSegmentTableAndFirstStep(tc)
            % [UNIT] A scalar step and a segment schedule.
            scalarStep = gjToolbox.Options(Step = 30);
            tc.verifyEqual(scalarStep.firstStep(), 30);
            tc.verifyEqual(scalarStep.segmentTable(), [30 Inf]);
            segmented = gjToolbox.Options(Step = [5 1800; 30 Inf]);
            tc.verifyEqual(segmented.firstStep(), 5);
            tc.verifySize(segmented.segmentTable(), [2 2]);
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
            tc.verifyFalse(contains(text, 'Verbose'), ...
                'a default value was printed');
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
                'gjToolbox:options:value');
            tc.verifyError(@() gjToolbox.Options(Events = @(t) t), ...
                'gjToolbox:options:handle');
        end

        function tABadlyShapedStepScheduleIsRefused(tc)
            % [CONTRACT] What a schedule means on its own (D-172): row i
            %   governs the steps after row i-1's end time, up to and
            %   including its own. Each of these used to be accepted, and
            %   then ignored with the rest of the schedule.
            bad = {
                [60 3600; -30 7200]      % steps of both signs
                [60 7200; 30 3600]       % end times out of order
                [60 3600; 30 3600]       % a repeated end time
                [60 NaN]                 % no end time at all
                [60 Inf; 30 7200]        % an open row before the last
                [-60 -3600; -30 -1800]   % backward steps, forward end times
                };
            for c = 1:numel(bad)
                tc.verifyError(@() gjToolbox.Options(Step = bad{c}), ...
                    'gjToolbox:options:step', mat2str(bad{c}));
            end
            for good = {[5 1800; 30 Inf], [-60 -3600; -30 -7200], ...
                    [-60 -3600; -30 Inf]}
                tc.verifyWarningFree(@() gjToolbox.Options(Step = good{1}));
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
end
