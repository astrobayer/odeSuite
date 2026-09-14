classdef tGjOptions < matlab.unittest.TestCase
%TGJOPTIONS Tests for gjToolbox.Options.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools')}));
        end
    end

    methods (Test, TestTags = {'unit'})

        function tDefaultsAreTheDocumentedOnes(tc)
            % [UNIT] Every property equals the value defaults() states; Step
            % is the one option without a default and is required.
            d = gjToolbox.Options.defaults();
            opts = gjToolbox.Options(Step = 5);
            names = fieldnames(d);
            for i = 1:numel(names)
                if names{i} == "Step"
                    continue
                end
                tc.verifyEqual(opts.(names{i}), d.(names{i}), names{i});
                tc.verifyTrue(opts.isDefault(names{i}), names{i});
            end
            tc.verifyEqual(opts.Step, 5);
            tc.verifyFalse(opts.isDefault("Step"));
            tc.verifyEqual(opts.Order, 8);
            tc.verifyEqual(opts.CorrectorIters, "auto");
            tc.verifyEqual(opts.CorrectorTol, 8 * eps);
            tc.verifyError(@() gjToolbox.Options(), 'gjToolbox:options:step');
        end

        function tCopyWithModificationLeavesTheBaseUntouched(tc)
            % [UNIT] Options(base, Name = Value) carries every other option
            % from the base and changes only the named one; the base is a
            % value and does not move.
            base = gjToolbox.Options(Step = [5 3600; 30 Inf], Order = 10, ...
                Startup = "onesided", OutputTimes = [10 20]);
            mod = gjToolbox.Options(base, Order = 12, Verbose = true);
            tc.verifyEqual(mod.Order, 12);
            tc.verifyTrue(mod.Verbose);
            tc.verifyEqual(mod.Step, base.Step);
            tc.verifyEqual(mod.Startup, "onesided");
            tc.verifyEqual(mod.OutputTimes, [10 20]);
            tc.verifyEqual(base.Order, 10);
            tc.verifyFalse(base.Verbose);
            % char and column forms are normalised to string and row
            c = gjToolbox.Options(Step = 5, Startup = 'seeded', ...
                Restarts = [100; 200], ...
                CorrectorIters = 2);
            tc.verifyClass(c.Startup, 'string');
            tc.verifyEqual(c.Restarts, [100 200]);
            tc.verifyEqual(c.CorrectorIters, 2);
        end

        function tDisplayShowsOnlyNonDefaults(tc)
            % [UNIT] display prints the changed options and nothing else;
            % an all-default set says so.
            txt = evalc('gjToolbox.Options(Step = 5, Order = 10).display()');
            tc.verifyTrue(contains(txt, 'Order'));
            tc.verifyTrue(contains(txt, 'Step'));
            tc.verifyFalse(contains(txt, 'Startup'));
            tc.verifyFalse(contains(txt, 'CorrectorTol'));
            % Step is never a default, so "all defaults" is unreachable
            % through the constructor: assert the branch through isDefault
            opts = gjToolbox.Options(Step = 5);
            tc.verifyTrue(all(cellfun(@(n) opts.isDefault(n), ...
                setdiff(fieldnames(gjToolbox.Options.defaults()), {'Step'}))));
            tc.verifyError(@() opts.isDefault("NoSuchOption"), ...
                'gjToolbox:options:invalid');
        end

    end

    methods (Test, TestTags = {'contract'})

        function tEveryDocumentedInvalidValueRaises(tc)
            % [CONTRACT] One representative violation per option raises
            % gjToolbox:options:invalid; the three combinations raise
            % gjToolbox:options:combination; an unknown name is MATLAB's.
            zoned = datetime(2026, 1, 1, 'TimeZone', 'UTC');
            bad = { ...
                "Order", 15; "Order", 7.5; "Step", -5; "Step", [5 100; 10 50]; ...
                "Step", [5 Inf; 10 Inf]; "Epoch", zoned; "Epoch", NaN; ...
                "Startup", "sideways"; "CorrectorIters", 0; ...
                "CorrectorIters", "always"; "MaxCorrectorIters", 0; ...
                "CorrectorTol", -1; "Variational", "everything"; ...
                "EstimateError", 1; "SmoothnessMonitor", "yes"; "Events", 3; ...
                "OutputTimes", [1 NaN]; "OutputSelection", "some"; ...
                "OutputSelection", [1.5 2]; "OutputFcn", "f"; "MaxForceEvals", 0; ...
                "Restarts", Inf; "Parallel", "on"; "Verbose", 2};
            for i = 1:size(bad, 1)
                args = [{'Step', 5}, {char(bad{i, 1}), bad{i, 2}}];
                tc.verifyError(@() gjToolbox.Options(args{:}), ...
                    'gjToolbox:options:invalid', ...
                    sprintf('%s = %s', bad{i, 1}, gjToolbox.valueSummary(bad{i, 2})));
            end
            tc.verifyError(@() gjToolbox.Options(Step = 5, Variational = "params"), ...
                'gjToolbox:options:combination');
            tc.verifyError(@() gjToolbox.Options(Step = 5, CorrectorIters = 5, ...
                MaxCorrectorIters = 4), 'gjToolbox:options:combination');
            tc.verifyError(@() gjToolbox.Options(Step = 5, Parallel = "batch", ...
                OutputFcn = @(t, r, v, a) false), 'gjToolbox:options:combination');
            tc.verifyError(@() gjToolbox.Options(5, Step = 5), ...
                'gjToolbox:options:invalid');
            tc.verifyError(@() gjToolbox.Options(Step = 5, Colour = "blue"), ...
                'MATLAB:TooManyInputs');            % the arguments block's own refusal
            % valid edge values are accepted
            ok = gjToolbox.Options(Step = [5 3600; 30 7200; 60 Inf], Order = 14, ...
                Epoch = [61100 0.25], OutputSelection = [0 10 20], ...
                MaxForceEvals = 100, Events = @(t, r, v) deal(r(3), 0, 1));
            tc.verifyEqual(ok.Order, 14);
        end

        function tImmutability(tc)
            % [CONTRACT] Assigning a property after construction is refused
            % by the language (SetAccess = immutable).
            opts = gjToolbox.Options(Step = 5);
            tc.verifyError(@() iAssign(opts), 'MATLAB:class:SetProhibited');
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.Options'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:options:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end
end

function iAssign(opts)
%IASSIGN Try to change an immutable option.
opts.Order = 10;                                                   %#ok<NASGU>
end
