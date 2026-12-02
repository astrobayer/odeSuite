classdef tContents < matlab.unittest.TestCase
%TCONTENTS The namespace index, checked against the namespace.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: what "help gjToolbox" prints
%
%   WHY AN INDEX NEEDS A TEST AT ALL. Contents.m is the only file in the
%   toolbox whose entire content is a claim about OTHER files, and nothing
%   fails when it stops being true. A function added without a line here is
%   invisible to "help gjToolbox"; a function renamed leaves a line pointing
%   at nothing; a summary edited in the source leaves this one describing the
%   old behaviour. Every one of those is silent (decision D-225).
%
%   THE SUMMARY MUST BE A PREFIX OF THE H1, NOT EQUAL TO IT. A Contents line
%   has to fit one line, and some H1 lines do not, so the generator truncates
%   at a word boundary. Asserting equality would force the H1 lines to be
%   short; asserting a PREFIX lets the index be shortened and still forbids it
%   being invented, which is the property that matters.
%
%   SYNTAX
%     results = runtests('tContents')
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
%     The index is parsed back out of Contents.m and compared with the folder
%     listing and with each file's own first help line.
%
%   EXAMPLE
%     runtests('tContents')
%
%   See also TCONTRACTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 15:00 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture({fullfile(root, 'toolbox'), ...
                fullfile(root, 'tools')}));
            tc.applyFixture(PathFixture(here));
        end
    end

    methods (Static)
        function [names, summaries, file] = indexOf(folder)
            %INDEXOF The entries a Contents.m lists, in order.
            %   FOLDER is the namespace folder below toolbox/, by default
            %   the public one.
            arguments
                folder (1, 1) string = fullfile("+gjToolbox")
            end
            here = fileparts(mfilename('fullpath'));
            file = fullfile(fileparts(here), 'toolbox', folder, 'Contents.m');
            lines = string(splitlines(fileread(file)));
            tok = regexp(lines, '^%   (\w+)\s\s+(\S.*)$', 'tokens', 'once');
            keep = ~cellfun(@isempty, tok);
            tok = tok(keep);
            names = string(cellfun(@(t) t{1}, tok, 'UniformOutput', false));
            summaries = string(cellfun(@(t) t{2}, tok, ...
                'UniformOutput', false));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryShippedFunctionIsListedExactlyOnce(tc)
            % [CONTRACT] The index and the namespace hold the same set. A
            % function added without a line here never appears in
            % "help gjToolbox", and a line left behind by a rename points at
            % nothing - both silent without this.
            [names, ~, file] = tContents.indexOf();
            tc.verifyTrue(isfile(file), 'Contents.m must exist');
            here = fileparts(mfilename('fullpath'));
            d = dir(fullfile(fileparts(here), 'toolbox', '+gjToolbox', '*.m'));
            shipped = setdiff(string(erase({d.name}, '.m')), "Contents");
            tc.verifyEqual(sort(names(:)), sort(shipped(:)), sprintf( ...
                ['listed but not shipped: %s\nshipped but not listed: %s'], ...
                strjoin(setdiff(names, shipped), ', '), ...
                strjoin(setdiff(shipped, names), ', ')));
            tc.verifyEqual(numel(unique(names)), numel(names), ...
                'no function may be listed twice');
        end

        function tEverySummaryIsTheFunctionsOwnFirstHelpLine(tc)
            % [CONTRACT] The index describes the code rather than something
            % someone once believed about it. A summary edited in the source
            % leaves this file describing the old behaviour, and nothing else
            % in the suite reads both.
            [names, summaries] = tContents.indexOf();
            here = fileparts(mfilename('fullpath'));
            for k = 1:numel(names)
                file = fullfile(fileparts(here), 'toolbox', '+gjToolbox', ...
                    names(k) + ".m");
                [~, h1] = gjToolboxBuild.helpBlock(file);
                body = strtrim(erase(string(h1), "%"));
                body = strtrim(extractAfter(body, strlength(names(k))));
                tc.verifyTrue(startsWith(body, summaries(k)), sprintf( ...
                    ['%s: the index says "%s"\n   the H1 says "%s"'], ...
                    names(k), summaries(k), body));
            end
        end

        function tTheIndexIsWhatHelpPrints(tc)
            % [CONTRACT] The file is in the place that makes it the
            % namespace's help. v1.8 put its Contents.m where "help" could
            % not find it at all, which is the failure this location exists
            % to avoid - so the location is asserted rather than assumed.
            here = fileparts(mfilename('fullpath'));
            tc.verifyTrue(isfile(fullfile(fileparts(here), 'toolbox', ...
                '+gjToolbox', 'Contents.m')), ...
                'Contents.m belongs in the namespace folder');
            text = help('gjToolbox');
            tc.verifyNotEmpty(strtrim(text), ...
                'help gjToolbox must print something');
            tc.verifyTrue(contains(text, "Gauss-Jackson Toolbox"), ...
                'and it must be this index');
            tc.verifyTrue(contains(text, "propagate"), ...
                'which names the entry point');
        end

        function tTheInternalIndexListsEveryKernel(tc)
            % [CONTRACT] gjToolbox.internal has its own index under the same
            %   two rules - every function once, each summary its own H1 -
            %   so "help gjToolbox.internal" cannot drift from the kernels
            %   it describes (decision D-257).
            folder = fullfile("+gjToolbox", "+internal");
            [names, summaries, file] = tContents.indexOf(folder);
            tc.assertTrue(isfile(file), 'the internal index must exist');
            d = dir(fullfile(fileparts(file), '*.m'));
            shipped = setdiff(string(erase({d.name}, '.m')), "Contents");
            tc.verifyEqual(sort(names(:)), sort(shipped(:)), sprintf( ...
                'listed but not present: %s\npresent but not listed: %s', ...
                strjoin(setdiff(names, shipped), ', '), ...
                strjoin(setdiff(shipped, names), ', ')));
            for k = 1:numel(names)
                [~, h1] = gjToolboxBuild.helpBlock(fullfile( ...
                    fileparts(file), names(k) + ".m"));
                body = strtrim(erase(string(h1), "%"));
                body = strtrim(extractAfter(body, strlength(names(k))));
                tc.verifyTrue(startsWith(body, summaries(k)), sprintf( ...
                    '%s: the index says "%s"\n   the H1 says "%s"', ...
                    names(k), summaries(k), body));
            end
            tc.verifyTrue(contains(help('gjToolbox.internal'), ...
                "COMPATIBILITY"), 'help gjToolbox.internal prints this index');
        end

        function tTheExamplesUseOnlyThePublicNamespace(tc)
            % [CONTRACT] The examples are what a user copies, so they call
            %   the interface and never gjToolbox.internal (decision D-257).
            here = fileparts(mfilename('fullpath'));
            d = dir(fullfile(fileparts(here), 'examples', '*.m'));
            tc.assertNotEmpty(d, 'no examples found');
            offenders = strings(1, 0);
            for k = 1:numel(d)
                text = fileread(fullfile(d(k).folder, d(k).name));
                if contains(text, "gjToolbox.internal")
                    offenders(end + 1) = string(d(k).name); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(offenders, sprintf( ...
                'examples calling gjToolbox.internal: %s', ...
                strjoin(offenders, ', ')));
        end
    end
end
