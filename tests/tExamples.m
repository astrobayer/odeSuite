classdef tExamples < matlab.unittest.TestCase
%TEXAMPLES Every shipped example runs, end to end, on every gate run.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHY THIS EXISTS. Examples are documentation that can be WRONG in a way
%   prose cannot: they can stop running. An example that no longer runs is
%   worse than no example, because it is the first thing a new user tries
%   and the failure looks like their mistake. Running them on every gate run
%   is the only way that claim stays true.
%
%   THEY ARE DISCOVERED, NOT LISTED. A new example is covered the moment it
%   is added, with no test to remember to update - which is the failure mode
%   a hard-coded list has.
%
%   SYNTAX
%     results = runtests('tExamples')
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
%     Each script is run with its console output captured, so a passing gate
%     stays readable and so a warning an example raises deliberately does
%     not leak into the run's warning inventory.
%
%   EXAMPLE
%     runtests('tExamples')
%
%   See also GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        exampleFile = tExamples.discover();
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(fullfile(root, 'examples')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tExampleRuns(tc, exampleFile)
            % [UNIT] The script runs to completion and prints something.
            %   "Prints something" is not decoration: an example that
            %   silently does nothing would pass a bare run check, and an
            %   example that prints nothing is not an example.
            text = evalc(exampleFile);
            tc.verifyGreaterThan(strlength(text), 0, sprintf( ...
                '%s produced no output', exampleFile));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryExampleIsDiscovered(tc)
            % [CONTRACT] The folder is not empty and the count is stated.
            %   A discovery-based test over an empty folder reports green
            %   over nothing, which is the silent failure the whole runner
            %   exists to catch.
            names = tExamples.discover();
            tc.verifyGreaterThanOrEqual(numel(names), 9, ...
                'fewer examples were discovered than the toolbox ships');
        end

        function tEachExampleStatesItsPlaceInTheSetCorrectly(tc)
            % [CONTRACT] Every page ends its preamble with "example N of M".
            %   THE COUNT IS WRITTEN IN AS MANY PLACES AS THERE ARE PAGES,
            %   so adding one falsifies every other page at once and
            %   nothing notices: the scripts still run, so tExampleRuns
            %   stays green. Adding the tenth page found all nine saying
            %   "of 9" (decision D-228). The set of N must be exactly
            %   1..M with M the discovered count, which catches a
            %   duplicated number and a gap as well as a stale total.
            here = fileparts(mfilename('fullpath'));
            listing = dir(fullfile(fileparts(here), 'examples', ...
                'gjExample*.m'));
            stated = zeros(1, numel(listing));
            totals = zeros(1, numel(listing));
            for k = 1:numel(listing)
                text = string(fileread(fullfile(listing(k).folder, ...
                    listing(k).name)));
                tok = regexp(text, ...
                    '% Gauss-Jackson Toolbox example (\d+) of (\d+)\.', ...
                    'tokens', 'once');
                tc.assertNotEmpty(tok, sprintf( ...
                    '%s states no place in the set', listing(k).name));
                stated(k) = str2double(tok(1));
                totals(k) = str2double(tok(2));
            end
            tc.verifyEqual(unique(totals), numel(listing), sprintf( ...
                'the pages claim a total of %s; %d were discovered', ...
                strjoin(string(unique(totals)), '/'), numel(listing)));
            tc.verifyEqual(sort(stated), 1:numel(listing), ...
                'the numbers must be 1..M with no gap and no repeat');
        end
    end

    % =====================================================================
    methods (Static)
        function names = discover()
            %DISCOVER Every examples/gjExample*.m, as script names.
            here = fileparts(mfilename('fullpath'));
            listing = dir(fullfile(fileparts(here), 'examples', ...
                'gjExample*.m'));
            names = cell(1, numel(listing));
            for k = 1:numel(listing)
                [~, base] = fileparts(listing(k).name);
                names{k} = base;
            end
            if isempty(names)
                names = {'noExamplesFound'};
            end
        end
    end
end
