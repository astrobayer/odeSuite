classdef tHelpExamples < matlab.unittest.TestCase
%THELPEXAMPLES Every EXAMPLE section in a help block runs, pasted unchanged.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: what the help text promises
%
%   WHY THIS EXISTS. The readability review (D-313) pasted every help
%   EXAMPLE into a fresh MATLAB and fifteen of them failed: undefined dyn,
%   r0 and v0, a 'TAI' time zone the same help says does not exist, a
%   matrix product of the wrong shape (decision D-315). Nothing ran them:
%   tExamples runs the scripts in examples/, doc_sync compares the reference
%   pages with the help text, and neither executes a help block. An example
%   is the first thing a reader copies; one that fails looks like the
%   reader's mistake.
%
%   THEY ARE DISCOVERED, NOT LISTED. Every function and class file in the
%   public namespace and in gjToolbox.internal is a parameter, so a new file
%   is covered the moment it exists, and a help block without an EXAMPLE
%   section fails tEveryHelpBlockHasAnExample instead of passing silently.
%
%   SYNTAX
%     results = runtests('tHelpExamples')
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
%     The EXAMPLE section is cut out of the help block: the lines after the
%     heading, up to the next section heading, with the comment marker and
%     the example indentation removed. It runs through EVALC inside a local
%     function, so it sees an empty workspace, its printing stays out of the
%     log and a warning it raises on purpose does not reach the run's
%     warning inventory. Figures it opens are invisible and closed. An
%     example that is a classdef body is the one form that cannot run as
%     text: it is written to a temporary folder as the file it names and
%     must then load as a class.
%
%   EXAMPLE
%     runtests('tHelpExamples')
%
%   See also TEXAMPLES, TCONTENTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-04 11:00 UTC by Claude Opus 5.5 (Anthropic).

    properties (TestParameter)
        helpFile = tHelpExamples.discover();
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture({root, ...
                fullfile(root, 'tools'), fullfile(root, 'examples')}));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tHelpExampleRuns(tc, helpFile)
            % [CONTRACT] The EXAMPLE section runs to completion, unchanged
            %   (decision D-315). The oracle is MATLAB itself: an error is
            %   the failure, reported with the example text so the reader
            %   sees what was run.
            code = tHelpExamples.exampleOf(helpFile);
            tc.assertNotEmpty(code, sprintf( ...
                '%s has no EXAMPLE section', helpFile));
            if tHelpExamples.isClassdef(code)
                tc.verifyTrue(iLoadsAsClass(tc, code), sprintf( ...
                    'the classdef EXAMPLE of %s does not load', helpFile));
                return
            end
            visible = get(groot, 'DefaultFigureVisible');
            set(groot, 'DefaultFigureVisible', 'off');
            before = findall(groot, 'Type', 'figure');
            restore = onCleanup(@() iRestoreFigures(visible, before));
            [ok, message] = iRun(code);
            tc.verifyTrue(ok, sprintf( ...
                'the EXAMPLE of %s fails: %s\n--- example ---\n%s', ...
                helpFile, message, code));
            clear restore
        end

        function tEveryHelpBlockHasAnExample(tc)
            % [CONTRACT] Discovery found the namespace, and every file in
            %   it has an EXAMPLE. A discovery over nothing is green over
            %   nothing, the failure the runner exists to catch; 66 files
            %   shipped with an EXAMPLE when this was written.
            names = struct2cell(tHelpExamples.discover());
            tc.verifyGreaterThanOrEqual(numel(names), 66, ...
                'fewer help files were discovered than the toolbox ships');
            missing = names(cellfun(@(n) isempty( ...
                tHelpExamples.exampleOf(n)), names));
            tc.verifyEmpty(missing, sprintf( ...
                'no EXAMPLE section in: %s', strjoin(string(missing), ', ')));
        end
    end

    % =====================================================================
    methods (Static)
        function names = discover()
            %DISCOVER Every file of the namespace, as a qualified name.
            %   A struct, so that each parameter is named after its file.
            here = fileparts(mfilename('fullpath'));
            ns = fullfile(fileparts(here), '+gjToolbox');
            names = struct();
            sets = {ns, 'gjToolbox.', ''; ...
                fullfile(ns, '+internal'), 'gjToolbox.internal.', 'internal_'};
            for s = 1:size(sets, 1)
                listing = dir(fullfile(sets{s, 1}, '*.m'));
                for k = 1:numel(listing)
                    [~, base] = fileparts(listing(k).name);
                    % Contents is no function; optionsEntry is a carried file of
                    % the options standard (D-332), whose example is a template.
                    if strcmp(base, 'Contents') || strcmp(base, 'optionsEntry')
                        continue
                    end
                    names.([sets{s, 3} base]) = [sets{s, 2} base];
                end
            end
        end

        function tf = isClassdef(code)
            %ISCLASSDEF Is the first line that is not a comment a classdef.
            %   An example that is a class body may open with comment lines
            %   saying which file to save it as.
            lines = strtrim(splitlines(string(code)));
            lines = lines(lines ~= "" & ~startsWith(lines, "%"));
            tf = ~isempty(lines) && startsWith(lines(1), "classdef");
        end

        function code = exampleOf(name)
            %EXAMPLEOF The EXAMPLE section of NAME's help, as runnable text.
            %   Empty when the help block has no EXAMPLE section.
            parts = split(string(name), ".");
            here = fileparts(mfilename('fullpath'));
            file = fullfile(fileparts(here), ...
                join("+" + parts(1:end - 1), filesep), parts(end) + ".m");
            lines = splitlines(string(fileread(file)));
            stop = find(~startsWith(strtrim(lines(2:end)), "%"), 1) + 1;
            if isempty(stop)
                stop = numel(lines) + 1;
            end
            help = lines(2:stop - 1);
            first = find(~cellfun(@isempty, regexp(help, ...
                '^%\s{1,4}EXAMPLES?\s*$', 'once')), 1);
            code = "";
            if isempty(first)
                return
            end
            rest = help(first + 1:end);
            heading = ~cellfun(@isempty, regexp(rest, ...
                '^%\s{1,4}(See also|[A-Z][A-Z /-]+$)', 'once'));
            last = find(heading, 1) - 1;
            if isempty(last)
                last = numel(rest);
            end
            body = regexprep(rest(1:last), '^%( {0,5})', '');
            code = strjoin(body, newline);
            code = char(strtrim(code));
        end
    end
end

% =========================================================================
function [ok, message] = iRun(code)
%IRUN Run CODE in this function's own, otherwise empty, workspace.
ok = true;
message = '';
try
    evalc(code);
catch err
    ok = false;
    message = sprintf('%s (%s)', err.message, err.identifier);
end
end

% =========================================================================
function tf = iLoadsAsClass(tc, code)
%ILOADSASCLASS Write a classdef EXAMPLE as its own file and load it.
import matlab.unittest.fixtures.TemporaryFolderFixture
import matlab.unittest.fixtures.PathFixture
% Anchored to a line START, so "classdef" in a leading comment is not read.
tok = regexp(code, '^\s*classdef\s+(?:\([^)]*\)\s*)?(\w+)', 'tokens', ...
    'once', 'lineanchors');
tf = false;
if isempty(tok)
    return
end
folder = tc.applyFixture(TemporaryFolderFixture).Folder;
fid = fopen(fullfile(folder, [tok{1} '.m']), 'w');
fwrite(fid, code);
fclose(fid);
tc.applyFixture(PathFixture(folder));
tf = ~isempty(meta.class.fromName(tok{1}));
end

% =========================================================================
function iRestoreFigures(visible, before)
%IRESTOREFIGURES Close what the example opened; restore the default.
opened = setdiff(findall(groot, 'Type', 'figure'), before);
close(opened);
set(groot, 'DefaultFigureVisible', visible);
end
