function findings = scanHelpConformance(roots)
%SCANHELPCONFORMANCE Check that every source file carries the standard help.
%   Enforces the file-header template of the coding standard: the help block
%   must open with an H1 line naming the function, and must contain the
%   sections a caller needs in order to use the function without reading its
%   body. Functions and classes have different required sections because the
%   template does; everything else (ALGORITHM, EXAMPLE, See also) is reported
%   as a warning rather than a failure, so a missing example never blocks a
%   build while a missing OUTPUTS block does.
%
%   SYNTAX
%     findings = gjToolboxBuild.scanHelpConformance()
%     findings = gjToolboxBuild.scanHelpConformance(roots)
%
%   INPUTS
%     roots  string  [1 x r]  Folders and/or .m files to scan, absolute or
%                             relative to the repository root. Optional;
%                             default "+gjToolbox".
%
%   OUTPUTS
%     findings  table  [f x 4]  One row per non-conforming file, empty when
%                               clean. Variables:
%                                 File      string  path relative to the root
%                                 Kind      string  "function" | "classdef"
%                                 Missing   string  required sections absent
%                                 Warnings  string  recommended ones absent
%
%   ERRORS
%     gjToolboxBuild:scan:noSuchRoot   A requested root is neither file nor folder.
%
%   ALGORITHM
%     The help block is the run of comment lines immediately following the
%     first FUNCTION or CLASSDEF line. Required sections:
%       function : SYNTAX, INPUTS, OUTPUTS, ERRORS
%       classdef : SYNTAX, PROPERTIES, METHODS, ERRORS
%     plus an H1 line of the form "%FUNCTIONNAME One-line summary."
%
%   EXAMPLE
%     f = gjToolboxBuild.scanHelpConformance("+gjToolbox");
%     assert(isempty(f), "help text does not conform");
%
%   See also GJTOOLBOXBUILD.SCANHARDCODEDVERSIONS, GJTOOLBOXBUILD.EXPORTHELPHTML.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    roots (1, :) string = "+gjToolbox"
end

root  = gjToolboxBuild.repoRoot();
files = gjToolboxBuild.listSourceFiles(roots, root);

reqFcn      = ["SYNTAX", "INPUTS", "OUTPUTS", "ERRORS"];
reqClass    = ["SYNTAX", "PROPERTIES", "METHODS", "ERRORS"];
recommended = ["ALGORITHM", "EXAMPLE"];

rows = cell(numel(files), 1);
for i = 1:numel(files)
    [kind, h1, block] = gjToolboxBuild.helpBlock(files(i));
    if kind == "script"
        continue    % scripts (examples, fixtures) are outside the template
    end

    [~, name] = fileparts(files(i));
    if kind == "classdef"
        required = reqClass;
    else
        required = reqFcn;
    end

    missing = required(~arrayfun(@(s) iHasSection(block, s), required));
    if ~startsWith(strtrim(h1), "%" + upper(string(name)) + " ")
        missing = ["H1", missing];                              %#ok<AGROW>
    end

    warns = recommended(~arrayfun(@(s) iHasSection(block, s), recommended));
    if ~any(contains(block, "See also"))
        warns = [warns, "See also"];                            %#ok<AGROW>
    end

    if ~isempty(missing) || ~isempty(warns)
        rel = erase(files(i), string(root) + string(filesep));
        rows{i} = table(rel, string(kind), ...
            string(strjoin(missing, ", ")), string(strjoin(warns, ", ")), ...
            'VariableNames', {'File', 'Kind', 'Missing', 'Warnings'});
    end
end

rows = rows(~cellfun(@isempty, rows));
if isempty(rows)
    findings = table(strings(0, 1), strings(0, 1), strings(0, 1), ...
        strings(0, 1), ...
        'VariableNames', {'File', 'Kind', 'Missing', 'Warnings'});
else
    findings = vertcat(rows{:});
end
end

% -------------------------------------------------------------------------
function tf = iHasSection(block, name)
%IHASSECTION True if the help block contains a section header line.
tf = any(~cellfun(@isempty, regexp(cellstr(block), ...
    ['^\s*%\s+' char(name) '\s*$'], 'once')));
end
