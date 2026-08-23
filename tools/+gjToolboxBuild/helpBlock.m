function [kind, h1, block] = helpBlock(file)
%HELPBLOCK Extract the leading help block of a MATLAB source file.
%   Single point of access for help-text parsing: the conformance scanner and
%   the HTML documentation generator must agree exactly on what "the help
%   text" is, otherwise a file can pass the check and still produce an empty
%   doc page. Only the block MATLAB itself would show for HELP is returned -
%   the run of comment lines immediately after the declaration - so the
%   provenance footer, separated by a blank line, is excluded.
%
%   SYNTAX
%     [kind, h1, block] = gjToolboxBuild.helpBlock(file)
%
%   INPUTS
%     file  string  [1 x 1]   Path of a .m file.
%
%   OUTPUTS
%     kind   string  [1 x 1]  "function", "classdef" or "script".
%     h1     string  [1 x 1]  The H1 line, raw, including its per cent sign;
%                             "" if the file has no help block.
%     block  string  [b x 1]  All help lines, raw, including per cent signs.
%
%   ERRORS
%     gjToolboxBuild:help:noSuchFile   FILE does not exist.
%
%   ALGORITHM
%     Skips leading blank and comment lines to find the declaration, then
%     collects the contiguous comment run that follows it.
%
%   EXAMPLE
%     [kind, h1] = gjToolboxBuild.helpBlock("toolbox/+gjToolbox/versionInfo.m");
%
%   See also GJTOOLBOXBUILD.SCANHELPCONFORMANCE, GJTOOLBOXBUILD.EXPORTHELPHTML.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    file (1, 1) string
end

if ~isfile(file)
    error('gjToolboxBuild:help:noSuchFile', 'No such file: %s', file);
end

lines = readlines(file);
kind  = "script";
h1    = "";
block = strings(0, 1);

decl = 0;
for k = 1:numel(lines)
    s = strtrim(lines(k));
    if s == "" || startsWith(s, "%")
        continue
    end
    if startsWith(s, "classdef")
        kind = "classdef";
        decl = k;
    elseif startsWith(s, "function")
        kind = "function";
        decl = k;
    end
    break
end

if decl == 0
    return
end

first = decl + 1;
last  = first - 1;
for k = first:numel(lines)
    if startsWith(strtrim(lines(k)), "%")
        last = k;
    else
        break
    end
end

if last >= first
    block = lines(first:last);
    h1    = block(1);
end
end
