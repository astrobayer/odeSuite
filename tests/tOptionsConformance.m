classdef tOptionsConformance < matlab.unittest.TestCase
%TOPTIONSCONFORMANCE  Every public function of the toolbox follows the options standard.
%
%   DESCRIPTION
%     Carried word for word by every astrobayer toolbox, like the engine and
%     tOptionsEngine, and therefore without a toolbox's version stamp. It
%     reads the toolbox's source (the package that tests/optionsFront.m
%     names) and fails when a public function departs from the rules of
%     ci-admin docs/OPTIONS_STANDARD.md:
%       R1  a public function declares a name-value option in its own
%           arguments block, or parses options with inputParser, instead of
%           taking them through the engine (unless tests/optionsExempt.txt
%           names it with a reason);
%       R3  a target named in a function has no schema, or a schema has no
%           function that uses it;
%       R4  the common files (optionsEngine.m, optionsEntry.m,
%           tOptionsEngine.m) differ from the pinned originals;
%       R6  a converted function checks one of its options again with a
%           MATLAB validator (mustBe*), which would raise MATLAB's identifier;
%       R7  the help of a converted function does not name one of its options;
%       R8  a function of the package prints on screen other than through
%           +<toolbox>/+internal/logbook.m (fprintf to the screen, disp,
%           display), or a function that calls logbook takes options whose
%           target lacks FileID or ShowOnScreen.
%     Change this file in ONE place (ci-admin options/) and copy it.
%
%       results = runtests("tOptionsConformance")
%
%   THE EXEMPTION FILE  tests/optionsExempt.txt (the toolbox's own)
%     One entry per line, "#" starts a comment:
%       function <name> <reason>    a public function (package-relative,
%                                   dots: "kernel.partials") that keeps its
%                                   arguments block; the reasons the standard
%                                   admits are a per-epoch kernel
%       target <name> <reason>      a registry target no function names
%                                   (e.g. used only through another front)
%       print <name> <reason>       a file of the package (relative to it,
%                                   dots, private/ and +internal/ included:
%                                   "private.drawTable") that may print on
%                                   screen itself (R8)
%
%   Created:  2026-12-18
%   Author:   Matthias Weigelt with support of Anthropic Claude
%             (Claude Opus 5.5, 2026-12-18 19:40 UTC). Version 1.0.0.
%   1.1.0 (2026-12-19 01:55 UTC, Claude Opus 5.5): in a classdef file the local
%             data functions past the class (dataArguments...) are no public
%             method (R1), and a method's options are looked for in the help
%             of that method as well as the class's (R7) - lsqvce verdict,
%             Results.
%   1.1.1 (2026-12-19 02:30 UTC, Claude Opus 5.5): the exemption reader no longer
%             assigns its loop variable (Code Analyzer FXSETA, referenceSystem CI).
%   1.2.0 (2026-12-19 02:50 UTC, Claude Opus 5.5): a classdef file at the
%             repository root beside the package (shAnalysis's shCoefficients,
%             shSeries, shClimatology) is a public unit like a file below the
%             package; its targets were reported as named by no function (R3).
%             Function files at the root (setup_, runTest_) stay outside.
%   1.3.0 (2026-12-21, Claude Opus 5.5): R8, messaging (the owner, 21-Dec-2026:
%             "Adopt for all messaging in all repos the attached function";
%             FileID and ShowOnScreen options of every function that prints);
%             logbook.m and tLogbook.m are pinned common files.

    properties (Constant)
        % SHA-256 of the common files, line ends normalised to LF, trailing
        % blank lines dropped (ci-admin options/PINS.txt). Change ONLY with
        % the originals, in every toolbox at once.
        EngineSha256 = "71336f3b5f64bc43a999b90fa797d942fa77f11beefbb964a7043f18a5f84492"
        EntrySha256 = "f0a4c1e30a9cd937f0d606cc2a7ea5442b3383a5d9bfa3903cdc19600ae493f0"
        EngineTestSha256 = "3786b2525bfb26f913543d2e043bccbb14729b498176006a92a8440a9bb1c80b"
        LogbookSha256 = "0c936c5ae4be3805c353e710d03f25dd9a3d60f2e2301f1e1418f81aa79fe54f"
        LogbookTestSha256 = "b12c96ff2ed1d8dfd4ebb96f6b68de499d946678ef1a686e3cadff99ce44af60"
    end

    properties
        Front     % tests/optionsFront.m: fn, engine, prefix
        Root      % the repository root
        Package   % the package folder, +<toolbox>
        Units     % one struct per public function file (see iUnits)
        Exempt    % struct: functions, targets (string)
    end

    methods (TestClassSetup)
        function setUp(tc)
            tc.Front = optionsFront();
            tc.Package = string(fileparts(fileparts(tc.Front.engine)));
            tc.Root = string(fileparts(tc.Package));
            tc.Units = iUnits(tc.Package);
            tc.Exempt = iExempt(fullfile(tc.Root, "tests", "optionsExempt.txt"));
        end
    end

    methods (Test)

        function tTheCommonFilesAreThePinnedOnes(tc)
            % R4: no drift between toolboxes.
            files = [fullfile(tc.Package, "private", "optionsEngine.m"), ...
                fullfile(tc.Package, "+internal", "optionsEntry.m"), ...
                fullfile(tc.Root, "tests", "tOptionsEngine.m"), ...
                fullfile(tc.Package, "+internal", "logbook.m"), ...
                fullfile(tc.Root, "tests", "tLogbook.m")];
            pins = [tc.EngineSha256, tc.EntrySha256, tc.EngineTestSha256, ...
                tc.LogbookSha256, tc.LogbookTestSha256];
            for k = 1:numel(files)
                tc.assertTrue(isfile(files(k)), files(k) + " is missing");
                tc.verifyEqual(iSha256(files(k)), pins(k), files(k) + " differs from the " + ...
                    "common original; copy it from ci-admin options/, never edit a copy");
            end
        end

        function tEveryOptionGoesThroughTheEngine(tc)
            % R1: no public function declares a name-value option itself.
            bad = strings(0, 1);
            for u = tc.Units
                if any(u.name == tc.Exempt.functions)
                    continue
                end
                if ~isempty(u.nameValue)
                    bad(end + 1, 1) = u.name + ": " + strjoin(u.nameValue, ", "); %#ok<AGROW>
                end
                if u.parser
                    bad(end + 1, 1) = u.name + ": inputParser"; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, "these public functions take options outside the engine " + ...
                "(R1):" + newline + strjoin(bad, newline));
        end

        function tTheExemptionsAreCurrent(tc)
            % An exemption names a public function that still has name-value options.
            names = [tc.Units.name];
            for f = tc.Exempt.functions
                tc.verifyTrue(any(f == names), "optionsExempt.txt names " + f + ...
                    ", which is no public function of the toolbox");
            end
        end

        function tEveryTargetHasAFunctionAndEveryFunctionATarget(tc)
            % R3: the targets named in the source exist, and each exists for a reason.
            targets = tc.Front.fn();
            used = unique([tc.Units.targets]);
            for t = used
                tc.verifyTrue(any(t == targets), "a function names the options target """ + ...
                    t + """, which the front does not know");
            end
            notFront = tc.Units(~ismember([tc.Units.name], ["optionSet" "options"]));
            source = strjoin(arrayfun(@(u) string(fileread(u.file)), notFront), newline);
            source = source + newline + iPrivateSource(tc.Package);
            for t = targets
                if any(t == tc.Exempt.targets)
                    continue
                end
                quoted = contains(source, """" + t + """") || contains(source, "'" + t + "'");
                tc.verifyTrue(quoted, "the options target """ + t + """ is named by no " + ...
                    "function of the toolbox (R3); remove it or list it in optionsExempt.txt");
            end
        end

        function tNoOptionIsCheckedAgainByAValidator(tc)
            % R6: an option's error is the engine's, never MATLAB's.
            bad = strings(0, 1);
            for u = tc.Units(~arrayfun(@(u) isempty(u.targets), tc.Units))
                text = string(fileread(u.file));
                vars = regexp(text, "^\s*\[?\s*(\w+)[^=\n]*=\s*[\w.]*optionsEntry\(", ...
                    "tokens", "lineanchors");
                vars = unique(cellfun(@(c) string(c{1}), vars));
                hit = strings(1, 0);
                for v = reshape(vars, 1, [])
                    hit = [hit, regexp(text, "mustBe\w*\(\s*" + v + "\.\w+", "match")]; %#ok<AGROW>
                end
                if ~isempty(hit)
                    bad(end + 1, 1) = u.name + ": " + strjoin(unique(hit), ", "); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, "options checked again by a MATLAB validator (R6):" + ...
                newline + strjoin(bad, newline));
        end

        function tEveryMessageGoesThroughTheLogbook(tc)
            % R8: no file of the package prints on screen itself; logbook.m does.
            bad = strings(0, 1);
            for f = iPackageFiles(tc.Package)
                if any(f.name == tc.Exempt.prints)
                    continue
                end
                hits = iScreenOutput(string(fileread(f.file)));
                if ~isempty(hits)
                    bad(end + 1, 1) = f.name + ": " + strjoin(hits, " | "); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, "screen output outside logbook (R8); print through " + ...
                "<toolbox>.internal.logbook(msg, options.FileID, options.ShowOnScreen):" + ...
                newline + strjoin(bad, newline));
        end

        function tEveryPrintingFunctionTakesFileIDAndShowOnScreen(tc)
            % R8: a function that calls logbook gives its caller the two options.
            bad = strings(0, 1);
            targets = tc.Front.fn();
            for u = tc.Units(~arrayfun(@(u) isempty(u.targets), tc.Units))
                text = regexprep(string(splitlines(fileread(u.file))), "%.*$", "");
                if ~any(contains(text, ".internal.logbook("))
                    continue
                end
                for t = u.targets(ismember(u.targets, targets))
                    T = tc.Front.fn(t, "-doc");
                    missing = setdiff(["FileID" "ShowOnScreen"], string(T.Name));
                    if ~isempty(missing)
                        bad(end + 1, 1) = u.name + " (" + t + "): " + ...
                            strjoin(missing, ", "); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, "functions that print without the options FileID and " + ...
                "ShowOnScreen (R8):" + newline + strjoin(bad, newline));
        end

        function tThePrintExemptionsAreCurrent(tc)
            % A print exemption names a file of the package.
            names = [iPackageFiles(tc.Package).name];
            for f = tc.Exempt.prints
                tc.verifyTrue(any(f == names), "optionsExempt.txt exempts " + f + ...
                    " from R8, which is no file of the package");
            end
        end

        function tTheHelpNamesEveryOption(tc)
            % R7: the help is the documentation; it names every option of its target.
            bad = strings(0, 1);
            targets = tc.Front.fn();
            for u = tc.Units(~arrayfun(@(u) isempty(u.targets), tc.Units))
                classText = string(help(u.qualified));
                for t = u.targets(ismember(u.targets, targets))   % unknown ones: R3
                    text = classText;
                    if contains(t, "_")                % Class_method: the method's own help
                        text = text + newline + string(help(u.qualified + "." + ...
                            extractAfter(t, "_")));
                    end
                    T = tc.Front.fn(t, "-doc");
                    top = T.Name(~contains(T.Name, "."));
                    missing = top(~arrayfun(@(n) ~isempty(regexp(text, "\<" + n + "\>", ...
                        "once")), top));
                    if ~isempty(missing)
                        bad(end + 1, 1) = u.name + " (" + t + "): " + ...
                            strjoin(missing', ", "); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, "options the help does not name (R7):" + newline + ...
                strjoin(bad, newline));
        end

    end
end

% ------------------------------------------------------------------ reading the source

function units = iUnits(package)
% One entry per public .m file below the package (not in private/ or +internal/),
% and one per classdef file at the repository root beside the package.
files = dir(fullfile(package, "**", "*.m"));
rootFiles = dir(fullfile(fileparts(package), "*.m"));
for k = 1:numel(rootFiles)
    code = string(fileread(fullfile(rootFiles(k).folder, rootFiles(k).name)));
    if any(~cellfun(@isempty, regexp(cellstr(splitlines(code)), "^\s*classdef\>", ...
            "once")))
        files(end + 1) = rootFiles(k); %#ok<AGROW>
    end
end
units = struct("file", {}, "name", {}, "qualified", {}, "nameValue", {}, "parser", {}, ...
    "targets", {});
top = string(fileparts(package));
for k = 1:numel(files)
    file = string(fullfile(files(k).folder, files(k).name));
    rel = extractAfter(file, strlength(top) + 1);
    parts = split(rel, filesep)';
    if any(parts == "private") || any(parts == "+internal")
        continue
    end
    if any(startsWith(parts(1:end - 1), "@"))
        cls = parts(startsWith(parts, "@"));
        if extractBefore(parts(end), ".m") ~= extractAfter(cls(1), 1)
            continue                             % a method file of an @-folder class
        end
        parts(startsWith(parts, "@")) = [];
    end
    stem = extractBefore(parts(end), ".m");
    if stem == "Contents"
        continue
    end
    pkgs = extractAfter(parts(1:end - 1), 1);
    text = string(fileread(file));
    [nameValue, parser] = iPublicNameValue(text);
    tokens = regexp(text, "optionsEntry\(\s*[""']([A-Za-z]\w*)[""']", "tokens");
    targets = strings(1, 0);
    for j = 1:numel(tokens)
        targets(end + 1) = string(tokens{j}{1}); %#ok<AGROW>
    end
    units(end + 1) = struct("file", file, "name", strjoin([pkgs(2:end), stem], "."), ...
        "qualified", strjoin([pkgs, stem], "."), "nameValue", nameValue, ...
        "parser", parser, "targets", unique(targets, "stable")); %#ok<AGROW>
end
end

function [names, parser] = iPublicNameValue(text)
% Name-value declarations in the arguments blocks of the public part of a file: the
% main function of a function file, the non-private methods of a classdef file.
lines = splitlines(text);
code = regexprep(lines, "%.*$", "");               % comments do not count
parser = any(contains(code, "inputParser"));
names = strings(1, 0);
isClass = any(~cellfun(@isempty, regexp(cellstr(code), "^\s*classdef\>", "once")));
publicMethods = true;
functions = 0;
dataFunction = false;
inArgs = false;
for k = 1:numel(code)
    c = strtrim(code(k));
    if isClass && startsWith(c, "methods")
        attributes = regexprep(c, "\s", "");
        publicMethods = (~contains(attributes, "Access=") || ...
            contains(attributes, "Access=public")) && ~contains(attributes, "Hidden");
    end
    if startsWith(c, "function ") || c == "function"
        functions = functions + 1;
        % the local data functions (options standard, section 2) are no public part, also
        % when they stand past the classdef's end
        dataFunction = ~isempty(regexp(c, "=\s*dataArguments\w*\s*\(", "once"));
    end
    if ~inArgs && ~isempty(regexp(c, "^arguments(\s*\(\s*(Input|Repeating)\s*\))?$", "once"))
        inArgs = true;
        continue
    end
    if inArgs && c == "end"
        inArgs = false;
        continue
    end
    if inArgs
        public = ((~isClass && functions == 1) || (isClass && publicMethods)) && ~dataFunction;
        hit = regexp(c, "^[A-Za-z]\w*\.([A-Za-z]\w*)", "tokens", "once");
        if public && ~isempty(hit)
            names(end + 1) = string(hit{1}); %#ok<AGROW>
        end
    end
end
names = unique(names, "stable");
end

function text = iPrivateSource(package)
% The private and +internal files, where a front may name its targets.
files = [dir(fullfile(package, "**", "private", "*.m")); ...
    dir(fullfile(package, "**", "+internal", "*.m"))];
text = "";
for k = 1:numel(files)
    if files(k).name == "optionsSchemas.m"
        continue                                 % the schemas themselves are no use
    end
    text = text + newline + string(fileread(fullfile(files(k).folder, files(k).name)));
end
end

function files = iPackageFiles(package)
% Every .m file below the package and every classdef file at the root beside it, but
% the carried common files; name relative to the package, dots ("private.helper").
list = dir(fullfile(package, "**", "*.m"));
top = string(fileparts(package));
files = struct("file", {}, "name", {});
for k = 1:numel(list)
    if any(string(list(k).name) == ["optionsEngine.m" "optionsEntry.m" "logbook.m"])
        continue
    end
    file = string(fullfile(list(k).folder, list(k).name));
    parts = split(extractAfter(file, strlength(top) + 1), filesep)';
    parts(1) = [];                                   % the package folder
    parts = regexprep(parts, "^[+@]", "");
    parts(end) = extractBefore(parts(end), ".m");
    files(end + 1) = struct("file", file, "name", strjoin(parts, ".")); %#ok<AGROW>
end
for u = iUnits(package)
    if ~startsWith(u.file, string(package))         % the root classdef files
        [~, stem] = fileparts(u.file);
        files(end + 1) = struct("file", u.file, "name", string(stem)); %#ok<AGROW>
    end
end
end

function hits = iScreenOutput(text)
% The lines of TEXT that print on screen: disp, display, fprintf to the screen (a text
% (or a bracketed concatenation of texts) as its first argument, or file identifier 1 or
% 2), in code, not in comments or text.
hits = strings(1, 0);
for line = string(splitlines(text))'
    code = iCodeOnly(line);
    if ~isempty(regexp(code, "^\s*function\>", "once"))
        continue                                     % a disp or display method's declaration
    end
    if ~isempty(regexp(code, "(^|[^\w.])(disp|display)\s*\(", "once")) || ...
            ~isempty(regexp(code, "^\s*(disp|display)\s+\S", "once")) || ...
            ~isempty(regexp(code, "(^|[^\w.])fprintf\s*\(\s*(@|\[|[12]\s*[,)])", "once"))
        hits(end + 1) = strtrim(line); %#ok<AGROW>
    end
end
end

function code = iCodeOnly(line)
% LINE with every text literal replaced by @ and the comment removed. A quote after a
% name, a closing bracket, a digit, a dot or another quote is a transpose.
q = char(39);                                       % the single quote
c = char(line);
out = blanks(0);
k = 1;
while k <= numel(c)
    ch = c(k);
    prev = strtrim(out);
    transpose = ch == q && ~isempty(prev) && ...
        (isstrprop(prev(end), "alphanum") || any(prev(end) == [')]}._"' q]));
    if ch == '%'
        break
    elseif (ch == q && ~transpose) || ch == '"'
        j = k + 1;
        while j <= numel(c)
            if c(j) == ch && j < numel(c) && c(j + 1) == ch
                j = j + 2;                           % a doubled quote inside the text
            elseif c(j) == ch
                break
            else
                j = j + 1;
            end
        end
        out = [out '@']; %#ok<AGROW>
        k = j + 1;
    else
        out = [out ch]; %#ok<AGROW>
        k = k + 1;
    end
end
code = string(out);
end

function E = iExempt(file)
E.functions = strings(1, 0);
E.targets = strings(1, 0);
E.prints = strings(1, 0);
if ~isfile(file)
    return
end
for raw = string(splitlines(fileread(file)))'
    line = strtrim(regexprep(raw, "#.*$", ""));
    if strlength(line) == 0
        continue
    end
    words = split(line)';
    assert(numel(words) >= 3 && any(words(1) == ["function" "target" "print"]), ...
        "tOptionsConformance:exempt", "optionsExempt.txt: """ + line + """ is not " + ...
        """function|target|print <name> <reason>""");
    if words(1) == "function"
        E.functions(end + 1) = words(2);
    elseif words(1) == "target"
        E.targets(end + 1) = words(2);
    else
        E.prints(end + 1) = words(2);
    end
end
end

function h = iSha256(file)
% SHA-256 of the text, line ends normalised to LF, trailing blank lines dropped.
lines = string(splitlines(fileread(file)));
while ~isempty(lines) && strlength(strtrim(lines(end))) == 0
    lines(end) = [];
end
bytes = unicode2native(char(strjoin(lines, newline) + newline), 'UTF-8');
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes(:), 'int8'));
h = string(sprintf('%02x', typecast(md.digest(), 'uint8')));
end
