function [options, dataPairs, leading] = optionsEntry(target, dataNames, args, nLeading)
%OPTIONSENTRY The one entry line of every function that takes options.
%
%   THE COMMON ENTRY HELPER OF THE ASTROBAYER TOOLBOXES. This file is carried
%   word for word by every toolbox (in +<toolbox>/+internal); the carried test
%   tOptionsConformance pins its SHA-256. Change it in ONE place (ci-admin
%   options/) and copy it; never edit a copy. The rules it serves are those
%   of ci-admin docs/OPTIONS_STANDARD.md.
%
%   SYNTAX
%     options              = <toolbox>.internal.optionsEntry(target, string.empty, varargin)
%     [options, dataPairs] = <toolbox>.internal.optionsEntry(target, dataNames, varargin)
%     [options, dataPairs, leading] = <toolbox>.internal.optionsEntry(target, dataNames, ...
%                                         varargin, nLeading)
%
%   DESCRIPTION
%     Every public function with name-value options starts with this line
%     (standard rule R4). The function's varargin holds, after its positional
%     data, one optional scalar struct and then name-value pairs (rule R2).
%     The helper
%       1. separates the arguments named in DATANAMES (objects, handles,
%          tables, series: what is not an option, standard section 2) from
%          the options, whether they come in the struct or as pairs;
%       2. hands the options to the toolbox's front <toolbox>.optionSet, which
%          completes, checks and stamps them through the options engine and
%          reports every problem in one error <toolbox>:options:<kind>;
%       3. returns the data as name-value pairs for the function's own local
%          arguments block (data = dataArguments(dataPairs{:})).
%     A function with OPTIONAL POSITIONAL arguments before its options passes
%     their number as NLEADING: up to that many leading arguments are taken as
%     positional, but a text scalar that is the name of an option or of a data
%     argument ends them, as MATLAB's arguments block does it (f(x, "Name", v)
%     with an optional second argument gives the option, not the argument);
%     so does a scalar struct that is stamped FOR THIS TARGET or, unstamped,
%     holds only such names (the options struct). A struct stamped for another
%     target is a positional argument (NonGravForces.Model(macro, o, ...) takes
%     the "model" options o as its second argument).
%     A stamped struct from <toolbox>.optionSet passes the front's fast path.
%     A call that gives no option at all gets the target's completed defaults
%     from a cache filled on the first such call (not for a target with a
%     derived default); "clear functions" empties it.
%     A call that gives only name-value pairs of SMALL values (numbers and
%     logicals of at most 16 elements, text of at most 256 characters, each
%     under an option's current name) is answered from a memo of the
%     completed options the same pairs gave before; a stamped struct given
%     alone is answered at once when it equals the struct the engine stamped
%     (ISEQUALN). Neither applies to a target with a derived default, a former
%     name (its warning must be raised every time) or a failed call. The memo
%     holds at most 1024 entries and is emptied when full. The engine's result
%     for the same input is the same struct, so a memo hit cannot differ from
%     a call; what it saves is the engine's schema build, completion and hash
%     (measured on matthiaspc, demoKernel with two pairs: 84 us a memoised call,
%     130 us a stamped struct; through the engine 1.28 ms for lsqvce's adjustBlock).
%     The toolbox is the package two folders above this file, so the copy is
%     the same in every toolbox.
%
%   INPUTS
%     target     (1,1) string   the options target, a field of the front's
%                               registry (normally the function's name)
%     dataNames  (1,:) string   the names the function takes as data by name;
%                               string.empty when it takes none
%     args       (1,:) cell     the function's varargin, unchanged
%     nLeading   (1,1) double   optional positional arguments before the
%                               options (default 0)
%
%   OUTPUTS
%     options    (1,1) struct   the complete, checked, stamped options
%                               (fields in schema order, plus .meta)
%     dataPairs  (1,2k) cell    the data given by name, as name-value pairs
%                               in the order given; a name given twice
%                               keeps its last value
%     leading    (1,m) cell     the optional positional arguments given,
%                               m <= nLeading
%
%   ERRORS
%     <toolbox>:options:badCall  the struct is not scalar, the pairs are not
%                                pairs, or a name is not text
%     <toolbox>:options:*        every problem the engine finds (via the front)
%     Errors are raised as from the calling function (THROWASCALLER).
%
%   EXAMPLE
%     function y = smooth(x, varargin)
%         options = demoBox.internal.optionsEntry("smooth", string.empty, varargin);
%         y = movmean(x, options.Window);
%     end
%
%   See also OPTIONSENGINE, THROWASCALLER.
%
%   Generated 2026-12-18 19:35 UTC by Claude Opus 5.5 (Anthropic) for the options
%   standard; it replaces callArguments (NonGravForces, orbitintegration),
%   entryOptions (lgdToolbox), leadingArguments (lgdToolbox) and
%   stageArguments (routeB). Version 1.0.0; 1.1.0, 2026-12-18 21:40 UTC
%   (Claude Opus 5.5): the defaults of a call without options are cached;
%   1.2.0, 2026-12-19 03:50 UTC (Claude Opus 5.5): a leading struct stamped for
%   another target stays positional (the three-day Route B run: Model's
%   "model" options were read as the options of the target Model).
%   1.3.0, 2026-12-19 11:00 UTC (Claude Opus 5.5): the memo of small pairs and
%   of stamped structs (the fast tier of lsqvce ran in 7 min 59 s of A8's 8;
%   about 9600 internal calls in three suites went through the engine).

persistent cache toolbox memo info       % defaults; pair memo; per-target names
if isempty(toolbox)
    here = fileparts(fileparts(mfilename('fullpath')));  % .../+<toolbox>
    [~, folder] = fileparts(here);
    toolbox = extractAfter(string(folder), 1);
    cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    memo = containers.Map('KeyType', 'char', 'ValueType', 'any');
    info = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
leading = cell(1, 0);
dataPairs = cell(1, 0);
if isempty(args)                                      % the common case, cheaply
    key = char(toolbox + "." + target);
    if isKey(cache, key) && isstruct(cache(key))
        options = cache(key);
        return
    end
end
target = string(target);
dataNames = string(dataNames);
if nargin < 4
    nLeading = 0;
end
names = strings(1, 0);
while numel(leading) < nLeading && ~isempty(args)
    a = args{1};
    isText = (ischar(a) && isrow(a)) || (isstring(a) && isscalar(a));
    if isText || (isstruct(a) && isscalar(a))
        if isempty(names)
            T = feval(toolbox + ".optionSet", target, "-doc");
            names = [T.Name(~contains(T.Name, "."))', dataNames];
        end
        if isText && any(string(a) == names)
            break                                % a name: the options begin
        end
        if ~isText
            if isfield(a, "meta")
                stampedHere = isstruct(a.meta) && isfield(a.meta, "target") && ...
                    isequal(string(a.meta.target), string(target));
            else
                stampedHere = all(ismember(string(fieldnames(a)), names));
            end
            if stampedHere
                break                            % the options struct
            end
        end
    end
    leading{end + 1} = a; %#ok<AGROW>
    args(1) = [];
end
given = struct();
first = 1;
if ~isempty(args) && isstruct(args{1})
    if ~isscalar(args{1})
        throwAsCaller(MException(toolbox + ":options:badCall", ...
            "%s.%s: the options struct must be a scalar struct, not %s.", toolbox, target, ...
            mat2str(size(args{1}))));
    end
    given = args{1};
    first = 2;
end
pairs = args(first:end);
if mod(numel(pairs), 2) ~= 0
    throwAsCaller(MException(toolbox + ":options:badCall", ...
        "%s.%s: options are name-value pairs after one optional struct; %d arguments " + ...
        "are no pairs.", toolbox, target, numel(pairs)));
end
if ~isempty(fieldnames(given))
    for name = reshape(intersect(string(fieldnames(given)), dataNames, "stable"), 1, [])
        dataPairs = [dataPairs, {name, given.(name)}]; %#ok<AGROW>
        given = rmfield(given, name);
    end
end
choicePairs = cell(1, 0);
for k = 1:2:numel(pairs)
    name = pairs{k};
    if ~((ischar(name) && (isrow(name) || isempty(name))) || (isstring(name) && isscalar(name)))
        throwAsCaller(MException(toolbox + ":options:badCall", ...
            "%s.%s: argument %d after the positional ones must be an option name (text); " + ...
            "it is a %s.", toolbox, target, first + k - 1, class(name)));
    end
    if any(string(name) == dataNames)
        dataPairs = [dataPairs, {string(name), pairs{k + 1}}]; %#ok<AGROW>
    else
        choicePairs = [choicePairs, pairs(k:k + 1)]; %#ok<AGROW>
    end
end
dataPairs = iLastWins(dataPairs);
if isempty(choicePairs) && isempty(fieldnames(given))
    % NO OPTION GIVEN: the completed defaults, computed once per target. A
    % per-epoch caller pays a lookup instead of the engine (0.7 ms a call,
    % measured 2026-12-18). A target with a derived default is never cached:
    % a derivation may read the clock or the disk.
    key = char(toolbox + "." + target);
    if isKey(cache, key) && isstruct(cache(key))
        options = cache(key);
        return
    end
    if ~isKey(cache, key)
        try
            options = feval(toolbox + ".optionSet", target);
        catch err
            throwAsCaller(err);
        end
        T = feval(toolbox + ".optionSet", target, "-doc");
        if any(T.Default == "(derived)")
            cache(key) = false;
        else
            cache(key) = options;
        end
        return
    end
end
% THE MEMO (1.3.0): small pairs alone, or a stamped struct alone.
tkey = char(toolbox + "." + target);
if ~isKey(info, tkey)
    T = feval(toolbox + ".optionSet", target, "-doc");
    info(tkey) = struct("names", string(T.Name)', "derived", any(T.Default == "(derived)"));
end
I = info(tkey);
mkey = '';
stamped = false;
if ~I.derived
    if isempty(fieldnames(given))
        mkey = iPairKey(choicePairs, I.names);
        if strlength(mkey) > 0
            mkey = [tkey char(29) mkey];
        end
    elseif isempty(choicePairs) && isfield(given, "meta") && isstruct(given.meta) && ...
            isscalar(given.meta) && isfield(given.meta, "hash") && isfield(given.meta, "target")
        stamped = true;
        mkey = [tkey char(28) char(string(given.meta.hash))];
    end
end
if ~isempty(mkey) && isKey(memo, mkey)
    hit = memo(mkey);
    if ~stamped
        options = hit;
        return
    end
    if isequaln(given, hit)
        options = given;
        return
    end
end
try
    options = feval(toolbox + ".optionSet", target, given, choicePairs{:});
catch err
    throwAsCaller(err);
end
if ~isempty(mkey) && (~stamped || isequal(string(options.meta.hash), string(given.meta.hash)))
    if memo.Count >= 1024
        remove(memo, keys(memo));
    end
    memo(mkey) = options;
end
end

function key = iPairKey(pairs, names)
% An exact text for small values under current names; '' when a pair is not memoised.
key = '';
parts = cell(1, numel(pairs));
for k = 1:2:numel(pairs)
    name = string(pairs{k});
    v = pairs{k + 1};
    if ~any(name == names)
        return                                   % a former name warns every time
    end
    if ~ismatrix(v)
        return
    end
    shape = sprintf('%dx%d:', size(v, 1), size(v, 2));
    if (isnumeric(v) || islogical(v)) && isreal(v) && ~issparse(v) && numel(v) <= 16
        if islogical(v), bytes = uint8(v(:)'); else, bytes = typecast(v(:)', 'uint8'); end
        t = [class(v) shape sprintf('%02x', bytes)];
    elseif ischar(v) && numel(v) <= 256
        t = ['c' shape v(:)'];
    elseif isstring(v) && numel(v) <= 16 && ~any(ismissing(v), 'all') && ...
            all(strlength(v) <= 256, 'all')
        if isempty(v)
            t = ['s' shape];                     % join of no strings is <missing>
        else
            t = ['s' shape char(join(v(:)', char(30)))];
        end
    else
        return
    end
    parts{k} = char(name);
    parts{k + 1} = [char(31) t char(29)];
end
key = [parts{:}];
end

function pairs = iLastWins(pairs)
% A name given twice keeps its last value, as in an arguments block.
names = string(pairs(1:2:end));
twice = false;                                   % unique() only when a name repeats
for k = 2:numel(names)
    if any(names(k) == names(1:k - 1))
        twice = true;
        break
    end
end
if ~twice
    return
end
[~, last] = unique(names, "last");
keep = sort(last);
idx = reshape([2 * keep' - 1; 2 * keep'], 1, []);
pairs = pairs(idx);
end
