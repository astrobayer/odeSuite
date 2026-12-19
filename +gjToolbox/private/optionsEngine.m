function out = optionsEngine(registry, prefix, target, varargin)
%OPTIONSENGINE Complete, validate and stamp an options struct against a schema.
%
%   THE COMMON OPTIONS ENGINE OF THE ASTROBAYER TOOLBOXES. This file is carried
%   word for word by every toolbox (in +<toolbox>/private); tOptionsEngine pins
%   its SHA-256. Change it in ONE place and copy it; never edit a copy.
%
%   SYNTAX
%     targets = optionsEngine(registry, prefix)
%     opts    = optionsEngine(registry, prefix, target)
%     opts    = optionsEngine(registry, prefix, target, partial)
%     opts    = optionsEngine(registry, prefix, target, partial, Name, Value, ...)
%     opts    = optionsEngine(registry, prefix, target, Name, Value, ...)
%     opts    = optionsEngine(..., "-preset", name)
%     opts    = optionsEngine(..., "-check", "resources", "-promised", paths)
%     opts    = optionsEngine(..., "-save", file)
%     opts    = optionsEngine(registry, prefix, target, "-load", file)
%     T       = optionsEngine(registry, prefix, target, "-doc")
%
%   DESCRIPTION
%     Called by a toolbox's one front function <toolbox>.options, which holds
%     the registry. The result is always COMPLETE (every option of the schema
%     is a field), VALIDATED and STAMPED (opts.meta). Resolution order, highest
%     first: name-value pairs, the passed struct, the preset, a derived
%     default, the static default. Every problem found is reported in ONE
%     error; the error's identifier is that of the first problem and each
%     problem is a cause (ME.cause{k}) with its own identifier.
%
%     A struct that carries a valid stamp of the same target, schema version
%     and engine, and was checked at least at the level asked for, is returned
%     as it is (the fast path). A struct edited after its completion has no
%     valid stamp and is completed and checked again. When a stamped struct is
%     passed together with name-value pairs, the fields it had taken from
%     defaults are resolved again, so derived defaults follow the overrides.
%
%     Check levels: "static" (names, class, size, range, allowed values,
%     absolute paths, rules) and "resources" (in addition: input files and
%     folders exist, an output folder or its parent exists). A path listed in
%     "-promised", or below a promised folder, counts as existing (a dry run
%     of a pipeline whose earlier stage will write it).
%
%   SCHEMA (a plain struct, returned by the function a registry entry names)
%     .name     (1,1) string   the target's name
%     .version  (1,1) double   raised when a field changes meaning (default 1)
%     .fields   (n,6) cell     one row per option:
%                 {Name, Default, Class, Size, Description, Extras}
%                 Class   "double" "single" "int8".."uint64" "logical" "string" "struct"
%                         "datetime"; several classes ["double" "datetime"] admit
%                         a value of any of them
%                 Size    [rows cols], NaN = any
%                 Extras  cell of name-value pairs:
%                   "Required" true          no default; omission is an error
%                   "Derive" @(o) ...        default computed from the options
%                                            resolved BEFORE this row
%                   "Min" "Max" x            bounds (inclusive)
%                   "MinExclusive" "MaxExclusive" true
%                   "Integer" true, "AllowNaN" true
%                   "Allowed" values         the admitted values
%                   "AllowEmpty" true        [] or "" passes every check
%                   "Validate" @(v) ...      returns "" or what is wrong with v
%                   "ValidateId" id          its identifier: "badValue", or
%                                            "<unit>:<reason>" for a documented one
%                   "Kind" k                 "value" "inputFile" "inputDir" "outputDir";
%                                            paths must be absolute
%                   "Aliases" names          former names, accepted with a warning
%                   "DeprecatedSince" v      the version that renamed it
%                   "Sub" schema             the row is a struct of sub-options
%                                            completed against this schema;
%                                            addressed as "Row.Option"
%     .rules    (m,3) cell     {Id, Message, @(o) true when satisfied}; an Id
%                              "<unit>:<reason>" is raised as <prefix>:<unit>:<reason>
%     .presets  struct         one field per preset, each a partial options struct
%     .example  struct         values for the required fields (used by the tests)
%     Values are restricted to numeric, logical, string, datetime and struct,
%     so that an options struct can be saved as JSON, hashed, and ported to
%     Julia. A datetime is written as ISO 8601 with nanoseconds and its zone.
%
%   INPUTS
%     registry  (1,1) struct           one field per target, each a function
%                                      handle returning that target's schema
%     prefix    (1,1) string           first component of every identifier,
%                                      the toolbox name (e.g. "orbitIntegration")
%     target    (1,1) string | struct  a registry field name, or a schema
%                                      struct itself; omitted or "": list targets
%     partial   (1,1) struct           options given so far (may be stamped)
%     Name      (1,1) string           an option name ("A" or "Sub.A"), or a flag
%     Value     any                    its value
%
%   OUTPUTS
%     opts     (1,1) struct   the complete options in schema order, plus
%                .meta.target         (1,1) string
%                .meta.schemaVersion  (1,1) double
%                .meta.engine         (1,1) string  this file's version
%                .meta.level          (1,1) string  "static" | "resources"
%                .meta.assumed        (1,k) string  options taken from defaults
%                .meta.hash           (1,1) string  SHA-256 of the canonical text
%     targets  (1,n) string   the registry's targets
%     T        (n,6) table    Name, Class, Size, Default, Kind, Description
%
%   IDENTIFIERS  <prefix>:options:<kind>, kind one of
%     unknownTarget badCall badSchema unknownName duplicateName missing
%     badType badSize badRange notAllowed badValue rule deriveFailed
%     unknownPreset wrongTarget missingResource cannotRead cannotWrite noJvm;
%     <prefix>:path:notAbsolute for a relative path (the data convention's
%     identifier); the identifiers a schema names itself ("ValidateId", a
%     rule's Id); and the warning <prefix>:options:deprecatedName
%
%   NOTES
%     - "meta" is a reserved field name at every level; it is not hashed.
%     - A vector, or an empty, is turned to the orientation its row asks for
%       (1.2.0); a row of size [NaN NaN] admits any size, an N-D array
%       included; any other size mismatch is refused (badSize). An empty
%       double [] given for a row of a non-numeric class is the empty of
%       that class (1.3.0); a scalar for a fixed size is expanded to it (1.3.2).
%       These are the rules of MATLAB's arguments blocks.
%     - The fast path does not look at the disk again: a file deleted after a
%       "resources" check is not noticed.
%     - A "struct" row without "Sub" is free-form: only its class is checked,
%       and a JSON round trip may turn its char into string.
%     - The hash needs the JVM (java.security.MessageDigest).
%
%   EXAMPLE
%     o = orbitIntegration.options("fitArc", "ArcLength_h", 30);
%     o = orbitIntegration.options("fitArc", o, "integrate.Order", 10);
%
%   See also JSONDECODE, MEXCEPTION.
%
%   Generated 2026-12-17 14:00 UTC by Claude Fable 5.2 (Anthropic); 1.1.0 the
%   same day: datetime, several classes, "Validate", identifiers of a schema.
%   1.1.1, 2026-12-18 07:00 UTC: a struct that gives some sub-options no
%   longer discards a preset's values for the other sub-options.
%   1.2.0, 2026-12-18 19:30 UTC (Claude Opus 5.5): a vector (or an empty)
%   given for a row (size [1 n] or [1 NaN]) is turned into a row, one given
%   for a column into a column, and [NaN NaN] admits an N-D array, as
%   MATLAB's arguments blocks do; the options standard
%   (ci-admin docs/OPTIONS_STANDARD.md) converts every arguments block to a
%   schema, and this keeps the calls that passed before passing.
%   1.3.0, 2026-12-18 22:30 UTC (Claude Opus 5.5): [] given for a row whose
%   classes are not numeric (string, datetime, logical, struct) is the empty
%   of its first class, as an arguments block converts it; "[] = not given"
%   keeps working where a schema typed a name its block left untyped.
%   1.3.1, 2026-12-18 22:55 UTC (Claude Opus 5.5): duplicateName also for an
%   option given as a pair under its name and under a former name; it fired
%   only inside a struct, and such pairs passed silently. One name twice
%   stays allowed: the last wins, as in MATLAB.
%   1.3.2, 2026-12-18 23:55 UTC (Claude Opus 5.5): a scalar given for a row of
%   a fixed size (such as [1 2]) is expanded to it, as an arguments block does.
%   1.3.3, 2026-12-19 02:50 UTC (Claude Opus 5.5): an unknown name for a target
%   without options is refused as unknownName (it compared the name with an empty
%   double: shAnalysis's forwarding methods, whose names are all data).
%   1.3.4, 2026-12-19 04:10 UTC (Claude Opus 5.5): a complex value for a numeric
%   option says so ("got complex double"; it read "must be double, got double").

prefix = string(prefix);
if nargin < 3 || (~isstruct(target) && all(strlength(string(target)) == 0))
    out = string(fieldnames(registry))';
    return
end
if isstruct(target)
    S = target;
else
    target = string(target);
    names = string(fieldnames(registry))';
    if ~isscalar(target) || ~any(target == names)
        target = strjoin(target, " ");
        iThrow(prefix, iProblem("unknownTarget", target, "no options target """ + target + ...
            """" + iSuggest(target, names) + "; the targets are: " + strjoin(names, ", ")));
    end
    fn = registry.(target);
    S = fn();
end
S = iNormalise(S, prefix);
[base, nv, flag] = iParse(varargin, prefix);
if flag.doc
    out = iDoc(S, "");
    return
end
loading = strlength(flag.load) > 0;
if loading
    if ~isempty(fieldnames(base))
        iThrow(prefix, iProblem("badCall", "-load", ...
            """-load"" reads the options from a file and takes no struct beside it"));
    end
    base = iLoad(flag.load, S);
end
[out, problems] = iComplete(S, base, nv, flag.preset, flag.level, flag.promised, loading, "");
if ~isempty(problems)
    iThrow(prefix, problems);
end
if strlength(flag.save) > 0
    iSave(flag.save, out, prefix);
end
end

% ------------------------------------------------------------------ parsing

function [base, nv, flag] = iParse(args, prefix)
% The call's arguments: an optional leading struct, then name-value pairs and flags.
base = struct();
nv = cell(0, 2);
flag = struct('doc', false, 'load', "", 'save', "", 'preset', "", 'level', "static", ...
    'promised', strings(1, 0));
k = 1;
if ~isempty(args) && isstruct(args{1})
    base = args{1};
    k = 2;
end
while k <= numel(args)
    name = args{k};
    if ~((ischar(name) && isrow(name)) || (isstring(name) && isscalar(name)))
        iThrow(prefix, iProblem("badCall", "", sprintf( ...
            'argument %d must be an option name or a flag, got a %s', k, class(name))));
    end
    name = string(name);
    if name == "-doc"
        flag.doc = true;
        k = k + 1;
        continue
    end
    if k == numel(args)
        iThrow(prefix, iProblem("badCall", name, """" + name + """ has no value after it"));
    end
    value = args{k + 1};
    switch name
        case {"-load", "-save", "-preset"}
            if ~((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)))
                iThrow(prefix, iProblem("badCall", name, """" + name + """ takes one text value"));
            end
            flag.(extractAfter(name, 1)) = string(value);
        case "-check"
            if ~((ischar(value) || isstring(value)) && isscalar(string(value)) ...
                    && any(string(value) == ["static" "resources"]))
                iThrow(prefix, iProblem("badCall", name, ...
                    """-check"" takes ""static"" or ""resources"""));
            end
            flag.level = string(value);
        case "-promised"
            value = string(value);
            flag.promised = value(:)';
        otherwise
            if startsWith(name, "-")
                iThrow(prefix, iProblem("badCall", name, "unknown flag """ + name + ...
                    """; the flags are -doc -load -save -preset -check -promised"));
            end
            nv(end + 1, :) = {name, value}; %#ok<AGROW>
    end
    k = k + 2;
end
end

% ------------------------------------------------------------------- schema

function S = iNormalise(S, prefix)
% The schema's cell table as a struct array, checked once.
if isfield(S, 'normalised')
    return
end
if ~isfield(S, 'name') || ~isfield(S, 'fields') || ~iscell(S.fields) || size(S.fields, 2) ~= 6
    iThrow(prefix, iProblem("badSchema", "", ...
        "a schema needs .name and .fields, an (n,6) cell: " + ...
        "{Name, Default, Class, Size, Description, Extras}"));
end
S.name = string(S.name);
S.prefix = prefix;
if ~isfield(S, 'version'), S.version = 1; end
if ~isfield(S, 'rules'), S.rules = cell(0, 3); end
if ~isfield(S, 'presets'), S.presets = struct(); end
if ~isfield(S, 'example'), S.example = struct(); end
C = S.fields;
n = size(C, 1);
blank = struct('name', "", 'default', [], 'class', "", 'size', [NaN NaN], 'doc', "", ...
    'required', false, 'derive', [], 'min', [], 'max', [], 'minExclusive', false, ...
    'maxExclusive', false, 'integer', false, 'allowNaN', false, 'allowed', [], ...
    'kind', "value", 'allowEmpty', false, 'aliases', strings(1, 0), ...
    'deprecatedSince', "", 'sub', [], 'validate', [], 'validateId', "badValue");
F = repmat(blank, 1, n);
classes = ["double" "single" "int8" "int16" "int32" "int64" "uint8" "uint16" "uint32" ...
    "uint64" "logical" "string" "struct" "datetime"];
for k = 1:n
    f = blank;
    f.name = string(C{k, 1});
    f.default = C{k, 2};
    f.class = string(C{k, 3});
    f.class = f.class(:)';
    f.size = double(C{k, 4});
    f.doc = string(C{k, 5});
    extras = C{k, 6};
    bad = "";
    if ~isscalar(f.name) || ~isvarname(f.name) || f.name == "meta"
        bad = "is not a valid option name";
    elseif isempty(f.class) || ~all(ismember(f.class, classes))
        bad = "has the unknown class """ + strjoin(f.class, " ") + """";
    elseif ~isequal(size(f.size), [1 2])
        bad = "needs a size [rows cols]";
    elseif ~iscell(extras) || mod(numel(extras), 2) ~= 0
        bad = "needs its extras as a cell of name-value pairs";
    end
    if strlength(bad) > 0
        iThrow(prefix, iProblem("badSchema", strjoin(f.name, " "), ...
            S.name + ": row " + k + " (" + strjoin(f.name, " ") + ") " + bad));
    end
    for j = 1:2:numel(extras)
        key = lower(string(extras{j}));
        val = extras{j + 1};
        switch key
            case "required",        f.required = logical(val);
            case "derive",          f.derive = val;
            case "min",             f.min = double(val);
            case "max",             f.max = double(val);
            case "minexclusive",    f.minExclusive = logical(val);
            case "maxexclusive",    f.maxExclusive = logical(val);
            case "integer",         f.integer = logical(val);
            case "allownan",        f.allowNaN = logical(val);
            case "allowed",         f.allowed = val;
            case "kind",            f.kind = string(val);
            case "allowempty",      f.allowEmpty = logical(val);
            case "aliases",         val = string(val); f.aliases = val(:)';
            case "deprecatedsince", f.deprecatedSince = string(val);
            case "sub",             f.sub = iNormalise(val, prefix);
            case "validate",        f.validate = val;
            case "validateid",      f.validateId = string(val);
            otherwise
                iThrow(prefix, iProblem("badSchema", f.name, S.name + ": " + f.name + ...
                    " has the unknown extra """ + key + """"));
        end
    end
    if ~any(f.kind == ["value" "inputFile" "inputDir" "outputDir"]) ...
            || (f.kind ~= "value" && ~isequal(f.class, "string"))
        iThrow(prefix, iProblem("badSchema", f.name, S.name + ": " + f.name + ...
            " has a kind that is unknown or not on a string row"));
    end
    if ~isempty(f.sub) && ~isequal(f.class, "struct")
        iThrow(prefix, iProblem("badSchema", f.name, S.name + ": " + f.name + ...
            " has sub-options and must be of class ""struct"""));
    end
    F(k) = f;
end
every = [F.name, F.aliases];
if numel(unique(every)) ~= numel(every)
    iThrow(prefix, iProblem("badSchema", "", S.name + ": option names and aliases must be unique"));
end
if ~iscell(S.rules) || (~isempty(S.rules) && size(S.rules, 2) ~= 3)
    iThrow(prefix, iProblem("badSchema", "", S.name + ...
        ": .rules must be an (m,3) cell {Id, Message, Function}"));
end
S.fields = F;
S.normalised = true;
end

% --------------------------------------------------------------- completion

function [o, problems, assumed] = iComplete(S, base, nv, preset, level, promised, loading, where)
% One level of options, complete and checked; sub-options by recursion.
problems = struct('kind', {}, 'name', {}, 'message', {});
assumed = strings(1, 0);
o = struct();
F = S.fields;
names = string([F.name]);   % strings(1, 0) for a target without options (1.3.3)
if ~isstruct(base) || ~isscalar(base)
    problems(end + 1) = iProblem("badType", where, iLabel(where, S.name) + ...
        " must be a scalar struct, got a " + iSizeText(size(base)) + " " + class(base));
    return
end

% The stamp: return a completed struct untouched, or resolve its defaults again.
if isfield(base, 'meta')
    m = base.meta;
    base = rmfield(base, 'meta');
    valid = iStampValid(m, base, S);
    if valid && isempty(nv) && strlength(preset) == 0 && iRank(m.level) >= iRank(level)
        o = base;
        o.meta = m;
        assumed = m.assumed;
        return
    end
    if isstruct(m) && isscalar(m) && isfield(m, 'target') && ~isequal(string(m.target), S.name)
        problems(end + 1) = iProblem("wrongTarget", where, iLabel(where, S.name) + ...
            " was completed for the target """ + strjoin(string(m.target), " ") + ...
            """, not for """ + S.name + """");
    elseif valid
        top = m.assumed(~contains(m.assumed, "."));
        base = rmfield(base, cellstr(intersect(string(fieldnames(base))', top)));
    end
end

% What was given: the struct's fields, then the name-value pairs over them.
given = struct();
subNv = struct();
for name = string(fieldnames(base))'
    [canon, problems] = iResolveName(name, S, where, problems);
    if strlength(canon) == 0
        continue
    end
    if isfield(given, canon)
        problems(end + 1) = iProblem("duplicateName", where + canon, where + canon + ...
            " is given twice, under its name and under a former name"); %#ok<AGROW>
    end
    given.(canon) = base.(name);
end
seenCanon = strings(1, 0);
seenAs = strings(1, 0);
for k = 1:size(nv, 1)
    parts = split(nv{k, 1}, ".")';
    [canon, problems] = iResolveName(parts(1), S, where, problems);
    if strlength(canon) == 0
        continue
    end
    if isscalar(parts) && any(seenCanon == canon & seenAs ~= parts(1))
        % one name twice: the last wins, as in MATLAB; the name and a former name for
        % one option: refused, as inside a struct (1.3.1)
        problems(end + 1) = iProblem("duplicateName", where + canon, where + canon + ...
            " is given twice, under its name and under a former name"); %#ok<AGROW>
    end
    if isscalar(parts)
        seenCanon(end + 1) = canon; %#ok<AGROW>
        seenAs(end + 1) = parts(1); %#ok<AGROW>
        given.(canon) = nv{k, 2};
    elseif isempty(F(names == canon).sub)
        problems(end + 1) = iProblem("unknownName", where + nv{k, 1}, where + nv{k, 1} + ...
            " is not an option: " + canon + " has no sub-options"); %#ok<AGROW>
    else
        if ~isfield(subNv, canon)
            subNv.(canon) = cell(0, 2);
        end
        subNv.(canon)(end + 1, :) = {strjoin(parts(2:end), "."), nv{k, 2}};
    end
end
P = struct();
if strlength(preset) > 0
    presets = string(fieldnames(S.presets))';
    if any(preset == presets)
        P = S.presets.(preset);
    else
        problems(end + 1) = iProblem("unknownPreset", where, iLabel(where, S.name) + ...
            " has no preset """ + preset + """" + iSuggest(preset, presets));
    end
end

% Every option of the schema, in its order.
for k = 1:numel(F)
    f = F(k);
    full = where + f.name;
    if ~isempty(f.sub)
        sub = struct();
        if isfield(P, f.name)
            sub = P.(f.name);                          % the preset's part of the sub-options ...
        end
        if isfield(given, f.name)
            sub = iOverlay(sub, given.(f.name));       % ... below every one that was given
        end
        subPairs = cell(0, 2);
        if isfield(subNv, f.name)
            subPairs = subNv.(f.name);
        end
        [v, p, a] = iComplete(f.sub, sub, subPairs, "", level, promised, loading, full + ".");
        problems = [problems, p]; %#ok<AGROW>
        assumed = [assumed, f.name + "." + a]; %#ok<AGROW>
        o.(f.name) = v;
        continue
    end
    if isfield(given, f.name)
        v = given.(f.name);
    elseif isfield(P, f.name)
        v = P.(f.name);
    elseif f.required
        problems(end + 1) = iProblem("missing", full, full + ...
            " is required and has no default (" + f.doc + ")"); %#ok<AGROW>
        o.(f.name) = [];
        continue
    elseif ~isempty(f.derive)
        try
            v = f.derive(o);
        catch err
            problems(end + 1) = iProblem("deriveFailed", full, full + ...
                ": its default could not be derived (" + string(err.message) + ")"); %#ok<AGROW>
            o.(f.name) = [];
            continue
        end
        assumed(end + 1) = f.name; %#ok<AGROW>
    else
        v = f.default;
        assumed(end + 1) = f.name; %#ok<AGROW>
    end
    [v, p] = iCheckValue(f, v, full, loading);
    problems = [problems, p]; %#ok<AGROW>
    o.(f.name) = v;
end

% Rules look at a struct whose options are individually sound.
if isempty(problems)
    for r = 1:size(S.rules, 1)
        note = "";
        try
            ok = isequal(S.rules{r, 3}(o), true);
        catch err
            ok = false;
            note = " (" + string(err.message) + ")";
        end
        if ~ok
            kind = "rule";
            if contains(string(S.rules{r, 1}), ":")
                kind = string(S.rules{r, 1});
            end
            problems(end + 1) = iProblem(kind, where + string(S.rules{r, 1}), ...
                iLabel(where, S.name) + ", rule " + string(S.rules{r, 1}) + ": " + ...
                string(S.rules{r, 2}) + note); %#ok<AGROW>
        end
    end
end
if isempty(problems) && level == "resources"
    for k = 1:numel(F)
        if F(k).kind ~= "value"
            problems = [problems, iCheckResource(F(k), o.(F(k).name), where, promised)]; %#ok<AGROW>
        end
    end
end
m = struct('target', S.name, 'schemaVersion', S.version, 'engine', iEngineVersion(), ...
    'level', level, 'assumed', assumed, 'hash', "");
if isempty(problems)
    try
        m.hash = iHash(o, S.prefix);
    catch err
        problems(end + 1) = iProblem("badType", where, iLabel(where, S.name) + ...
            " cannot be stamped (" + string(err.message) + ")");
    end
end
o.meta = m;
end

function [canon, problems] = iResolveName(name, S, where, problems)
% A given name as the schema's name: itself, through an alias (warned), or "".
F = S.fields;
names = string([F.name]);   % strings(1, 0) for a target without options (1.3.3)
canon = "";
if any(name == names)
    canon = name;
    return
end
for k = 1:numel(F)
    if any(name == F(k).aliases)
        canon = F(k).name;
        since = "";
        if strlength(F(k).deprecatedSince) > 0
            since = " since " + F(k).deprecatedSince;
        end
        warning(S.prefix + ":options:deprecatedName", '%s', where + name + ...
            " is the former name of " + where + canon + since + ...
            "; it is accepted for one major version");
        return
    end
end
problems(end + 1) = iProblem("unknownName", where + name, where + name + ...
    " is not an option of " + S.name + iSuggest(name, names));
end

function [v, p] = iCheckValue(f, v, full, loading)
% One value against its row: class (with the lossless conversions), size, range, set, path.
p = struct('kind', {}, 'name', {}, 'message', {});
if loading
    v = iLoadCoerce(f.class(1), v);
end
ok = false;
if isa(v, 'double') && isempty(v) && ~any(ismember(f.class, ["double" "single" "int8" ...
        "int16" "int32" "int64" "uint8" "uint16" "uint32" "uint64"]))
    v = iEmptyOf(f.class(1), size(v));   % [] as the empty of the class (1.3.0)
end
for cls = f.class
    [w, ok] = iAsClass(cls, v);
    if ok
        v = w;
        break
    end
end
if ~ok
    got = string(class(v));
    if isnumeric(v) && ~isreal(v)
        got = "complex " + got;                  % "double" is real (1.3.4)
    end
    p(1) = iProblem("badType", full, full + " must be " + strjoin(f.class, " or ") + ...
        ", got " + got);
    return
end
if f.allowEmpty && (isempty(v) || (isstring(v) && isscalar(v) && strlength(v) == 0))
    return
end
if isscalar(v) && ~any(isnan(f.size)) && ~isequal(f.size, [1 1]) && ~isstruct(v)
    v = repmat(v, f.size);           % a scalar for a fixed size: expanded, as an arguments
                                     % block expands it (1.3.2)
end
if all(isnan(f.size))
    % any size, an N-D array included, as an arguments block without a size
elseif (isvector(v) || isempty(v)) && numel(f.size) == 2 && f.size(1) == 1 && ~isrow(v)
    v = reshape(v, 1, []);           % a column (or an empty) for a row: turned, as an
elseif (isvector(v) || isempty(v)) && numel(f.size) == 2 && f.size(2) == 1 && ~iscolumn(v)
    v = reshape(v, [], 1);           % arguments block does; a row for a column likewise
end
if ~all(isnan(f.size)) && (~ismatrix(v) || ~all(isnan(f.size) | size(v) == f.size))
    p(1) = iProblem("badSize", full, full + " must have size " + iSizeText(f.size) + ...
        ", got " + iSizeText(size(v)));
    return
end
if isnumeric(v)
    x = double(v(:));
    bad = "";
    if ~f.allowNaN && any(isnan(x))
        bad = "must not be NaN";
    elseif f.integer && any(x(~isnan(x)) ~= fix(x(~isnan(x))) | isinf(x(~isnan(x))))
        bad = "must be integer-valued";
    elseif ~isempty(f.min) && f.minExclusive && any(x <= f.min)
        bad = "must be > " + f.min;
    elseif ~isempty(f.min) && ~f.minExclusive && any(x < f.min)
        bad = "must be >= " + f.min;
    elseif ~isempty(f.max) && f.maxExclusive && any(x >= f.max)
        bad = "must be < " + f.max;
    elseif ~isempty(f.max) && ~f.maxExclusive && any(x > f.max)
        bad = "must be <= " + f.max;
    end
    if strlength(bad) > 0
        p(1) = iProblem("badRange", full, full + " " + bad);
        return
    end
end
if ~isempty(f.allowed) && ~all(ismember(v, f.allowed), 'all')
    p(1) = iProblem("notAllowed", full, full + " must be one of: " + ...
        strjoin(string(f.allowed(:)'), ", "));
    return
end
if ~isempty(f.validate)
    try
        why = string(f.validate(v));
    catch err
        why = "could not be validated (" + string(err.message) + ")";
    end
    if ~(isscalar(why) && strlength(why) == 0)
        p(1) = iProblem(f.validateId, full, full + " " + strjoin(why, " "));
        return
    end
end
if f.kind ~= "value"
    t = v(strlength(v) > 0);
    isAbs = ~cellfun(@isempty, regexp(cellstr(t(:)), '^([A-Za-z]:[\\/]|\\\\|/)', 'once'));
    if ~all(isAbs)
        t = t(:);
        p(1) = iProblem("path:notAbsolute", full, full + " must be an absolute path, got """ + ...
            strjoin(t(~isAbs)', """, """) + """");
    end
end
end

function v = iEmptyOf(cls, sz)
% The empty value of a class, of the size of the [] it replaces, as an arguments block
% converts [] to its declared class.
switch cls
    case "string",   v = strings(sz);
    case "logical",  v = false(sz);
    case "struct",   v = repmat(struct(), sz);
    case "datetime", v = NaT(sz);
    otherwise,       v = zeros(sz);
end
end

function [v, ok] = iAsClass(cls, v)
% The value as one admitted class, by the lossless conversions only.
switch cls
    case "string"
        if (ischar(v) && (isrow(v) || isempty(v))) || iscellstr(v) %#ok<ISCLSTR>
            v = string(v);
        end
        ok = isstring(v) && ~any(ismissing(v), 'all');
    case "logical"
        if isnumeric(v) && isreal(v) && all(v == 0 | v == 1, 'all')
            v = logical(v);
        end
        ok = islogical(v);
    case "struct"
        ok = isstruct(v);
    case "datetime"
        ok = isdatetime(v);
    otherwise
        ok = isnumeric(v) && isreal(v);
        if ok && ~isa(v, cls)
            w = cast(v, cls);
            ok = isequaln(double(w), double(v));
            if ok
                v = w;
            end
        end
end
end

function p = iCheckResource(f, v, where, promised)
% The disk: an input exists (or is promised); an output folder or its parent exists.
p = struct('kind', {}, 'name', {}, 'message', {});
if ~isstring(v)
    return
end
v = v(strlength(v) > 0);
for path = v(:)'
    switch f.kind
        case "inputFile"
            ok = isfile(path) || iPromised(path, promised);
            what = "the file";
        case "inputDir"
            ok = isfolder(path) || iPromised(path, promised);
            what = "the folder";
        otherwise
            parent = string(fileparts(char(strip(path, 'right', filesep))));
            ok = isfolder(path) || isfolder(parent) || iPromised(path, promised) ...
                || iPromised(parent, promised);
            what = "the output folder (or its parent)";
    end
    if ~ok
        p(end + 1) = iProblem("missingResource", where + f.name, where + f.name + ": " + ...
            what + " """ + path + """ does not exist"); %#ok<AGROW>
    end
end
end

function tf = iPromised(path, promised)
% True when the path is a promised one or lies below a promised folder.
tf = false;
if isempty(promised)
    return
end
norm = @(s) regexprep(replace(s, "\", "/"), "/+$", "");
a = norm(path);
b = norm(promised);
if ispc
    a = lower(a);
    b = lower(b);
end
tf = any(a == b) || any(startsWith(a, b + "/"));
end

% -------------------------------------------------------------------- stamp

function base = iOverlay(base, given)
%IOVERLAY The given sub-options over a preset's: option by option, at every depth.
%   Precedence is per option. A struct that gives one sub-option does not
%   discard the preset's values for the others (1.1.1).
if ~(isstruct(given) && isscalar(given) && isstruct(base) && isscalar(base))
    base = given;                                      % nothing to merge; checked later
    return
end
names = fieldnames(given);
for k = 1:numel(names)
    n = names{k};
    if isfield(base, n) && isstruct(base.(n)) && isstruct(given.(n))
        base.(n) = iOverlay(base.(n), given.(n));
    else
        base.(n) = given.(n);
    end
end
end

function v = iEngineVersion()
% This file's version; part of every stamp.
v = "1.3.4";
end

function r = iRank(level)
% The order of the check levels.
r = find(string(level) == ["static" "resources"], 1);
if isempty(r)
    r = 0;
end
end

function tf = iStampValid(m, base, S)
% True when the stamp belongs to exactly this content, target, schema and engine.
tf = false;
try
    tf = isstruct(m) && isscalar(m) ...
        && all(isfield(m, {'target', 'schemaVersion', 'engine', 'level', 'assumed', 'hash'})) ...
        && isequal(string(m.target), S.name) && isequal(m.schemaVersion, S.version) ...
        && isequal(string(m.engine), iEngineVersion()) ...
        && isequal(string(m.hash), iHash(base, S.prefix));
catch
end
end

function h = iHash(o, prefix)
% SHA-256 (lower-case hex) of the canonical text of the options, UTF-8.
if ~usejava('jvm')
    iThrow(prefix, iProblem("noJvm", "", ...
        "the options stamp needs the JVM (java.security.MessageDigest)"));
end
bytes = unicode2native(char(iCanon(o)), 'UTF-8');
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes(:), 'int8'));
h = string(sprintf('%02x', typecast(md.digest(), 'uint8')));
end

function t = iCanon(v)
% The canonical JSON text of a value: sorted keys, no "meta", scalars plain,
% arrays as {"s":[rows,cols],"v":[column-major]}, numbers by %.17g.
if isstruct(v)
    if isscalar(v)
        keys = sort(string(fieldnames(v)))';
        keys(keys == "meta") = [];
        parts = strings(1, numel(keys));
        for k = 1:numel(keys)
            parts(k) = """" + keys(k) + """:" + iCanon(v.(keys(k)));
        end
        t = "{" + strjoin(parts, ",") + "}";
    else
        parts = strings(1, numel(v));
        for k = 1:numel(v)
            parts(k) = iCanon(v(k));
        end
        t = iArray(size(v), strjoin(parts, ","));
    end
elseif ischar(v)
    t = iText(string(v));
    if ~isscalar(t)
        t = iArray(size(t), strjoin(t(:)', ","));
    end
elseif isstring(v)
    t = iText(v);
    if ~isscalar(v)
        t = iArray(size(v), strjoin(t(:)', ","));
    end
elseif islogical(v)
    words = ["false" "true"];
    t = strjoin(words(double(v(:)') + 1), ",");
    if ~isscalar(v)
        t = iArray(size(v), t);
    end
elseif isnumeric(v) && isreal(v)
    if isinteger(v)
        t = sprintf('%d,', v);
    else
        t = sprintf('%.17g,', double(v));
        t = regexprep(t, '(-?Inf|NaN)', '"$1"');
        t = regexprep(t, '(?<=^|,)-0(?=,)', '0');
    end
    t = string(t(1:end - 1));
    if ~isscalar(v)
        t = iArray(size(v), t);
    end
elseif isdatetime(v)
    list = string(v(:)', 'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSSS');
    list(isnat(v(:)')) = "NaT";
    t = "{""d"":[" + size(v, 1) + "," + prod(size(v, 2:ndims(v))) + "],""v"":[" + ...
        strjoin(iText(list), ",") + "],""z"":" + iText(string(v.TimeZone)) + "}";
elseif iscell(v)
    parts = strings(1, numel(v));
    for k = 1:numel(v)
        parts(k) = iCanon(v{k});
    end
    t = "{""c"":[" + size(v, 1) + "," + size(v, 2) + "],""v"":[" + strjoin(parts, ",") + "]}";
else
    error('optionsEngine:canon', 'a %s cannot be part of an options struct', class(v));
end
end

function t = iArray(sz, list)
% The array form of the canonical text.
if ismissing(list)
    list = "";
end
t = "{""s"":[" + sz(1) + "," + prod(sz(2:end)) + "],""v"":[" + list + "]}";
end

function t = iText(s)
% JSON strings, elementwise: backslash, quote and control characters escaped.
t = replace(s, "\", "\\");
t = replace(t, """", "\""");
t = regexprep(t, '[\x00-\x1f]', '${sprintf(''\\u%04x'', double($0))}');
t = """" + t + """";
end

% ------------------------------------------------------------ save and load

function iSave(file, o, prefix)
% The complete options as canonical JSON, with the stamp's facts beside them.
text = "{""engine"":" + iCanon(o.meta.engine) + ",""target"":" + iCanon(o.meta.target) + ...
    ",""schemaVersion"":" + iCanon(o.meta.schemaVersion) + ",""level"":" + ...
    iCanon(o.meta.level) + ",""hash"":" + iCanon(o.meta.hash) + ",""assumed"":" + ...
    iCanon(o.meta.assumed) + ",""options"":" + iCanon(o) + "}";
fid = fopen(file, 'w', 'n', 'UTF-8');
if fid < 0
    iThrow(prefix, iProblem("cannotWrite", "-save", "cannot write """ + file + """"));
end
closer = onCleanup(@() fclose(fid));
fwrite(fid, unicode2native(char(text + newline), 'UTF-8'));
end

function base = iLoad(file, S)
% The options of a saved file, shapes restored; values are checked by the completion.
try
    j = jsondecode(fileread(file));
catch err
    iThrow(S.prefix, iProblem("cannotRead", "-load", "cannot read """ + file + """ (" + ...
        string(err.message) + ")"));
end
if ~isstruct(j) || ~all(isfield(j, {'target', 'options'}))
    iThrow(S.prefix, iProblem("cannotRead", "-load", """" + file + ...
        """ is not a saved options file"));
end
if ~isequal(string(j.target), S.name)
    iThrow(S.prefix, iProblem("wrongTarget", "-load", """" + file + ...
        """ holds the options of """ + string(j.target) + """, not of """ + S.name + """"));
end
base = iDecode(j.options);
if ~isstruct(base)
    base = struct();
end
end

function x = iDecode(x)
% Undo the array form of the canonical text after JSONDECODE.
if isstruct(x)
    if isscalar(x) && isequal(sort(fieldnames(x)), {'d'; 'v'; 'z'})
        list = string(x.v);
        if isempty(x.v)
            list = strings(0, 1);
        end
        t = NaT(numel(list), 1, 'TimeZone', char(string(x.z)));
        isT = list(:) ~= "NaT";
        if any(isT)
            t(isT) = datetime(list(isT), 'InputFormat', ...
                'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSSS', 'TimeZone', char(string(x.z)));
        end
        x = reshape(t, x.d(:)');
    elseif isscalar(x) && isequal(sort(fieldnames(x)), {'s'; 'v'})
        v = x.v;
        if iscell(v)
            isC = cellfun(@ischar, v);
            isN = cellfun(@(e) (isnumeric(e) || islogical(e)) && isscalar(e), v);
            if all(isC)
                v = string(v);
            elseif all(isC | isN)
                w = zeros(size(v));
                w(isN) = cellfun(@double, v(isN));
                w(isC) = str2double(string(v(isC)));
                v = w;
            else
                v = cellfun(@iDecode, v, 'UniformOutput', false);
                try
                    v = [v{:}];
                catch
                end
            end
        elseif isstruct(v)
            w = v;
            for k = 1:numel(v)
                w(k) = iDecode(v(k));
            end
            v = w;
        end
        x = reshape(v, x.s(:)');
    else
        names = fieldnames(x);
        for k = 1:numel(x)
            for n = 1:numel(names)
                x(k).(names{n}) = iDecode(x(k).(names{n}));
            end
        end
    end
elseif iscell(x)
    x = cellfun(@iDecode, x, 'UniformOutput', false);
end
end

function v = iLoadCoerce(cls, v)
% What JSON cannot carry: the class of an empty array, and NaN and Inf as numbers.
switch cls
    case "string"
        if isempty(v) && isnumeric(v)
            v = strings(size(v));
        end
    case "logical"
        if isempty(v) && isnumeric(v)
            v = false(size(v));
        end
    case "struct"
    otherwise
        if (ischar(v) && isrow(v)) || isstring(v)
            w = str2double(string(v));
            if all(~isnan(w) | string(v) == "NaN", 'all')
                v = w;
            end
        end
end
end

% ------------------------------------------------------------ documentation

function T = iDoc(S, where)
% One row per option, sub-options flattened under dotted names.
F = S.fields;
rows = strings(0, 6);
for k = 1:numel(F)
    f = F(k);
    if ~isempty(f.sub)
        default = "(sub-options of " + f.sub.name + ")";
    elseif f.required
        default = "(required)";
    elseif ~isempty(f.derive)
        default = "(derived)";
    else
        default = iCanon(f.default);
        if strlength(default) > 40
            default = extractBefore(default, 38) + "...";
        end
    end
    rows(end + 1, :) = [where + f.name, strjoin(f.class, " | "), iSizeText(f.size), default, ...
        f.kind, f.doc]; %#ok<AGROW>
    if ~isempty(f.sub)
        sub = iDoc(f.sub, where + f.name + ".");
        rows = [rows; string(table2cell(sub))]; %#ok<AGROW>
    end
end
T = array2table(rows, 'VariableNames', ...
    {'Name', 'Class', 'Size', 'Default', 'Kind', 'Description'});
end

% ------------------------------------------------------------------ helpers

function p = iProblem(kind, name, message)
% One finding: its kind (the identifier's last component), the option, the text.
p = struct('kind', string(kind), 'name', string(name), 'message', string(message));
end

function iThrow(prefix, problems)
% ONE error for every problem; each problem is a cause with its own identifier.
n = numel(problems);
if n == 1
    text = problems.message;
else
    text = strjoin([n + " problems in the options:", "  - " + [problems.message]], newline);
end
ME = MException(iIdentifier(prefix, problems(1).kind), '%s', text);
for k = 1:n
    ME = addCause(ME, MException(iIdentifier(prefix, problems(k).kind), '%s', ...
        problems(k).message));
end
throwAsCaller(ME);
end

function id = iIdentifier(prefix, kind)
% <prefix>:options:<kind>, or <prefix>:<unit>:<reason> for a kind that names its unit.
if contains(kind, ":")
    id = prefix + ":" + kind;
else
    id = prefix + ":options:" + kind;
end
end

function label = iLabel(where, name)
% How a level is called in a message: its dotted path, or the target's name.
if strlength(where) > 0
    label = extractBefore(where, strlength(where));
else
    label = "the options of " + name;
end
end

function t = iSizeText(sz)
% [3 NaN] as "3x:".
t = string(sz);
t(isnan(sz)) = ":";
t = strjoin(t, "x");
end

function hint = iSuggest(name, names)
% "; did you mean ...?" for the nearest name within a third of its length.
hint = "";
if isempty(names)
    return
end
d = arrayfun(@(c) iEditDistance(lower(char(name)), lower(char(c))), names);
[best, at] = min(d);
if best <= max(2, floor(strlength(name) / 3))
    hint = "; did you mean """ + names(at) + """?";
end
end

function d = iEditDistance(a, b)
% Levenshtein distance of two char rows.
row = 0:numel(b);
for i = 1:numel(a)
    prev = row;
    row(1) = i;
    for j = 1:numel(b)
        row(j + 1) = min([prev(j + 1) + 1, row(j) + 1, prev(j) + (a(i) ~= b(j))]);
    end
end
d = row(end);
end
