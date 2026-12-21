function varargout = optionSet(target, varargin)
%OPTIONSET  Complete, check and stamp the options of a function.
%
%   SYNTAX
%     targets = gjToolbox.optionSet()
%     opts    = gjToolbox.optionSet(target)
%     opts    = gjToolbox.optionSet(target, Name, Value, ...)
%     opts    = gjToolbox.optionSet(target, partial, Name, Value, ...)
%     T       = gjToolbox.optionSet(target, "-doc")
%     opts    = gjToolbox.optionSet(target, ..., "-save", file)
%     opts    = gjToolbox.optionSet(target, "-load", file)
%
%   DESCRIPTION
%     The single point of access to the options of every function of the
%     toolbox (the options standard, ci-admin docs/OPTIONS_STANDARD.md). A target
%     has the name of its function (a class method: Class_method). The result
%     holds every option of the target as a field, with its default where none
%     was given, checked against the target's schema, and a stamp (opts.meta)
%     with a SHA-256 of the content for a run record. Every function completes
%     and checks its options in the same way on entry, so this function is needed
%     only to prepare, inspect, save or reuse them:
%         o = gjToolbox.optionSet("Dynamics", ...);
%         y = gjToolbox.Dynamics(data, o, Name, Value);   % pairs win over the struct
%     What a function takes as DATA (objects, handles, tables, series) is no
%     option and is not in opts; it is passed as before.
%
%   INPUTS
%     target   string  [1 x 1]  A target; omitted: the list of targets.
%     partial  struct  [1 x 1]  Options given so far (may be a stamped result).
%     Name     string  [1 x 1]  An option of the target (exact, case-sensitive),
%                               or a flag: "-doc", "-save" file, "-load" file,
%                               "-preset" name, "-check" "static"|"resources".
%     Value    any     [n x m]  Its value.
%
%   OUTPUTS
%     opts     struct  [1 x 1]  Every option in the schema's order, and .meta:
%                               .target, .schemaVersion, .engine, .level,
%                               .assumed [1 x k] string, .hash [1 x 1] string.
%     targets  string  [1 x n]  The targets.
%     T        table   [n x 6]  Name, Class, Size, Default, Kind, Description;
%                               printed when no output is asked for.
%
%   ERRORS
%     gjToolbox:options:unknownTarget, unknownName (with the nearest name),
%     badType, badSize, badRange, notAllowed, badValue, rule, missing, badCall,
%     cannotRead, cannotWrite, wrongTarget, noJvm. Several problems of one call
%     are ONE error; each is a cause (ME.cause{k}).
%
%   ALGORITHM
%     The engine resolves, highest first: name-value pairs, the struct, a preset,
%     a derived default, the static default; checks class, size, range, admitted
%     values, rules and (with "-check" "resources") files; stamps the result with
%     a SHA-256 of its canonical text. A stamped struct passes unchecked.
%
%   EXAMPLE
%     targets = gjToolbox.optionSet();
%     gjToolbox.optionSet(targets(1), "-doc")
%     o = gjToolbox.optionSet(targets(1));
%
%   See also gjToolbox.internal.optionsEntry.
%
%   The engine is the common one of the astrobayer toolboxes
%   (private/optionsEngine.m, carried word for word; version in opts.meta.engine).
%   Generated 2026-12-18 20:43 UTC by Claude Opus 5.5 (Anthropic); convertToEngine.py.
if nargin < 1
    target = "";
end
out = optionsEngine(optionsSchemas(), "gjToolbox", target, varargin{:});
if nargout == 0 && istable(out)
    gjToolbox.internal.logbook(formattedDisplayText(out));   % R8
else
    varargout{1} = out;
end
end
