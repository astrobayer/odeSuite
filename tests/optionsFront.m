function front = optionsFront()
%OPTIONSFRONT  The toolbox's options front, for the carried tests tOptionsEngine and
%   tOptionsConformance: front.fn, front.engine (the copy of the engine), front.prefix.
root = fileparts(fileparts(mfilename('fullpath')));
front.fn = @gjToolbox.optionSet;
front.engine = string(fullfile(root, '+gjToolbox', 'private', 'optionsEngine.m'));
front.prefix = "gjToolbox";
end
%   Generated 2026-12-18 20:40 UTC by Claude Opus 5.5 (Anthropic); convertToEngine.py.
