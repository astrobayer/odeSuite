function q = qualifiedName(file, toolboxDir)
%QUALIFIEDNAME Map a source path to the name a user types at the prompt.
%   toolbox/+gjToolbox/Budget.m becomes "gjToolbox.Budget", and
%   becomes "gjToolbox.versionInfo". Single point of access, so that the documentation
%   generator, the help checker and any future contract test all name a file
%   the same way.
%
%   SYNTAX
%     q = gjToolboxBuild.qualifiedName(file)
%     q = gjToolboxBuild.qualifiedName(file, toolboxDir)
%
%   INPUTS
%     file        string  [1 x 1]  Absolute path of a .m file.
%     toolboxDir  string  [1 x 1]  Root of the toolbox path. Optional;
%                                  default <repoRoot>/toolbox.
%
%   OUTPUTS
%     q  string  [1 x 1]  Dotted, callable name.
%
%   ERRORS
%     (none)
%
%   ALGORITHM
%     Strips the toolbox root, drops the .m extension, and turns each "+dir"
%     path component into a dotted package qualifier.
%
%   EXAMPLE
%     gjToolboxBuild.qualifiedName("toolbox/+gjToolbox/Budget.m")   % "gjToolbox.Budget"
%
%   See also GJTOOLBOXBUILD.EXPORTHELPHTML.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    file       (1, 1) string
    toolboxDir (1, 1) string = string(fullfile(gjToolboxBuild.repoRoot(), 'toolbox'))
end

rel = erase(file, toolboxDir + string(filesep));
rel = erase(rel, ".m");
parts = split(rel, filesep);
isPkg = startsWith(parts, "+");
parts(isPkg) = extractAfter(parts(isPkg), 1);
q = strjoin(parts, ".");
end
