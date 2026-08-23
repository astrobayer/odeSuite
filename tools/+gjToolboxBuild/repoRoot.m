function p = repoRoot()
%REPOROOT Return the absolute path of the repository root.
%   Single point of access for every path the build tasks and the repository
%   contract tests need, so that no file computes ".." twice and no test
%   depends on the current working directory.
%
%   SYNTAX
%     p = gjToolboxBuild.repoRoot()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     p   char  [1 x c]   Absolute path of the repository root, i.e. the
%                         folder containing buildfile.m.
%
%   ERRORS
%     (none)
%
%   ALGORITHM
%     Derived from MFILENAME('fullpath'): tools/+gjToolboxBuild/repoRoot.m sits three
%     levels below the root.
%
%   EXAMPLE
%     src = fullfile(gjToolboxBuild.repoRoot(), 'toolbox');
%
%   See also GJTOOLBOXBUILD.SCANHARDCODEDVERSIONS, GJTOOLBOXBUILD.SCANHELPCONFORMANCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

p = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
