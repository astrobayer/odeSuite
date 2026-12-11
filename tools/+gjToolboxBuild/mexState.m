function s = mexState(root)
%MEXSTATE Say whether the native kernel is built and newer than its sources.
%   setup_odeSuite asks this before it builds, so that Build = "auto" compiles
%   only when the gateway is missing or older than a C source (decision
%   D-241). A git pull that changes csrc/ leaves the old binary in place; its
%   modification time is then older than the pulled source, and the kernel is
%   rebuilt on the next setup.
%
%   SYNTAX
%     s = gjToolboxBuild.mexState()
%     s = gjToolboxBuild.mexState(root)
%
%   INPUTS
%     root  char  [1 x c]  Repository root, the folder holding csrc/ and
%                          toolbox/. Optional; default gjToolboxBuild.repoRoot().
%
%   OUTPUTS
%     s  struct  [1 x 1]  Fields:
%          .Gateway  string  [1 x 1]  Absolute path the gateway is built to,
%                                     toolbox/+gjToolbox/private/gj_stepper.<mexext>.
%          .Exists   logical [1 x 1]  The gateway file is there.
%          .Sources  double  [1 x 1]  Number of csrc/*.c and csrc/*.h files.
%          .Newest   string  [1 x 1]  Name of the newest source, "" when
%                                     there are none.
%          .Stale    logical [1 x 1]  A build is owed: sources exist and the
%                                     gateway is missing or older than the
%                                     newest of them.
%          .Reason   string  [1 x 1]  One line saying why, for the setup's
%                                     report.
%
%   ERRORS
%     (none) A missing csrc/ folder is not an error: there is then nothing to
%     build, .Sources is 0 and .Stale is false.
%
%   ALGORITHM
%     Compares DIR modification times. Every .c and .h file in csrc/ counts,
%     not only the four translation units gjToolboxBuild.buildMex compiles:
%     the headers are compiled in through #include, and keeping a second
%     copy of buildMex's source list here would let the two drift (one
%     authority per fact). An edit to a file the gateway does not use costs
%     one unneeded rebuild, never a stale kernel.
%
%   EXAMPLE
%     s = gjToolboxBuild.mexState();
%     if s.Stale, gjToolboxBuild.buildMex(); end
%
%   See also GJTOOLBOXBUILD.BUILDMEX, GJTOOLBOXBUILD.COMPILERNAME, SETUP_ODESUITE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-11-28 22:30 UTC by Claude Opus 5.5 (Anthropic).

arguments
    root (1, :) char = gjToolboxBuild.repoRoot()
end

gateway = fullfile(root, 'toolbox', '+gjToolbox', 'private', ['gj_stepper.' mexext]);
src = [dir(fullfile(root, 'csrc', '*.c')); dir(fullfile(root, 'csrc', '*.h'))];

s = struct('Gateway', string(gateway), 'Exists', isfile(gateway), ...
    'Sources', numel(src), 'Newest', "", 'Stale', false, 'Reason', "");

if isempty(src)
    s.Reason = "no C sources in csrc/, nothing to build";
    return
end
[newest, k] = max([src.datenum]);
s.Newest = string(src(k).name);

if ~s.Exists
    s.Stale = true;
    s.Reason = "gj_stepper." + mexext + " is not built";
    return
end
g = dir(gateway);
if newest > g.datenum
    s.Stale = true;
    s.Reason = "csrc/" + s.Newest + " is newer than gj_stepper." + mexext;
else
    s.Reason = "gj_stepper." + mexext + " is newer than every source";
end
end
