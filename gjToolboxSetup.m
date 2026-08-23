function added = gjToolboxSetup(opt)
%GJTOOLBOXSETUP Put the Gauss-Jackson Toolbox on the path and register its docs.
%   Run this once per MATLAB session, from anywhere: the function finds the
%   repository root from its own file location, so the current folder does not
%   matter. It is the single point of access for everything a fresh session
%   needs before RUN_GJTOOLBOX, BUILDTOOL or DOC will work.
%
%   WHAT IT DOES, AND WHAT IT DELIBERATELY DOES NOT DO
%   It adds toolbox/ (which makes the gj.* packages visible), plus tests/,
%   tools/ and examples/ when they exist, and then asks MATLAB to rebuild the
%   Help browser search index so that "doc gjToolbox.versionInfo" resolves.
%
%   It does NOT call SAVEPATH and writes nothing outside the repository. A
%   setup script that edits pathdef.m makes a machine-global change on behalf
%   of a user who only asked to try a toolbox, and on a shared or read-only
%   installation it either fails confusingly or silently alters a file nobody
%   expected to change. To make the path permanent, call gjToolboxSetup from your
%   own startup.m - that is your decision, not the toolbox's.
%
%   Only folders that EXIST are added: ADDPATH warns on a missing target, and
%   a warning raised by the setup script would land in the very warning
%   inventory RUN_GJTOOLBOX uses to judge a run.
%
%   SYNTAX
%     gjToolboxSetup()
%     added = gjToolboxSetup()
%     added = gjToolboxSetup(RegisterDocs = false)
%     added = gjToolboxSetup(RegisterDocs = false, Verbose = false)
%
%   INPUTS
%     RegisterDocs  logical [1 x 1]  Rebuild the Help browser search index.
%                                    Default true. This is by far the slowest
%                                    part of the function and nothing except
%                                    "doc" depends on it, so a test fixture
%                                    turns it off.
%     Verbose       logical [1 x 1]  Print what was added and the version
%                                    banner. Default true.
%
%   OUTPUTS
%     added  string  [1 x k]  The folders actually added to the path, in the
%                             order they were added. Empty when every folder
%                             was already on the path.
%
%   ERRORS
%     gjToolbox:setup:noToolbox  The folder holding this file has no toolbox/
%                          subfolder, so it is not a Gauss-Jackson
%                          repository root.
%
%   ALGORITHM
%     The root is FILEPARTS of this file. Candidate folders are filtered
%     against the disk, then against PATH so that a repeated call is a no-op
%     and the returned list means what it says. Doc registration is
%     BUILDDOCSEARCHDB over toolbox/doc/html, which is where info.xml points.
%
%   EXAMPLE
%     gjToolboxSetup();
%     summary = run_gjToolbox();
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also RUN_GJTOOLBOX, GJTOOLBOX.VERSIONINFO, BUILDTOOL, ADDPATH, BUILDDOCSEARCHDB.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).

arguments
    opt.RegisterDocs (1, 1) logical = true
    opt.Verbose      (1, 1) logical = true
end

root = fileparts(mfilename('fullpath'));
if exist(fullfile(root, 'toolbox'), 'dir') ~= 7
    error('gjToolbox:setup:noToolbox', ...
        ['%s has no toolbox/ subfolder, so it is not a Gauss-Jackson ' ...
         'repository root. Run the gjToolboxSetup that sits beside the ' ...
         'toolbox/ folder you mean to use.'], root);
end

candidates = ["toolbox", "tests", "tools", "examples"];
added = strings(1, 0);
for k = 1:numel(candidates)
    folder = fullfile(root, char(candidates(k)));
    if exist(folder, 'dir') ~= 7
        continue
    end
    if iOnPath(folder)
        continue
    end
    addpath(folder);
    added(end + 1) = string(folder);                             %#ok<AGROW>
end

if opt.RegisterDocs
    htmlDir = fullfile(root, 'toolbox', 'doc', 'html');
    if exist(htmlDir, 'dir') == 7
        try
            builddocsearchdb(htmlDir);
        catch err
            % Never fatal: the toolbox is fully usable without a search
            % index, and a failure here must not stop a user from computing.
            if opt.Verbose
                fprintf(['gjToolboxSetup: help index not rebuilt (%s). ' ...
                    '"doc gjToolbox.versionInfo" may not resolve; ' ...
                    '"help gjToolbox.versionInfo" ' ...
                    'always will.\n'], err.message);
            end
        end
    end
end

if opt.Verbose
    try
        fprintf('%s\n', gjToolbox.versionInfo("string"));
    catch
        fprintf('Gauss-Jackson Toolbox (gjToolbox.versionInfo did not resolve)\n');
    end
    if isempty(added)
        fprintf('  path   : already set up, nothing added\n');
    else
        fprintf('  added  : %s\n', strjoin(added, ', '));
    end
    fprintf('  tests  : run_gjToolbox()      writes tests/last_run.txt\n');
    fprintf('  build  : buildtool      check + test\n');
end

if nargout == 0
    clear added
end
end

% =========================================================================
function tf = iOnPath(folder)
%IONPATH True when FOLDER is already on the MATLAB search path.
%   Compared as canonical absolute paths, because a relative entry and an
%   absolute one naming the same folder are the same folder, and adding it
%   twice would make the returned list of additions a lie.
parts = strsplit(path, pathsep);
target = iCanonical(folder);
tf = false;
for k = 1:numel(parts)
    if strcmp(iCanonical(parts{k}), target)
        tf = true;
        return
    end
end
end

% =========================================================================
function p = iCanonical(folder)
%ICANONICAL A comparable form of a folder name: absolute, no trailing sep.
%   On Windows the comparison is case-insensitive, matching the file system.
p = char(folder);
if isempty(p)
    return
end
info = dir(p);
if ~isempty(info)
    p = info(1).folder;
end
while numel(p) > 1 && p(end) == filesep
    p(end) = [];
end
if ispc
    p = lower(p);
end
end
