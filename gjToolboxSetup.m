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
%   Then, unless Save = false, it calls SAVEPATH so that the path survives
%   the next MATLAB start (decision D-240, ruled by the owner 2026-11-28 so
%   that toolboxInstaller can offer "Save path (savepath)" for every package
%   alike). Saving is the default because a user who installs a toolbox
%   expects to find it again tomorrow. It writes pathdef.m, a machine-global
%   file, so a session that only wants to try the toolbox, a CI job or a test
%   passes Save = false. A SAVEPATH that fails - a shared or read-only
%   installation, typically - is a WARNING, gjToolbox:setup:savepath, and
%   never an error: the path is set for this session either way, and the
%   user can still make it permanent from startup.m.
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
%     added = gjToolboxSetup(Save = false)
%
%   INPUTS
%     RegisterDocs  logical [1 x 1]  Rebuild the Help browser search index.
%                                    Default true. This is by far the slowest
%                                    part of the function and nothing except
%                                    "doc" depends on it, so a test fixture
%                                    turns it off.
%     Verbose       logical [1 x 1]  Print what was added and the version
%                                    banner. Default true.
%     Save          logical [1 x 1]  Call SAVEPATH after the path is set, so
%                                    it persists across MATLAB sessions.
%                                    Default true. Pass false in CI, in tests
%                                    and wherever pathdef.m must not change.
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
%   WARNINGS
%     gjToolbox:setup:savepath   Save is true and SAVEPATH returned nonzero
%                          or raised an error. The path is still set for
%                          the current session.
%
%   ALGORITHM
%     The root is FILEPARTS of this file. Candidate folders are filtered
%     against the disk, then against PATH so that a repeated call is a no-op
%     and the returned list means what it says. Doc registration is
%     BUILDDOCSEARCHDB over toolbox/doc/html, which is where info.xml points.
%     SAVEPATH runs after the path is complete and before the doc index, so
%     what it saves is exactly the path this call produced.
%
%   EXAMPLE
%     gjToolboxSetup();
%     summary = run_gjToolbox();
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also RUN_GJTOOLBOX, GJTOOLBOX.VERSIONINFO, BUILDTOOL, ADDPATH, SAVEPATH,
%   BUILDDOCSEARCHDB.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).

arguments
    opt.RegisterDocs (1, 1) logical = true
    opt.Verbose      (1, 1) logical = true
    opt.Save         (1, 1) logical = true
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

saved = false;
if opt.Save
    saved = iSavePath();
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
    if saved
        fprintf('  saved  : path written by savepath\n');
    elseif ~opt.Save
        fprintf('  saved  : no (Save = false), this session only\n');
    end
    fprintf('  tests  : run_gjToolbox()      writes tests/last_run.txt\n');
    fprintf('  build  : buildtool      check + test\n');
end

if nargout == 0
    clear added
end
end

% =========================================================================
function saved = iSavePath()
%ISAVEPATH Call SAVEPATH; a failure is a warning, never an error.
%   SAVEPATH reports failure by returning 1, and can also raise. Both become
%   gjToolbox:setup:savepath, because the path is already set for this
%   session and a refused pathdef.m must not stop anyone from computing.
reason = '';
try
    status = savepath();
    if status ~= 0
        reason = sprintf('savepath returned %d', status);
    end
catch err
    reason = err.message;
end
saved = isempty(reason);
if ~saved
    warning('gjToolbox:setup:savepath', ...
        ['gjToolboxSetup: the path is set for this session but was not ' ...
         'saved (%s). pathdef.m is probably not writable; call ' ...
         'gjToolboxSetup from your startup.m instead, or pass ' ...
         'Save = false.'], reason);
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
