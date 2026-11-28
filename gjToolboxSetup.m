function [added, report] = gjToolboxSetup(opt)
%GJTOOLBOXSETUP Install the Gauss-Jackson Toolbox: path, saved path, kernel, docs.
%   Run this once after a clone or a git pull, from anywhere: the function
%   finds the repository root from its own file location, so the current
%   folder does not matter. It is the whole installation (decision D-241):
%   with no arguments it sets the path, saves it, builds the native kernel
%   when it is missing or stale, registers the documentation and prints what
%   it did. Every step has an option that turns it off.
%
%   WHAT IT DOES, IN ORDER
%   1. PATH. It adds toolbox/ (which makes the gjToolbox namespace visible),
%      plus tests/, tools/ and examples/ when they exist. Only folders that
%      EXIST are added: ADDPATH warns on a missing target, and a warning
%      raised by the setup would land in the very warning inventory
%      RUN_GJTOOLBOX uses to judge a run.
%   2. SAVE. Unless Save = false, it calls SAVEPATH so that the path survives
%      the next MATLAB start (decision D-240). It writes pathdef.m, a
%      machine-global file, so a session that only wants to try the toolbox,
%      a CI job or a test passes Save = false. A SAVEPATH that fails - a
%      shared or read-only installation, typically - is the WARNING
%      gjToolbox:setup:savepath, never an error.
%   3. BUILD. A git pull brings the C sources in csrc/ but not the binary,
%      and without it the native binding refuses with
%      gjToolbox:native:notBuilt. With Build = "auto" (the default) the
%      setup asks gjToolboxBuild.mexState whether the gateway is missing or
%      older than a source, and only then calls gjToolboxBuild.buildMex, the
%      one definition of the build (D-236). A machine without a C compiler
%      gets the WARNING gjToolbox:setup:noCompiler and the setup continues;
%      the native binding then refuses exactly as it did before, and every
%      MATLAB binding works. A build that fails is the WARNING
%      gjToolbox:setup:build, for the same reason: nothing else in the setup
%      depends on the kernel.
%   4. DOCS. It asks MATLAB to rebuild the Help browser search index so that
%      "doc gjToolbox.versionInfo" resolves. A failure is reported, never
%      raised.
%   5. REPORT. With Verbose = true it prints one line per step, saying what
%      was done or why it was skipped; the same is returned in REPORT.
%
%   This toolbox reads and writes no data, so the data-pool steps of the
%   setup convention do not apply (docs/DATA_POOL.md).
%
%   SYNTAX
%     gjToolboxSetup()
%     added = gjToolboxSetup()
%     [added, report] = gjToolboxSetup()
%     ... = gjToolboxSetup(RegisterDocs = false)
%     ... = gjToolboxSetup(Verbose = false)
%     ... = gjToolboxSetup(Save = false)
%     ... = gjToolboxSetup(Build = "never")
%
%   INPUTS
%     RegisterDocs  logical [1 x 1]  Rebuild the Help browser search index.
%                                    Default true. Nothing except "doc"
%                                    depends on it, so a test fixture turns
%                                    it off.
%     Verbose       logical [1 x 1]  Print the version banner and one line
%                                    per step, and let the build print its
%                                    compiler output. Default true.
%     Save          logical [1 x 1]  Call SAVEPATH after the path is set, so
%                                    it persists across MATLAB sessions.
%                                    Default true. Pass false in CI, in tests
%                                    and wherever pathdef.m must not change.
%     Build         string  [1 x 1]  When to build the native kernel:
%                                    "auto"   - only when it is missing or
%                                               older than a csrc/ source
%                                               (default);
%                                    "always" - on every call;
%                                    "never"  - not at all.
%
%   OUTPUTS
%     added   string  [1 x k]  The folders actually added to the path, in the
%                              order they were added. Empty when every folder
%                              was already on the path.
%     report  struct  [1 x 1]  What each step did. Fields:
%               .Added        string  [1 x k]  the same as ADDED
%               .Saved        logical [1 x 1]  SAVEPATH ran and succeeded
%               .Build        string  [1 x 1]  "built", "current",
%                                              "skipped", "noSources",
%                                              "noCompiler" or "failed"
%               .BuildDetail  string  [1 x 1]  one line saying why
%               .Docs         string  [1 x 1]  "registered", "skipped" or
%                                              "failed"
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
%     gjToolbox:setup:noCompiler A build is owed but MEX has no C compiler
%                          selected. The kernel stays unbuilt (or stale);
%                          run "mex -setup C" and call the setup again.
%     gjToolbox:setup:build      The build was attempted, or the kernel's
%                          state inspected, and that raised an error. Its
%                          message is quoted.
%
%   ALGORITHM
%     The root is FILEPARTS of this file. Candidate folders are filtered
%     against the disk, then against PATH so that a repeated call is a no-op
%     and the returned list means what it says. SAVEPATH runs after the path
%     is complete, so what it saves is exactly the path this call produced.
%     The build runs after the path, because gjToolboxBuild.buildMex calls
%     the built gateway through gjToolbox.nativeStepper to prove it loads.
%     With Verbose = false the build's own output is captured by EVALC and
%     dropped; its warnings are not. Doc registration is BUILDDOCSEARCHDB
%     over toolbox/doc/html, which is where info.xml points.
%
%   EXAMPLE
%     gjToolboxSetup();
%     summary = run_gjToolbox();
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also RUN_GJTOOLBOX, GJTOOLBOX.VERSIONINFO, GJTOOLBOXBUILD.BUILDMEX,
%   GJTOOLBOXBUILD.MEXSTATE, BUILDTOOL, ADDPATH, SAVEPATH, BUILDDOCSEARCHDB.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).

arguments
    opt.RegisterDocs (1, 1) logical = true
    opt.Verbose      (1, 1) logical = true
    opt.Save         (1, 1) logical = true
    opt.Build        (1, 1) string ...
        {mustBeMember(opt.Build, ["auto", "always", "never"])} = "auto"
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

[build, buildDetail] = iBuild(root, opt.Build, opt.Verbose);
[docs, docsDetail] = iRegisterDocs(root, opt.RegisterDocs);

report = struct('Added', added, 'Saved', saved, 'Build', build, ...
    'BuildDetail', buildDetail, 'Docs', docs);

if opt.Verbose
    try
        fprintf('%s\n', gjToolbox.versionInfo("string"));
    catch
        fprintf('Gauss-Jackson Toolbox (gjToolbox.versionInfo did not resolve)\n');
    end
    if isempty(added)
        fprintf('  path   : already set up, nothing added\n');
    else
        fprintf('  path   : added %s\n', strjoin(added, ', '));
    end
    if saved
        fprintf('  saved  : path written by savepath\n');
    elseif ~opt.Save
        fprintf('  saved  : no (Save = false), this session only\n');
    else
        fprintf('  saved  : NO, savepath failed (see the warning)\n');
    end
    fprintf('  build  : %s - %s\n', build, buildDetail);
    fprintf('  docs   : %s - %s\n', docs, docsDetail);
    fprintf('  data   : none, this toolbox reads and writes no data\n');
    fprintf('  tests  : run_gjToolbox()      writes tests/last_run.txt\n');
end

if nargout == 0
    clear added
end
end

% =========================================================================
function [status, detail] = iBuild(root, mode, verbose)
%IBUILD Build the native kernel when MODE asks for it; never raise.
%   Every outcome is a status and a one-line detail for the report. A build
%   that is owed but cannot happen is a warning with an identifier, because
%   the path and the MATLAB bindings are usable without the kernel and the
%   native binding refuses on its own with gjToolbox:native:notBuilt.
if mode == "never"
    status = "skipped";
    detail = "Build = ""never""";
    return
end
try
    state = gjToolboxBuild.mexState(root);
catch err
    status = "failed";
    detail = "could not inspect the kernel: " + string(err.message);
    warning('gjToolbox:setup:build', 'gjToolboxSetup: %s', detail);
    return
end
if state.Sources == 0
    status = "noSources";
    detail = state.Reason;
    return
end
if mode == "auto" && ~state.Stale
    status = "current";
    detail = state.Reason;
    return
end
cc = gjToolboxBuild.compilerName();
if cc == ""
    status = "noCompiler";
    detail = state.Reason + ", and no C compiler, so not built";
    warning('gjToolbox:setup:noCompiler', ...
        ['gjToolboxSetup: the native kernel is owed a build (%s) but MEX ' ...
         'has no C compiler selected. The native binding refuses with ' ...
         'gjToolbox:native:notBuilt until it is built; everything else ' ...
         'works. Run "mex -setup C", then gjToolboxSetup again.'], ...
        state.Reason);
    return
end
try
    if verbose
        gjToolboxBuild.buildMex();
    else
        evalc('gjToolboxBuild.buildMex();');
    end
    status = "built";
    detail = "gj_stepper." + mexext + " built with " + cc + " (" + ...
        state.Reason + ")";
catch err
    status = "failed";
    detail = "the build raised " + string(err.identifier) + ": " + ...
        string(err.message);
    warning('gjToolbox:setup:build', ...
        ['gjToolboxSetup: the native kernel did not build (%s). The ' ...
         'native binding refuses until it does; everything else works. ' ...
         'Run "buildtool mex" to see the full compiler output.'], detail);
end
end

% =========================================================================
function [status, detail] = iRegisterDocs(root, register)
%IREGISTERDOCS Rebuild the Help browser search index; never raise.
%   Never fatal: the toolbox is fully usable without a search index, and a
%   failure here must not stop a user from computing.
status = "skipped";
detail = "RegisterDocs = false";
if ~register
    return
end
htmlDir = fullfile(root, 'toolbox', 'doc', 'html');
if exist(htmlDir, 'dir') ~= 7
    detail = "no toolbox/doc/html, run ""buildtool doc""";
    return
end
try
    builddocsearchdb(htmlDir);
    status = "registered";
    detail = "Help browser search index rebuilt";
catch err
    status = "failed";
    detail = "help index not rebuilt (" + string(err.message) + ...
        "), ""help gjToolbox.versionInfo"" always works";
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
