function [added, report] = setup_odeSuite(varargin)
%SETUP_ODESUITE Set up odeSuite, the Gauss-Jackson Toolbox: path, kernel, docs.
%   Run this once after a clone or a git pull, from anywhere: the function
%   finds the repository root from its own file location, so the current
%   folder does not matter. It is the whole installation (decision D-241)
%   and the ONLY setup of this repository, named after it as in every
%   astrobayer toolbox (decision D-329, docs/DATA_POOL.md section 5): with no
%   arguments it sets the path, checks the MATLAB release and the toolboxes
%   this one needs, saves the path, builds the native kernel when it is
%   missing or stale, registers the documentation and prints what it did.
%   It downloads nothing, creates no folder and stores no setting.
%
%   WHAT IT DOES, IN ORDER
%   1. PATH. It adds the repository root (so that SETUP_ODESUITE and
%      RUNTEST_ODESUITE are callable from any folder and the gjToolbox
%      namespace +gjToolbox/ is visible), plus tests/, tools/ and
%      examples/ when they exist. Only folders that EXIST are added: ADDPATH
%      warns on a missing target, and a warning raised by the setup would
%      land in the very warning inventory RUNTEST_ODESUITE uses to judge a
%      run.
%   2. CHECK. It asks gjToolbox.versionInfo("check") whether this MATLAB is
%      new enough, then checks the toolboxes this one needs: on the path,
%      at a minimum version. odeSuite needs NONE, so the table is empty; the
%      check is there because every astrobayer setup has it. A toolbox that
%      is missing or too old is NEVER fetched or set up from here: the setup
%      stops with gjToolbox:setup:missingDependency, which names the
%      repository to clone and the setup to run first. The check comes
%      after the path because the release floor lives in versionInfo, and
%      before SAVEPATH, so a refused setup has written nothing.
%   3. SAVE. Unless Save = false, it calls SAVEPATH so that the path survives
%      the next MATLAB start (decision D-240). It writes pathdef.m, a
%      machine-global file, so a session that only wants to try the toolbox,
%      a CI job or a test passes Save = false. A SAVEPATH that fails - a
%      shared or read-only installation, typically - is the WARNING
%      gjToolbox:setup:savepath, never an error.
%   4. BUILD. A git pull brings the C sources in mex/ but not the binary,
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
%   5. DOCS. It asks MATLAB to rebuild the Help browser search index so that
%      "doc gjToolbox.versionInfo" resolves. A failure is reported, never
%      raised.
%   6. REPORT. With Verbose = true it prints one line per step, saying what
%      was done or why it was skipped; the same is returned in REPORT.
%
%   This toolbox reads and writes no data, so the setup has no data
%   instructions to print and no DataPool option (docs/DATA_POOL.md
%   section 6); its "data" line says so.
%
%   SYNTAX
%     setup_odeSuite()
%     added = setup_odeSuite()
%     [added, report] = setup_odeSuite()
%     ... = setup_odeSuite(RegisterDocs = false)
%     ... = setup_odeSuite(Verbose = false)
%     ... = setup_odeSuite(Save = false)
%     ... = setup_odeSuite(Build = "never")
%
%   INPUTS
%     RegisterDocs  logical [1 x 1]  Rebuild the Help browser search index.
%                                    Default true. Nothing except "doc"
%                                    depends on it, so a test fixture turns
%                                    it off.
%     Verbose       logical [1 x 1]  Print the version banner and one line
%                                    per step, and let the build print its
%                                    compiler output. Default true.
%     FileID        double  [1 x 1]  File identifier from fopen the report
%                                    lines also go to; -1 (default) none
%                                    (ci-admin R8). The compiler output of
%                                    the build is MATLAB's own.
%     ShowOnScreen  logical [1 x 1]  Print the report lines on screen.
%                                    Default true.
%     Save          logical [1 x 1]  Call SAVEPATH after the path is set, so
%                                    it persists across MATLAB sessions.
%                                    Default true. Pass false in CI, in tests
%                                    and wherever pathdef.m must not change.
%     Build         string  [1 x 1]  When to build the native kernel:
%                                    "auto"   - only when it is missing or
%                                               older than a mex/ source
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
%               .Needs        string  [1 x 1]  "none", or the toolboxes
%                                              found, comma separated
%               .Saved        logical [1 x 1]  SAVEPATH ran and succeeded
%               .Build        string  [1 x 1]  "built", "current",
%                                              "skipped", "noSources",
%                                              "noCompiler" or "failed"
%               .BuildDetail  string  [1 x 1]  one line saying why
%               .Docs         string  [1 x 1]  "registered", "skipped" or
%                                              "failed"
%
%   ERRORS
%     gjToolbox:setup:noToolbox  The folder holding this file has no +gjToolbox/
%                          subfolder, so it is not a Gauss-Jackson
%                          repository root.
%     gjToolbox:setup:missingDependency  A toolbox this one needs is not on
%                          the path or is older than the minimum. The
%                          message lists each, its repository and its setup.
%                          Nothing was saved, built or registered.
%     gjToolbox:setup:badHook    An unknown name was passed to the test hook.
%     gjToolbox:version:matlabTooOld  This MATLAB is older than the release
%                          gjToolbox.versionInfo names as the minimum.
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
%     and the returned list means what it says. The dependency check is one
%     pass over a table with one row per toolbox - name, probe function
%     (which returns its version as "X.Y.Z"), minimum version, repository
%     and setup - and raises ONE error listing every row that fails.
%     setup_odeSuite('testHook', 'checkDependencies', rows) runs that pass on
%     rows a test supplies, which is how an empty table is still tested.
%     SAVEPATH runs after the path is complete, so what it saves is exactly
%     the path this call produced.
%     The build runs after the path, because gjToolboxBuild.buildMex calls
%     the built gateway through gjToolbox.nativeStepper to prove it loads.
%     With Verbose = false the build's own output is captured by EVALC and
%     dropped; its warnings are not. Doc registration is BUILDDOCSEARCHDB
%     over html, which is where info.xml points.
%
%   EXAMPLE
%     setup_odeSuite();
%     summary = runTest_odeSuite("fast");
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also RUNTEST_ODESUITE, GJTOOLBOX.VERSIONINFO, GJTOOLBOXBUILD.BUILDMEX,
%   GJTOOLBOXBUILD.MEXSTATE, BUILDTOOL, ADDPATH, SAVEPATH, BUILDDOCSEARCHDB.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).
%   Revised 2026-12-11 14:20 UTC by Claude Fable 5.2 (Anthropic): renamed from
%   the former setup name, release and dependency check, root on the path (D-329).

% The test hook is dispatched FIRST, as in runTest_odeSuite: it takes its own
% argument list and sets nothing up.
if nargin >= 1 && (ischar(varargin{1}) || isstring(varargin{1})) && ...
        strcmp(char(varargin{1}), 'testHook')
    added = iTestHook(varargin{2:end});
    return
end
opt = iParseOptions(varargin{:});
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), opt.FileID, ...
    opt.ShowOnScreen);                                         % R8

root = fileparts(mfilename('fullpath'));
if exist(fullfile(root, '+gjToolbox'), 'dir') ~= 7
    error('gjToolbox:setup:noToolbox', ...
        ['%s has no +gjToolbox/ subfolder, so it is not a Gauss-Jackson ' ...
         'repository root. Run the setup_odeSuite that sits beside the ' ...
         '+gjToolbox/ folder you mean to use.'], root);
end

% The root itself first: the two entry points live there, and nothing else
% that is a function does.
candidates = ["", "tests", "tools", "examples"];
added = strings(1, 0);
for k = 1:numel(candidates)
    folder = fullfile(root, char(candidates(k)));
    if strlength(candidates(k)) == 0
        folder = root;
    end
    if exist(folder, 'dir') ~= 7
        continue
    end
    if iOnPath(folder)
        continue
    end
    addpath(folder);
    added(end + 1) = string(folder);                             %#ok<AGROW>
end

% BEFORE savepath, build and docs: a refused setup leaves nothing on disk.
gjToolbox.versionInfo("check");
needs = iCheckDependencies(iDependencies());

saved = false;
if opt.Save
    saved = iSavePath();
end

[build, buildDetail] = iBuild(root, opt.Build, opt.Verbose);
[docs, docsDetail] = iRegisterDocs(root, opt.RegisterDocs);

report = struct('Added', added, 'Needs', needs, 'Saved', saved, ...
    'Build', build, 'BuildDetail', buildDetail, 'Docs', docs);

if opt.Verbose
    try
        say('%s\n', gjToolbox.versionInfo("string"));
    catch
        say('Gauss-Jackson Toolbox (gjToolbox.versionInfo did not resolve)\n');
    end
    if isempty(added)
        say('  path   : already set up, nothing added\n');
    else
        say('  path   : added %s\n', strjoin(added, ', '));
    end
    if needs == "none"
        say('  needs  : no other toolbox\n');
    else
        say('  needs  : %s, found\n', needs);
    end
    if saved
        say('  saved  : path written by savepath\n');
    elseif ~opt.Save
        say('  saved  : no (Save = false), this session only\n');
    else
        say('  saved  : NO, savepath failed (see the warning)\n');
    end
    say('  build  : %s - %s\n', build, buildDetail);
    say('  docs   : %s - %s\n', docs, docsDetail);
    say('  data   : none, this toolbox reads and writes no data\n');
    say('  tests  : runTest_odeSuite("fast")   writes tests/last_run.txt\n');
    say('  try    : gjExample01QuickStart\n');
end

if nargout == 0
    clear added
end
end

% =========================================================================
function opt = iParseOptions(opt)
%IPARSEOPTIONS Name-value options of the setup, via an arguments block.
arguments
    opt.RegisterDocs (1, 1) logical = true
    opt.Verbose      (1, 1) logical = true
    opt.Save         (1, 1) logical = true
    opt.Build        (1, 1) string ...
        {mustBeMember(opt.Build, ["auto", "always", "never"])} = "auto"
    opt.FileID       (1, 1) double {mustBeInteger} = -1
    opt.ShowOnScreen (1, 1) logical = true
end
end

% =========================================================================
function out = iTestHook(what, varargin)
%ITESTHOOK Reach the setup's pure helpers from a test class.
%   SYNTAX
%     needs = setup_odeSuite('testHook', 'checkDependencies', rows)
%     rows  = setup_odeSuite('testHook', 'dependencies')
%     tf    = setup_odeSuite('testHook', 'versionLess', have, need)
%   ERRORS
%     gjToolbox:setup:badHook  WHAT names no helper.
switch char(what)
    case 'checkDependencies'
        out = iCheckDependencies(varargin{:});
    case 'dependencies'
        out = iDependencies();
    case 'versionLess'
        out = iVersionLess(varargin{:});
    otherwise
        error('gjToolbox:setup:badHook', ...
            ['''%s'' names no helper. Available: checkDependencies, ' ...
             'dependencies, versionLess.'], char(what));
end
end

% =========================================================================
function rows = iDependencies()
%IDEPENDENCIES The toolboxes odeSuite needs: none.
%   The table is the pattern of every astrobayer setup, one row per toolbox:
%     .name        char  what to call it in a message
%     .probe       char  a function whose presence on the path proves the
%                        toolbox is set up, and which returns its version as
%                        "X.Y.Z" when called with no arguments
%     .minVersion  char  the lowest version the tests pass with
%     .repository  char  where to clone it from
%     .setup       char  the setup to run there first
rows = struct('name', {}, 'probe', {}, 'minVersion', {}, ...
    'repository', {}, 'setup', {});
end

% =========================================================================
function needs = iCheckDependencies(rows)
%ICHECKDEPENDENCIES One error naming every toolbox missing or too old.
%   Nothing is cloned, added to the path or set up from here (D-329).
%   INPUTS   rows   struct [1 x r]  as IDEPENDENCIES returns them
%   OUTPUTS  needs  string [1 x 1]  "none" for an empty table, otherwise the
%                                   names found, comma separated
lines = strings(1, 0);
for k = 1:numel(rows)
    if isempty(which(rows(k).probe))
        lines(end + 1) = sprintf('%s is not on the path', rows(k).name); %#ok<AGROW>
    else
        have = string(feval(rows(k).probe));
        if ~iVersionLess(have, rows(k).minVersion)
            continue
        end
        lines(end + 1) = sprintf('%s is %s, %s or later is needed', ...
            rows(k).name, have, rows(k).minVersion);             %#ok<AGROW>
    end
    lines(end + 1) = sprintf('    clone %s and run %s there', ...
        rows(k).repository, rows(k).setup);                      %#ok<AGROW>
end
if ~isempty(lines)
    error('gjToolbox:setup:missingDependency', ...
        ['setup_odeSuite: odeSuite needs toolboxes that are not set up. ' ...
         'This setup fetches and sets up nothing; do it yourself, then ' ...
         'run setup_odeSuite again:\n  %s'], strjoin(lines, '\n  '));
end
if isempty(rows)
    needs = "none";
else
    needs = strjoin(string({rows.name}), ", ");
end
end

% =========================================================================
function tf = iVersionLess(have, need)
%IVERSIONLESS True when version text HAVE ("X.Y.Z") is lower than NEED.
%   Missing parts count as zero: major.minor equals major.minor with patch 0.
h = sscanf(char(have), '%d.%d.%d').';
n = sscanf(char(need), '%d.%d.%d').';
h(end + 1:3) = 0;
n(end + 1:3) = 0;
k = find(h ~= n, 1);
tf = ~isempty(k) && h(k) < n(k);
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
    warning('gjToolbox:setup:build', 'setup_odeSuite: %s', detail);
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
        ['setup_odeSuite: the native kernel is owed a build (%s) but MEX ' ...
         'has no C compiler selected. The native binding refuses with ' ...
         'gjToolbox:native:notBuilt until it is built; everything else ' ...
         'works. Run "mex -setup C", then setup_odeSuite again.'], ...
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
        ['setup_odeSuite: the native kernel did not build (%s). The ' ...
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
htmlDir = fullfile(root, 'html');
if exist(htmlDir, 'dir') ~= 7
    detail = "no html, run ""buildtool doc""";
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
        ['setup_odeSuite: the path is set for this session but was not ' ...
         'saved (%s). pathdef.m is probably not writable; call ' ...
         'setup_odeSuite from your startup.m instead, or pass ' ...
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
