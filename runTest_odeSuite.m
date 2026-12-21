function summary = runTest_odeSuite(varargin)
%RUNTEST_ODESUITE Run the Gauss-Jackson test suite, one tier, into tests/last_run.txt.
%   THIS IS THE ONE RUNNER, and the only test entry point of the repository,
%   named after it as in every astrobayer toolbox (decision D-329,
%   docs/DATA_POOL.md section 5). A developer, "buildtool test" and the CI
%   job call this file and nothing else. It runs one of two TIERS:
%     "fast"  (default) every deterministic tag. What every pull request
%             runs. It reads no data folder and no network.
%     "deep"  the fast tier plus the tag "speed", the wall-clock timings,
%             whose verdict depends on the machine. It runs only when
%             somebody starts it.
%   odeSuite reads no data, so there is no "realdata" tag and no DataPool
%   option here (docs/DATA_POOL.md section 6).
%
%   It is both the narrow tool and the acceptance
%   gate: with no arguments it verifies the shipped tree, runs every static
%   check that "buildtool check" runs, executes every discovered test class,
%   and writes ONE file that carries the whole verdict. There is no second
%   engine that could disagree with it about what "the suite" means, and no
%   result worth reading that is not in that file.
%
%   The file it writes is the only channel back from your MATLAB to a review.
%   Upload tests/last_run.txt; everything needed to judge the round is in it.
%
%   SYNTAX
%     runTest_odeSuite()
%     summary = runTest_odeSuite()
%     summary = runTest_odeSuite(tier)
%     summary = runTest_odeSuite("deep")
%     summary = runTest_odeSuite(..., "Suite", "tBudget")
%     summary = runTest_odeSuite(..., "Name", "*Exceeded*")
%     summary = runTest_odeSuite(..., "Tag", ["unit" "speed"])
%     summary = runTest_odeSuite(..., "LogFile", "C:\temp\gjt.txt")
%     summary = runTest_odeSuite(..., "Strict", true)
%     runTest_odeSuite(tier, "Exit", true)
%
%   INPUTS
%     tier             string  [1 x 1]  "fast" or "deep". Optional and
%                                       positional, ahead of the name-value
%                                       pairs. Default "fast".
%     Suite            string  [1 x 1]  Run only this test class. A bare name
%                                       ("tBudget"), a file name ("tBudget.m")
%                                       or a path. Default "" (every class).
%     Name             string  [1 x 1]  Extra test-NAME filter handed to
%                                       RUNTESTS, e.g. "*Exceeded*".
%                                       Default "" (no filter).
%     Tag              string  [1 x t]  Explicit tag selection, overriding the
%                                       tier's set. Default: the tier's -
%                                       for "fast" every DETERMINISTIC tag
%                                       of the registry in IKNOWNTAGS; "deep"
%                                       adds "speed", the only
%                                       machine-dependent one.
%     LogFile          string  [1 x 1]  Where to write the single output file.
%                                       Default tests/last_run.txt. Pass ""
%                                       to disable logging entirely.
%     Strict           logical [1 x 1]  Throw gjToolbox:runTests:gateFailed when the
%                                       gate is not green, so an automated
%                                       caller fails loudly. Default false.
%     Label            string  [1 x 1]  What to record in the log header as
%                                       the origin of this run. The build
%                                       tasks pass their own name; a direct
%                                       call leaves it "" and the runner
%                                       works it out from the stack. It
%                                       exists because one runner writing one
%                                       file means the file must say who
%                                       asked for it.
%     FileID           double  [1 x 1]  File identifier from fopen the
%                                       console lines also go to; -1
%                                       (default) none (ci-admin R8).
%     ShowOnScreen     logical [1 x 1]  Print the console lines on screen.
%                                       Default true.
%     Exit             logical [1 x 1]  End MATLAB when the run is over, with
%                                       status 0 for a green gate and 1
%                                       otherwise. For batch runs
%                                       (matlab -batch). Default false.
%     AllowIncomplete  logical [1 x 1]  Treat incomplete (filtered or errored)
%                                       test points as acceptable. Default
%                                       false: at this stage of the project no
%                                       test may skip itself, and a filtered
%                                       test is not a passing test.
%
%   OUTPUTS
%     summary  struct  [1 x 1]  The run, machine readable. Fields:
%       .suite       struct  [1 x S]  one row per DISCOVERED class, fields
%                                       .name        char    class name
%                                       .loaded      logical file loaded, ran
%                                       .passed      double  passing points
%                                       .failed      double  failing points
%                                       .incomplete  double  points not done
%                                       .total       double  points in file
%                                       .secs        double  wall clock, s
%                                       .message     char    load error or ''
%       .skipped     cellstr [1 x K]  files in tests/ that match the glob but
%                                     are not a CLASSDEF, with the reason
%       .passed      double  [1 x 1]  grand total of passing points
%       .failed      double  [1 x 1]  grand total of failing points
%       .incomplete  double  [1 x 1]  grand total of incomplete points
%       .total       double  [1 x 1]  grand total of points that RAN
%       .secs        double  [1 x 1]  wall clock for the whole run, s
%       .loadErrors  cellstr [1 x E]  'class: message' per file that did not
%                                     load; the totals EXCLUDE those files
%       .warnings    struct  [1 x W]  inventory, descending by count, fields
%                                     .identifier char, .count double
%       .unexpected  cellstr [1 x U]  identifiers outside the baseline
%       .armed       cellstr [1 x A]  project warnings that were OFF on entry
%                                     and were re-armed for the duration
%       .manifest    struct  [1 x 1]  transfer check; see the ALGORITHM below
%                                       .ok       logical  every listed file
%                                                          present and matching
%                                       .checked  double   files compared
%                                       .findings cellstr  one sentence each
%                                       .path     char     manifest read or ''
%       .static      struct  [1 x 1]  the static half of the gate, fields
%                                       .ok          logical
%                                       .version     table   version literals
%                                       .help        table   help conformance
%                                       .analyzer    cellstr error severity
%                                       .ranAnalyzer logical CODEISSUES ran
%                                       .errors      cellstr check itself broke
%                                       .native      struct  .built logical,
%                                                    .note char - REPORTED,
%                                                    never gating (D-122)
%       .env         struct  [1 x 1]  machine and release; see IENVIRONMENT
%       .setupErrors cellstr [1 x P]  instrumentation steps that threw.
%                                     Non-empty means NOT green: the run
%                                     happened, but something that observes
%                                     it is broken
%       .tier        char    [1 x k]  'fast' or 'deep', as asked for
%       .tags        string  [1 x t]  the tag selection actually used
%       .tagAudit    struct  [1 x 1]  the tree's tags against that selection;
%                                     .ok false means a tag exists that no
%                                     tier names, which is NOT green, and
%                                     .excluded counts the points this tier
%                                     deliberately left out. See ISCANTAGS
%       .label       char    [1 x k]  what invoked this run
%       .green       logical [1 x 1]  the gate; see the GATE section below
%       .logFile     char    [1 x L]  the file written, '' when disabled
%       .nested      logical [1 x 1]  true when this call was REFUSED because
%                                     a run was already in progress; a nested
%                                     summary is not a result
%
%   ERRORS
%     gjToolbox:runTests:noToolbox      The folder of this file has no +gjToolbox/
%                               folder, so it is not the repository root.
%     gjToolbox:runTests:badTier        The tier is neither "fast" nor "deep".
%     gjToolbox:runTests:noSuchSuite    The Suite value matches no file in tests/.
%                               The message lists what does exist.
%     gjToolbox:runTests:gateFailed     Strict was true and the gate was not green.
%     gjToolbox:runTests:badManifest    The manifest verifier was pointed at a path
%                               that is not a folder. A caller bug.
%     gjToolbox:runTests:badDepthAction The nesting helper was called with an unknown
%                               action. A bug in this file.
%     gjToolbox:runTests:badHook        An unknown name was passed to the test hook.
%     gjToolbox:runTests:badInventory   IUNEXPECTEDWARNINGS was handed something that
%                               is not a warning inventory.
%     gjToolbox:runTests:noLog          Warning, not an error: the log file could not
%                               be opened for writing.
%     gjToolbox:runTests:summaryFailed  Warning, not an error: the console summary
%                               could not be printed. The log is unaffected.
%
%   ALGORITHM
%     0. Remember the path, call setup_odeSuite(Save = false) - which sets
%        the path for this session, builds the native kernel when it is
%        stale and writes nothing else - and restore the path found when
%        the run ends, however it ends.
%     1. Verify tools/MANIFEST.txt against the tree BEFORE discovering a
%        single suite. The zip is the only channel between the authoring
%        sandbox and this machine and transfers lose files; a lost class drops
%        silently out of a discovery-based runner and the totals still read
%        green over what did arrive. Base MATLAB has no SHA, so the cheap
%        two-part checksum in the manifest is what is verified: it catches
%        truncation, substitution and reordering, which is the whole of the
%        transfer-loss failure mode.
%     2. Run the STATIC half of the gate: the hard-coded version scan, the
%        help-text conformance scan and, where available, CODEISSUES at error
%        severity. These are the checks the "check" build task runs. Running
%        them here too is what makes the single uploaded file answer the WHOLE
%        acceptance gate rather than half of it.
%     3. Discover tests/t*.m, keep the CLASSDEF files, and call RUNTESTS once
%        per file. Per-file invocation is what makes a load failure
%        attributable: RUNTESTS over a folder silently omits a file that fails
%        to load, so the remaining files still report green while an entire
%        class never ran.
%     4. Harvest warning identifiers from the captured console text with
%        verbose warnings on, that being the only way to see the identifier of
%        a warning raised inside RUNTESTS.
%     5. Write the log, THEN print the console summary. A failure while
%        printing must cost the report, never the record.
%
%   GATE
%     Green means ALL of: the manifest verified; the static checks clean; the
%     TAG AUDIT clean; no instrumentation step threw; at least one class
%     discovered; every discovered class loaded; zero failed; zero incomplete
%     unless AllowIncomplete; and no warning identifier outside the baseline.
%     The pass count alone is not the gate.
%
%     THE TAG AUDIT IS THERE BECAUSE THE PASS COUNT CANNOT SEE ITS OWN
%     OMISSIONS. A test whose tag no tier names is not failed and not skipped
%     - it is never selected, and every count in this summary is a count of
%     what ran. That silently subtracted fifteen points at L1 and three more
%     at L9.2 before anything compared the tree's tags against the selection
%     (decision D-212).
%
%   NESTING
%     A test class may want to assert the runner's own contract, which would
%     mean calling runTest_odeSuite while runTest_odeSuite is running: unbounded mutual
%     recursion. The outer call runs normally; any call made while one is in
%     progress returns at once with .nested true and does no work. Tests
%     should reach the pure helpers through the test hook instead, which is
%     what tests/tRunner.m does.
%
%   EXAMPLE
%     summary = runTest_odeSuite();
%     if ~summary.green
%         disp({summary.suite(~[summary.suite.loaded]).name});
%     end
%     summary = runTest_odeSuite("deep", "Strict", true);
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also SETUP_ODESUITE, BUILDTOOL, RUNTESTS, MATLAB.UNITTEST.TESTRESULT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 22:12 UTC by Claude Opus 5 (Anthropic).
%   Revised 2026-12-11 14:20 UTC by Claude Fable 5.2 (Anthropic): moved from
%   tests/ to the root under the repository's name, tier argument, Exit (D-329).

root = fileparts(mfilename('fullpath'));      % repository root
here = fullfile(root, 'tests');               % .../tests

% The test hook is dispatched FIRST: it takes its own argument list, does no
% run, and must work whether or not a run is in progress.
if nargin >= 1 && (ischar(varargin{1}) || isstring(varargin{1})) && ...
        strcmp(char(varargin{1}), 'testHook')
    summary = iTestHook(varargin{2:end});
    return
end

if exist(fullfile(root, '+gjToolbox'), 'dir') ~= 7
    error('gjToolbox:runTests:noToolbox', ...
        ['%s contains no +gjToolbox/ folder, so this is not a Gauss-Jackson ' ...
         'repository root. Run the runTest_odeSuite that sits beside the ' ...
         '+gjToolbox/ folder of the tree you mean to test.'], root);
end

opt = iParseOptions(varargin{:});
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), opt.FileID, ...
    opt.ShowOnScreen);                                         % R8

% THE PATH THIS CALL FOUND IS THE PATH IT LEAVES (D-329). A nested call
% returns below before it touches anything, so only the outer run sets up.
if iRunDepth('get') == 0
    pathBefore = path;
    restorePath = onCleanup(@() path(pathBefore));              %#ok<NASGU>
    setup_odeSuite('Save', false, 'RegisterDocs', false, 'Verbose', false);
else
    addpath(root);
    addpath(fullfile(root, 'tools'));
end
logFile = iResolveLogFile(opt.LogFile, here);

% BEFORE discovery, on purpose. If files went missing in transfer then the
% class list is already wrong and every number below describes a tree that is
% not the one that was shipped.
manifest = iVerifyManifest(root);
iPrintManifest(manifest, opt);

[files, skipped] = iDiscoverSuites(here, opt.Suite);

% ---- recursion guard ----------------------------------------------------
if iRunDepth('get') > 0
    summary = iNestedCallSummary(files);
    if nargout == 0
        say(['runTest_odeSuite: nested call ignored (already running). The ' ...
                 'outer run reports the result.\n']);
        clear summary
    end
    return
end
iRunDepth('increment');
guard = onCleanup(@() iRunDepth('decrement'));                  %#ok<NASGU>

% Verbose warnings make the IDENTIFIER visible in the captured text; there is
% no supported way to read the id of a warning raised inside RUNTESTS
% otherwise. Backtrace off keeps the captured text parseable. The entry state
% is restored unconditionally, so running the tests has no lasting effect on
% the caller's session.
verboseState   = warning('query', 'verbose');
backtraceState = warning('query', 'backtrace');
entryState     = warning('query');
warning('verbose', 'on');
warning('backtrace', 'off');
restore = onCleanup(@() iRestoreWarningState(verboseState, ...
    backtraceState, entryState));                               %#ok<NASGU>

% EVERY STEP FROM HERE TO THE RUN IS INSTRUMENTATION, AND INSTRUMENTATION
% MUST NOT BE ABLE TO DESTROY THE RUN. The first real MATLAB execution of
% this file died inside the warning-arming helper, before a single test had
% been attempted and before the log existed - so the defect cost the entire
% round rather than one line of a report. That is the same rule that already
% puts the log ahead of the console summary, applied earlier: a failure in
% something that merely OBSERVES the run is recorded and stepped over.
[armed,  armErr] = iAttempt(@iArmToolboxWarnings, cell(1, 0));
[env,    envErr] = iAttempt(@() iEnvironment(root), struct());
[static, staErr] = iAttempt(@() iStaticChecks(root), iBlankStatic());
setupErrors = [armErr, envErr, staErr];
if isempty(fieldnames(env))
    env = iBlankEnvironment(root);      % keep the log format unconditional
end
iPrintStatic(static, opt);

tags = iResolveTags(opt);
label = iResolveLabel(opt.Label);
tagAudit = iScanTags(files, tags);
iPrintTagAudit(tagAudit, opt);
[summary, capture] = iRunSuites(files, opt.Name, tags, opt);

summary.skipped    = skipped;
summary.armed      = armed;
summary.warnings   = iInventoryWarnings(capture);
summary.unexpected = iUnexpectedWarnings(summary.warnings);
summary.manifest   = manifest;
summary.static     = static;
summary.env        = env;
summary.tier       = char(opt.Tier);
summary.tags       = tags;
summary.tagAudit   = tagAudit;
summary.label      = label;
summary.setupErrors = setupErrors;
summary.green      = summary.green && manifest.ok && static.ok && ...
    tagAudit.ok && isempty(setupErrors) && ...
    isempty(summary.unexpected) && ...
    (opt.AllowIncomplete || summary.incomplete == 0);
summary.logFile    = char(logFile);

% THE LOG IS WRITTEN BEFORE THE CONSOLE SUMMARY and the console summary cannot
% prevent it. A reporting failure must cost the report, never the record.
if ~isempty(summary.logFile)
    iWriteLog(summary, capture, opt);
end

try
    iPrintSummary(summary, opt);
catch err
    warning('gjToolbox:runTests:summaryFailed', ...
        ['The console summary could not be printed (%s: %s). The RUN ' ...
         'ITSELF is unaffected and the full log was already written to ' ...
         '%s - read it there.'], err.identifier, err.message, summary.logFile);
end

if opt.Exit
    % The log is on disk and the summary printed; nothing is owed after this.
    exit(iExitCode(summary));
end

if opt.Strict && ~summary.green
    error('gjToolbox:runTests:gateFailed', ...
        ['The gate is not green: %d failed, %d incomplete, %d file(s) did ' ...
         'not load. See %s.'], summary.failed, summary.incomplete, ...
         numel(summary.loadErrors), summary.logFile);
end

if nargout == 0
    clear summary
end
end

% =========================================================================
function out = iTestHook(what, varargin)
%ITESTHOOK Reach the runner's pure helpers from a test class.
%   The runner's contract has to be tested, and the obvious way - calling
%   runTest_odeSuite from a class - is the one thing it must not do, because the
%   nesting guard correctly refuses it and every such test would then assert
%   against a zeroed summary instead of against behaviour. So the PIECES are
%   tested rather than the re-entrant whole.
%
%   SYNTAX
%     inventory = runTest_odeSuite('testHook', 'inventoryWarnings', capture)
%     found     = runTest_odeSuite('testHook', 'discoverSuites', testDir, wanted)
%                 -> struct with .files and .skipped
%     summary   = runTest_odeSuite('testHook', 'nestedCallSummary', files)
%     depth     = runTest_odeSuite('testHook', 'runDepth', action)
%     report    = runTest_odeSuite('testHook', 'verifyManifest', root)
%     d         = runTest_odeSuite('testHook', 'fileDigest', path)
%     ids       = runTest_odeSuite('testHook', 'unexpectedWarnings', inventory)
%     base      = runTest_odeSuite('testHook', 'baselineWarnings')
%     tf        = runTest_odeSuite('testHook', 'isProjectWarning', id)
%     r         = runTest_odeSuite('testHook', 'attempt', fcn, fallback)
%                 -> struct with .value and .problems
%     tags      = runTest_odeSuite('testHook', 'resolveTags', opt)
%     opt       = runTest_odeSuite('testHook', 'parseOptions', varargin)
%     code      = runTest_odeSuite('testHook', 'exitCode', summary)
%     label     = runTest_odeSuite('testHook', 'resolveLabel', requested)
%     text      = runTest_odeSuite('testHook', 'printSummary', summary)
%
%   INPUTS
%     what      char  [1 x c]  Name of the helper to call.
%     varargin  any   [1 x n]  Arguments forwarded to that helper.
%
%   OUTPUTS
%     out       any   [1 x 1]  Whatever the helper returns.
%
%   ERRORS
%     gjToolbox:runTests:badHook   WHAT names no helper. The message lists them all.
%
%   ALGORITHM
%     A dispatch table, nothing more. It exists so that no test needs to
%     re-enter the runner to reach a pure function.
%
%   EXAMPLE
%     ids = runTest_odeSuite('testHook', 'baselineWarnings');
%
%   See also RUNTEST_ODESUITE.
switch char(what)
    case 'inventoryWarnings'
        out = iInventoryWarnings(varargin{:});
    case 'discoverSuites'
        % Both outputs, in one struct: a hook that could only return the
        % first would leave the SKIPPED list untestable, and that list is
        % precisely the part a reader is most likely to get wrong.
        [f, s] = iDiscoverSuites(varargin{:});
        out = struct('files', {f}, 'skipped', {s});
    case 'nestedCallSummary'
        out = iNestedCallSummary(varargin{:});
    case 'runDepth'
        out = iRunDepth(varargin{:});
    case 'verifyManifest'
        out = iVerifyManifest(varargin{:});
    case 'fileDigest'
        out = iFileDigest(varargin{:});
    case 'unexpectedWarnings'
        out = iUnexpectedWarnings(varargin{:});
    case 'baselineWarnings'
        out = iBaselineWarnings();
    case 'isProjectWarning'
        out = iIsProjectWarning(varargin{:});
    case 'attempt'
        [value, problems] = iAttempt(varargin{:});
        out = struct('value', {value}, 'problems', {problems});
    case 'resolveTags'
        out = iResolveTags(varargin{:});
    case 'parseOptions'
        out = iParseOptions(varargin{:});
    case 'exitCode'
        out = iExitCode(varargin{:});
    case 'knownTags'
        out = iKnownTags();
    case 'scanTags'
        out = iScanTags(varargin{:});
    case 'resolveLabel'
        out = iResolveLabel(varargin{:});
    case 'printSummary'
        out = evalc('iPrintSummary(varargin{1})');
    otherwise
        error('gjToolbox:runTests:badHook', ...
            ['''%s'' names no helper. Available: inventoryWarnings, ' ...
             'discoverSuites, nestedCallSummary, runDepth, ' ...
             'verifyManifest, fileDigest, unexpectedWarnings, ' ...
             'baselineWarnings, isProjectWarning, attempt, resolveTags, ' ...
             'parseOptions, exitCode, ' ...
             'knownTags, scanTags, ' ...
             'resolveLabel, ' ...
             'printSummary.'], char(what));
end
end

% =========================================================================
function opt = iParseOptions(varargin)
%IPARSEOPTIONS The tier and the name-value options of the runner.
%   THE TIER IS POSITIONAL AND OPTIONAL, AHEAD OF NAME-VALUE PAIRS, and an
%   arguments block cannot say that: with an optional positional argument,
%   runTest_odeSuite("Suite", "tRat") would bind "Suite" to the tier. Pairs
%   come in twos, so an ODD argument count means the first one is the tier.
%   That one decision is made here; everything else is the arguments block
%   of IPARSEPAIRS (design rule R8).
%   INPUTS   varargin  cell [1 x n]  what runTest_odeSuite was called with
%   OUTPUTS  opt       struct [1x1]  the options, plus .Tier string [1x1]
%   ERRORS   gjToolbox:runTests:badTier  the tier is not "fast" or "deep"
tier = "fast";
if mod(numel(varargin), 2) == 1
    tier = varargin{1};
    varargin(1) = [];
    ok = (ischar(tier) && isrow(tier)) || (isstring(tier) && isscalar(tier));
    if ~ok || ~any(strcmp(string(tier), ["fast", "deep"]))
        shown = '<not text>';
        if ok
            shown = char(tier);
        end
        error('gjToolbox:runTests:badTier', ...
            ['The tier is "%s"; it is "fast" (default: every ' ...
             'deterministic tag) or "deep" (adds the speed tag). ' ...
             'Name-value options follow the tier.'], shown);
    end
end
opt = iParsePairs(varargin{:});
opt.Tier = string(tier);
end

% =========================================================================
function opt = iParsePairs(opt)
%IPARSEPAIRS Name-value overlay for the runner, via an arguments block.
%   Design rule R8: validation lives in an ARGUMENTS block, never in
%   hand-rolled parsing. LogFile defaults to MISSING rather than to a path, so
%   that "" can mean "no log at all" without colliding with the default.
arguments
    opt.Suite           (1, 1) string  = ""
    opt.Name            (1, 1) string  = ""
    opt.Tag             (1, :) string  = string.empty(1, 0)
    opt.LogFile         (1, 1) string  = string(missing)
    opt.Strict          (1, 1) logical = false
    opt.Exit            (1, 1) logical = false
    opt.AllowIncomplete (1, 1) logical = false
    opt.Label           (1, 1) string  = ""
    opt.FileID          (1, 1) double {mustBeInteger} = -1
    opt.ShowOnScreen    (1, 1) logical = true
end
end

% =========================================================================
function code = iExitCode(summary)
%IEXITCODE The process status for Exit = true: 0 green, 1 anything else.
%   INPUTS   summary  struct [1x1]  the run; field .green
%   OUTPUTS  code     double [1x1]  0 or 1
code = double(~(isfield(summary, 'green') && isequal(summary.green, true)));
end

% =========================================================================
function logFile = iResolveLogFile(requested, testDir)
%IRESOLVELOGFILE Turn the LogFile option into a path, or "" for no log.
%   INPUTS   requested  string [1x1]  the option as given; MISSING is default
%            testDir    char   [1xc]  the tests/ folder
%   OUTPUTS  logFile    string [1x1]  absolute path, or "" when logging is off
if ismissing(requested)
    logFile = string(fullfile(testDir, 'last_run.txt'));
else
    logFile = requested;
end
end

% =========================================================================
function label = iResolveLabel(requested)
%IRESOLVELABEL Who asked for this run, for the record in the log header.
%   ONE RUNNER AND ONE LOG FILE IS THE RULE (section 8, S1), and it is the
%   right one: a reviewer must never have to work out which of several files
%   is the current result. The cost is that a bare runTest_odeSuite() call and a
%   "buildtool test" both land in tests/last_run.txt with an identical header,
%   so the file could not say which produced it. It says now.
%
%   The build tasks pass their own label, which is exact. A direct call has
%   none, so the stack is inspected: it is only used to distinguish "somebody
%   called this from a script" from "somebody typed it", and a wrong guess
%   costs one line of prose, never a result.
%   INPUTS   requested  string [1x1]  the Label option, or ""
%   OUTPUTS  label      char   [1xk]  what to print in the header
if strlength(requested) > 0
    label = char(requested);
    return
end
st = dbstack('-completenames');
% st(1) is this function, st(2) is runTest_odeSuite itself; anything beyond that
% is a caller.
if numel(st) > 2
    [~, who] = fileparts(st(3).file);
    label = sprintf('called from %s', who);
else
    label = 'runTest_odeSuite, called directly';
end
end

% =========================================================================
function tags = iResolveTags(opt)
%IRESOLVETAGS The tag selection this run hands to RUNTESTS.
%   THE SPLIT IS DETERMINISM, AND IT USED TO BE HABIT. The default runs every
%   tag whose verdict does not depend on the machine; "deep" adds the one that
%   does. Only "speed" is machine-dependent, for a measured reason: a budget is
%   a ratio against a recorded baseline ON THE SAME MACHINE, and a hosted
%   runner is a different machine every run.
%
%   THIS IS A REPAIR, RECORDED AS SUCH. The default was unit, property and
%   contract, inherited from the build task without anyone asking whether it
%   was the right gate. It was not: "regression" and "precision" are
%   deterministic and were being excluded for no reason at all. At L1 that
%   silently dropped FIFTEEN test points from every verdict - the external
%   Adams-Moulton oracle, the comparison of every shipped coefficient table
%   against the generator, and the byte-for-byte regeneration test that IS the
%   level's acceptance gate. Three green runs reported a gate that had not
%   executed.
%
%   It was found by reconciling a missed prediction, which is exactly what
%   VALIDATION_GUIDE Part 7 says predictions are for: 97 predicted, 82
%   executed, and the difference was not a counting error.
%
%   AND IT HAPPENED A SECOND TIME, WHICH IS WHY THE LIST IS NO LONGER WRITTEN
%   HERE. The repair above fixed the LIST and left the MECHANISM alone: two
%   places still knew which tags exist - this function, and every TestTags
%   block in the tree - with nothing comparing them. Adding a "reference" tag
%   to a new class in 2026-09 dropped its three most important tests out of
%   both tiers exactly as before, and the gate printed GREEN over them,
%   because a tag the selection does not name is not skipped, it is simply
%   never selected. The registry in IKNOWNTAGS is now the single authority and
%   ISCANTAGS compares the tree against it, so a tag that would be dropped is
%   a RED GATE rather than a quiet subtraction (decision D-212).
%
%   An explicit Tag still wins over both, because a caller who names tags has
%   already made the decision.
%   INPUTS   opt   struct [1x1]  parsed options; fields .Tag and .Tier
%   OUTPUTS  tags  string [1xt]  tag names, never empty
if ~isempty(opt.Tag)
    tags = opt.Tag;
    return
end
reg = iKnownTags();
if opt.Tier == "deep"
    tags = reg.Tag(:).';
else
    tags = reg.Tag(~reg.FullOnly).';
end
end

% =========================================================================
function reg = iKnownTags()
%IKNOWNTAGS THE registry of test tags, and the only place that knows them.
%   A tag is in this table or it is a defect. Nothing else in the toolbox may
%   hold a list of tags: IRESOLVETAGS builds both tiers from here, and
%   ISCANTAGS checks the tree against here, so the two can no longer drift
%   apart (decision D-212).
%
%   FULLONLY IS A CLAIM ABOUT DETERMINISM, not about cost. A tag is Full-only
%   when its verdict depends on the machine, because the default tier is what
%   a hosted runner is allowed to judge. "speed" is the only one: a budget is a
%   ratio against a baseline recorded ON THE SAME MACHINE, and a hosted runner
%   is a different machine every run. A slow-but-deterministic tag does NOT
%   belong here - it belongs in the default tier, slow.
%
%   "speed" WAS CALLED "perf" BEFORE D-242. Every toolbox of the suite names its
%   user-started timing tier "speed", so the tag was renamed rather than given
%   a second name: two names for one tier would be two rows to keep in step
%   (decision D-242).
%
%   AND "external" IS NOT FULL-ONLY EITHER, for the same reason read the other
%   way. It marks a test that needs a resource which may be absent - the
%   Koblick archive is the case the handover names - and such a test SKIPS
%   with a message when the resource is missing. A skip is a reported outcome
%   the runner already counts; excluding the tag from the default tier would
%   instead make the test INVISIBLE, which is the failure D-212 exists to
%   prevent. What it needs is to be in a tier and to say when it did nothing.
%
%   THE REGISTRY IS BUILT FROM THE RECORD, NOT FROM THE TREE, and this row is
%   why that distinction matters. The first version of iKnownTags was written
%   from the tags the tests actually carried, and "external" carries no tests
%   yet - so it was omitted, and the gate would have gone red the moment L9.6
%   added the class the handover has specified since section 5a's tag list was
%   written. It is listed there, with "external only when the Koblick files
%   are on the path", and that list is the authority (decision D-219).
%
%   "cost" SPLIT FROM "speed" AT D-328 (ci-admin CI_GUIDE D-27). "speed"
%   meant "cost, in force evaluations first and seconds second", so thirteen
%   tests that assert only deterministic counts, laws and arithmetic sat in
%   the Full-only tier and ran on no pull request - D-212's own rule, read
%   above, says they belong in the default tier. "cost" is that tier's name
%   for them; "speed" keeps the wall clock alone.
%
%   INPUTS   (none)
%   OUTPUTS  reg  table [n x 3]  .Tag string, .FullOnly logical, .Why string
tag = ["unit"; "property"; "contract"; "precision"; "regression"; ...
       "reference"; "external"; "cost"; "speed"];
fullOnly = [false; false; false; false; false; false; false; false; true];
why = [ ...
    "one function, one behaviour, in isolation"
    "an identity that must hold across a set of inputs"
    "the documented interface: shapes, identifiers, errors, determinism"
    "a known answer, to a tolerance whose source is named"
    "an answer this toolbox produced before and must keep producing"
    "agreement with an authority NOT built here"
    "needs a resource that may not be present; SKIPS when it is not"
    "a deterministic cost law: force-evaluation counts, memory arithmetic"
    "a ratio against a baseline on the same machine"];
reg = table(tag, fullOnly, why, 'VariableNames', {'Tag', 'FullOnly', 'Why'});
end

% =========================================================================
function audit = iScanTags(files, tags)
%ISCANTAGS What tags the tree actually carries, against what this run selects.
%   THE INSTRUMENT THAT MAKES A SILENT SUBTRACTION IMPOSSIBLE. Twice now a
%   test point has been written, been green when run by hand, and never once
%   been executed by the gate, because the tag it carried was not in the
%   selection. Neither time did anything say so: an unselected point is not
%   reported as skipped, it does not exist as far as the run is concerned.
%
%   THE TAGS ARE MEASURED FROM THE SUITE, NOT PARSED OUT OF THE TEXT. Building
%   the unfiltered suite asks MATLAB the same question RUNTESTS will ask, so a
%   tag inherited from a superclass or set on a method group counts exactly as
%   it will count when it runs. A regular expression over TestTags would agree
%   with the file and not necessarily with the framework, and it is the
%   framework that decides. Measured cost on the shipped tree: 39 classes, 899
%   points, 1.3 s - against a gate that runs for minutes.
%
%   AN EXCLUDED POINT IS NOT A DEFECT; AN UNREGISTERED ONE IS. Running the
%   default tier legitimately leaves "speed" behind, so .excluded is REPORTED
%   rather than judged, and it is the count the next reader needs in order to
%   reconcile a prediction. A tag absent from IKNOWNTAGS is different: nothing
%   decided to leave it out, so .ok is false and the gate is red.
%
%   INPUTS   files  cellstr [1xF]  absolute paths of the discovered classes
%            tags   string  [1xt]  the tag selection this run will use
%   OUTPUTS  audit  struct  [1x1]  .ok logical, .unknown table, .counts table,
%                                  .excluded double, .failed cellstr
audit = struct('ok', true, 'unknown', table(), 'counts', table(), ...
    'excluded', 0, 'failed', {cell(1, 0)});
known = iKnownTags().Tag;
seenTag = string.empty(1, 0);
seenCls = string.empty(1, 0);
for k = 1:numel(files)
    [~, nm] = fileparts(files{k});
    try
        s = matlab.unittest.TestSuite.fromFile(files{k});
    catch err
        % A CLASS THAT WILL NOT LOAD IS ALREADY THE RUNNER'S FINDING, and it
        % is reported there with its message. Recording the name and moving on
        % keeps this instrument from turning one load failure into two
        % findings that read like different problems.
        audit.failed{end + 1} = sprintf('%s: %s', nm, err.message);
        continue
    end
    for j = 1:numel(s)
        t = string(s(j).Tags);
        seenTag = [seenTag, t(:).'];                              %#ok<AGROW>
        seenCls = [seenCls, repmat(string(nm), 1, numel(t))];     %#ok<AGROW>
    end
end
if isempty(seenTag)
    return
end
u = unique(seenTag);
points = arrayfun(@(x) nnz(seenTag == x), u);
selected = ismember(u, tags);
audit.counts = table(u(:), points(:), selected(:), ...
    'VariableNames', {'Tag', 'Points', 'Selected'});
audit.excluded = sum(points(~selected));

bad = ~ismember(seenTag, known);
if any(bad)
    % EXTRACTBEFORE AND EXTRACTAFTER, NOT SPLIT, because split on a SCALAR
    % string returns the parts as a column and on a vector as a matrix, so the
    % shape depends on how many offenders there are - and the single-offender
    % case is the overwhelmingly likely one, which is exactly the case that
    % would then throw instead of reporting. An instrument must not fail in
    % the situation it was built for. Neither a class name nor a tag can
    % contain "|", so the join is unambiguous.
    [pair, ~, idx] = unique(seenCls(bad) + "|" + seenTag(bad));
    pair = pair(:);
    audit.unknown = table(extractBefore(pair, "|"), extractAfter(pair, "|"), ...
        accumarray(idx(:), 1), ...
        'VariableNames', {'Class', 'Tag', 'Points'});
    audit.ok = false;
end
end

% =========================================================================
function iPrintTagAudit(audit, opt)
%IPRINTTAGAUDIT Say what this tier leaves out, every run, before it runs.
%   PRINTED WHETHER OR NOT ANYTHING IS WRONG. The point is not the error
%   case - it is that "879 of 899, the 20 speed points are not in this tier"
%   appears in front of whoever reads the verdict, so a prediction can be
%   reconciled without re-deriving where the difference came from.
%   INPUTS   audit  struct [1x1]  from ISCANTAGS
%   OUTPUTS  (none) Prints to the command window.
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
if isempty(audit.counts)
    return
end
if audit.excluded > 0
    left = audit.counts.Tag(~audit.counts.Selected);
    say(['runTest_odeSuite -- tag audit: %d point(s) not in this tier ' ...
        '(%s)\n'], audit.excluded, strjoin(left(:).', ', '));
else
    say('runTest_odeSuite -- tag audit: every discovered point is in tier\n');
end
for k = 1:numel(audit.failed)
    say('runTest_odeSuite -- tag audit could not read %s\n', audit.failed{k});
end
if ~audit.ok
    say(['runTest_odeSuite -- TAG AUDIT FAILED: a tag no tier names, so ' ...
        'these points CANNOT RUN\n']);
    for k = 1:height(audit.unknown)
        say('    %s: tag "%s", %d point(s) never selected\n', ...
            audit.unknown.Class(k), audit.unknown.Tag(k), ...
            audit.unknown.Points(k));
    end
    say('    add it to iKnownTags, or retag the tests.\n');
end
end

% =========================================================================
function n = iRunDepth(action)
%IRUNDEPTH The one place the nesting depth of runTest_odeSuite is stored.
%   A persistent declared inside runTest_odeSuite would be invisible to the ONCLEANUP
%   handler, which would then decrement a different variable and latch the
%   guard forever. Keeping the counter here is what lets entry and cleanup
%   reach the same one.
%   INPUTS   action  char   [1xc]  'get', 'increment', 'decrement', 'reset'
%   OUTPUTS  n       double [1x1]  the depth after the action
%   ERRORS   gjToolbox:runTests:badDepthAction  ACTION is none of the four
persistent depth
if isempty(depth)
    depth = 0;
end
switch char(action)
    case 'get'
        % nothing to do
    case 'increment'
        depth = depth + 1;
    case 'decrement'
        depth = max(0, depth - 1);      % never negative, even if unbalanced
    case 'reset'
        depth = 0;
    otherwise
        error('gjToolbox:runTests:badDepthAction', ...
            'Unknown runDepth action ''%s''.', char(action));
end
n = depth;
end

% =========================================================================
function summary = iNestedCallSummary(files)
%INESTEDCALLSUMMARY The summary a nested runTest_odeSuite call returns.
%   Shape compatible with a real run so a caller can index it without a
%   special case, but reporting nothing and explicitly NOT green: a nested
%   call did no work and must never be read as a passing gate.
blank = struct('name', '', 'loaded', false, 'passed', 0, 'failed', 0, ...
    'incomplete', 0, 'total', 0, 'secs', NaN, ...
    'message', 'not run: nested runTest_odeSuite call');
suite = repmat(blank, 1, numel(files));
for k = 1:numel(files)
    [~, suite(k).name] = fileparts(files{k});
end
summary        = iBlankSummary();
summary.suite  = suite;
summary.nested = true;
end

% =========================================================================
function summary = iBlankSummary()
%IBLANKSUMMARY The summary shape, so no caller ever needs an ISFIELD test.
summary = struct();
summary.suite      = struct('name', {}, 'loaded', {}, 'passed', {}, ...
    'failed', {}, 'incomplete', {}, 'total', {}, 'secs', {}, 'message', {});
summary.skipped    = cell(1, 0);
summary.passed     = 0;
summary.failed     = 0;
summary.incomplete = 0;
summary.total      = 0;
summary.secs       = 0;
summary.loadErrors = cell(1, 0);
summary.warnings   = struct('identifier', {}, 'count', {});
summary.unexpected = cell(1, 0);
summary.armed      = cell(1, 0);
summary.manifest   = iBlankManifest();
summary.static     = iBlankStatic();
summary.env        = struct();
summary.setupErrors = cell(1, 0);
summary.tier       = 'fast';
summary.tags       = string.empty(1, 0);
summary.tagAudit   = struct('ok', true, 'unknown', table(), ...
    'counts', table(), 'excluded', 0, 'failed', {cell(1, 0)});
summary.label      = '';
summary.green      = false;
summary.logFile    = '';
summary.nested     = false;
end

% =========================================================================
function [files, skipped] = iDiscoverSuites(testDir, wanted)
%IDISCOVERSUITES Absolute paths of the test classes to run, sorted by name.
%   Discovery, not registration: every tests/t*.m participates, so a class
%   cannot be forgotten. A file that matches the glob but is not a CLASSDEF is
%   REPORTED as skipped rather than silently dropped or run: that is how a
%   fixture left behind by a crashed earlier run announces itself instead of
%   turning into a mysterious load error.
%   INPUTS   testDir  char    [1xc]  the tests/ folder
%            wanted   string  [1x1]  a single class to keep, or ""
%   OUTPUTS  files    cellstr [1xF]  absolute paths, sorted
%            skipped  cellstr [1xK]  'name: reason' per non-classdef match
%   ERRORS   gjToolbox:runTests:noSuchSuite   WANTED matches nothing in TESTDIR
if nargin < 2
    wanted = "";
end
listing = dir(fullfile(testDir, 't*.m'));
every   = cell(1, numel(listing));
for k = 1:numel(listing)
    every{k} = fullfile(listing(k).folder, listing(k).name);
end
every = sort(every);

isClass = false(1, numel(every));
skipped = cell(1, numel(every));
nSkip   = 0;
for k = 1:numel(every)
    isClass(k) = iIsClassdef(every{k});
    if ~isClass(k)
        nSkip = nSkip + 1;
        [~, nm] = fileparts(every{k});
        skipped{nSkip} = sprintf(['%s: not a classdef, so it is not a ' ...
            'test class. Left over from an earlier run?'], nm);
    end
end
skipped = skipped(1:nSkip);
every   = every(isClass);

if strlength(wanted) == 0
    files = every;
    return
end

[~, stem] = fileparts(char(wanted));            % tolerates .m and a path
hit = false(1, numel(every));
for k = 1:numel(every)
    [~, thisStem] = fileparts(every{k});
    hit(k) = strcmpi(thisStem, stem);
end
files = every(hit);

if isempty(files)
    known = cell(1, numel(every));
    for k = 1:numel(every)
        [~, known{k}] = fileparts(every{k});
    end
    error('gjToolbox:runTests:noSuchSuite', ...
        'No test class named ''%s'' in %s. Available: %s.', ...
        stem, testDir, strjoin(known, ', '));
end
end

% =========================================================================
function tf = iIsClassdef(file)
%IISCLASSDEF True when the first CODE line of FILE is a CLASSDEF.
%   Comments and blank lines are skipped, so a file that opens with a licence
%   header is judged on its code and not on its first line.
tf = false;
fid = fopen(file, 'r');
if fid < 0
    return
end
closer = onCleanup(@() fclose(fid));                            %#ok<NASGU>
while true
    line = fgetl(fid);
    if ~ischar(line)
        return
    end
    s = strtrim(line);
    if isempty(s) || s(1) == '%'
        continue
    end
    tf = startsWith(s, 'classdef');
    return
end
end

% =========================================================================
function [value, problems] = iAttempt(fcn, fallback)
%IATTEMPT Run an INSTRUMENTATION step; never let it end the run.
%   A step that only observes the run - reading the environment, arming
%   warnings, scanning the sources - must not be able to prevent the run from
%   happening or the log from being written. On failure the fallback is
%   returned and the reason is recorded so it appears in the log and turns the
%   gate red, which is the correct outcome: the round is not clean, but it is
%   also not lost.
%   INPUTS   fcn       function_handle [1x1]  the step, called with no args
%            fallback  any             [1x1]  value to use when it throws
%   OUTPUTS  value     any             [1x1]  the result, or FALLBACK
%            problems  cellstr         [1xk]  empty, or one sentence
problems = cell(1, 0);
try
    value = fcn();
catch err
    value = fallback;
    problems = {sprintf('%s threw %s: %s', func2str(fcn), err.identifier, ...
        err.message)};
end
end

% =========================================================================
function env = iBlankEnvironment(root)
%IBLANKENVIRONMENT The environment record when even reading it failed.
%   Every field the log prints is present, so a broken environment probe
%   costs the CONTENT of that section and not the section itself.
env = struct('matlab', '<unknown>', 'release', '<unknown>', ...
    'computer', '<unknown>', 'arch', '<unknown>', 'when', '<unknown>', ...
    'root', char(root), 'banner', '<gjToolbox.versionInfo did not resolve>', ...
    'versionOk', false, 'versionErr', 'the environment probe itself failed', ...
    'parallel', false);
end

% =========================================================================
function env = iEnvironment(root)
%IENVIRONMENT Everything about the machine that could explain a result.
%   A number that cannot be reproduced is not evidence, and the commonest
%   reason two runs of the same tree disagree is that they were not the same
%   machine, release or session. All of it goes in the log.
%   INPUTS   root  char   [1xc]  repository root
%   OUTPUTS  env   struct [1x1]  .matlab .release .computer .arch .when .root
%                                .banner .versionOk .versionErr .parallel
env = struct();
env.matlab     = version;
env.release    = version('-release');
env.computer   = computer;
env.arch       = computer('arch');
% TimeZone set explicitly: the 'z' offset character is only legal on a
% ZONED datetime, and an unzoned one errors rather than dropping it.
env.when       = char(datetime('now', 'TimeZone', 'local', ...
    'Format', 'uuuu-MM-dd HH:mm:ss z'));
env.root       = root;
env.banner     = '<gjToolbox.versionInfo did not resolve>';
env.versionOk  = false;
env.versionErr = '';
env.parallel   = false;
try
    env.banner   = char(gjToolbox.versionInfo("string"));
    v            = gjToolbox.versionInfo();
    env.parallel = v.Dependencies.ParallelToolbox;
catch err
    env.versionErr = sprintf('%s: %s', err.identifier, err.message);
end
try
    gjToolbox.versionInfo("check");
    env.versionOk = true;
catch err
    env.versionErr = sprintf('%s: %s', err.identifier, err.message);
end
end

% =========================================================================
function static = iStaticChecks(root)
%ISTATICCHECKS The static half of the acceptance gate, run in this process.
%   These are exactly the checks the "check" build task runs. They are
%   repeated here so that the ONE uploaded file answers the WHOLE gate: a log
%   that shows a green test run while the version scan was never executed
%   answers half the question and reads like the whole of it.
%   INPUTS   root    char   [1xc]  repository root
%   OUTPUTS  static  struct [1x1]  .ok .version .help .analyzer .ranAnalyzer
%                                  .errors .native
static = iBlankStatic();
try
    static.version = gjToolboxBuild.scanHardcodedVersions();
catch err
    static.errors{end + 1} = sprintf('version scan failed: %s', err.message);
end
try
    % The two root-level deliverables are function files too, so the
    % same help template applies to them. Test CLASSES are excluded on
    % purpose: they follow the class map of section 4.1, not the function
    % help template.
    static.help = gjToolboxBuild.scanHelpConformance(["+gjToolbox", "tools", ...
        "setup_odeSuite.m", "runTest_odeSuite.m"]);
catch err
    static.errors{end + 1} = sprintf('help scan failed: %s', err.message);
end

% CODEISSUES is R2023a and newer. Its absence is REPORTED, never assumed
% harmless: a gate that quietly drops a check when a function is missing gets
% weaker on exactly the machines that need it most.
if exist('codeIssues', 'file') == 2 || exist('codeIssues', 'builtin') == 5
    try
        issues = codeIssues(root);
        tbl = issues.Issues;
        if ~isempty(tbl)
            rows = tbl(string(tbl.Severity) == "error", :);
            % The column names of this table are MathWorks', not ours, and
            % they have changed across releases. Ask the table what it has
            % rather than assuming: a gate that dies on a renamed column
            % teaches nothing about the code it was meant to check.
            fileCol = iFirstVariable(rows, ...
                ["FullFilename", "Location", "File", "Filename"]);
            lineCol = iFirstVariable(rows, ["LineStart", "Line"]);
            static.analyzer = cell(1, height(rows));
            for k = 1:height(rows)
                where = '<file unknown>';
                if ~isempty(fileCol)
                    where = char(string(rows.(fileCol)(k)));
                end
                atLine = ' ';
                if ~isempty(lineCol)
                    atLine = sprintf('(%d)', rows.(lineCol)(k));
                end
                static.analyzer{k} = sprintf('%s%s: %s', where, atLine, ...
                    char(string(rows.Description(k))));
            end
        end
        static.ranAnalyzer = true;
    catch err
        static.errors{end + 1} = sprintf('codeIssues failed: %s', err.message);
    end
end

% THE NATIVE KERNEL IS REPORTED AND NOT DEMANDED - decision D-122, chosen
% over reddening an unbuilt tree and over inventing a tag. It is ASKED, never
% assumed (rule R3), and through the same door tNative uses, so this block
% cannot claim a kernel the tests did not find. It deliberately does NOT enter
% static.ok below: a tree without the MEX has no defect, it has less coverage,
% and the line below is where that is said.
try
    static.native.built = gjToolbox.nativeStepper("available");
catch err
    static.native.note = sprintf('%s: %s', err.identifier, err.message);
end

hasHelpProblem = false;
if ~isempty(static.help)
    hasHelpProblem = any(strlength(string(static.help.Missing)) > 0);
end
static.ok = isempty(static.errors) && isempty(static.version) && ...
    ~hasHelpProblem && isempty(static.analyzer);
end

% =========================================================================
function name = iFirstVariable(tbl, candidates)
%IFIRSTVARIABLE The first of CANDIDATES that TBL actually has, or ''.
%   INPUTS   tbl         table  [n x m]  any table
%            candidates  string [1 x c]  variable names, best first
%   OUTPUTS  name        char   [1 x k]  the winner, '' when none matched
name = '';
have = string(tbl.Properties.VariableNames);
for k = 1:numel(candidates)
    if any(have == candidates(k))
        name = char(candidates(k));
        return
    end
end
end

% =========================================================================
function static = iBlankStatic()
%IBLANKSTATIC The static-check report shape.
static = struct('ok', false, 'version', {table()}, 'help', {table()}, ...
    'analyzer', {cell(1, 0)}, 'ranAnalyzer', false, 'errors', {cell(1, 0)}, ...
    'native', struct('built', false, 'note', ''));
end

% =========================================================================
function iPrintNative(fid, native)
%IPRINTNATIVE Say whether the native stepping kernel is built in this tree.
%   DECISION D-122, AND THE SHAPE IS THE documentation sync LINE'S. The gate
%   keeps ONE meaning of green: an unbuilt kernel is not a defect, so it does
%   not redden anything - but a log that showed 40 classes green while the
%   native arithmetic was never executed would answer half the question and
%   read like the whole of it. So the coverage is stated, here, in the file a
%   review actually reads.
%   INPUTS   fid     double [1x1]  open log file
%            native  struct [1x1]  .built logical, .note char
%   OUTPUTS  (none) It writes.
if ~isempty(native.note)
    fprintf(fid, ['  native kernel      : COULD NOT BE ASKED - %s.\n' ...
        '                       tNative judges this too and its first ' ...
        'test asks the\n                       same question, so the ' ...
        'failure is recorded there as well.\n'], native.note);
    return
end
if native.built
    fprintf(fid, ['  native kernel      : BUILT. tNative exercised the ' ...
        'native arithmetic and\n                       compared it with ' ...
        'gjToolbox.internal.coreStep.\n']);
    return
end
fprintf(fid, ['  native kernel      : NOT BUILT. tNative asserted the ' ...
    'refusals only; the native\n                       arithmetic is not ' ...
    'exercised in this run. CI builds it\n                       with ' ...
    '"buildtool mex" before this runner, and so can\n' ...
    '                       this machine.\n']);
end

% =========================================================================
function [summary, capture] = iRunSuites(files, nameFilter, tags, opt)
%IRUNSUITES Run each class in its own RUNTESTS call and tally the outcome.
%   Per-file invocation is what makes a load failure attributable and keeps a
%   single hang traceable to one file instead of to "the suite".
%   INPUTS   files       cellstr [1xF]  absolute paths of the classes
%            nameFilter  string  [1x1]  test-name filter, or ""
%            tags        string  [1xt]  tag selection
%   OUTPUTS  summary     struct  [1x1]  see RUNTEST_ODESUITE
%            capture     cell    [1xF]  console text of each file
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
summary = iBlankSummary();
blank = struct('name', '', 'loaded', false, 'passed', 0, 'failed', 0, ...
    'incomplete', 0, 'total', 0, 'secs', NaN, 'message', '');
suite      = repmat(blank, 1, numel(files));
capture    = cell(1, numel(files));
loadErrors = cell(1, numel(files));
nLoadErr   = 0;

say('\nrunTest_odeSuite -- %d test class(es) discovered, tags: %s\n', ...
    numel(files), strjoin(tags, ' '));
say('%s\n', repmat('-', 1, 72));

for k = 1:numel(files)
    f = files{k};
    [~, nm] = fileparts(f);
    suite(k).name = nm;

    args = {f, 'Tag', cellstr(tags)};
    if any(strcmp(nm, {'tOptionsEngine', 'tOptionsConformance', 'tLogbook'}))
        % THE CARRIED TESTS OF THE OPTIONS STANDARD (D-332) carry no tag, being
        % the same file in every toolbox; every tier runs them whole.
        args = {f};
    end
    if strlength(nameFilter) > 0
        args = [args, {'Name', char(nameFilter)}];
    end

    tSuite = tic;
    try
        % EVALC keeps warnings, measured SPEED numbers and failure diagnostics
        % in the log instead of scrolling past.
        text = evalc('r = runtests(args{:});');
        suite(k).secs       = toc(tSuite);
        suite(k).loaded     = true;
        suite(k).passed     = sum([r.Passed]);
        suite(k).failed     = sum([r.Failed]);
        suite(k).incomplete = sum([r.Incomplete]);
        suite(k).total      = numel(r);
        capture{k} = sprintf('\n===== %s =====\n%s', nm, text);
    catch ME
        suite(k).secs    = toc(tSuite);
        suite(k).message = sprintf('%s: %s', ME.identifier, ME.message);
        nLoadErr = nLoadErr + 1;
        loadErrors{nLoadErr} = sprintf('%s: %s', nm, ME.message);
        capture{k} = sprintf(['\n===== %s =====\nLOAD ERROR: %s\n' ...
            'NOTHING IN THIS FILE RAN. The totals EXCLUDE it, so a green ' ...
            'total does not mean the class is green.\n'], nm, suite(k).message);
        say('  %-26s : LOAD ERROR  <-- NOTHING IN THIS FILE RAN\n', nm);
        say('  %-26s   %s\n', '', ME.message);
        continue
    end

    flag = '';
    if suite(k).failed > 0 || suite(k).incomplete > 0
        flag = '   <-- CHECK';
    end
    say('  %-26s : %3d/%-3d pass, %d fail, %d incomplete %7.2fs%s\n', ...
        nm, suite(k).passed, suite(k).total, suite(k).failed, ...
        suite(k).incomplete, suite(k).secs, flag);
end

summary.suite      = suite;
summary.passed     = sum([suite.passed]);
summary.failed     = sum([suite.failed]);
summary.incomplete = sum([suite.incomplete]);
summary.total      = sum([suite.total]);
summary.secs       = sum([suite.secs], 'omitnan');
summary.loadErrors = loadErrors(1:nLoadErr);
% A run that discovered NOTHING is not green: ALL([]) is true, so without the
% first clause an empty tests/ folder would report a clean gate over zero
% tests. That is the same silent nothing-ran failure as a load error.
summary.green = ~isempty(suite) && summary.failed == 0 && ...
    nLoadErr == 0 && all([suite.loaded]);
end

% =========================================================================
function inventory = iInventoryWarnings(capture)
%IINVENTORYWARNINGS Count warning identifiers in the captured console text.
%   Warnings are a signal, not noise: a new identifier appearing between
%   rounds is how a silently degraded numerical path announces itself.
%
%   Under verbose warnings MATLAB appends a suppression hint naming the
%   identifier. In the desktop that hint is HYPERLINKED, so the literal
%   'warning off <id>' occurs TWICE per warning - once in the href and once in
%   the visible link text - and a naive count doubles every identifier. The
%   block also opens with '[Warning:' rather than 'Warning:', so an anchor on
%   '^Warning:' counts none and drops every unidentified warning. Markup is
%   therefore stripped FIRST, which collapses the pair, and the anchor allows
%   the leading bracket.
%   INPUTS   capture    cell   [1xF]  console text per class
%   OUTPUTS  inventory  struct [1xW]  .identifier, .count; descending by count
text = strjoin(capture, '');

text = regexprep(text, '<a\s[^>]*>', '');
text = regexprep(text, '</a>', '');

ids = regexp(text, 'warning off ([A-Za-z]\w*(?::\w+)+)', 'tokens');
ids = [ids{:}];

nWarn = numel(regexp(text, '(?m)^\[?Warning:', 'start'));
nUnidentified = max(0, nWarn - numel(ids));

if nUnidentified > 0
    ids = [ids, {'<unidentified>'}];
    extra = nUnidentified - 1;          % the token above adds one already
else
    extra = 0;
end

inventory = struct('identifier', {}, 'count', {});
if isempty(ids)
    return
end

[uniqueIds, ~, bin] = unique(ids);
counts = accumarray(bin(:), 1).';
isUnknown = strcmp(uniqueIds, '<unidentified>');
counts(isUnknown) = counts(isUnknown) + extra;

[counts, order] = sort(counts, 'descend');
uniqueIds = uniqueIds(order);
inventory = struct('identifier', uniqueIds, 'count', num2cell(counts));
end

% =========================================================================
function ids = iBaselineWarnings()
%IBASELINEWARNINGS Identifiers a CLEAN run is allowed to report.
%   EMPTY at level L0: nothing in the toolbox warns yet, so every warning is
%   news. Adding to this list is a handover-level decision, not a way to quiet
%   a noisy test; a test that raises a warning on purpose turns it off for the
%   duration with an ONCLEANUP restore instead. The list is short on purpose:
%   the moment it grows, a real warning can hide in it.
%   OUTPUTS  ids  cellstr [1xB]  permitted identifiers
ids = cell(1, 0);
end

% =========================================================================
function ids = iUnexpectedWarnings(inventory)
%IUNEXPECTEDWARNINGS The inventory identifiers that are not in the baseline.
%   A pure function of its argument, so a test can exercise the gate rule
%   without provoking a real warning and without re-entering runTest_odeSuite.
%   INPUTS   inventory  struct  [1xK]  fields .identifier and .count
%   OUTPUTS  ids        cellstr [1xU]  identifiers outside the baseline
%   ERRORS   gjToolbox:runTests:badInventory  INVENTORY has no .identifier field
if isempty(inventory)
    ids = cell(1, 0);
    return
end
if ~isstruct(inventory) || ~isfield(inventory, 'identifier')
    error('gjToolbox:runTests:badInventory', ...
        ['INVENTORY must be the struct array runTest_odeSuite puts in ' ...
         'summary.warnings, with an ''identifier'' field.']);
end
known = iBaselineWarnings();
seen  = {inventory.identifier};
ids   = reshape(seen(~ismember(seen, known)), 1, []);
end

% =========================================================================
function tf = iIsProjectWarning(id)
%IISPROJECTWARNING True when ID belongs to this project's namespace.
%   Split out of IARMTOOLBOXWARNINGS so that it is a PURE function of its
%   argument and can be tested without touching the session's warning state.
%   It was not, and the first real MATLAB run died here: the previous version
%   called STRNCMP with a VECTOR of prefix lengths, which STRNCMP does not
%   accept - the length argument must be a scalar. Nothing in the sandbox
%   could catch that, and nothing in the test class could reach it. Both
%   failures are fixed by making the predicate reachable and by using
%   STARTSWITH, which takes a list of patterns directly and needs no lengths.
%   INPUTS   id  char    [1xc]  a warning identifier
%   OUTPUTS  tf  logical [1x1]  true when it starts with a project prefix
tf = startsWith(string(id), ["gjToolbox:", "gjToolboxBuild:"]);
tf = any(tf);
end

% =========================================================================
function ids = iArmToolboxWarnings()
%IARMTOOLBOXWARNINGS Turn every disarmed project warning back on for this run.
%   A suppressed warning cannot be observed, so a gate whose verdict depends
%   on what happened earlier in the same MATLAB session is not a gate. Only
%   identifiers belonging to this project, and only ones that are currently
%   OFF, are touched: the user's own preferences are left alone and the whole
%   state is restored on cleanup. The count is REPORTED rather than silently
%   repaired, because an incoming polluted state also means the previous run's
%   inventory under-counted.
%   OUTPUTS  ids  cellstr [1xK]  identifiers that were re-armed
st  = warning('query');
ids = cell(1, numel(st));
n   = 0;
for k = 1:numel(st)
    id = st(k).identifier;
    if strcmp(st(k).state, 'off') && iIsProjectWarning(id)
        warning('on', id);
        n = n + 1;
        ids{n} = id;
    end
end
ids = ids(1:n);
end

% =========================================================================
function iRestoreWarningState(verboseState, backtraceState, entryState)
%IRESTOREWARNINGSTATE Put the caller's warning state back exactly as it was.
%   Called from ONCLEANUP, so it runs even if the run errors: leaving a
%   session in verbose-warning mode would be a side effect of running the
%   tests, which a test runner has no business causing. ENTRYSTATE goes first
%   because it is the bulk state; verbosity and backtrace are separate
%   settings that WARNING('query') does not carry.
warning(entryState);
warning(verboseState);
warning(backtraceState);
end

% =========================================================================
function report = iVerifyManifest(root)
%IVERIFYMANIFEST Check the shipped tree against tools/MANIFEST.txt.
%   THE FAILURE MODE THIS EXISTS FOR. The zip is the only channel from the
%   authoring sandbox to this machine and transfers lose files. Nothing else
%   notices: the runner DISCOVERS its classes, so a class that did not arrive
%   is simply not in the list and the totals still read green over the files
%   that did. This converts that into one sentence at the top of the log.
%
%   It is deliberately ONE-DIRECTIONAL. Every LISTED file must be present and
%   match; a file present in the tree and absent from the manifest means the
%   manifest is stale, which is an authoring mistake caught in the sandbox.
%   Here, what matters is what went missing on the way.
%
%   BASE MATLAB ONLY: no toolbox, no Java. The manifest carries a SHA-256
%   prefix and a cheap two-part checksum; base MATLAB has no SHA, so the cheap
%   one is what is verified. It catches truncation, substitution and
%   reordering - the whole of the transfer-loss failure mode - and it is not
%   proof against a crafted collision, which nothing here needs.
%   INPUTS   root    char   [1xc]  the repository root
%   OUTPUTS  report  struct [1x1]  .ok .checked .findings .path
%   ERRORS   gjToolbox:runTests:badManifest  ROOT is not an existing folder
if ~(ischar(root) || isstring(root)) || exist(char(root), 'dir') ~= 7
    error('gjToolbox:runTests:badManifest', 'ROOT must name an existing folder.');
end
root = char(root);
report = iBlankManifest();
report.path = fullfile(root, 'tools', 'MANIFEST.txt');

if exist(report.path, 'file') ~= 2
    report.path = '';
    report.ok = false;
    report.findings = {['MANIFEST: tools/MANIFEST.txt is missing. Every ' ...
        'zip carries one, so the transfer did not arrive complete and no ' ...
        'result below can be trusted.']};
    return
end

entries  = iReadManifest(report.path);
findings = cell(1, numel(entries));
nFind    = 0;
for k = 1:numel(entries)
    e = entries(k);
    full = fullfile(root, strrep(e.path, '/', filesep));
    if exist(full, 'file') ~= 2
        nFind = nFind + 1;
        findings{nFind} = sprintf(['MANIFEST: %s expected %d lines, found ' ...
            'none (the file is missing)'], e.path, e.lines);
        continue
    end
    d = iFileDigest(full);
    if d.lines ~= e.lines
        nFind = nFind + 1;
        findings{nFind} = sprintf(['MANIFEST: %s expected %d lines, found ' ...
            '%d (missing or truncated in transfer)'], e.path, e.lines, d.lines);
    elseif d.s1 ~= e.s1 || d.s2 ~= e.s2
        nFind = nFind + 1;
        findings{nFind} = sprintf(['MANIFEST: %s has the right line count ' ...
            'and the wrong content (checksum %05d-%010d, expected ' ...
            '%05d-%010d)'], e.path, d.s1, d.s2, e.s1, e.s2);
    end
end

report.checked  = numel(entries);
report.findings = findings(1:nFind);
% Gated on the structural reason: a manifest that listed nothing is not a
% verified tree, it is an empty check reporting success.
report.ok = ~isempty(entries) && nFind == 0;
if isempty(entries)
    report.findings = {['MANIFEST: tools/MANIFEST.txt lists no files, ' ...
        'so nothing was verified.']};
end
end

% =========================================================================
function report = iBlankManifest()
%IBLANKMANIFEST The manifest report shape, so no caller needs an ISFIELD test.
report = struct('ok', false, 'checked', 0, 'findings', {cell(1, 0)}, ...
    'path', '');
end

% =========================================================================
function entries = iReadManifest(path)
%IREADMANIFEST Parse the manifest into a struct array.
%   Comment lines (#) and blank lines are skipped, so the file can carry the
%   explanation of its own format where a reader will actually see it.
%   INPUTS   path     char   [1xc]  the manifest file
%   OUTPUTS  entries  struct [1xE]  .path .sha .s1 .s2 .lines
entries = struct('path', {}, 'sha', {}, 's1', {}, 's2', {}, 'lines', {});
lines = strsplit(fileread(path), newline);
keep  = entries;
n = 0;
for k = 1:numel(lines)
    one = strtrim(lines{k});
    if isempty(one) || one(1) == '#'
        continue
    end
    parts = strsplit(one);
    if numel(parts) < 4
        continue
    end
    check = strsplit(parts{2}, '-');
    if numel(check) ~= 2
        continue
    end
    n = n + 1;
    keep(n).path  = parts{4};
    keep(n).sha   = parts{1};
    keep(n).s1    = str2double(check{1});
    keep(n).s2    = str2double(check{2});
    keep(n).lines = str2double(parts{3});
end
if n > 0
    entries = keep;
end
end

% =========================================================================
function d = iFileDigest(path)
%IFILEDIGEST Line count and cheap checksum of one file's normalised bytes.
%   THE NORMALISATION IS NOT COSMETIC. A zip round trip through a Windows tool
%   can rewrite LF as CRLF, and a checksum over the raw bytes would then
%   report every file in the tree as altered - a check that cries wolf, which
%   is the one outcome worse than no check. CRLF and lone CR both fold to LF
%   here and in tools/python/make_manifest.py before anything is counted.
%
%   THE ARITHMETIC IS EXACT IN DOUBLE PRECISION. The weighted sum peaks near
%   255*n^2/2, which is 1.3e14 for a one-megabyte file against the 9.0e15
%   where doubles stop counting integers exactly, so MATLAB and Python agree
%   to the last digit rather than to a tolerance.
%   INPUTS   path  char   [1xc]  the file to digest
%   OUTPUTS  d     struct [1x1]  .lines .s1 .s2 .bytes; all -1 when unreadable
fid = fopen(path, 'r');
if fid < 0
    d = struct('lines', -1, 's1', -1, 's2', -1, 'bytes', -1);
    return
end
closer = onCleanup(@() fclose(fid));                            %#ok<NASGU>
b = fread(fid, inf, '*uint8');
b = b(:);

if any(b == 13)
    isCR = (b == 13);
    nextIsLF = [b(2:end) == 10 ; false];
    b(isCR & nextIsLF) = [];             % drop the CR of a CRLF pair
    b(b == 13) = 10;                     % a lone CR is a line ending too
end

n = numel(b);
v = double(b);
d = struct();
d.bytes = n;
d.lines = sum(b == 10);
if n > 0 && b(end) ~= 10
    d.lines = d.lines + 1;               % a final line with no newline
end
if n == 0
    d.s1 = 0;
    d.s2 = 0;
    return
end
d.s1 = mod(sum(v), 65521);
% Weight DESCENDING, matching tools/python/make_manifest.py. A plain sum is
% blind to reordering; the weight is what makes a transposition visible.
d.s2 = mod(sum(v .* (n:-1:1).'), 2147483647);
end

% =========================================================================
function iPrintManifest(report, opt)
%IPRINTMANIFEST The manifest verdict, on the console, before anything else.
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
if report.ok
    say('\nrunTest_odeSuite -- manifest OK, %d file(s) verified\n', report.checked);
    return
end
say('\n%s\n', repmat('!', 1, 72));
say('  MANIFEST CHECK FAILED - THE TREE IS NOT THE ONE THAT WAS SHIPPED\n');
say('  Nothing below can be trusted until this is fixed.\n');
for k = 1:numel(report.findings)
    say('  %s\n', report.findings{k});
end
say('%s\n', repmat('!', 1, 72));
end

% =========================================================================
function iPrintStatic(static, opt)
%IPRINTSTATIC The static half of the gate, on the console.
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
if static.ok
    if static.ranAnalyzer
        say(['runTest_odeSuite -- static checks OK (version scan, help ' ...
            'conformance, code analyzer)\n']);
    else
        say(['runTest_odeSuite -- static checks OK (version scan, help ' ...
            'conformance; code analyzer NOT AVAILABLE)\n']);
    end
    return
end
say('\n  STATIC CHECKS: NOT CLEAN\n');
if ~isempty(static.version)
    say(['    %d hard-coded version literal(s) outside ' ...
        'gjToolbox.versionInfo.m\n'], ...
        height(static.version));
end
if ~isempty(static.help)
    missing = strlength(string(static.help.Missing)) > 0;
    if any(missing)
        say('    %d file(s) with a missing required help section\n', ...
            sum(missing));
    end
end
for k = 1:numel(static.analyzer)
    say('    analyzer: %s\n', static.analyzer{k});
end
for k = 1:numel(static.errors)
    say('    %s\n', static.errors{k});
end
end

% =========================================================================
function iPrintSummary(summary, opt)
%IPRINTSUMMARY The console headline: totals, load errors, warning inventory.
if nargin < 2                                  % the test hook prints a summary alone
    opt = struct('FileID', -1, 'ShowOnScreen', true);
end
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
say('%s\n', repmat('-', 1, 72));
say('  GRAND TOTAL : %d / %d passed, %d failed, %d incomplete (%.2fs)\n', ...
    summary.passed, summary.total, summary.failed, summary.incomplete, ...
    summary.secs);

if ~isempty(summary.unexpected)
    say('\n  --- UNEXPECTED WARNING IDENTIFIER(S) - NOT GREEN ---\n');
    for k = 1:numel(summary.unexpected)
        say(['    %s was raised and is not in the baseline. A test ' ...
            'that raises a warning on purpose must turn it off with an ' ...
            'onCleanup restore.\n'], summary.unexpected{k});
    end
end

loaded = {summary.suite([summary.suite.loaded]).name};
say('  LOADED (%d of %d) : %s\n', numel(loaded), numel(summary.suite), ...
    strjoin(loaded, ', '));

if ~isempty(summary.skipped)
    say('  SKIPPED (%d) :\n', numel(summary.skipped));
    for k = 1:numel(summary.skipped)
        say('       %s\n', summary.skipped{k});
    end
end

if ~isempty(summary.loadErrors)
    say(['  %d FILE(S) FAILED TO LOAD - THE TOTAL ABOVE IS ' ...
        'INCOMPLETE\n'], numel(summary.loadErrors));
    for k = 1:numel(summary.loadErrors)
        say('       %s\n', summary.loadErrors{k});
    end
end

if isempty(summary.warnings)
    say('  WARNINGS    : none\n');
else
    say('  WARNINGS    : %d identifier(s)\n', numel(summary.warnings));
    for k = 1:numel(summary.warnings)
        say('       %5d x %s\n', summary.warnings(k).count, ...
            summary.warnings(k).identifier);
    end
end

if ~isempty(summary.setupErrors)
    say('\n  --- INSTRUMENTATION FAILED - NOT GREEN ---\n');
    for k = 1:numel(summary.setupErrors)
        say('    %s\n', summary.setupErrors{k});
    end
end

say('  MANIFEST    : %s\n', iTernary(summary.manifest.ok, 'OK', 'FAILED'));
say('  STATIC      : %s\n', iTernary(summary.static.ok, 'OK', 'NOT CLEAN'));
% NAMED IN THE VERDICT BLOCK because it can turn the gate red, and every other
% condition that can do that is named here.
say('  TAG AUDIT   : %s\n', iTernary(summary.tagAudit.ok, ...
    sprintf('OK, %d point(s) not in this tier', summary.tagAudit.excluded), ...
    'FAILED - a tag no tier names'));
if summary.green
    say('  GATE        : GREEN\n');
else
    say('  GATE        : NOT GREEN\n');
end
if ~isempty(summary.logFile)
    say('  UPLOAD THIS : %s\n', summary.logFile);
end
say('%s\n', repmat('-', 1, 72));
end

% =========================================================================
function iWriteLog(summary, capture, opt)
%IWRITELOG Persist the whole run so it can be uploaded and read verbatim.
%   The user returns this ONE file, so everything needed to judge the round
%   has to be in it: environment, manifest, static checks, totals, which files
%   loaded, per-class seconds, the warning inventory, and the raw console text
%   with the failure diagnostics and the measured SPEED numbers.
say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
    opt.FileID, opt.ShowOnScreen);                 % R8
fid = fopen(summary.logFile, 'w');
if fid < 0
    warning('gjToolbox:runTests:noLog', ...
        'Could not open %s for writing; the run is not logged.', ...
        summary.logFile);
    return
end
closer = onCleanup(@() fclose(fid));                            %#ok<NASGU>

env = summary.env;
fprintf(fid, '=== runTest_odeSuite log ===\n');
fprintf(fid, 'when     : %s\n', env.when);
fprintf(fid, 'toolbox  : %s\n', env.banner);
fprintf(fid, 'matlab   : %s\n', env.matlab);
fprintf(fid, 'computer : %s (%s)\n', env.computer, env.arch);
fprintf(fid, 'root     : %s\n', env.root);
fprintf(fid, 'parallel : %d\n', env.parallel);
fprintf(fid, 'release  : %s\n', ...
    iTernary(env.versionOk, 'supported', 'NOT SUPPORTED'));
if ~isempty(env.versionErr)
    fprintf(fid, 'version  : %s\n', env.versionErr);
end
fprintf(fid, 'invoked  : %s\n', summary.label);
fprintf(fid, 'suite    : %s\n', ...
    iTernary(strlength(opt.Suite) == 0, '<all>', char(opt.Suite)));
fprintf(fid, 'filter   : %s\n', ...
    iTernary(strlength(opt.Name) == 0, '<none>', char(opt.Name)));
fprintf(fid, 'tier     : %s\n', summary.tier);
fprintf(fid, 'tags     : %s\n', strjoin(summary.tags, ' '));
fprintf(fid, 'result   : %d / %d passed, %d failed, %d incomplete\n', ...
    summary.passed, summary.total, summary.failed, summary.incomplete);
fprintf(fid, 'wall     : %.2f s\n', summary.secs);
fprintf(fid, 'gate     : %s\n', iTernary(summary.green, 'GREEN', 'NOT GREEN'));

% At the TOP of the log, before anything else, because a transfer loss
% invalidates every number below it.
fprintf(fid, '\n--- MANIFEST (transfer check) ---\n');
if isempty(summary.manifest.path)
    fprintf(fid, ['  MANIFEST: tools/MANIFEST.txt is MISSING. The zip ' ...
        'did not arrive complete.\n']);
elseif summary.manifest.ok
    fprintf(fid, '  %d file(s) verified against tools/MANIFEST.txt\n', ...
        summary.manifest.checked);
else
    fprintf(fid, ['  %d PROBLEM(S) - THE TREE IS NOT THE ONE THAT WAS ' ...
        'SHIPPED\n'], numel(summary.manifest.findings));
    for k = 1:numel(summary.manifest.findings)
        fprintf(fid, '  %s\n', summary.manifest.findings{k});
    end
end

if ~isempty(summary.setupErrors)
    fprintf(fid, ['\n--- INSTRUMENTATION FAILED - NOT GREEN ---\n    The run ' ...
        'below still happened; what failed is a step that OBSERVES it.\n']);
    for k = 1:numel(summary.setupErrors)
        fprintf(fid, '  %s\n', summary.setupErrors{k});
    end
end

% IN THE LOG, NOT ONLY ON THE CONSOLE. The console scrolls and the log is what
% a review reads; a count that exists only in the terminal is a count nobody
% reconciles. This is the table that says what the tier left behind.
fprintf(fid, '\n--- TAG AUDIT (what this tier judged) ---\n');
if isempty(summary.tagAudit.counts)
    fprintf(fid, '  no tags observed\n');
else
    t = summary.tagAudit.counts;
    for k = 1:height(t)
        fprintf(fid, '  %-12s %5d point(s)  %s\n', t.Tag(k), t.Points(k), ...
            iTernary(t.Selected(k), 'judged', 'NOT IN THIS TIER'));
    end
    fprintf(fid, '  excluded   : %d point(s)\n', summary.tagAudit.excluded);
end
for k = 1:numel(summary.tagAudit.failed)
    fprintf(fid, '  unreadable : %s\n', summary.tagAudit.failed{k});
end
if ~summary.tagAudit.ok
    fprintf(fid, ['  FAILED: a tag no tier names. These points CANNOT RUN ' ...
        'and the gate is red.\n']);
    for k = 1:height(summary.tagAudit.unknown)
        fprintf(fid, '    %s: tag "%s", %d point(s)\n', ...
            summary.tagAudit.unknown.Class(k), ...
            summary.tagAudit.unknown.Tag(k), ...
            summary.tagAudit.unknown.Points(k));
    end
end

fprintf(fid, '\n--- STATIC CHECKS (the "check" build task) ---\n');
fprintf(fid, '  code analyzer available : %d\n', summary.static.ranAnalyzer);
if isempty(summary.static.version)
    fprintf(fid, '  version literals   : none outside gjToolbox.versionInfo.m\n');
else
    fprintf(fid, '  version literals   : %d FOUND\n', ...
        height(summary.static.version));
    for k = 1:height(summary.static.version)
        fprintf(fid, '    %s:%d  %s\n', ...
            char(summary.static.version.File(k)), ...
            summary.static.version.Line(k), ...
            char(summary.static.version.Text(k)));
    end
end
if isempty(summary.static.help)
    fprintf(fid, '  help conformance   : clean\n');
else
    fprintf(fid, '  help conformance   : %d file(s) reported\n', ...
        height(summary.static.help));
    for k = 1:height(summary.static.help)
        fprintf(fid, '    %-40s missing[%s] warn[%s]\n', ...
            char(summary.static.help.File(k)), ...
            char(summary.static.help.Missing(k)), ...
            char(summary.static.help.Warnings(k)));
    end
end
for k = 1:numel(summary.static.analyzer)
    fprintf(fid, '  analyzer error     : %s\n', summary.static.analyzer{k});
end
for k = 1:numel(summary.static.errors)
    fprintf(fid, '  CHECK ITSELF FAILED: %s\n', summary.static.errors{k});
end
iPrintNative(fid, summary.static.native);
% R3: a diagnostic is a claim about the world too. This file must not READ as
% the whole gate when one part of the gate is judged elsewhere.
fprintf(fid, ['  documentation sync : NOT JUDGED HERE. The reference pages ' ...
    'are checked against\n                       the help blocks by ' ...
    'tools/python/doc_sync.py, in the static\n' ...
    '                       CI job, which every branch passes before this ' ...
    'one runs.\n']);

if ~isempty(summary.unexpected)
    fprintf(fid, '\n--- UNEXPECTED WARNING IDENTIFIER(S) - NOT GREEN ---\n');
    for k = 1:numel(summary.unexpected)
        fprintf(fid, ['  %s was raised and is not in the baseline. A test ' ...
            'that raises a warning on purpose must turn it off with an ' ...
            'onCleanup restore.\n'], summary.unexpected{k});
    end
end

loaded = {summary.suite([summary.suite.loaded]).name};
fprintf(fid, '\n--- CLASSES THAT LOADED (%d of %d) ---\n', numel(loaded), ...
    numel(summary.suite));
for k = 1:numel(loaded)
    fprintf(fid, '  %s\n', loaded{k});
end

if ~isempty(summary.skipped)
    fprintf(fid, '\n--- FILES SKIPPED BY DISCOVERY (%d) ---\n', ...
        numel(summary.skipped));
    for k = 1:numel(summary.skipped)
        fprintf(fid, '  %s\n', summary.skipped{k});
    end
end

if ~isempty(summary.loadErrors)
    fprintf(fid, '\n--- FILES THAT DID NOT LOAD (%d) ---\n', ...
        numel(summary.loadErrors));
    fprintf(fid, ['    The pass counts above EXCLUDE these files: an ' ...
        'unknown number of tests never ran.\n']);
    for k = 1:numel(summary.loadErrors)
        fprintf(fid, '  %s\n', summary.loadErrors{k});
    end
end

silent = summary.suite([summary.suite.loaded] & [summary.suite.total] == 0);
if ~isempty(silent)
    fprintf(fid, ['\n--- CLASSES THAT LOADED BUT RAN NOTHING (%d) ---\n' ...
        '    Not a failure: the tag selection above excluded every test in\n' ...
        '    them. It is here because "loaded and green" and "loaded and\n' ...
        '    empty" look identical in a pass count.\n'], numel(silent));
    for k = 1:numel(silent)
        fprintf(fid, '  %s\n', silent(k).name);
    end
end

fprintf(fid, '\n--- PER-CLASS SECONDS ---\n');
fprintf(fid, ['    Compare these between rounds: a test that quietly ' ...
    'starts doing real work costs\n    seconds and shows up nowhere in a ' ...
    'pass count.\n']);
for k = 1:numel(summary.suite)
    s = summary.suite(k);
    fprintf(fid, '  %-26s : %3d/%-3d pass, %d fail, %d incomplete %8.2fs\n', ...
        s.name, s.passed, s.total, s.failed, s.incomplete, s.secs);
end

if ~isempty(summary.armed)
    fprintf(fid, ['\n--- WARNING STATE ON ENTRY (%d identifier(s) were ' ...
        'OFF and have been re-armed) ---\n'], numel(summary.armed));
    for k = 1:numel(summary.armed)
        fprintf(fid, '  %s\n', summary.armed{k});
    end
    fprintf(fid, ['  These were disarmed BEFORE this run started, so the ' ...
        'previous run''s inventory\n  under-counted. The runner arms them ' ...
        'for the duration and restores your session\n  afterwards.\n']);
end

fprintf(fid, '\n--- WARNING INVENTORY (by identifier) ---\n');
if isempty(summary.warnings)
    fprintf(fid, '  none\n');
else
    for k = 1:numel(summary.warnings)
        fprintf(fid, '  %6d x %s\n', summary.warnings(k).count, ...
            summary.warnings(k).identifier);
    end
end

failed = summary.suite([summary.suite.failed] > 0);
if ~isempty(failed)
    fprintf(fid, '\n--- CLASSES WITH FAILURES ---\n');
    for k = 1:numel(failed)
        fprintf(fid, '  %s (%d)\n', failed(k).name, failed(k).failed);
    end
end

fprintf(fid, ['\n--- CONSOLE OUTPUT (warnings, diagnostics and measured ' ...
    'SPEED numbers) ---\n']);
for k = 1:numel(capture)
    fprintf(fid, '%s', capture{k});
end
fprintf(fid, '\n');

say('  full log    : %s\n', summary.logFile);
end

% =========================================================================
function out = iTernary(condition, whenTrue, whenFalse)
%ITERNARY Select one of two CHAR values; keeps the log format strings flat.
if condition
    out = whenTrue;
else
    out = whenFalse;
end
end
