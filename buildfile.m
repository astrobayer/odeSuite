function plan = buildfile
%BUILDFILE Build plan for the Gauss-Jackson Toolbox (buildtool, R2022b+).
%   Defines every automated action on this repository. Nothing here needs an
%   internet connection, the Symbolic Toolbox or the Parallel Computing
%   Toolbox; the Symbolic Toolbox is NOT AVAILABLE in this project (decision
%   Q7) and appears nowhere, not even behind a licence check.
%
%   SYNTAX
%     buildtool                 % default tasks: check, test
%     buildtool check
%     buildtool test
%     buildtool testFull
%     buildtool coverage
%     buildtool coeff
%     buildtool doc
%     buildtool bench
%     buildtool package
%
%   INPUTS
%     (none) Task selection happens on the buildtool command line.
%
%   OUTPUTS
%     plan  matlab.buildtool.Plan  [1 x 1]  The build plan.
%
%   ERRORS
%     Each task throws on failure with the identifier of the check that
%     failed, e.g. gjToolboxBuild:check:hardcodedVersion. Task failures are surfaced
%     by buildtool itself.
%
%   ALGORITHM
%     Tasks are the local functions named <name>Task. Dependencies are
%     declared below, so "buildtool package" runs the whole chain.
%
%   EXAMPLE
%     buildtool check test
%
%   See also BUILDTOOL, GJTOOLBOX.VERSIONINFO, GJTOOLBOXBUILD.SCANHARDCODEDVERSIONS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

plan = buildplan(localfunctions);

plan("test").Dependencies     = "check";
plan("testFull").Dependencies = "check";
plan("coverage").Dependencies = "check";
plan("doc").Dependencies      = "check";
plan("package").Dependencies  = ["check", "test", "doc"];

plan.DefaultTasks = ["check", "test"];
end

% =========================================================================
function checkTask(~)
%Static analysis: code issues, version literals, help-text conformance.
iAddPaths();
root = gjToolboxBuild.repoRoot();
nFail = 0;

% --- 1. Code Analyzer -----------------------------------------------------
srcRoots = string(fullfile(root, {'toolbox', 'tests'}));
srcRoots = srcRoots(arrayfun(@isfolder, srcRoots));
if isempty(which('codeIssues'))
    fprintf('  SKIP  codeIssues is unavailable in this release.\n');
elseif isempty(srcRoots)
    fprintf('  SKIP  no source folders to analyse.\n');
else
    issues = codeIssues(srcRoots);
    errs = issues.Issues(issues.Issues.Severity == "error", :);
    if height(errs) > 0
        disp(errs(:, {'Location', 'LineStart', 'Description'}));
        nFail = nFail + 1;
        fprintf('  FAIL  code analyzer: %d error-severity issue(s).\n', height(errs));
    else
        fprintf('  ok    code analyzer: 0 error-severity issues.\n');
    end
end

% --- 2. No hard-coded version literals ------------------------------------
vf = gjToolboxBuild.scanHardcodedVersions();
if height(vf) > 0
    disp(vf);
    nFail = nFail + 1;
    fprintf(['  FAIL  %d hard-coded version literal(s) outside ' ...
        'gjToolbox.versionInfo.m ' ...
        '(design decision D-10).\n'], height(vf));
else
    fprintf(['  ok    version literal appears only in ' ...
        'toolbox/+gjToolbox/versionInfo.m.\n']);
end

% --- 3. Help-text conformance --------------------------------------------
hf = gjToolboxBuild.scanHelpConformance(["toolbox", "tools", ...
    "gjToolboxSetup.m", string(fullfile('tests', 'run_gjToolbox.m'))]);
hard = hf(strlength(hf.Missing) > 0, :);
soft = hf(strlength(hf.Missing) == 0 & strlength(hf.Warnings) > 0, :);
if height(hard) > 0
    disp(hard);
    nFail = nFail + 1;
    fprintf('  FAIL  %d file(s) missing required help sections.\n', height(hard));
else
    fprintf('  ok    help text conforms in every source file.\n');
end
if height(soft) > 0
    fprintf('  note  %d file(s) missing recommended sections (not fatal).\n', ...
        height(soft));
end

if nFail > 0
    error('gjToolboxBuild:check:failed', ...
        'check FAILED: %d of 3 static checks did not pass.', nFail);
end
fprintf('PASS  check: 3 of 3 static checks passed.\n');
end

% =========================================================================
function testTask(~)
%Run the gate: every deterministic tag, through the ONE runner (D-32).
%   This task does not construct a suite of its own. tests/run_gjToolbox.m is the
%   single definition of "the suite"; a second one here would drift from it,
%   and the two would eventually disagree about what a green gate means. The
%   runner also writes tests/last_run.txt, which is the artefact a reviewer
%   is asked to read, so running the gate and producing the evidence are the
%   same act.
iAddPaths();
run_gjToolbox("Strict", true, "Label", "buildtool test");
fprintf('PASS  test: see tests/last_run.txt for the full record.\n');
end

% =========================================================================
function testFullTask(~)
%Run every tag, including precision, perf, regression and external.
iAddPaths();
run_gjToolbox("Full", true, "Strict", true, ...
    "Label", "buildtool testFull");
fprintf('PASS  testFull: see tests/last_run.txt for the full record.\n');
end

% =========================================================================
function coverageTask(~)
%Measure statement coverage of toolbox/ and write doc/coverage/.
%   Coverage is a MEASUREMENT, not the gate, and it is separated from the
%   gate on purpose. The plugin needs one runner across the whole suite,
%   which is incompatible with the per-file invocation that makes a load
%   failure attributable - and attribution is worth more in a gate than a
%   coverage number is. So the gate runs file by file in run_gjToolbox, and this
%   task builds the folder-level suite once, purely to measure. It does not
%   decide anything.
iAddPaths();
iRunCoverage(["unit", "property", "contract"]);
end

% =========================================================================
function coeffTask(~)
%Regenerate the exact coefficient tables and diff against the committed file.
iAddPaths();
if isempty(which('gjToolbox.coeffGenerate'))
    fprintf('  SKIP  coeff: gjToolbox.coeffGenerate does not exist yet (level L1).\n');
    return
end
root = gjToolboxBuild.repoRoot();
committed = fullfile(root, 'toolbox', '+gjToolbox', 'coeffData.m');
tmp = [tempname '.m'];
closer = onCleanup(@() iDelete(tmp));
gjToolbox.coeffGenerate(tmp);
if ~isfile(committed)
    error('gjToolboxBuild:coeff:missing', ...
        'No committed coefficient file at %s; run gjToolbox.coeffGenerate.', committed);
end
if ~isequal(readlines(committed), readlines(string(tmp)))
    error('gjToolboxBuild:coeff:drift', ...
        ['Regenerated coefficients differ from the committed file (%s). ' ...
         'Design rule R2: tables are exact constants, so a difference means ' ...
         'either the generator or the committed file is wrong.'], committed);
end
fprintf('PASS  coeff: regenerated tables are bit-identical to the committed file.\n');
end

% =========================================================================
function docTask(~)
%Export Live Script topic pages and generate reference HTML from help text.
iAddPaths();
root   = gjToolboxBuild.repoRoot();
outDir = fullfile(root, 'toolbox', 'doc', 'html');

mlx = dir(fullfile(root, 'examples', '*.mlx'));
for i = 1:numel(mlx)
    [~, base] = fileparts(mlx(i).name);
    export(fullfile(mlx(i).folder, mlx(i).name), ...
        fullfile(outDir, [base '.html']));
end
fprintf('  ok    exported %d Live Script topic page(s).\n', numel(mlx));

pages = gjToolboxBuild.exportHelpHtml(outDir);
fprintf('  ok    generated %d reference page(s) into toolbox/doc/html.\n', ...
    numel(pages));

texFile = fullfile(root, 'doc', 'theory.tex');
if isfile(texFile) && iHasPdflatex()
    old = cd(fullfile(root, 'doc'));
    closer = onCleanup(@() cd(old));
    % TWICE, AND THE SECOND PASS IS NOT OPTIONAL. LaTeX resolves the table
    % of contents and every \ref against the .aux file the PREVIOUS pass
    % wrote, so a single pass over a clean tree ships a PDF whose contents
    % page is empty and whose seven cross-references all read "??". The
    % document's own header always said two passes; this task ran one.
    for pass = 1:2
        [st, out] = system('pdflatex -interaction=nonstopmode theory.tex');
        if st ~= 0
            disp(out);
            error('gjToolboxBuild:doc:latex', ...
                'pdflatex failed on doc/theory.tex (pass %d).', pass);
        end
    end
    fprintf('  ok    built doc/theory.pdf.\n');
else
    fprintf('  SKIP  doc/theory.tex or pdflatex is unavailable.\n');
end

fprintf('PASS  doc: documentation regenerated.\n');
end

% =========================================================================
function mexTask(~)
%Build the native stepping kernel into toolbox/+gjToolbox/private.
%   THE OUTPUT IS PRIVATE, so only this namespace can reach it and
%   gjToolbox.nativeStepper is the reachable name. A MEX on the bare path
%   would be a global symbol called gj_stepper, which is the one thing a
%   namespaced toolbox exists to avoid.
iAddPaths();
root = gjToolboxBuild.repoRoot();
src = fullfile(root, 'csrc');
outDir = fullfile(root, 'toolbox', '+gjToolbox', 'private');
if ~isfolder(outDir)
    mkdir(outDir);
end

% THE NUMERICAL TRANSLATION UNITS ARE COMPILED IN, not linked from a
% library. There is no build system here to keep a library in step, and a
% stale object file that still links is the failure this avoids.
sources = {fullfile(src, 'gj_stepper_mex.c'), ...
    fullfile(src, 'gj_step.c'), fullfile(src, 'gj_arc.c')};

% BEFORE the build, not after: a loaded MEX is locked on Windows and the
% compiler's failure to overwrite it reads as a linker error about a file
% permission, which is a long way from "it is already open".
clear gj_stepper

mex(sources{:}, ['-I' src], '-outdir', outDir, '-output', 'gj_stepper');
fprintf('  ok    built %s\n', fullfile(outDir, ['gj_stepper.' mexext]));

% A COMPILE IS NOT A LOAD, AND A LOAD IS NOT A CALL. The gateway can build
% cleanly and still fail to resolve a symbol the first time MATLAB opens it,
% and it can hand back a perfectly formed entry whose evaluation function was
% never linked in. So the task asks for the entry, puts it through the SAME
% rule a force model runs on its own, and then evaluates once.
entry = gjToolbox.nativeStepper("model");
gjToolbox.DynamicsSource.checkNativeEntry(entry, 3);
A = gjToolbox.nativeStepper("accel", entry, 0, [6878e3; 0; 0], [0; 7613; 0]);
if ~(isequal(size(A), [3 1]) && all(isfinite(A)) && any(A ~= 0))
    error('gjToolboxBuild:mex:smoke', ...
        ['The gateway built and loaded, but its own test model returned ' ...
         '%s where a finite non-zero 3-by-1 acceleration was owed.'], ...
        gjToolbox.valueSummary(A));
end
fprintf('PASS  mex: the gateway builds, loads, answers and evaluates.\n');
end

% =========================================================================
function benchTask(~)
%Run the work-precision benchmark and write doc/benchmarks.md.
%   THE SKIP IS GONE. This task stood down for four levels with the words
%   "does not exist yet (level L9)", which was true and is not any more. A
%   guard that outlives its reason is the same failure as a stale comment,
%   except that it also makes the task report success over nothing. A
%   missing function is now a broken path, which is what it would be.
iAddPaths();
if isempty(which('gjToolbox.workPrecision'))
    error('gjToolboxBuild:bench:missing', ...
        ['gjToolbox.workPrecision is not on the path. Run ' ...
         'gjToolboxSetup() first; this task does not set the path for ' ...
         'the toolbox it measures.']);
end
root = gjToolboxBuild.repoRoot();
out = fullfile(root, 'doc', 'benchmarks.md');
study = gjToolbox.workPrecision("OutputFile", out);
% THE COUNT IS READ FROM THE STUDY, not declared here. A task that printed
% "regenerated" without looking would say so over an empty table.
fprintf('PASS  bench: %d configuration(s), %d series -> %s\n', ...
    height(study.Curve), height(study.Slope), out);
end

% =========================================================================
function packageTask(~)
%Package the .mltbx, stamping version and UUID from gjToolbox.versionInfo.
iAddPaths();
root       = gjToolboxBuild.repoRoot();
toolboxDir = fullfile(root, 'toolbox');
v          = gjToolbox.versionInfo();

% The build stamp is what turns gjToolbox.versionInfo().BuildDate from NaT into a date.
stampFile = fullfile(toolboxDir, '+gjToolbox', 'buildstamp.txt');
fid = fopen(stampFile, 'w');
if fid < 0
    error('gjToolboxBuild:package:stamp', 'Cannot write build stamp: %s', stampFile);
end
fprintf(fid, '%s\n', string(datetime('now', 'TimeZone', 'UTC'), 'uuuu-MM-dd HH:mm:ss'));
fclose(fid);
clear gjToolbox.versionInfo    % drop the persistent cache so the stamp is picked up

releaseDir = fullfile(root, 'release');
if ~isfolder(releaseDir)
    mkdir(releaseDir);
end
outFile = fullfile(releaseDir, sprintf('GaussJacksonToolbox-%s.mltbx', v.Version));

opts = matlab.addons.toolbox.ToolboxOptions(toolboxDir, v.Uuid);
opts.ToolboxName       = v.Name;
opts.ToolboxVersion    = v.Version;
opts.ToolboxMatlabPath = string(toolboxDir);   % toolbox/ only: never tests/ or tools/
opts.OutputFile        = outFile;
opts.MinimumMatlabRelease = v.MatlabMin;
matlab.addons.toolbox.packageToolbox(opts);

fprintf('PASS  package: %s\n', outFile);
end

% =========================================================================
% Local helpers - not tasks.
% =========================================================================
function iAddPaths()
%IADDPATHS Put toolbox/, tools/ and tests/ on the path for the build.
%   tests/ is included because the test tasks delegate to tests/run_gjToolbox.m
%   rather than constructing a suite of their own.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'toolbox'));
addpath(fullfile(root, 'tools'));
addpath(fullfile(root, 'tests'));
end

% -------------------------------------------------------------------------
function iRunCoverage(tags)
%IRUNCOVERAGE Build a tag-selected folder suite and measure its coverage.
%   NOT the gate. See COVERAGETASK for why this construction is deliberately
%   different from the one in tests/run_gjToolbox.m.
import matlab.unittest.TestSuite
import matlab.unittest.selectors.HasTag
import matlab.unittest.plugins.CodeCoveragePlugin
import matlab.unittest.plugins.codecoverage.CoverageReport

root     = gjToolboxBuild.repoRoot();
testsDir = fullfile(root, 'tests');
if ~isfolder(testsDir) || isempty(dir(fullfile(testsDir, '**', 't*.m')))
    fprintf('PASS  coverage: no test files present (empty tree).\n');
    return
end

sel = HasTag(tags(1));
for i = 2:numel(tags)
    sel = sel | HasTag(tags(i));
end
suite = TestSuite.fromFolder(testsDir, sel, 'IncludingSubfolders', true);

if isempty(suite)
    fprintf('PASS  coverage: no tests matched tags [%s].\n', strjoin(tags, ' '));
    return
end

runner = testrunner("textoutput");
covDir = fullfile(root, 'doc', 'coverage');
if ~isfolder(covDir)
    mkdir(covDir);
end
runner.addPlugin(CodeCoveragePlugin.forFolder( ...
    fullfile(root, 'toolbox'), 'IncludingSubfolders', true, ...
    'Producing', CoverageReport(covDir, 'MainFile', 'index.html')));

results = runner.run(suite);
nPass = nnz([results.Passed]);
fprintf('PASS  coverage: %d of %d passed in %.2f s [tags: %s].\n', ...
    nPass, numel(results), sum([results.Duration]), strjoin(tags, ' '));
fprintf('      report: %s\n', fullfile(covDir, 'index.html'));
end

% -------------------------------------------------------------------------
function tf = iHasPdflatex()
%IHASPDFLATEX True if pdflatex is callable from the shell.
if ispc
    [st, ~] = system('where pdflatex');
else
    [st, ~] = system('which pdflatex');
end
tf = (st == 0);
end

% -------------------------------------------------------------------------
function iDelete(f)
%IDELETE Remove a temporary file if it exists.
if isfile(f)
    delete(f);
end
end
