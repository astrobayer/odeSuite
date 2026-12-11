function report = coverageReport(opt)
%COVERAGEREPORT Statement and function coverage of the shipped namespace.
%   THE L9 ACCEPTANCE GATE ASKS FOR MEASURED NUMBERS, not a claim that it
%   passed, and a number measured once by hand is a number nobody can check.
%   This is the measurement, runnable.
%
%   IT IS NOT A TEST, AND THE NAME IS WHY. Discovery is `tests/t*.m`, so a
%   file beginning with "c" is never picked up by the gate. Coverage
%   instrumentation roughly doubles the wall time and the gate is already the
%   thing CI runs on every push; this is for the person asking the acceptance
%   question, not for every commit.
%
%   THE THREE TESTS THAT DO NOT PASS HERE ARE REPORTED, NOT HIDDEN. Running
%   the suite through a bare TestRunner is not the same as running it through
%   runTest_odeSuite: three tests assert that a warning is RAISED, and MATLAB
%   does not re-raise a warning already issued in the session, so they fail
%   without the runner's warning-state handling. That is a property of this
%   harness rather than of the toolbox, and it is printed so that a reader
%   comparing 961 with 958 is not left to guess (decision D-223).
%
%   SYNTAX
%     report = coverageReport()
%     report = coverageReport(Tag = "unit")
%
%   INPUTS
%     Tag  string [1 x 1]  Run only this tag. Default "", meaning every test,
%                          which is what the acceptance gate asks about.
%
%   OUTPUTS
%     report  struct [1 x 1]
%       .StatementCovered, .StatementTotal, .StatementPercent  double [1 x 1]
%       .FunctionCovered, .FunctionTotal, .FunctionPercent     double [1 x 1]
%       .FilesWithNoFunctionEntered  double [1 x 1]  files the suite never
%                                                    enters at all
%       .PartialFiles  table [P x 3]  files with a function never entered
%       .NotPassed     string [1 x F]  tests that did not pass here
%       .Seconds       double [1 x 1]
%
%   ERRORS
%     (none) It reports; it judges nothing.
%
%   ACCURACY
%     Coverage is exact: it is a count of instrumented statements, not a
%     sample. The wall time is not.
%
%   ALGORITHM
%     matlab.unittest.plugins.CodeCoveragePlugin over toolbox/+gjToolbox,
%     subfolders included, with a CoverageResult format so the counts can be
%     read rather than only rendered.
%
%   EXAMPLE
%     r = coverageReport();
%     fprintf('%.2f %% of statements\n', r.StatementPercent);
%
%   LIMITATIONS
%     IT MEASURES THE SHIPPED NAMESPACE ONLY. tools/ and tests/ are not
%     instrumented: the gate's question is about what a user receives.
%
%   See also RUNTEST_ODESUITE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 14:00 UTC by Claude (Anthropic).

arguments
    opt.Tag (1, 1) string = ""
end

import matlab.unittest.TestRunner
import matlab.unittest.plugins.CodeCoveragePlugin
import matlab.unittest.plugins.codecoverage.CoverageResult

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
files = dir(fullfile(here, 't*.m'));
paths = fullfile({files.folder}, {files.name});
if strlength(opt.Tag) > 0
    suite = testsuite(paths, 'Tag', char(opt.Tag));
else
    suite = testsuite(paths);
end

fmt = CoverageResult;
runner = TestRunner.withNoPlugins;
runner.addPlugin(CodeCoveragePlugin.forFolder( ...
    fullfile(root, 'toolbox', '+gjToolbox'), 'Producing', fmt, ...
    'IncludingSubfolders', true));

t0 = tic;
results = runner.run(suite);
seconds = toc(t0);

cov = fmt.Result;
st = cov.coverageSummary("statement");
fn = cov.coverageSummary("function");
names = string({cov.Filename});
partial = fn(:, 1) > 0 & fn(:, 1) < fn(:, 2);
[~, shortName] = arrayfun(@(f) fileparts(f), names(partial), ...
    'UniformOutput', false);

report = struct( ...
    'StatementCovered', sum(st(:, 1)), ...
    'StatementTotal', sum(st(:, 2)), ...
    'StatementPercent', 100 * sum(st(:, 1)) / sum(st(:, 2)), ...
    'FunctionCovered', sum(fn(:, 1)), ...
    'FunctionTotal', sum(fn(:, 2)), ...
    'FunctionPercent', 100 * sum(fn(:, 1)) / sum(fn(:, 2)), ...
    'FilesWithNoFunctionEntered', nnz(fn(:, 1) == 0), ...
    'PartialFiles', table(string(shortName(:)), fn(partial, 1), ...
        fn(partial, 2), 'VariableNames', {'File', 'Entered', 'Total'}), ...
    'NotPassed', string({results(~[results.Passed]).Name}), ...
    'Seconds', seconds);

fprintf('\ncoverage of toolbox/+gjToolbox, %d tests, %.0f s\n', ...
    numel(results), seconds);
fprintf('  statements : %d / %d = %.2f %%   (the gate asks for 90)\n', ...
    report.StatementCovered, report.StatementTotal, ...
    report.StatementPercent);
fprintf('  functions  : %d / %d = %.2f %%\n', report.FunctionCovered, ...
    report.FunctionTotal, report.FunctionPercent);
fprintf(['  files the suite never enters at all : %d   (the gate asks ' ...
    'for 0)\n'], report.FilesWithNoFunctionEntered);
if ~isempty(report.NotPassed)
    fprintf(['  %d test(s) did not pass HERE - see this file''s help; ' ...
        'through runTest_odeSuite they do:\n'], numel(report.NotPassed));
    fprintf('     %s\n', report.NotPassed{:});
end
end
