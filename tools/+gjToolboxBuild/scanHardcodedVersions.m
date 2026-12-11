function findings = scanHardcodedVersions(roots)
%SCANHARDCODEDVERSIONS Find semantic-version literals outside gjToolbox.versionInfo.m.
%   Implements design decision D-10: the version literal exists exactly once
%   in the repository, in toolbox/+gjToolbox/versionInfo.m. This scanner
%   that keeps it that way; it is called both by the "check" build task and by
%   the [CONTRACT] test in tests/tVersionInfo.m, so the rule cannot be enforced
%   in one place and forgotten in the other. It is the direct answer to the
%   v1.8 provenance drift, where several files each claimed a version of their
%   own.
%
%   A line may opt out by carrying the comment marker  % version-literal-ok
%   which exists for generated fixtures, never for hand-written source.
%
%   SYNTAX
%     findings = gjToolboxBuild.scanHardcodedVersions()
%     findings = gjToolboxBuild.scanHardcodedVersions(roots)
%
%   INPUTS
%     roots  string  [1 x r]  Folders and/or files to scan, absolute or
%                             relative to the repository root. Optional;
%                             default ["toolbox" "tests" "tools"
%                             "buildfile.m" "setup_odeSuite.m"
%                             "runTest_odeSuite.m"].
%
%   OUTPUTS
%     findings  table  [f x 4]  One row per offending line, empty when clean.
%                               Variables:
%                                 File   string  path relative to the root
%                                 Line   double  1-based line number
%                                 Match  string  the offending literal
%                                 Text   string  the trimmed source line
%
%   ERRORS
%     gjToolboxBuild:scan:noSuchRoot   A requested root is neither file nor folder.
%
%   ALGORITHM
%     Regular expression search for digit-dot-digit-dot-digit over every .m
%     file below the roots, excluding versionInfo.m (the one legitimate
%     home) and any line carrying the opt-out marker. Vectorised over the
%     lines of each file; nothing grows in a loop.
%
%   EXAMPLE
%     f = gjToolboxBuild.scanHardcodedVersions();
%     assert(isempty(f), "hard-coded version literals found");
%
%   See also GJTOOLBOXBUILD.SCANHELPCONFORMANCE, GJTOOLBOX.VERSIONINFO.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    roots (1, :) string = ["toolbox", "tests", "tools", "buildfile.m", ...
        "setup_odeSuite.m", "runTest_odeSuite.m"]
end

root    = gjToolboxBuild.repoRoot();
pattern = '\d+\.\d+\.\d+';
marker  = 'version-literal-ok';
% THE PATH PARTS ARE SEPARATE ARGUMENTS, so a bulk rename that rewrites
% dotted NAMES cannot be trusted to rewrite them correctly: the namespace
% migration turned the old version file name into a dotted one that
% matches nothing, and the one legitimate version literal in
% the repository stopped being excluded. tests/tVersionInfo.m now checks
% that this path resolves to a file that exists.
allowed = string(fullfile(root, 'toolbox', '+gjToolbox', 'versionInfo.m'));

files = gjToolboxBuild.listSourceFiles(roots, root);
files = files(files ~= allowed);

perFile = cell(numel(files), 1);
for i = 1:numel(files)
    txt  = readlines(files(i));
    hits = string(regexp(txt, pattern, 'match', 'once'));
    keep = strlength(hits) > 0 & ~contains(txt, marker);
    idx  = find(keep);
    if isempty(idx)
        continue
    end
    rel = erase(files(i), string(root) + string(filesep));
    perFile{i} = table(repmat(rel, numel(idx), 1), idx, hits(idx), ...
        strtrim(txt(idx)), ...
        'VariableNames', {'File', 'Line', 'Match', 'Text'});
end

perFile = perFile(~cellfun(@isempty, perFile));
if isempty(perFile)
    findings = table(strings(0, 1), zeros(0, 1), strings(0, 1), ...
        strings(0, 1), 'VariableNames', {'File', 'Line', 'Match', 'Text'});
else
    findings = vertcat(perFile{:});
end
end
