function files = listSourceFiles(roots, root)
%LISTSOURCEFILES List every .m file below a set of roots.
%   Single point of access for file discovery, shared by both repository
%   scanners and by the documentation generator, so that all three agree on
%   exactly which files are "the source" - including files inside package
%   folders, which a naive DIR('*.m') misses.
%
%   SYNTAX
%     files = gjToolboxBuild.listSourceFiles(roots)
%     files = gjToolboxBuild.listSourceFiles(roots, root)
%
%   INPUTS
%     roots  string  [1 x r]  Folders and/or .m files, absolute or relative
%                             to ROOT.
%     root   char    [1 x c]  Repository root used to resolve relative
%                             entries. Optional; default gjToolboxBuild.repoRoot().
%
%   OUTPUTS
%     files  string  [f x 1]  Absolute paths, sorted, duplicates removed; the
%                             carried files of the options standard (D-332)
%                             are left out.
%
%   ERRORS
%     gjToolboxBuild:scan:noSuchRoot   An entry of ROOTS is neither file nor folder.
%
%   ALGORITHM
%     DIR with the recursive wildcard; results accumulate into a preallocated
%     cell array and are concatenated once, so nothing grows in a loop.
%
%   EXAMPLE
%     f = gjToolboxBuild.listSourceFiles("+gjToolbox");
%
%   See also GJTOOLBOXBUILD.SCANHARDCODEDVERSIONS, GJTOOLBOXBUILD.REPOROOT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    roots (1, :) string
    root  (1, :) char = gjToolboxBuild.repoRoot()
end

chunks = cell(numel(roots), 1);
for j = 1:numel(roots)
    p = char(roots(j));
    if ~isfolder(p) && ~isfile(p)
        p = fullfile(root, char(roots(j)));
    end
    if isfile(p)
        chunks{j} = string(p);
    elseif isfolder(p)
        d = dir(fullfile(p, '**', '*.m'));
        if isempty(d)
            chunks{j} = strings(0, 1);
        else
            chunks{j} = string(fullfile({d.folder}', {d.name}'));
        end
    else
        error('gjToolboxBuild:scan:noSuchRoot', ...
            'Scan root "%s" is neither a file nor a folder.', roots(j));
    end
end

files = unique(vertcat(chunks{:}));
% THE CARRIED FILES OF THE OPTIONS STANDARD (D-332): copied word for word from
% ci-admin options/, so they follow the organisation's text, not this toolbox's
% help, lint and version rules; tOptionsConformance checks they are the pinned ones.
[~, names, ext] = fileparts(files);
carried = ["optionsEngine" "optionsEntry" "tOptionsEngine" "tOptionsConformance" ...
    "logbook" "tLogbook"];
files = files(~(ismember(names, carried) & ext == ".m"));
if isempty(files)
    files = strings(0, 1);
end
end
