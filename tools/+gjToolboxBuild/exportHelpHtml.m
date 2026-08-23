function pages = exportHelpHtml(outDir, roots)
%EXPORTHELPHTML Generate doc-browser HTML from the in-code help of every file.
%   Produces the pages that DOC gjToolbox.thing opens, straight from the help blocks,
%   so that layer 2 of the documentation cannot drift from layer 1: there is
%   no hand-written HTML to forget to update. From level L10 the Live-Script
%   topic pages in examples/ are exported into the same folder and take over
%   the narrative role; these generated reference pages remain the
%   per-function backing for them.
%
%   SYNTAX
%     pages = gjToolboxBuild.exportHelpHtml()
%     pages = gjToolboxBuild.exportHelpHtml(outDir)
%     pages = gjToolboxBuild.exportHelpHtml(outDir, roots)
%
%   INPUTS
%     outDir  string  [1 x 1]  Destination folder. Optional; default
%                              <repoRoot>/toolbox/doc/html.
%     roots   string  [1 x r]  Source folders. Optional; default "toolbox".
%
%   OUTPUTS
%     pages   string  [p x 1]  Absolute paths of every file written, including
%                              index.html, helptoc.xml and the stylesheet.
%
%   ERRORS
%     gjToolboxBuild:doc:noSource   No .m files were found below ROOTS.
%     gjToolboxBuild:doc:write      A destination file could not be opened.
%
%   ALGORITHM
%     For each source file: parse the help block, strip the comment markers,
%     escape HTML, and wrap it in a PRE element. Section headers recognised by
%     the conformance scanner are promoted to H2 so the page is navigable. The
%     index and helptoc.xml are generated from the same file list.
%
%   EXAMPLE
%     gjToolboxBuild.exportHelpHtml();     % then: doc gjToolbox.Budget
%
%   See also GJTOOLBOXBUILD.HELPBLOCK, GJTOOLBOXBUILD.SCANHELPCONFORMANCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    outDir (1, 1) string = string(fullfile(gjToolboxBuild.repoRoot(), 'toolbox', ...
                                           'doc', 'html'))
    roots  (1, :) string = "toolbox"
end

root       = gjToolboxBuild.repoRoot();
toolboxDir = string(fullfile(root, 'toolbox'));
files      = gjToolboxBuild.listSourceFiles(roots, root);
files      = files(~contains(files, string(filesep) + "doc" + string(filesep)));

if isempty(files)
    error('gjToolboxBuild:doc:noSource', ...
        'No .m files found below: %s', strjoin(roots, ', '));
end

if ~isfolder(outDir)
    mkdir(outDir);
end

banner  = gjToolbox.versionInfo("string");
names   = strings(numel(files), 1);
h1s     = strings(numel(files), 1);
written = strings(numel(files) + 3, 1);

for i = 1:numel(files)
    [~, h1, block] = gjToolboxBuild.helpBlock(files(i));
    q        = gjToolboxBuild.qualifiedName(files(i), toolboxDir);
    names(i) = q;
    h1s(i)   = iH1Text(h1);

    pageFile = fullfile(outDir, q + ".html");
    iWrite(pageFile, iPage(q, h1s(i), iBody(block), banner));
    written(i) = pageFile;
end

[names, ord] = sort(names);
h1s = h1s(ord);

idxFile = fullfile(outDir, "index.html");
iWrite(idxFile, iIndexPage(names, h1s, banner));
written(numel(files) + 1) = idxFile;

tocFile = fullfile(outDir, "helptoc.xml");
iWrite(tocFile, iHelptoc(names, h1s));
written(numel(files) + 2) = tocFile;

cssFile = fullfile(outDir, "gjToolbox.css");
iWrite(cssFile, iCss());
written(numel(files) + 3) = cssFile;

pages = written;
end

% -------------------------------------------------------------------------
function t = iH1Text(h1)
%IH1TEXT Strip the leading per cent sign and NAME from an H1 line.
t = strtrim(regexprep(h1, '^\s*%\s*\S+\s*', ''));
end

% -------------------------------------------------------------------------
function body = iBody(block)
%IBODY Turn a raw help block into escaped HTML with promoted section headers.
if isempty(block)
    body = "<p><em>No help text.</em></p>";
    return
end

txt    = regexprep(block, '^\s*%\s?', '');      % drop the comment marker
txt    = iEscape(txt);
isHead = ~cellfun(@isempty, regexp(cellstr(strtrim(txt)), ...
    '^[A-Z][A-Z ]+$', 'once'));

parts = cell(numel(txt) + 1, 1);
buf   = strings(0, 1);
n     = 0;
for k = 1:numel(txt)
    if isHead(k)
        n = n + 1;
        parts{n} = [iFlush(buf); "<h2>" + strtrim(txt(k)) + "</h2>"];
        buf = strings(0, 1);
    else
        buf(end+1, 1) = txt(k);                                 %#ok<AGROW>
    end
end
n = n + 1;
parts{n} = iFlush(buf);

body = strjoin(vertcat(parts{1:n}), newline);
end

% -------------------------------------------------------------------------
function s = iFlush(buf)
%IFLUSH Wrap accumulated lines in a PRE element, or nothing when empty.
if isempty(buf) || all(strtrim(buf) == "")
    s = strings(0, 1);
else
    s = "<pre>" + strjoin(buf, newline) + "</pre>";
end
end

% -------------------------------------------------------------------------
function s = iEscape(s)
%IESCAPE Escape the three characters that matter in HTML text nodes.
s = replace(s, "&", "&amp;");
s = replace(s, "<", "&lt;");
s = replace(s, ">", "&gt;");
end

% -------------------------------------------------------------------------
function html = iPage(name, h1, body, banner)
%IPAGE Assemble one reference page.
html = strjoin([ ...
    "<!DOCTYPE html>"
    "<html lang=""en"">"
    "<head>"
    "<meta charset=""utf-8""/>"
    "<title>" + name + "</title>"
    "<link rel=""stylesheet"" type=""text/css"" href=""gjToolbox.css""/>"
    "</head>"
    "<body>"
    "<div class=""content"">"
    "<p class=""crumb""><a href=""index.html"">Gauss-Jackson Toolbox</a></p>"
    "<h1>" + name + "</h1>"
    "<p class=""lead"">" + h1 + "</p>"
    body
    "<p class=""footer"">" + banner + "</p>"
    "</div>"
    "</body>"
    "</html>"], newline);
end

% -------------------------------------------------------------------------
function html = iIndexPage(names, h1s, banner)
%IINDEXPAGE Assemble the contents page.
rows = "<tr><td><a href=""" + names + ".html"">" + names + ...
    "</a></td><td>" + h1s + "</td></tr>";
lead = "Precise orbit propagation by the doubly summed Gauss-Jackson " + ...
    "method. Reference pages are generated from the in-code help, so they " + ...
    "cannot drift.";
html = strjoin([ ...
    "<!DOCTYPE html>"
    "<html lang=""en"">"
    "<head>"
    "<meta charset=""utf-8""/>"
    "<title>Gauss-Jackson Toolbox</title>"
    "<link rel=""stylesheet"" type=""text/css"" href=""gjToolbox.css""/>"
    "</head>"
    "<body>"
    "<div class=""content"">"
    "<h1>Gauss-Jackson Toolbox</h1>"
    "<p class=""lead"">" + lead + "</p>"
    "<h2>Functions and classes</h2>"
    "<table class=""api"">"
    rows
    "</table>"
    "<p class=""footer"">" + banner + "</p>"
    "</div>"
    "</body>"
    "</html>"], newline);
end

% -------------------------------------------------------------------------
function xml = iHelptoc(names, h1s)
%IHELPTOC Assemble helptoc.xml for the MATLAB documentation browser.
items = "        <tocitem target=""" + names + ".html"">" + names + ...
    " - " + h1s + "</tocitem>";
xml = strjoin([ ...
    "<?xml version=""1.0"" encoding=""utf-8""?>"
    "<toc version=""2.0"">"
    "    <tocitem target=""index.html"">Gauss-Jackson Toolbox"
    "        <tocitem target=""index.html"">Reference</tocitem>"
    items
    "    </tocitem>"
    "</toc>"], newline);
end

% -------------------------------------------------------------------------
function css = iCss()
%ICSS The stylesheet, deliberately small and dependency-free.
css = strjoin([ ...
    "body { font-family: Helvetica, Arial, sans-serif; margin: 0;"
    "       color: #1a1a1a; }"
    ".content { max-width: 52rem; margin: 0 auto; padding: 2rem 1.5rem 4rem; }"
    "h1 { font-size: 1.7rem; border-bottom: 2px solid #cfd8dc;"
    "     padding-bottom: .3rem; }"
    "h2 { font-size: 1.05rem; letter-spacing: .06em; color: #37474f;"
    "     margin-top: 1.8rem; }"
    ".lead { font-size: 1.05rem; color: #37474f; }"
    ".crumb a { color: #00695c; text-decoration: none; font-size: .85rem; }"
    "pre { background: #f5f7f8; border-left: 3px solid #b0bec5;"
    "      padding: .7rem 1rem; overflow-x: auto; font-size: .87rem;"
    "      line-height: 1.45; }"
    "table.api { border-collapse: collapse; width: 100%; font-size: .92rem; }"
    "table.api td { border-bottom: 1px solid #e0e0e0; padding: .35rem .5rem;"
    "               vertical-align: top; }"
    "table.api td:first-child { white-space: nowrap;"
    "                           font-family: Consolas, monospace; }"
    ".footer { margin-top: 2.5rem; color: #78909c; font-size: .8rem; }"], ...
    newline);
end

% -------------------------------------------------------------------------
function iWrite(file, text)
%IWRITE Write UTF-8 text, creating nothing and overwriting silently.
fid = fopen(file, 'w', 'n', 'UTF-8');
if fid < 0
    error('gjToolboxBuild:doc:write', 'Cannot open for writing: %s', file);
end
closer = onCleanup(@() fclose(fid));                            %#ok<NASGU>
fprintf(fid, '%s\n', text);
end
