function out = versionInfo(mode)
%VERSIONINFO Return version and provenance metadata for this toolbox.
%   GJTOOLBOX.VERSIONINFO is the SOLE source of version information in this
%   repository. Nothing else - no help text, no buildfile task, no test - may
%   hard-code a version string; the build task "check" greps the tree for
%   semantic-version literals and fails if it finds one outside this file
%   (design decision D-10). The returned struct is cached in a
%   persistent variable because the licence and product queries behind the
%   .Dependencies field are slow (order 10 ms) relative to everything else in
%   the toolbox. Call CLEAR GJTOOLBOX.VERSIONINFO to force a re-query.
%
%   SYNTAX
%     v  = gjToolbox.versionInfo()
%     v  = gjToolbox.versionInfo("struct")
%     s  = gjToolbox.versionInfo("string")
%     ok = gjToolbox.versionInfo("check")
%
%   INPUTS
%     mode  string  [1 x 1]  What to return. One of:
%                              "struct" - the metadata struct (default)
%                              "string" - a one-line human-readable banner
%                              "check"  - validate the running MATLAB release
%
%   OUTPUTS
%     out   struct  [1 x 1]  For mode "struct". Fields:
%                              .Name          string   [1x1] toolbox name
%                              .Version       string   [1x1] semantic version
%                              .ReleaseDate   datetime [1x1] release day, TZ UTC
%                              .BuildDate     datetime [1x1] the instant in
%                                                    buildstamp.txt, TZ UTC;
%                                                    NaT when there is none,
%                                                    which is every clone
%                              .GeneratedBy   string   [1x1] provenance line
%                              .MatlabMin     string   [1x1] minimum release,
%                                                    e.g. "R2024b"
%                              .Uuid          string   [1x1] stable toolbox
%                                                    identifier, a UUID
%                              .Dependencies  struct   [1x1] optional products:
%                                .ParallelToolbox logical [1x1] installed and
%                                                    licensed (the ONLY
%                                                    optional dependency)
%           string  [1 x 1]  For mode "string", of the form
%                            "Gauss-Jackson Toolbox <Version> (<ReleaseDate>)",
%                            the date as yyyy-MM-dd.
%           logical [1 x 1]  For mode "check", always true; the failure mode
%                            is an error, not a false return.
%
%   ERRORS
%     gjToolbox:version:matlabTooOld   The running MATLAB release is older than
%                              .MatlabMin (mode "check" only).
%
%   ALGORITHM
%     Metadata is a literal table built once and cached. .BuildDate is read
%     from toolbox/+gjToolbox/buildstamp.txt ("uuuu-MM-dd HH:mm:ss", UTC) if
%     that file exists. The file is git-ignored and no build task writes it
%     (distribution is the GitHub repository only, decision D-323), so in a
%     clone .BuildDate is NaT; a corrupt stamp also yields NaT.
%     Release comparison maps "R2024b" to a sortable integer key, so "a" and
%     "b" releases order correctly without string comparison.
%
%   EXAMPLE
%     v = gjToolbox.versionInfo();
%     fprintf("%s, Parallel Computing Toolbox: %d\n", ...
%             gjToolbox.versionInfo("string"), v.Dependencies.ParallelToolbox);
%     gjToolbox.versionInfo("check");   % errors on an unsupported MATLAB release
%
%   NOTE ON TIME
%     .ReleaseDate and .BuildDate are UTC, not TAI. They are provenance
%     metadata only. Every time quantity that enters the INTEGRATOR is TAI
%     (project decision Q5); no conversion happens here or anywhere else in
%     this toolbox.
%
%   REFERENCES
%     (none)
%
%   See also VER, LICENSE, VERSION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

arguments
    mode (1, 1) string {mustBeMember(mode, ["struct", "string", "check"])} = "struct"
end

persistent cached
if isempty(cached)
    cached = iBuildMetadata();
end

switch mode
    case "struct"
        out = cached;

    case "string"
        % STRING() is explicit: the help promises a string scalar, and
        % SPRINTF's return class should not decide the contract.
        out = string(sprintf("%s %s (%s)", cached.Name, cached.Version, ...
            string(cached.ReleaseDate, "uuuu-MM-dd")));

    case "check"
        running = string(version('-release'));            % e.g. "2026a"
        % CHAR literals for the built-ins on purpose: VERSION, VER,
        % LICENSE and MFILENAME are old built-ins whose string-argument
        % support is not worth relying on, and a char literal costs
        % nothing. The surrounding code stays string-typed.
        if iReleaseKey(running) < iReleaseKey(cached.MatlabMin)
            error("gjToolbox:version:matlabTooOld", ...
                "%s requires MATLAB %s or newer; this is R%s. %s", ...
                cached.Name, cached.MatlabMin, running, ...
                "Upgrade MATLAB, or use an earlier toolbox release.");
        end
        out = true;
end
end

% -------------------------------------------------------------------------
function v = iBuildMetadata()
%IBUILDMETADATA Assemble the metadata struct. Called once per session.

v = struct();
v.Name        = "Gauss-Jackson Toolbox";
v.Version     = "0.14.0";              % THE version literal. Nowhere else.
v.ReleaseDate = datetime(2026, 12, 11, "TimeZone", "UTC");
v.BuildDate   = iReadBuildStamp();
v.GeneratedBy = "Claude Opus 5 (Anthropic), 2026-07-31";
v.MatlabMin   = "R2024b";             % arguments blocks, string, allfinite
v.Uuid        = "a851ec74-4ed0-4ea6-bd88-300465f60d2d";
v.Dependencies = struct("ParallelToolbox", iHasParallel());
end

% -------------------------------------------------------------------------
function d = iReadBuildStamp()
%IREADBUILDSTAMP Read the packaging timestamp, or return NaT in a dev tree.

d = NaT("TimeZone", "UTC");
% THIS FILE NOW LIVES INSIDE THE PACKAGE, so the stamp sits beside it:
% FILEPARTS of the full path is already .../toolbox/+gjToolbox. Before the
% namespace was flattened this function reached DOWN into the package from
% toolbox/, and the migration would have left it reaching into a folder that
% does not exist.
stampFile = fullfile(fileparts(mfilename('fullpath')), "buildstamp.txt");
if ~isfile(stampFile)
    return
end
try
    txt = strtrim(string(fileread(stampFile)));
    d = datetime(txt, "InputFormat", "uuuu-MM-dd HH:mm:ss", "TimeZone", "UTC");
catch
    % A corrupt stamp is a build-artefact problem, not a user problem: report
    % an unknown build date rather than failing every call into the toolbox.
    d = NaT("TimeZone", "UTC");
end
end

% -------------------------------------------------------------------------
function tf = iHasParallel()
%IHASPARALLEL True if the Parallel Computing Toolbox is installed AND licensed.

try
    tf = ~isempty(ver('parallel')) && ...
        license('test', 'Distrib_Computing_Toolbox') == 1;
catch
    tf = false;    % no licence manager reachable: treat as unavailable
end
end

% -------------------------------------------------------------------------
function k = iReleaseKey(rel)
%IRELEASEKEY Map a MATLAB release name to a sortable integer key.
%   "R2024b" -> 2*2024 + 2. Accepts the leading "R" or not; an unparseable
%   release yields -Inf so that a strange version() string never blocks a user.

s = upper(strtrim(string(rel)));
tok = regexp(s, "^R?(\d{4})([AB])$", "tokens", "once");
if isempty(tok)
    k = -Inf;
    return
end
k = 2 * str2double(tok(1)) + double(tok(2) == "B") + 1;
end
