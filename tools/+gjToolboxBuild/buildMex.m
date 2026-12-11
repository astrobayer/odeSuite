function mexFile = buildMex()
%BUILDMEX Build the native stepping kernel and prove it loads and evaluates.
%   Compiles csrc/ into toolbox/+gjToolbox/private/gj_stepper.<mexext>, then
%   asks the built gateway for its test model, checks the entry with the rule
%   a force model is held to, and evaluates it once. This is the ONE
%   definition of the native build: "buildtool mex" calls it, and so does
%   setup_odeSuite when the kernel is missing or stale (Build = "auto",
%   decision D-241), because a git pull brings the C sources but not the
%   binary, and the native binding then refuses with gjToolbox:native:notBuilt
%   (decision D-236).
%
%   THE OUTPUT IS PRIVATE, so only the gjToolbox namespace can reach it and
%   gjToolbox.nativeStepper is the reachable name. A MEX on the bare path
%   would be a global symbol called gj_stepper, which is the one thing a
%   namespaced toolbox exists to avoid.
%
%   The toolbox/ folder must be on the path (setup_odeSuite puts it there);
%   this function does not set the path for the toolbox it builds.
%
%   SYNTAX
%     gjToolboxBuild.buildMex()
%     mexFile = gjToolboxBuild.buildMex()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     mexFile  string  [1 x 1]  Absolute path of the built gateway.
%
%   ERRORS
%     gjToolboxBuild:mex:smoke   The gateway built and loaded, but its own
%                                test model did not return a finite non-zero
%                                3-by-1 acceleration.
%     (from MEX)                 No supported C compiler, or a compile or link
%                                error; MEX raises its own identifier.
%     (from gjToolbox)           The built entry fails
%                                gjToolbox.DynamicsSource.checkNativeEntry.
%
%   ALGORITHM
%     The numerical translation units csrc/gj_step.c and csrc/gj_arc.c are
%     compiled in with the gateway csrc/gj_stepper_mex.c, not linked from a
%     library: there is no build system here to keep a library in step, and
%     a stale object file that still links is the failure this avoids.
%     "clear gj_stepper" runs BEFORE the compile, because a loaded MEX is
%     locked on Windows and the compiler's failure to overwrite it reads as a
%     linker error about a file permission. A compile is not a load and a
%     load is not a call, so the result is loaded, checked and evaluated.
%
%   EXAMPLE
%     setup_odeSuite(RegisterDocs = false, Save = false);
%     gjToolboxBuild.buildMex();
%     entry = gjToolbox.nativeStepper("model");
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.DYNAMICSSOURCE,
%   GJTOOLBOXBUILD.MEXSTATE, SETUP_ODESUITE, MEX, BUILDTOOL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-11-08 11:30 UTC by Claude Opus 5.5 (Anthropic).

root = gjToolboxBuild.repoRoot();
src = fullfile(root, 'csrc');
outDir = fullfile(root, 'toolbox', '+gjToolbox', 'private');
if ~isfolder(outDir)
    mkdir(outDir);
end

sources = {fullfile(src, 'gj_stepper_mex.c'), ...
    fullfile(src, 'gj_step.c'), fullfile(src, 'gj_arc.c'), ...
    fullfile(src, 'gj_variational.c')};

clear gj_stepper

mex(sources{:}, ['-I' src], '-outdir', outDir, '-output', 'gj_stepper');
mexFile = string(fullfile(outDir, ['gj_stepper.' mexext]));
fprintf('  ok    built %s\n', mexFile);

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
if nargout == 0
    clear mexFile
end
end
