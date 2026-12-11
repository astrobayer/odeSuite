function name = compilerName()
%COMPILERNAME Name the C compiler MEX would use, or "" when there is none.
%   setup_odeSuite asks this before it builds the native kernel, so that a
%   machine without a C compiler gets a warning with an identifier instead of
%   a compiler error from deep inside MEX (decision D-241).
%
%   SYNTAX
%     name = gjToolboxBuild.compilerName()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     name  string  [1 x 1]  The selected C compiler's name, for example
%                            "MinGW64 Compiler (C)"; "" when MEX has none
%                            selected or the query itself fails.
%
%   ERRORS
%     (none) A failed query reads as "no compiler", because what the caller
%     decides from it - whether to attempt a build - is the same.
%
%   ALGORITHM
%     MEX.GETCOMPILERCONFIGURATIONS('C', 'Selected'). It reports a compiler
%     MEX has been set up to use; a compiler that is installed but not
%     selected reads as none, and MEX -SETUP C selects one.
%
%   EXAMPLE
%     if gjToolboxBuild.compilerName() == "", disp('no C compiler'); end
%
%   See also GJTOOLBOXBUILD.BUILDMEX, GJTOOLBOXBUILD.MEXSTATE, MEX.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-11-28 22:30 UTC by Claude Opus 5.5 (Anthropic).

name = "";
try
    cc = mex.getCompilerConfigurations('C', 'Selected');
    if ~isempty(cc)
        name = string(cc(1).Name);
    end
catch
    name = "";
end
end
