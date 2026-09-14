function varargout = nativeStepper(command, varargin)
%NATIVESTEPPER Call the native stepping kernel, or say why it is not there.
%   A THIN PASS-THROUGH AND NOTHING ELSE. The MEX gateway lives in
%   toolbox/+gjToolbox/private, where only this namespace can reach it, and
%   this is the reachable name. Putting logic here would put a third
%   implementation of the stepping loop in the repository: the MATLAB one in
%   gjToolbox.coreStep, the C one in csrc/gj_arc.c, and a MATLAB shim that
%   "just" reshaped something on the way past.
%
%   IT IS NOT WIRED INTO gjToolbox.propagate YET. Issue #31 round 2 builds the
%   kernel and proves it compiles and loads; the comparison against
%   gjToolbox.coreStep and the Binding = "native" path are round 3. Until then
%   this is how the kernel is reached, and gjToolbox.Dynamics still refuses
%   Binding = "native" by name.
%
%   SYNTAX
%     tf  = gjToolbox.nativeStepper("available")
%     ptr = gjToolbox.nativeStepper("model")
%     out = gjToolbox.nativeStepper("run", state, coeff, entry, iters, steps)
%
%   INPUTS
%     command  string [1 x 1]  "available", "model" or "run".
%     varargin                 The remaining arguments of "run":
%                              state struct [1x1] with fields n, m, M, h, t0,
%                              node, slot, R, V, sHalf, sHalfComp, S, SComp,
%                              Aw; coeff struct [1x1] with aPredict,
%                              bPredictStep, aCorrect, bCorrect; entry struct
%                              [1x1] as gjToolbox.DynamicsSource.NativeEntry
%                              describes; iters double [1x1]; steps double
%                              [1x1].
%
%   OUTPUTS
%     varargout  For "available", tf logical [1x1]. For "model", ptr uint64
%                [1x1], the address of a built-in J2 test model published
%                through csrc/gj_native.h - a fixture and a worked example,
%                never a force model a run should use. For "run", out struct
%                [1x1] with fields R, V, A (each [n*m x steps]), State and
%                Report.
%
%   ERRORS
%     gjToolbox:native:notBuilt  The MEX gateway has not been built. Run
%                                buildtool mex. The message says so rather
%                                than letting MATLAB report an undefined
%                                function, which sends the reader looking for
%                                a spelling mistake.
%     gjToolbox:native:usage     The command is unknown, or "run" was given
%                                the wrong number of arguments. Raised by the
%                                gateway.
%     gjToolbox:native:entry     The native entry is unusable: a version skew,
%                                a null pointer, or a shape the model does not
%                                serve. Raised by the gateway, applying the
%                                same rule as
%                                gjToolbox.DynamicsSource.checkNativeEntry.
%     gjToolbox:native:field     A state or coefficient field is missing or
%                                the wrong length. Raised by the gateway.
%     gjToolbox:native:shape     n, m, M or slot is outside what the kernel
%                                holds. Raised by the gateway.
%
%   ALGORITHM
%     The kernel is csrc/gj_arc.c around csrc/gj_step.c, both plain C99 with
%     no MATLAB dependency, both checked against the Python mirror on every
%     push. The gateway marshals and nothing else. What it promises is in the
%     "what a native stepper promises a native model" section of
%     gjToolbox.DynamicsSource: the same evaluation count, returned so the
%     caller can check it; a refusal or a non-finite acceleration abandoning
%     the step at the evaluation that produced it; the startup staying in
%     MATLAB; and agreement with the MATLAB kernel at D-73's measured 10.2
%     ulp over 200 steps rather than bitwise, because a matrix product and a
%     Neumaier-compensated loop are two summation orders.
%
%   EXAMPLE
%     if gjToolbox.nativeStepper("available")
%         ptr = gjToolbox.nativeStepper("model");
%         fprintf('the test model lives at %s\n', num2str(ptr));
%     end
%
%   LIMITATIONS
%     Not wired into gjToolbox.propagate. The pointer "model" returns is a
%     fixture: a real force model is compiled by its own toolbox and hands
%     its entry across through gjToolbox.DynamicsSource.NativeEntry.
%
%   REFERENCES
%     (none) The contract it serves is csrc/gj_native.h.
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.CORESTEP, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 18:30 UTC by Claude (Anthropic).

arguments
    command (1, 1) string
end
arguments (Repeating)
    varargin
end

built = exist('gj_stepper', 'file') == 3;
if command == "available"
    varargout{1} = built;
    return
end
if ~built
    error('gjToolbox:native:notBuilt', ...
        ['The native stepping kernel has not been built. Run ' ...
         '"buildtool mex" to compile csrc/gj_stepper_mex.c into ' ...
         'toolbox/+gjToolbox/private. This is said plainly because the ' ...
         'alternative - an undefined-function error naming gj_stepper - ' ...
         'sends the reader looking for a spelling mistake in a file they ' ...
         'have never seen.']);
end
[varargout{1:max(nargout, 1)}] = gj_stepper(char(command), varargin{:});
end
