function varargout = nativeStepper(command, varargin)
%NATIVESTEPPER Call the native stepping kernel, or say why it is not there.
%   A THIN PASS-THROUGH AND NOTHING ELSE. The MEX gateway lives in
%   toolbox/+gjToolbox/private, where only this namespace can reach it, and
%   this is the reachable name. Putting logic here would put a third
%   implementation of the stepping loop in the repository: the MATLAB one in
%   gjToolbox.internal.coreStep, the C one in csrc/gj_arc.c, and a MATLAB shim that
%   "just" reshaped something on the way past.
%
%   gjToolbox.propagate REACHES IT THROUGH gjToolbox.internal.coreStepNative, and only
%   for a dynamics built with Binding = "native" (decision D-134). Every
%   evaluation the MATLAB side of such a run makes - the startup, a reseed, a
%   gradient probe - comes through "accel" on the same entry, so the run
%   evaluates one model and not two.
%
%   SYNTAX
%     tf    = gjToolbox.nativeStepper("available")
%     gjToolbox.nativeStepper("require")
%     entry = gjToolbox.nativeStepper("model")
%     entry = gjToolbox.nativeStepper("model", tEnd)
%     entry = gjToolbox.nativeStepper("modelStep", w2, F, tStep)
%     g     = gjToolbox.nativeStepper("modelGradient")
%     A     = gjToolbox.nativeStepper("accel", entry, t, R, V)
%     [Gr, Gv, Gp] = gjToolbox.nativeStepper("gradient", g, t, r, v)
%     out   = gjToolbox.nativeStepper("run", state, coeff, entry, ...
%                 iters, steps)
%     out   = gjToolbox.nativeStepper("run", state, coeff, entry, ...
%                 iters, steps, sides)
%     ad    = gjToolbox.nativeStepper("varCreate", entry, g, columns, ...
%                 phiR, phiV, parameter, parameterId, windows)
%     gjToolbox.nativeStepper("varActive", handle, active)
%     gjToolbox.nativeStepper("varFree", handle)
%     k     = gjToolbox.nativeStepper("varCount")
%
%   INPUTS
%     command  string [1 x 1]  One of the twelve commands above.
%     varargin                 The remaining arguments, by command:
%       "model"       tEnd double [1x1], s, optional - the model is then
%                     SERVED ONLY UP TO t = tEnd and refuses every later
%                     evaluation with the "domain" status, the way a real
%                     model refuses past the end of its data.
%       "modelStep"   w2, F, tStep double [1x1]: the step fixture
%                     x'' = -w2 x + F H(t - tStep), y'' = -w2 y,
%                     z'' = -w2 z with H(0) = 1, ONE object like the
%                     served window, for tNative.
%       "accel"       entry struct [1x1]; t double [1x1], s; R, V double
%                     [n x m], m and m/s.
%       "gradient"    g struct [1x1], a NativeGradient; t double [1x1], s;
%                     r, v double [n x 1], m and m/s.
%       "run"         state struct [1x1] with fields n, m, M, h, t0, node,
%                     slot, R, V, sHalf, sHalfComp, S, SComp, Aw - what
%                     gjToolbox.nativeState("pack", ...) produces; coeff
%                     struct [1x1] carrying aPredict, bPredictStep,
%                     aCorrect, bCorrect, which gjToolbox.coeffTables
%                     returns among its other rows; entry struct [1x1];
%                     iters double [1x1]; steps double [1x1]; sides double
%                     [1x3], optional, [tOpen tClose sign] as
%                     gjToolbox.Dynamics.breakpointSides returns them: a
%                     sample at tClose is asked at tClose - sign*4 ulp and
%                     one at tOpen at tOpen + sign*4 ulp, as accel() asks
%                     (decision D-302).
%       "varCreate"   entry struct [1x1], the inner model's NativeEntry;
%                     g struct [1x1], its NativeGradient; columns double
%                     [1x1], m; phiR, phiV, parameter, parameterId double
%                     row vectors, the ColumnMap of
%                     gjToolbox.VariationalSource; windows double [q x 2],
%                     s. Builds the variational adapter of
%                     csrc/gj_variational.h (D-238).
%       "varActive"   handle uint64 [1x1], from "varCreate"; active double
%                     [1 x q], the parameter each carried column serves
%                     in the next segment, 0 for none (D-187).
%       "varFree"     handle uint64 [1x1]. Frees that adapter.
%
%   OUTPUTS
%     varargout  cell [1 x nargout]  The outputs, by command:
%       "available"   tf logical [1x1].
%       "require"     nothing: it returns when the kernel is built and
%                     raises when it is not.
%       "model"       entry struct [1x1] with exactly the fields
%                     gjToolbox.DynamicsSource.checkNativeEntry demands,
%                     naming a built-in J2 test model published through
%                     csrc/gj_native.h - a fixture and a worked example,
%                     never a force model a run should use. The
%                     served-until variant is ONE object: asking for it
%                     again moves the end of the window for every holder,
%                     which a fixture may do and a real model must not.
%       "modelStep"   entry struct [1x1], the same four fields.
%       "modelGradient"  g struct [1x1], the J2 fixture's NativeGradient,
%                     with the four fields checkNativeGradient demands.
%       "accel"       A double [n x m], m/s^2.
%       "gradient"    Gr, Gv double [n x n]; Gp double [n x p].
%       "run"         out struct [1x1] with fields R, V, A (each double
%                     [n*m x steps]); Gap double [1 x steps], m, the
%                     largest |r_corr - r_pred| each committed step
%                     measured, which gjToolbox.internal.coreLte turns into
%                     the local error; State struct [1x1]; and Report
%                     struct [1x1] with fields StepsDone, Evals, Status
%                     (char: "ok" or the refusal's name), FailNode,
%                     FailTime and Theta, the worst corrector contraction
%                     factor over the committed steps under decision
%                     D-58's rule, 0 when none was sampled, which under
%                     PECE is always.
%       "varCreate"   ad struct [1x1] with fields Handle uint64 [1x1] and
%                     Entry, a NativeEntry for the EXTENDED system.
%       "varActive", "varFree"  nothing.
%       "varCount"    k double [1x1], the adapters currently alive; a
%                     test reads it to prove release() freed them.
%
%   ERRORS
%     gjToolbox:native:notBuilt  The MEX gateway has not been built. Run
%                                buildtool mex. The message says so rather
%                                than letting MATLAB report an undefined
%                                function, which sends the reader looking for
%                                a spelling mistake. "require" raises nothing
%                                else, which is what makes it the one sentence
%                                every caller that needs the kernel repeats.
%     gjToolbox:native:usage     The command is unknown, a command was given
%                                the wrong number of arguments, or "model"
%                                was given a tEnd that is not a real double
%                                scalar or is NaN. Raised by the gateway.
%     gjToolbox:native:accel     The model refused the evaluation, or wrote a
%                                non-finite acceleration; or a native
%                                gradient refused. The message names the
%                                time and the reason, because a NaN caught
%                                at the source names the model and a NaN
%                                caught at the end of an arc names nothing.
%                                Raised by the gateway.
%     gjToolbox:native:entry     The native entry is unusable: a version skew,
%                                a null pointer, or a shape the model does not
%                                serve. Raised by the gateway, applying the
%                                same rule as
%                                gjToolbox.DynamicsSource.checkNativeEntry.
%     gjToolbox:native:gradient  The NativeGradient handed to "gradient" or
%                                "varCreate" is unusable. Raised by the
%                                gateway.
%     gjToolbox:native:adapter   "varCreate" was given a column layout the
%                                adapter cannot serve, or "varActive" or
%                                "varFree" a freed or foreign handle.
%                                Raised by the gateway.
%     gjToolbox:native:field     A state or coefficient field is missing or
%                                the wrong length. Raised by the gateway.
%     gjToolbox:native:shape     n, m, M or slot is outside what the kernel
%                                holds, or "accel" was given an R and a V
%                                that do not describe the same block. Raised
%                                by the gateway.
%
%   ALGORITHM
%     The kernel is csrc/gj_arc.c around csrc/gj_step.c, both plain C99 with
%     no MATLAB dependency, both checked against the Python mirror on every
%     push. The gateway marshals and nothing else. What it promises is in the
%     "what a native stepper promises a native model" section of
%     gjToolbox.DynamicsSource: the same evaluation count, returned so the
%     caller can check it; a refusal or a non-finite acceleration abandoning
%     the step at the evaluation that produced it; the startup staying in
%     MATLAB; and agreement with the MATLAB kernel to a stated number of ulps
%     rather than bitwise, because a matrix product and a
%     Neumaier-compensated loop are two summation orders - measured at 1.00
%     over 200 steps on two machines and five deliberate associations
%     (decisions D-130, D-141).
%
%   LIMITATIONS
%     The entry "model" returns is a fixture: a real force model is compiled
%     by its own toolbox and hands its entry across through
%     gjToolbox.DynamicsSource.NativeEntry. A run never needs to call this
%     function itself: gjToolbox.Dynamics calls "accel" and
%     gjToolbox.internal.coreStepNative calls "run".
%
%   EXAMPLE
%     % Runs its body only where the native kernel is built.
%     if gjToolbox.nativeStepper("available")
%         entry = gjToolbox.nativeStepper("model");
%         gjToolbox.DynamicsSource.checkNativeEntry(entry, 3);
%         A = gjToolbox.nativeStepper("accel", entry, 0, ...
%             [6878e3; 0; 100e3], [0; 7.613e3; 0]);
%         fprintf('radial acceleration %.6f m/s^2\n', norm(A));
%     end
%
%   REFERENCES
%     (none) The contract it serves is csrc/gj_native.h.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEPNATIVE, GJTOOLBOX.NATIVESTATE,
%   GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 22:40 UTC by Claude (Anthropic).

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
if command == "require" && built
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
