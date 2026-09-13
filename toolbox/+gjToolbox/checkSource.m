function [ok, report] = checkSource(source, context)
%CHECKSOURCE Conformance harness for a gjToolbox.DynamicsSource subclass.
%   Runs the checks the frozen interface promises (handover L3.1, D-37,
%   D-39) against ONE source object and ONE context, and reports them as a
%   table rather than throwing, so a force-model author sees every finding
%   at once. This is the harness the force-model toolbox runs on its own
%   Source class; tGjDynamics proves that each check fires on a planted
%   defect and stays silent on a conforming source.
%
%   SYNTAX
%     ok = gjToolbox.checkSource(source, context)
%     [ok, report] = gjToolbox.checkSource(source, context)
%
%   INPUTS
%     source   gjToolbox.DynamicsSource [1 x 1]  Constructed, NOT prepared.
%     context  struct  [1 x 1]  From gjToolbox.DynamicsSource.context, with
%                               a ProbeState (.t .r .v) - the checks
%                               evaluate there.
%
%   OUTPUTS
%     ok       logical [1 x 1]  Every check passed.
%     report   table   [c x 3]  Variables Check (string), Passed (logical),
%                               Detail (string): one row per check, in the
%                               order below.
%
%   CHECKS (the Check column)
%     "value class"        not a handle class (Rule 5).
%     "no handle state"    no public property holds a handle object.
%     "unprepared"         IsPrepared is false on the constructed object.
%     "prepare copy"       prepare returns a prepared copy and leaves the
%                          original unprepared (value semantics).
%     "parameter spec"     the five fields, consistent sizes, windows.
%     "breakpoints"        node-aligned, inside the span, kinds valid.
%     "accel shape"        n-by-1 and n-by-3 finite, with the three equal
%                          columns of a repeated state agreeing bitwise
%                          when isVectorized is true.
%     "repeatable"         accel at t, then at an earlier t, then at t
%                          again returns the first value bitwise (no
%                          cursor, no cache assuming forward time).
%     "gradient honesty"   hasGradient true: gradient shapes and agreement
%                          with central differences to 1e-6 relative (the
%                          gjToolbox.Dynamics limit); false: gradient()
%                          errors rather than returning zeros.
%     "param columns"      Gp has one column per parameter active at t.
%     "needsRestart"       returns a logical scalar.
%     "release"            returns an object of the same class.
%
%   ERRORS
%     gjToolbox:checkSource:notASource   source is not a
%                                        gjToolbox.DynamicsSource.
%     gjToolbox:checkSource:noProbe      context has no ProbeState.
%
%   ALGORITHM
%     Each check runs in a try/catch and records the error message as its
%     Detail, so one failing check never hides the next. The gradient
%     comparison uses the same central-difference rule as
%     gjToolbox.Dynamics (cbrt(eps) steps).
%
%   EXAMPLE
%     g   = gjToolbox.Grid(0, 60, 100);
%     ctx = gjToolbox.DynamicsSource.context(g, StateSize = 3, ...
%         ProbeState = struct('t', 0, 'r', [7e6; 0; 0], 'v', [0; 7.5e3; 0]));
%     [ok, rep] = gjToolbox.checkSource(mySource, ctx);
%     disp(rep(~rep.Passed, :))
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    source
    context (1, 1) struct
end

if ~isa(source, 'gjToolbox.DynamicsSource')
    error('gjToolbox:checkSource:notASource', ...
        'checkSource takes a gjToolbox.DynamicsSource; got %s.', ...
        gjToolbox.valueSummary(source));
end
if ~isfield(context, 'ProbeState') || isempty(context.ProbeState)
    error('gjToolbox:checkSource:noProbe', ...
        'The context needs a ProbeState (.t .r .v) to evaluate the source at.');
end
ps = context.ProbeState;
n = numel(ps.r);

names = strings(0, 1); passed = false(0, 1); detail = strings(0, 1);
    function record(name, tf, msg)
        names(end + 1, 1) = name;
        passed(end + 1, 1) = tf;
        detail(end + 1, 1) = msg;
    end
    function run(name, fcn)
        try
            [tf, msg] = fcn();
        catch e
            tf = false; msg = string(e.message);
        end
        record(name, tf, msg);
    end

% ---- construction-time checks ----------------------------------------------
run("value class", @() deal(~isa(source, 'handle'), ...
    iIf(isa(source, 'handle'), "handle class: not parfor-safe (Rule 5)", "ok")));
run("no handle state", @() iNoHandleState(source));
run("unprepared", @() deal(~source.IsPrepared, ...
    iIf(source.IsPrepared, "IsPrepared is true before prepare", "ok")));

% ---- prepare -------------------------------------------------------------------
prepared = [];
run("prepare copy", @() iPrepareCopy());
    function [tf, msg] = iPrepareCopy()
        prepared = source.prepare(context);
        tf = isa(prepared, 'gjToolbox.DynamicsSource') && prepared.IsPrepared ...
            && ~source.IsPrepared;
        msg = iIf(tf, "ok", ...
            "prepare must return a prepared copy and not mutate the original");
    end
if isempty(prepared) || ~isa(prepared, 'gjToolbox.DynamicsSource')
    report = table(names, passed, detail, ...
        'VariableNames', {'Check', 'Passed', 'Detail'});
    ok = false;
    return
end

run("parameter spec", @() iSpec(prepared.ParameterSpec));
run("breakpoints", @() iBreakpoints(prepared, context.Grid));

% ---- evaluation ----------------------------------------------------------------
run("accel shape", @() iAccelShape(prepared, ps, n));
run("repeatable", @() iRepeatable(prepared, ps));
run("gradient honesty", @() iGradient(prepared, ps, n));
run("param columns", @() iParamColumns(prepared, ps, n));
run("needsRestart", @() iNeedsRestart(prepared, ps));
run("release", @() iRelease(prepared));

report = table(names, passed, detail, 'VariableNames', {'Check', 'Passed', 'Detail'});
ok = all(passed);
end

% =========================================================================
function s = iIf(tf, a, b)
%IIF Inline conditional for the detail strings.
if tf
    s = string(a);
else
    s = string(b);
end
end

% -------------------------------------------------------------------------
function [tf, msg] = iNoHandleState(source)
%INOHANDLESTATE No public property may hold a handle object.
mc = metaclass(source);
tf = true; msg = "ok";
for k = 1:numel(mc.PropertyList)
    p = mc.PropertyList(k);
    if ~strcmp(p.GetAccess, 'public') || p.Dependent
        continue
    end
    v = source.(p.Name);
    if isa(v, 'handle') && ~isa(v, 'function_handle')
        tf = false;
        msg = sprintf('property %s holds a %s (handle): shared mutable state', ...
            p.Name, class(v));
        return
    end
end
end

% -------------------------------------------------------------------------
function [tf, msg] = iSpec(spec)
%ISPEC The five fields and consistent windows.
want = {'Count'; 'ActiveFrom'; 'ActiveTo'; 'Id'; 'Meta'};
if ~isstruct(spec) || ~isequal(sort(fieldnames(spec)), sort(want))
    tf = false;
    msg = "ParameterSpec must have exactly Count, ActiveFrom, ActiveTo, Id, Meta";
    return
end
tf = spec.Count == numel(spec.ActiveFrom) && spec.Count == numel(spec.ActiveTo) ...
    && all(spec.ActiveTo >= spec.ActiveFrom) && isstring(spec.Id) && isscalar(spec.Id);
msg = iIf(tf, sprintf("ok (%d parameters, %d global)", spec.Count, ...
    nnz(gjToolbox.DynamicsSource.isGlobal(spec))), "Count, windows or Id inconsistent");
end

% -------------------------------------------------------------------------
function [tf, msg] = iBreakpoints(prepared, grid)
%IBREAKPOINTS Node-aligned, inside the span, kinds valid.
bp = prepared.Breakpoints;
kinds = prepared.BreakpointKinds;
if isempty(bp)
    tf = isempty(kinds); msg = iIf(tf, "ok (none)", "kinds given without breakpoints");
    return
end
k = grid.indexOf(bp);
tf = all(k == round(k)) && all(grid.contains(bp));
msg = iIf(tf, "ok", "a breakpoint is off-node or outside the span");
if tf && ~isempty(kinds)
    tf = numel(kinds) == numel(bp) && all(ismember(kinds, ["discontinuity", "marker"]));
    msg = iIf(tf, "ok", ...
        "BreakpointKinds must match Breakpoints and be discontinuity|marker");
end
end

% -------------------------------------------------------------------------
function [tf, msg] = iAccelShape(prepared, ps, n)
%IACCELSHAPE n-by-1 and n-by-3, finite, columns consistent when vectorized.
a1 = prepared.accel(ps.t, ps.r, ps.v);
tf = isequal(size(a1), [n 1]) && all(isfinite(a1));
if ~tf
    msg = sprintf("accel at the probe returned %s", mat2str(size(a1))); return
end
if prepared.isVectorized()
    A = prepared.accel(ps.t, [ps.r ps.r ps.r], [ps.v ps.v ps.v]);
    tf = isequal(size(A), [n 3]) && isequal(A(:, 1), a1) && isequal(A(:, 2), a1) ...
        && isequal(A(:, 3), a1);
    msg = iIf(tf, "ok (vectorized)", "n-by-3 call disagrees with the n-by-1 call");
else
    msg = "ok (not vectorized: column loop in gjToolbox.Dynamics)";
end
end

% -------------------------------------------------------------------------
function [tf, msg] = iRepeatable(prepared, ps)
%IREPEATABLE Same t, same answer, whatever was asked in between.
a1 = prepared.accel(ps.t, ps.r, ps.v);
prepared.accel(ps.t - 1, ps.r, ps.v);
a2 = prepared.accel(ps.t, ps.r, ps.v);
tf = isequal(a1, a2);
msg = iIf(tf, "ok", ...
    "accel at the same t changed after a call at an earlier t (cursor?)");
end

% -------------------------------------------------------------------------
function [tf, msg] = iGradient(prepared, ps, n)
%IGRADIENT hasGradient must be honest in both directions.
if prepared.hasGradient()
    [Gr, Gv, Gp] = prepared.gradient(ps.t, ps.r, ps.v);
    if ~isequal(size(Gr), [n n]) || ~isequal(size(Gv), [n n]) || size(Gp, 1) ~= n
        tf = false; msg = "gradient shapes are not n-by-n, n-by-n, n-by-pA"; return
    end
    a = @(t, r, v) prepared.accel(t, r, v);
    [Fr, Fv] = iFd(a, ps.t, ps.r, ps.v);
    er = norm(Gr - Fr, 'fro') / max(norm(Fr, 'fro'), realmin);
    ev = norm(Gv - Fv, 'fro') / max(norm(Fv, 'fro'), 1e-300 + norm(Gv, 'fro'));
    tf = er <= 1e-6 && ev <= 1e-6;      % the gjToolbox.Dynamics limit
    msg = sprintf("Gr %.1e, Gv %.1e relative to central differences", er, ev);
else
    try
        [Gr, ~, ~] = prepared.gradient(ps.t, ps.r, ps.v);
        tf = false;
        msg = sprintf("hasGradient is false but gradient returned %s (zeros?)", ...
            mat2str(size(Gr)));
    catch
        tf = true; msg = "ok (no gradient, and gradient() says so)";
    end
end
end

% -------------------------------------------------------------------------
function [tf, msg] = iParamColumns(prepared, ps, n)
%IPARAMCOLUMNS Gp columns equal the parameters active at the probe t.
if ~prepared.hasGradient()
    tf = true; msg = "n/a (no gradient)"; return
end
[~, ~, Gp] = prepared.gradient(ps.t, ps.r, ps.v);
pA = nnz(gjToolbox.DynamicsSource.activeAt(prepared.ParameterSpec, ps.t));
tf = isequal(size(Gp), [n pA]);
msg = iIf(tf, sprintf("ok (%d active)", pA), ...
    sprintf("Gp is %s, %d parameters active at t", mat2str(size(Gp)), pA));
end

% -------------------------------------------------------------------------
function [tf, msg] = iNeedsRestart(prepared, ps)
%INEEDSRESTART A logical scalar.
r = prepared.needsRestart(ps.t, ps.r, ps.v);
tf = islogical(r) && isscalar(r);
msg = iIf(tf, "ok", "needsRestart must return a logical scalar");
end

% -------------------------------------------------------------------------
function [tf, msg] = iRelease(prepared)
%IRELEASE Returns an object of the same class.
r = prepared.release();
tf = isa(r, class(prepared));
msg = iIf(tf, "ok", "release must return the object");
end

% -------------------------------------------------------------------------
function [Gr, Gv] = iFd(a, t, r, v)
%IFD Central differences, cbrt(eps) steps with floor 1 (as in Dynamics).
n = numel(r);
Gr = zeros(n); Gv = zeros(n);
c = eps^(1/3);
for i = 1:n
    d = c * max(abs(r(i)), 1); e = zeros(n, 1); e(i) = d;
    Gr(:, i) = (a(t, r + e, v) - a(t, r - e, v)) / (2 * d);
    d = c * max(abs(v(i)), 1); e(i) = d;
    Gv(:, i) = (a(t, r, v + e) - a(t, r, v - e)) / (2 * d);
end
end
