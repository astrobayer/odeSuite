function out = nativeState(action, state, flat)
%NATIVESTATE Convert a kernel state between the MATLAB and native layouts.
%   THE TWO KERNELS INDEX THE SAME RING DIFFERENTLY, and this is the one
%   place that knows it. Four conversions are needed and each of them is a
%   defect waiting to be written twice; a second copy in a test, in a
%   benchmark or inside gjToolbox.propagate would be four more chances to get
%   the ring rotation backwards in a way that still runs (decision D-126).
%
%   WHAT DIFFERS, AND WHY EACH ONE IS THE WAY IT IS.
%
%   THE SLOT. gjToolbox.internal.coreStep holds Slot as the 1-based COLUMN OF THE
%   NEWEST acceleration and reads it as Aw(:, Slot). csrc/gj_step.c holds
%   slot as the 0-based index of the OLDEST and reaches the newest through
%   (slot + M - 1) mod M, because its corrector writes into the oldest slot
%   and that write IS the window's shift. The two conventions meet at
%
%       slotC = mod(slotM, M)        and       slotM = mod(slotC - 1, M) + 1
%
%   which maps coreStartup's Slot = M onto slotC = 0, the newest then sitting
%   at ring index M-1 on both sides. Both kernels then read the window
%   oldest-first with the identical coefficient order, which is the property
%   worth checking and not the arithmetic of the formula.
%
%   THE ACCUMULATORS. state.sHalf and state.S are gjToolbox.compensated
%   pairs; the kernel keeps the sum and the Neumaier compensation as separate
%   flat vectors. Dropping the compensation here would leave the native arc
%   starting from a state a few ulp away from the MATLAB one and would show
%   up as a tolerance that needs widening - which is the finding guide rule G6
%   names, arriving three steps from where it was caused.
%
%   THE SHAPES. R, V and the accumulators are n-by-m in MATLAB and flat in C,
%   column-major both ways, so a reshape and nothing else.
%
%   AND t0 IS THE GRID'S ORIGIN, which is derived and not assumed. The kernel
%   evaluates at t0 + node*h; gjToolbox.Grid.offset(k) is the high part of
%   a two-product for k*h followed by a two-sum with the grid's Origin, which
%   is fl(Origin + fl(k*h)). The two agree for every node exactly when t0 is
%   the origin - zero for an arc that starts at zero - and tNative asserts
%   that against real Grids, one with an awkward origin, rather than trusting
%   this sentence. A t0 taken from the epoch would have agreed perfectly
%   against every test model here - all of them ignore t - and failed on the
%   first time-dependent force. The origin is read from state.Origin, which
%   gjToolbox.internal.coreStartup sets; a state without one is on an axis starting
%   at zero (D-159).
%
%   SYNTAX
%     flat  = gjToolbox.nativeState("pack", state)
%     state = gjToolbox.nativeState("unpack", state, flat)
%
%   INPUTS
%     action  string [1 x 1]  "pack" or "unpack".
%     state   struct [1 x 1]  A kernel state from gjToolbox.internal.coreStartup or
%                             gjToolbox.internal.coreStep. Fields read: n, m, M, h,
%                             Node, Slot, R, V, Aw, sHalf, S, and Origin
%                             when present (0 otherwise). For "unpack"
%                             it is the state that was packed, supplying the
%                             shapes and everything the kernel does not
%                             return (Order, Epoch, h).
%     flat    struct [1 x 1]  "unpack" only: the State block returned by
%                             gjToolbox.nativeStepper("run", ...), with
%                             fields node, slot, R, V, sHalf, sHalfComp, S,
%                             SComp, Aw.
%
%   OUTPUTS
%     out  struct [1 x 1]  For "pack", the gateway's state layout: n, m, M,
%                          h, t0, node, slot, R, V, sHalf, sHalfComp, S,
%                          SComp, Aw, every one a double scalar or a flat
%                          double vector. For "unpack", STATE advanced to
%                          what the native kernel reached, in the layout
%                          gjToolbox.internal.coreStep would have produced.
%
%   ERRORS
%     gjToolbox:nativeState:action  ACTION is neither "pack" nor "unpack".
%     gjToolbox:nativeState:field   A required field is absent, or Slot is
%                                   outside 1..M, or an array does not have
%                                   the element count its shape implies. The
%                                   count is checked HERE rather than in the
%                                   gateway alone, because past that boundary
%                                   a short array is a read off the end of
%                                   the heap and not a message.
%
%   ALGORITHM
%     Field copies and one modulo. There is no arithmetic on the values
%     themselves: a conversion that rounded would make every comparison
%     downstream a comparison of two unknowns.
%
%   LIMITATIONS
%     It converts a state and says nothing about whether the two kernels
%     agree from it. That is the comparison instrument in tNative.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 120);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     s0 = gjToolbox.internal.coreStartup(dyn, g, [6878e3; 0; 0], [0; 7613; 0], C);
%     flat = gjToolbox.nativeState("pack", s0);
%     fprintf('MATLAB slot %d is native slot %d\n', s0.Slot, flat.slot);
%
%   REFERENCES
%     (none) The layouts it joins are gjToolbox.internal.coreStep and csrc/gj_step.h.
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.INTERNAL.CORESTEP,
%   GJTOOLBOX.INTERNAL.CORESTARTUP, GJTOOLBOX.COMPENSATED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 20:10 UTC by Claude (Anthropic).

arguments
    action (1, 1) string
    state (1, 1) struct
    flat (1, 1) struct = struct()
end

if action ~= "pack" && action ~= "unpack"
    error('gjToolbox:nativeState:action', ...
        'ACTION must be "pack" or "unpack"; got %s.', ...
        gjToolbox.valueSummary(action));
end

iRequire(state, ["n", "m", "M", "h", "Node", "Slot", "R", "V", "Aw", ...
    "sHalf", "S"], 'state');
n = state.n;
m = state.m;
M = state.M;
nm = n * m;
if ~(isscalar(state.Slot) && state.Slot == fix(state.Slot) && ...
        state.Slot >= 1 && state.Slot <= M)
    error('gjToolbox:nativeState:field', ...
        ['state.Slot is %s and must be an integer in 1..M with M = %d. ' ...
         'The 1-based column of the NEWEST acceleration is what ' ...
         'gjToolbox.internal.coreStep keeps; 0 is the native kernel''s convention ' ...
         'and does not belong on this side.'], ...
        gjToolbox.valueSummary(state.Slot), M);
end

if action == "pack"
    iCount(state.R, nm, 'state.R');
    iCount(state.V, nm, 'state.V');
    iCount(state.Aw, nm * M, 'state.Aw');
    iRequire(state.sHalf, ["sum", "comp"], 'state.sHalf');
    iRequire(state.S, ["sum", "comp"], 'state.S');
    iCount(state.sHalf.sum, nm, 'state.sHalf.sum');
    iCount(state.sHalf.comp, nm, 'state.sHalf.comp');
    iCount(state.S.sum, nm, 'state.S.sum');
    iCount(state.S.comp, nm, 'state.S.comp');
    t0 = 0;
    if isfield(state, 'Origin')
        t0 = state.Origin;
    end
    out = struct( ...
        'n', n, 'm', m, 'M', M, 'h', state.h, ...
        't0', t0, ...
        'node', state.Node, ...
        'slot', mod(state.Slot, M), ...
        'R', state.R(:), 'V', state.V(:), ...
        'sHalf', state.sHalf.sum(:), 'sHalfComp', state.sHalf.comp(:), ...
        'S', state.S.sum(:), 'SComp', state.S.comp(:), ...
        'Aw', state.Aw(:));
    return
end

iRequire(flat, ["node", "slot", "R", "V", "sHalf", "sHalfComp", "S", ...
    "SComp", "Aw"], 'flat');
iCount(flat.R, nm, 'flat.R');
iCount(flat.V, nm, 'flat.V');
iCount(flat.sHalf, nm, 'flat.sHalf');
iCount(flat.sHalfComp, nm, 'flat.sHalfComp');
iCount(flat.S, nm, 'flat.S');
iCount(flat.SComp, nm, 'flat.SComp');
iCount(flat.Aw, nm * M, 'flat.Aw');
if ~(isscalar(flat.slot) && flat.slot == fix(flat.slot) && ...
        flat.slot >= 0 && flat.slot < M)
    error('gjToolbox:nativeState:field', ...
        'flat.slot is %s and the native ring of %d holds 0..%d.', ...
        gjToolbox.valueSummary(flat.slot), M, M - 1);
end

out = state;
out.Node = flat.node;
out.Slot = mod(flat.slot - 1, M) + 1;
out.R = reshape(flat.R, n, m);
out.V = reshape(flat.V, n, m);
out.Aw = reshape(flat.Aw, nm, M);
% INIT AND THEN SET THE COMPENSATION. gjToolbox.compensated.init is the one
% place the pair's shape is decided, and starting from it means a later
% change there reaches this file instead of passing it by.
out.sHalf = gjToolbox.compensated.init(reshape(flat.sHalf, n, m));
out.sHalf.comp = reshape(flat.sHalfComp, n, m);
out.S = gjToolbox.compensated.init(reshape(flat.S, n, m));
out.S.comp = reshape(flat.SComp, n, m);
end

% =========================================================================
function iRequire(s, names, what)
%IREQUIRE Every name in NAMES is a field of S, or say which are not.
missing = names(~isfield(s, names));
if ~isempty(missing)
    error('gjToolbox:nativeState:field', ...
        ['%s is missing the field(s) %s. The layout is fixed by ' ...
         'csrc/gj_stepper_mex.c on one side and gjToolbox.internal.coreStep on ' ...
         'the other, so a missing field is a version skew rather than ' ...
         'something to fill in with a default.'], what, ...
        strjoin(missing, ", "));
end
end

% =========================================================================
function iCount(value, want, what)
%ICOUNT WHAT has exactly WANT elements, checked before C ever sees it.
if ~(isnumeric(value) && isreal(value) && numel(value) == want)
    error('gjToolbox:nativeState:field', ...
        ['%s must be a real numeric array of %d element(s); got %s. ' ...
         'The count is checked on this side because past the gateway a ' ...
         'short array is a read off the end of the heap.'], what, want, ...
        gjToolbox.valueSummary(value));
end
end
