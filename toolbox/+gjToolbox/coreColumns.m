function [state, closed] = coreColumns(state, map, closeSlots, openSlots)
%CORECOLUMNS Close and open sensitivity columns of a kernel state at a node.
%   The state surgery behind the time-windowed sensitivity scheme (handover
%   L3.3, decisions D-37 I9 and D-52). At a node where parameter windows
%   change, the driver CLOSES the columns of the parameters whose windows
%   end there - their 2n-vector and the state transition matrix at that
%   node are returned for storage, the slot is dropped and every higher
%   slot moves down one - and then OPENS a zero column for each parameter
%   whose window starts there, at the slot the gjToolbox.VariationalSource
%   convention assigns (active parameters occupy the first slots in spec
%   order). A column is zero in EVERY field of the state (r, v, the sums
%   and their compensations, the whole acceleration ring), because a
%   sensitivity is identically zero before its window opens and the summed
%   recursions must see that history.
%
%   SYNTAX
%     [state, closed] = gjToolbox.coreColumns(state, map, closeSlots, openSlots)
%
%   INPUTS
%     state       struct  [1 x 1]  A kernel state (gjToolbox.coreStartup /
%                                  coreStep) with m = map.m columns.
%     map         struct  [1 x 1]  The ColumnMap (gjToolbox.modelVariational)
%                                  with .params, the parameter slots.
%     closeSlots  double  [1 x K]  Parameter slot numbers (1..pMax) whose
%                                  columns close at this node, in any
%                                  order; [] for none.
%     openSlots   double  [1 x L]  Slot numbers (1..pMax) to open AFTER the
%                                  closes, in increasing order; each is
%                                  inserted at that position, shifting
%                                  higher occupied slots up. [] for none.
%
%   OUTPUTS
%     state   struct  [1 x 1]  The same state with the columns rearranged.
%     closed  struct  [1 x K]  For each closed slot, in the order given:
%                              .slot, .S (2n x 1, [r; v] of that column),
%                              .Phi (2n x 2n, the state transition matrix
%                              at this node from the STM columns).
%
%   ERRORS
%     gjToolbox:columns:slot   A slot is outside 1..pMax, is repeated, or
%                              opening would exceed pMax active columns.
%
%   ALGORITHM
%     Columns of r, v, s, sc, S, Sc are [n x m]; the ring A is [n*m x M] and
%     is reshaped to [n x m x M] for the move. A close deletes column
%     params(k) and appends a zero column at the end of the parameter
%     block; an open inserts a zero column at params(k) and drops the last
%     parameter column, which must be zero (otherwise pMax is exceeded).
%
%   EXAMPLE
%     [state, closed] = gjToolbox.coreColumns(state, map, [1 2 3], [1 2 3]);
%     closed(1).S, closed(1).Phi      % the bucket that just closed
%
%   See also GJTOOLBOX.VARIATIONALSOURCE, GJTOOLBOX.MODELVARIATIONAL,
%   GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    state (1, 1) struct
    map (1, 1) struct
    closeSlots double = zeros(1, 0)
    openSlots double = zeros(1, 0)
end

pMax = map.pMax;
n = state.n; m = state.m; M = size(state.A, 2);
iCheck(closeSlots, pMax, "close");
iCheck(openSlots, pMax, "open");
if ~isempty(openSlots) && any(diff(openSlots) <= 0)
    error('gjToolbox:columns:slot', 'openSlots must be strictly increasing.');
end
ring = reshape(state.A, n, m, M);
fields = {'r', 'v', 's', 'sc', 'S', 'Sc'};
Phi = gjToolbox.VariationalSource.stmFromColumns(map, state.r, state.v);

% ---- closes, highest slot first so the lower indices stay valid --------
closed = struct('slot', {}, 'S', {}, 'Phi', {});
for k = closeSlots(:).'
    col = map.params(k);
    closed(end + 1) = struct('slot', k, 'S', [state.r(:, col); state.v(:, col)], ...
        'Phi', Phi);                                                        %#ok<AGROW>
end
for k = sort(closeSlots(:).', 'descend')
    col = map.params(k);
    last = map.params(end);
    keep = [1:col - 1, col + 1:last];
    for f = fields
        x = state.(f{1});
        state.(f{1}) = [x(:, keep), zeros(n, 1)];
    end
    ring = cat(2, ring(:, keep, :), zeros(n, 1, M));
end

% ---- opens, lowest slot first ------------------------------------------
for k = openSlots(:).'
    col = map.params(k);
    last = map.params(end);
    if any(abs(state.r(:, last)) > 0) || any(abs(ring(:, last, :)) > 0, 'all')
        error('gjToolbox:columns:slot', ...
            ['Opening slot %d would exceed the %d parameter slots: the last slot ' ...
             'is still occupied.'], k, pMax);
    end
    for f = fields
        x = state.(f{1});
        state.(f{1}) = [x(:, 1:col - 1), zeros(n, 1), x(:, col:last - 1)];
    end
    ring = cat(2, ring(:, 1:col - 1, :), zeros(n, 1, M), ring(:, col:last - 1, :));
end
state.A = reshape(ring, n * m, M);
end

% -------------------------------------------------------------------------
function iCheck(slots, pMax, what)
if isempty(slots)
    return
end
bad = any(slots < 1 | slots > pMax | slots ~= fix(slots));
if bad || numel(unique(slots)) < numel(slots)
    error('gjToolbox:columns:slot', ...
        'Slots to %s must be distinct integers in 1..%d; got %s.', what, pMax, ...
        mat2str(slots));
end
end
