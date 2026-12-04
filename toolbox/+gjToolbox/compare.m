function cmp = compare(solA, solB, opt)
%COMPARE Two arcs on a common grid, differenced in the frame orbit people read.
%   EACH SOLUTION IS RESAMPLED WITH ITS OWN NATIVE INTERPOLANT (P-15), and
%   that is the whole reason this function exists rather than a subtraction
%   at the caller. Two arcs integrated at different steps do not share
%   nodes; interpolating one of them with the OTHER's polynomial injects a
%   foreign interpolation error into the difference, and that error looks
%   exactly like the integration error being measured. Here each solution
%   answers for itself through gjToolbox.Solution.eval, so the only error in
%   the difference is the two arcs' own.
%
%   THE ALONG-TRACK EXPONENT IS THE POINT. |along-track| ~ t when the energy
%   is right and ~ t^2 when it is drifting: a wrong semi-major axis is a
%   wrong mean motion, and the phase error accumulates on top of the
%   position error. The exponent turns "the error is large" into "the error
%   is large FOR THIS REASON", which is how the 930x defect of the
%   predecessor toolbox was found. It is reported with the RMS residual of
%   its own log-log fit, so an exponent fitted to something that is not a
%   power law is visible as a large residual rather than read as a clean
%   answer.
%
%   SYNTAX
%     cmp = gjToolbox.compare(solA, solB)
%     cmp = gjToolbox.compare(solA, truthFcn)
%     cmp = gjToolbox.compare(..., Times = tq)
%     cmp = gjToolbox.compare(..., Frame = "xyz")
%
%   INPUTS
%     solA  gjToolbox.Solution [1 x 1]  The REFERENCE. Its state builds the
%                             RTN triad and the difference is A minus B, so
%                             swapping the two flips every sign.
%     solB  gjToolbox.Solution [1 x 1] | function_handle  The other arc, or
%                             a truth function [r, v] = f(t) taking t
%                             [1 x K] and returning r and v as [3 x K] each:
%                             COLUMNS ARE TIMES, unlike the K-by-n rows of
%                             gjToolbox.Solution.eval, and two outputs,
%                             unlike workPrecision's one [2n x K] Truth.
%
%   NAME-VALUE ARGUMENTS
%     Times double [1 x K]    Comparison times, s from the epoch. Default:
%                             solA's own nodes that lie inside the overlap,
%                             because they are the times at which A needs no
%                             interpolation at all.
%     Frame string [1 x 1]    "rtn" (default) or "xyz" - which the plot
%                             draws. BOTH are always computed and stored.
%
%   OUTPUTS
%     cmp  gjToolbox.Comparison [1 x 1]
%
%   ERRORS
%     gjToolbox:compare:epoch    The two arcs carry DIFFERENT epochs. A
%                                solution's T is on the axis of its own
%                                epoch, so arcs from different epochs can
%                                report the same numbers for different
%                                instants; the epoch is what tells them
%                                apart.
%     gjToolbox:compare:overlap  The two spans do not overlap on their
%                                shared axis - an arc over [0 1800] and one
%                                over [3600 5400] from the same epoch
%                                (D-159).
%     gjToolbox:compare:times    A requested time lies outside one of the
%                                arcs, or fewer than two times remain.
%     gjToolbox:compare:input    SOLB is neither a Solution nor a handle.
%     gjToolbox:compare:truth    The truth function did not return two
%                                3-by-K arrays.
%
%   ALGORITHM
%     Resample both, difference, rotate the difference into RTN with
%     gjToolbox.frames using A's state, then summarise. The exponent is a
%     straight line through log|along-track| against log|t - t0|, t0 the
%     first comparison time - by default A's first node, the start of its
%     arc in either direction - over the samples where both are positive.
%     |t - t0| AND NOT t - t0, so that a backward arc is fitted at all
%     (decision D-293).
%
%   LIMITATIONS
%     Three-dimensional states only: the RTN triad and the truth contract
%     are both built for n = 3.
%
%   EXAMPLE
%     coarse = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
%         [0 86400], [6878e3; 0; 0], [0; 7.613e3; 0], ...
%         gjToolbox.Options(Order = 4, Step = 240));
%     fine = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
%         [0 86400], [6878e3; 0; 0], [0; 7.613e3; 0], ...
%         gjToolbox.Options(Order = 12, Step = 30));
%     cmp = gjToolbox.compare(fine, coarse);
%     cmp.report();
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 7.1.
%
%   See also GJTOOLBOX.COMPARISON, GJTOOLBOX.FRAMES, GJTOOLBOX.INVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 15:55 UTC by Claude (Anthropic).

arguments
    solA (1, 1) gjToolbox.Solution
    solB
    opt.Times (1, :) double = []
    opt.Frame (1, 1) string {mustBeMember(opt.Frame, ["rtn", "xyz"])} = "rtn"
end

iCheckEpoch(solA, solB);
tq = iTimes(solA, solB, opt.Times);
% EVAL RETURNS K-BY-N, which is what a caller reads, and everything below
% works in the 3-BY-N orientation gjToolbox.frames takes. The transpose is
% here, once, rather than at four call sites.
[rA, vA] = solA.eval(tq);
rA = rA.';
vA = vA.';
[rB, vB] = iSample(solB, tq);

dR = rA - rB;
dV = vA - vB;
dRrtn = gjToolbox.frames.toRtn(dR, rA, vA);
dVrtn = gjToolbox.frames.toRtn(dV, rA, vA);

cmp = gjToolbox.Comparison(struct( ...
    'T', tq(:), ...
    'Position', dR.', ...
    'Velocity', dV.', ...
    'PositionRtn', dRrtn.', ...
    'VelocityRtn', dVrtn.', ...
    'Frame', opt.Frame, ...
    'Stats', iStats(tq, dR, dV, dRrtn)));
end

% =========================================================================
function iCheckEpoch(a, b)
%ICHECKEPOCH Two arcs at different epochs are not simultaneous.
%   A SOLUTION'S T IS ON THE AXIS OF ITS OWN EPOCH (D-159). Two arcs over
%   [0 1800] from epochs an hour apart both report T = 0 .. 1800, and
%   NOTHING IN T DISTINGUISHES THEM: the same numbers, on two axes.
%   Differencing them node for node would compare two different hours of the
%   orbit and report the result as an integration error.
%
%   The epoch is what tells them apart, so when both arcs carry one and the
%   two differ, this refuses. When either is NaT there is nothing to compare
%   against and one shared axis is the caller's reading - which is why the
%   help says the caller owns that choice. Arcs from one epoch separate by
%   their T alone (D-76, D-159).
if ~isa(b, 'gjToolbox.Solution')
    return
end
ea = a.Grid.Epoch;
eb = b.Grid.Epoch;
if isnat(ea) || isnat(eb) || ea == eb
    return
end
error('gjToolbox:compare:epoch', ...
    ['The arcs are anchored to different epochs, %s and %s TAI, and each ' ...
     'reports T on the axis of its own - so equal times are not equal ' ...
     'instants. Re-propagate both from one epoch, or pass arcs without an ' ...
     'epoch and accept one shared axis deliberately.'], ...
    string(ea, 'yyyy-MM-dd HH:mm:ss'), string(eb, 'yyyy-MM-dd HH:mm:ss'));
end

% =========================================================================
function tq = iTimes(a, b, requested)
%ITIMES The overlap, and A's own nodes inside it unless told otherwise.
[loA, hiA] = bounds(a.T);
if isa(b, 'gjToolbox.Solution')
    [loB, hiB] = bounds(b.T);
else
    % A TRUTH FUNCTION IS DEFINED EVERYWHERE A IS. It is analytic; there is
    % no history to run off the end of.
    loB = loA;
    hiB = hiA;
end
lo = max(loA, loB);
hi = min(hiA, hiB);
if hi < lo
    error('gjToolbox:compare:overlap', ...
        ['The arcs do not overlap: one covers [%.17g %.17g] s and the ' ...
         'other [%.17g %.17g]. There is no time at which both exist, so ' ...
         'this refuses rather than differencing an empty set - which ' ...
         'would report a maximum difference of zero and read as perfect ' ...
         'agreement.'], loA, hiA, loB, hiB);
end

if isempty(requested)
    tq = a.T(a.T >= lo & a.T <= hi).';
else
    tq = requested;
    outside = tq < lo | tq > hi;
    if any(outside)
        error('gjToolbox:compare:times', ...
            ['%d requested time(s) lie outside the overlap [%.17g ' ...
             '%.17g] s, the first of them %.17g. Dense output does not ' ...
             'extrapolate (decision D-62), so these cannot be ' ...
             'answered.'], sum(outside), lo, hi, tq(find(outside, 1)));
    end
end

if numel(tq) < 2
    error('gjToolbox:compare:times', ...
        ['A comparison needs at least two times; %d lie in the overlap ' ...
         '[%.17g %.17g] s.'], numel(tq), lo, hi);
end
end

% =========================================================================
function [r, v] = iSample(b, tq)
%ISAMPLE The other arc, through ITS OWN interpolant or its own formula.
if isa(b, 'gjToolbox.Solution')
    [r, v] = b.eval(tq);
    r = r.';
    v = v.';
    return
end
if ~isa(b, 'function_handle')
    error('gjToolbox:compare:input', ...
        ['The second argument must be a gjToolbox.Solution or a truth ' ...
         'function [r, v] = f(t); got %s.'], gjToolbox.valueSummary(b));
end
[r, v] = b(tq);
if ~isequal(size(r), [3 numel(tq)]) || ~isequal(size(v), [3 numel(tq)])
    error('gjToolbox:compare:truth', ...
        ['The truth function must return two 3-by-%d arrays for %d ' ...
         'times; got %s and %s.'], numel(tq), numel(tq), ...
        mat2str(size(r)), mat2str(size(v)));
end
end

% =========================================================================
function stats = iStats(tq, dR, dV, dRrtn)
%ISTATS The summary, and the along-track exponent with its own residual.
posNorm = vecnorm(dR);
velNorm = vecnorm(dV);
[p, resid] = iExponent(tq, abs(dRrtn(2, :)));
stats = struct( ...
    'MaxPosition', max(posNorm), ...
    'RmsPosition', sqrt(mean(posNorm .^ 2)), ...
    'MaxVelocity', max(velNorm), ...
    'RmsVelocity', sqrt(mean(velNorm .^ 2)), ...
    'MaxRtn', max(abs(dRrtn), [], 2).', ...
    'RmsRtn', sqrt(mean(dRrtn .^ 2, 2)).', ...
    'AlongTrackExponent', p, ...
    'AlongTrackResidual', resid);
end

% =========================================================================
function [p, resid] = iExponent(tq, e)
%IEXPONENT The fitted p in e ~ t^p, measured from the start of the overlap.
%   NaN RATHER THAN A NUMBER when there is nothing to fit. Two solutions
%   that agree exactly have no error to take a logarithm of, and returning
%   0 there would read as "the error is constant" rather than "there is no
%   error".
% THE ELAPSED TIME IS |t - t0| (decision D-293). On a backward arc t - t0
% is negative at every sample, "dt > 0" dropped them all, and the exponent
% came back NaN - "there is no error" - beside a 3.66 m difference.
t0 = tq(1);
dt = abs(tq - t0);
keep = dt > 0 & e > 0 & isfinite(e);
if sum(keep) < 3
    p = NaN;
    resid = NaN;
    return
end
x = log(dt(keep));
y = log(e(keep));
xbar = mean(x);
sxx = sum((x - xbar) .^ 2);
if sxx == 0
    p = NaN;
    resid = NaN;
    return
end
p = sum((x - xbar) .* (y - mean(y))) / sxx;
resid = sqrt(mean((y - (mean(y) + p * (x - xbar))) .^ 2));
end
