function s = discontinuous(opt)
%DISCONTINUOUS A dynamics with a STEP in its acceleration at a known time.
%   FOR THE TWO TESTS THAT ARE OPPOSITES. A declared discontinuity must be
%   honoured as a breakpoint and cost the integrator nothing; an UNDECLARED
%   one must be caught by the smoothness monitor. The same model serves both,
%   and which it is depends only on whether the source declares it - so a
%   test can flip one bit and ask the opposite question of identical physics
%   (decisions D-193, D-194).
%
%   THE JUMP IS IN THE ACCELERATION, NOT IN THE STATE. A multistep method
%   loses its order across an acceleration that is not smooth, because its
%   difference table is built from accelerations either side of the break;
%   the trajectory itself stays continuous, which is what makes the defect
%   hard to see in the output and worth a monitor.
%
%   SYNTAX
%     s = fixtures.discontinuous()
%     s = fixtures.discontinuous(At = 1800, Size = 1e-3, Declared = true)
%
%   INPUTS
%     At        double  (1800)   Offset, s, where the acceleration steps.
%     Size      double  (1e-3)   The jump, m/s^2, added to the x component
%                                after At. The default is about 1e-4 of
%                                LEO gravity - small enough that the
%                                trajectory looks fine and large enough that
%                                a monitor watching the difference table can
%                                see it.
%     Declared  logical (false)  Whether the SOURCE declares it as a
%                                breakpoint. False makes it the undeclared
%                                case the smoothness monitor must catch.
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .At        double [1 x 1]  as given
%       .Size      double [1 x 1]  as given
%       .Declared  logical [1 x 1] as given
%       .Source    gjToolbox.DynamicsSource [1 x 1]
%       .R0, .V0   double [3 x 1]  the circular fixture's state, so that the
%                                  arc is an ordinary orbit apart from the
%                                  jump
%       .Mu        double [1 x 1]  the circular fixture's
%
%   ERRORS
%     fixtures:discontinuous:at  At is not one finite, positive number.
%
%   ACCURACY
%     Not applicable: the model is two-body plus a constant, and its purpose
%     is the BREAK rather than a trajectory anyone compares.
%
%   ALGORITHM
%     a(t, r, v) = -mu r / |r|^3 + [Size; 0; 0] (t >= At), with the gradient
%     of the two-body part supplied analytically - the added constant has
%     zero gradient, so declaring it costs nothing and saves every test on
%     this fixture the finite-difference fallback.
%
%   EXAMPLE
%     s = fixtures.discontinuous(Declared = true);
%     sol = gjToolbox.propagate(s.Source, [0 3600], s.R0, s.V0, ...
%         gjToolbox.Options(Step = 60));
%     height(sol.Plan.Breakpoints)          % 1: it was honoured
%
%   LIMITATIONS
%     ONE jump, in one component. A model that breaks repeatedly, or whose
%     break is in the gradient rather than the acceleration, is a different
%     fixture and does not exist yet.
%
%   See also FIXTURES.MOCKDYNAMICS, GJTOOLBOX.INTERNAL.CORESMOOTHNESS,
%   GJTOOLBOX.FUNCTIONHANDLESOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

arguments
    opt.At (1, 1) double = 1800
    opt.Size (1, 1) double = 1e-3
    opt.Declared (1, 1) logical = false
end

if ~(isfinite(opt.At) && opt.At > 0)
    error('fixtures:discontinuous:at', ...
        'At must be one finite, positive offset in seconds; got %s.', ...
        gjToolbox.valueSummary(opt.At));
end

c = fixtures.circular();
mu = c.Mu;
at = opt.At;
jump = opt.Size;

accel = @(t, R, V) -mu * R ./ vecnorm(R) .^ 3 + ...
    [jump * (t >= at); 0; 0];
grad = @(t, r, v) deal(iTwoBodyGradient(mu, r), zeros(3));

args = {accel, 'StateSize', 3, 'Gradient', grad};
if opt.Declared
    args = [args, {'Breakpoints', at, 'BreakpointKinds', "restart"}];
end

s = struct( ...
    'At', at, ...
    'Size', jump, ...
    'Declared', opt.Declared, ...
    'Source', gjToolbox.FunctionHandleSource(args{:}), ...
    'R0', c.R0, ...
    'V0', c.V0, ...
    'Mu', mu);
end

% =========================================================================
function Gr = iTwoBodyGradient(mu, r)
%ITWOBODYGRADIENT The point-mass position gradient, so the fixture needs no
%   finite differences. The added constant contributes nothing to it.
n = norm(r);
Gr = mu * (3 * (r * r.') / n ^ 5 - eye(3) / n ^ 3);
end
