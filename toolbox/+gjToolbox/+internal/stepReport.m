function out = stepReport(nodes, T, R, V, A, forceEvals, theta, lte, stopped)
%STEPREPORT Assemble a stepper call's output struct and warn on weak contraction.
%   The one copy of what both steppers do after their last step:
%   gjToolbox.internal.coreStep and gjToolbox.internal.coreStepNative hand
%   it what they measured, and it issues the weak-contraction warning and
%   builds the output struct, field for field the same for both engines
%   (decision D-323). The values are copied, not computed, except the
%   maximum and mean of LTE.
%
%   SYNTAX
%     out = gjToolbox.internal.stepReport(nodes, T, R, V, A, forceEvals, ...
%         theta, lte, stopped)
%
%   INPUTS
%     nodes       double [1 x K]       Node indices reached.
%     T           double [1 x K]       Their offsets, s.
%     R           double [n x m x K]   Position history, m; [] when not
%                                      collected.
%     V           double [n x m x K]   Velocity history, m/s; [] likewise.
%     A           double [n x m x K]   Acceleration history, m/s^2; []
%                                      likewise.
%     forceEvals  double [1 x 1]       Evaluations charged by the call.
%     theta       double [1 x 1]       Worst corrector contraction measured;
%                                      NaN when none was measured.
%     lte         double [1 x K]       Per-step position error estimate of
%                                      the trajectory column, m.
%     stopped     logical [1 x 1]      An OutputFcn asked to stop.
%
%   OUTPUTS
%     out  struct [1 x 1]  Fields .Nodes, .T, .R, .V, .A, .ForceEvals,
%                          .Steps (= K), .Theta, .LteMax and .LteMean (max
%                          and mean of LTE, both 0 when K = 0) and .Stopped.
%                          gjToolbox.internal.coreStep documents each.
%
%   ERRORS
%     (none) It raises no error of its own.
%
%   WARNINGS
%     gjToolbox:step:weakContraction  THETA exceeded 0.5: the step is large
%                                     enough that the corrector is barely
%                                     converging. Issued once, with the
%                                     measured value. NaN never warns.
%
%   ALGORITHM
%     The warning first, then the struct in the field order above. The
%     empty-arc case sets LteMax and LteMean to 0 rather than the empty
%     result of max over nothing.
%
%   EXAMPLE
%     out = gjToolbox.internal.stepReport(1:2, [60 120], [], [], [], 4, ...
%         NaN, [1e-9 2e-9], false);
%     out.LteMax                                               % 2e-09
%
%   REFERENCES
%     (none) This function implements no published algorithm.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORESTEPNATIVE,
%   GJTOOLBOX.INTERNAL.STEPLASTNODE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-04 14:00 UTC by Claude Opus 5.5 (Anthropic).

% NaN > 0.5 is false, so a run that measured no contraction stays quiet.
if theta > 0.5
    warning('gjToolbox:step:weakContraction', ...
        ['The corrector contraction factor reached %.3g, against the ' ...
         '0.5 that makes a single corrector pass safe. The step is large ' ...
         'for this order: theta scales as h^2, so halving the step ' ...
         'quarters it.'], theta);
end

out = struct();
out.Nodes = nodes;
out.T = T;
out.R = R;
out.V = V;
out.A = A;
out.ForceEvals = forceEvals;
out.Steps = numel(nodes);
out.Theta = theta;
out.LteMax = max(lte, [], 'all');
out.LteMean = mean(lte);
out.Stopped = stopped;
if isempty(out.LteMax)
    out.LteMax = 0;
    out.LteMean = 0;
end
end
