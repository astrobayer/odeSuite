function est = coreLte(rPred, rCorr, vPred, vCorr, C, h)
%CORELTE Milne estimate of the local truncation error of a corrected step.
%   Fixed step is preserved (rule R5): the local error is ESTIMATED and
%   reported, never used to adapt h (design decision D-07). For a
%   predictor-corrector pair whose leading error constants are c_p and c_c
%   (shipped in C.errorConst, derived exactly with the coefficients), the
%   local truncation error of the corrected value is
%       lte ~= c_c / (c_p - c_c) * (y_corr - y_pred)
%   for position and velocity separately, with their own constants. This
%   function is the tested reference; gjToolbox.coreStep inlines the same
%   two lines per step (a call per step would cost more than the estimate)
%   and tLte asserts the two agree bitwise.
%
%   SYNTAX
%     est = gjToolbox.coreLte(rPred, rCorr, vPred, vCorr, C, h)
%
%   INPUTS
%     rPred, rCorr  double  [n x m]  Predicted and corrected position, m.
%     vPred, vCorr  double  [n x m]  Predicted and corrected velocity, m/s.
%     C             struct  [1 x 1]  gjToolbox.coeffTables(order).
%     h             double  [1 x 1]  Step, s (its sign is irrelevant).
%
%   ACCURACY (measured 2026-09-14, handover section 5d). With the error
%   constants L1 ships, which are the defects of the individual rows on
%   u^(order+1), the estimate is 0.27 x the true local defect of the
%   summed recursions for the position at order 8 (0.16 and 0.22 at orders
%   2 and 4) and 5-10 x for the velocity, on the oscillator with the sums
%   seeded consistently from the exact solution. The device is right and
%   the constants are the wrong ones for the summed form; re-deriving them
%   is L1.3's (coeffVerify property 5). Until then treat .position as a
%   lower bound within a factor of 4 and .velocity as an upper bound.
%
%   OUTPUTS
%     est  struct  [1 x 1]
%       .position  double  [n x m]  |lte| of the position, m.
%       .velocity  double  [n x m]  |lte| of the velocity, m/s.
%       .relative  double  [1 x 1]  max over columns of ||lte_r|| / (|h|
%                                   ||v_corr||): the position error per
%                                   step relative to the distance covered
%                                   in that step, dimensionless.
%
%   ERRORS
%     gjToolbox:lte:shape   The four arrays are not all the same size.
%
%   ALGORITHM
%     Two elementwise differences scaled by the two Milne factors; the
%     factors come from C.errorConst.rPredict, .rCorrect, .vPredict,
%     .vCorrect and are never typed here. No force evaluation, no
%     allocation beyond the outputs.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     est = gjToolbox.coreLte(rPred, rCorr, vPred, vCorr, C, 60);
%     max(est.position(:))
%
%   REFERENCES
%     Milne, W. E. (1926). Numerical integration of ordinary differential
%     equations. Amer. Math. Monthly 33, 455-460.
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.CORESTEP, GJTOOLBOX.CORESMOOTHNESS, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 16:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    rPred double
    rCorr double
    vPred double
    vCorr double
    C (1, 1) struct
    h (1, 1) double
end
if ~isequal(size(rPred), size(rCorr), size(vPred), size(vCorr))
    error('gjToolbox:lte:shape', ...
        'rPred, rCorr, vPred and vCorr must all be n-by-m; got %s, %s, %s, %s.', ...
        mat2str(size(rPred)), mat2str(size(rCorr)), mat2str(size(vPred)), ...
        mat2str(size(vCorr)));
end
ec = C.errorConst;
milneR = ec.rCorrect / (ec.rPredict - ec.rCorrect);
milneV = ec.vCorrect / (ec.vPredict - ec.vCorrect);
est = struct();
est.position = abs(milneR * (rCorr - rPred));
est.velocity = abs(milneV * (vCorr - vPred));
travelled = abs(h) * sqrt(sum(vCorr.^2, 1));
travelled(travelled == 0) = realmin;
est.relative = max(sqrt(sum(est.position.^2, 1)) ./ travelled);
end
