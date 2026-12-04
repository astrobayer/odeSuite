function est = coreLte(rPred, rCorr, vPred, vCorr, C, h)
%CORELTE Local truncation error by the Milne device. Estimate, never adapt.
%   Design decision D-07: the step stays fixed (rule R5, because adapting it
%   inside a segment would corrupt the running sums), so the error is
%   MEASURED and REPORTED rather than acted on. A user who does not like the
%   number changes the step or the order and runs again, with
%   gjToolbox.selectStep to help.
%
%   THE COEFFICIENT IS NOT THE TEXTBOOK ONE, and this is the single most
%   easily got wrong line in the toolbox. The usual Milne device for a
%   predictor-corrector pair is c_c/(c_p - c_c) times the difference, using
%   the two constants for the quantity being estimated. In the SUMMED form
%   that is wrong for position: the seed carries its own velocity defect
%   into S through s, so the position corrector's defect is governed by the
%   VELOCITY error constant. Derived in closed form and verified exactly in
%   gjToolbox.coeffVerify, property 5:
%
%       r_corr - r_exact = f * vCorrect
%       r_corr - r_pred  = f * (rPredict - rCorrect)
%   so
%       lte = vCorrect / (rPredict - rCorrect) * (r_corr - r_pred)
%
%   and on an acceleration of degree order+1 that identity is EXACT, not
%   asymptotic. Using rCorrect/(rPredict - rCorrect) instead is wrong by
%   the factor vCorrect/rCorrect, which from C.errorConst is 3.70 at order
%   8, 6.33 at order 2 and 3.40 at order 14 (decision D-294) - large enough
%   to matter and small enough to look plausible.
%
%   THE VELOCITY ESTIMATE IS AN UPPER BOUND, NOT THE LEADING TERM. In the
%   summed form the corrected VELOCITY is one order more accurate than the
%   corrected position: the same defect enters the seed and the
%   reconstruction and cancels. So the predictor-corrector difference in
%   velocity is dominated by the PREDICTOR's error, which is O(h^(order+2))
%   against the corrector's O(h^(order+3)). The number returned in .velocity
%   is therefore a bound on the corrected velocity error and not an estimate
%   of it. Reporting it as an estimate would understate the accuracy of a
%   run, which is the safe direction but is still not true.
%
%   SYNTAX
%     est = gjToolbox.internal.coreLte(rPred, rCorr, vPred, vCorr, C, h)
%
%   INPUTS
%     rPred  double [n x m]  Predicted position, m.
%     rCorr  double [n x m]  Corrected position, m.
%     vPred  double [n x m]  Predicted velocity, m/s.
%     vCorr  double [n x m]  Corrected velocity, m/s.
%     C      struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     h      double [1 x 1]  Step size, s. Present for the interface's sake
%                            and because a future estimator may need it; the
%                            device itself is h-free, since both differences
%                            already carry the step.
%
%   OUTPUTS
%     est  struct [1 x 1]  Fields:
%       .position  double [n x m]  estimated error of rCorr, m, ABSOLUTE
%       .velocity  double [n x m]  BOUND on the error of vCorr, m/s
%       .relative  double [n x m]  .position ./ max(|rCorr|, floor)
%       .maxPosition double [1x1]  the largest .position, m
%       .maxRelative double [1x1]  the largest .relative
%
%   ERRORS
%     gjToolbox:lte:size  The four state arrays are not the same size.
%
%   ALGORITHM
%     Two scalar multiplies of an n-by-m difference. No force evaluations,
%     no allocation beyond the result, and no branch: the cost is meant to
%     be invisible next to one acceleration call.
%
%     THE RELATIVE FLOOR is eps times the largest |rCorr| in the array, not
%     a constant: a state whose components span metres and megametres would
%     otherwise report a meaningless relative error on its small components.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     rPred = [6878e3; 0; 0];
%     rCorr = rPred + [1e-6; 0; 0];         % a 1 um predictor-corrector gap
%     vPred = [0; 7613; 0];
%     vCorr = vPred + [0; 1e-9; 0];
%     est = gjToolbox.internal.coreLte(rPred, rCorr, vPred, vCorr, C, 60);
%     fprintf('local error %.3g m\n', est.maxPosition);
%
%   REFERENCES
%     Milne, W. E. (1926). Numerical integration of ordinary differential
%     equations. Amer. Math. Monthly 33(9), 455-460.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORESMOOTHNESS,
%   GJTOOLBOX.COEFFVERIFY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    rPred double
    rCorr double
    vPred double
    vCorr double
    C (1, 1) struct
    h (1, 1) double                                               %#ok<INUSA>
end

if ~isequal(size(rPred), size(rCorr), size(vPred), size(vCorr))
    error('gjToolbox:lte:size', ...
        ['The four state arrays must be the same size; got %s, %s, %s ' ...
         'and %s.'], mat2str(size(rPred)), mat2str(size(rCorr)), ...
        mat2str(size(vPred)), mat2str(size(vCorr)));
end

E = C.errorConst;
kPosition = E.vCorrect / (E.rPredict - E.rCorrect);
kVelocity = E.vCorrect / (E.vPredict - E.vCorrect);

est = struct();
est.position = kPosition * (rCorr - rPred);
est.velocity = kVelocity * (vCorr - vPred);

floorValue = eps * max(abs(rCorr), [], 'all');
est.relative = abs(est.position) ./ max(abs(rCorr), max(floorValue, realmin));
est.maxPosition = max(abs(est.position), [], 'all');
est.maxRelative = max(est.relative, [], 'all');
end
