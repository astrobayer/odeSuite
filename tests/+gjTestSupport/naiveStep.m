function [R, V] = naiveStep(dyn, state, C, N)
%NAIVESTEP Test double: the summed GJ step with a SHIFTED window, no ring.
%   The plain reading of the per-step algorithm, written independently of
%   gjToolbox.coreStep: the acceleration window is an ordered n*m-by-M
%   array shifted by one column per step, the sums are accumulated with the
%   same TwoSum compensation, and every contraction is an explicit loop in
%   NODE order (oldest first). PECE, one corrector pass. Returns the
%   accepted states at the N nodes after state.node, [n x m x N]. Not
%   shipped.
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 13:30 UTC by Claude Fable 5.1 (Anthropic).

n = state.n; m = state.m; nm = n * m; M = state.M; h = state.h; h2 = h * h;
accel = dyn.Bound.accel;
% window in node order from the ring: position p holds the node newest-(M-p)
pos = mod((1:M) - state.head - 1, M) + 1;
win = zeros(nm, M);
win(:, pos) = state.A;
s = state.s; sc = state.sc; S = state.S; Sc = state.Sc;
node = state.node;
bP = C.bPredictExplicit; aP = C.aPredict; bC = C.bCorrect; aC = C.aCorrect;
R = zeros(n, m, N); V = zeros(n, m, N);
for step = 1:N
    t1 = (node + 1) * h;
    aN = reshape(win(:, M), n, m);
    x = s + aN / 2;
    t = S + x; z = t - S; Sc = Sc + ((S - (t - z)) + (x - z)); S = t;
    Tb = zeros(nm, 1); Ta = zeros(nm, 1);
    for k = 1:M
        Tb = Tb + bP(k) * win(:, k);
        Ta = Ta + aP(k) * win(:, k);
    end
    vPred = h * (x + reshape(Tb, n, m));
    rPred = h2 * (S + Sc + reshape(Ta, n, m));
    aNew = accel(t1, rPred, vPred);
    win = [win(:, 2:M), aNew(:)];                   % shift: the naive way
    x = (aN + aNew) / 2;
    t = s + x; z = t - s; sc = sc + ((s - (t - z)) + (x - z)); s = t;
    Tb = zeros(nm, 1); Ta = zeros(nm, 1);
    for k = 1:M
        Tb = Tb + bC(k) * win(:, k);
        Ta = Ta + aC(k) * win(:, k);
    end
    vCorr = h * (s + sc + reshape(Tb, n, m));
    rCorr = h2 * (S + Sc + reshape(Ta, n, m));
    aNew = accel(t1, rCorr, vCorr);
    win(:, M) = aNew(:);
    node = node + 1;
    R(:, :, step) = rCorr; V(:, :, step) = vCorr;
end
end
