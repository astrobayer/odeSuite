function [R, V, T, restarts] = rk4(dyn, t0, R0, V0, h, N)
%RK4 Test double: fixed-step classical RK4 on a second-order n-by-m system.
%   The reference stepper of decision D-38: it lets the L3 wrappers be
%   exercised before the Gauss-Jackson kernel exists. Steps y' = [V; A]
%   with A = dyn.accel(t, R, V); honours dyn.needsRestart by calling the
%   source's rectify (Encke) and swapping it in, counting the restarts.
%   Not shipped. Error: h^4 local, so tolerances in the tests are derived
%   from (h * omega)^4 * N.
%
%   [R, V, T, restarts] = gjTestSupport.rk4(dyn, t0, R0, V0, h, N)
%     R, V  [n x m x (N+1)], T [1 x (N+1)], restarts double.
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:30 UTC by Claude Fable 5.1 (Anthropic).

[n, m] = size(R0);
R = zeros(n, m, N + 1); V = zeros(n, m, N + 1); T = t0 + h * (0:N);
R(:, :, 1) = R0; V(:, :, 1) = V0;
r = R0; v = V0;
restarts = 0;
canRectify = ismethod(dyn.Source, 'rectify');
for k = 1:N
    t = T(k);
    a1 = dyn.accel(t, r, v);
    r2 = r + 0.5 * h * v;              v2 = v + 0.5 * h * a1;
    a2 = dyn.accel(t + 0.5 * h, r2, v2);
    r3 = r + 0.5 * h * v2;             v3 = v + 0.5 * h * a2;
    a3 = dyn.accel(t + 0.5 * h, r3, v3);
    r4 = r + h * v3;                   v4 = v + h * a3;
    a4 = dyn.accel(t + h, r4, v4);
    r = r + h / 6 * (v + 2 * v2 + 2 * v3 + v4);
    v = v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4);
    tn = T(k + 1);
    if canRectify && dyn.needsRestart(tn, r, v)
        [src, r, v] = dyn.Source.rectify(tn, r, v);
        dyn.swapSource(src);
        restarts = restarts + 1;
    end
    R(:, :, k + 1) = r; V(:, :, k + 1) = v;
end
end
