%% A J2 arc, and the secular rates that check it
% J2 gives a non-trivial, exactly differentiable gradient - which is what
% makes it the right fixture for state-transition tests - and a known
% secular precession of the node, which is a WEAK truth that nevertheless
% catches a wrong sign, a wrong factor or a wrong frame.
%
% Gauss-Jackson Toolbox example 7 of 14.
%
%   Generated 2026-09-11 09:00 UTC by Claude Opus 5 (Anthropic).

mu = 3.986004418e14;
Re = 6378136.3;
alt = 700e3;
a = Re + alt;
inc = deg2rad(98.2);                  % close to sun-synchronous

r0 = [a; 0; 0];
speed = sqrt(mu / a);
v0 = [0; speed * cos(inc); speed * sin(inc)];

%% Propagate one day
opts = gjToolbox.Options(Order = 10, Step = 30);
N = round(86400 / 30);
sol = gjToolbox.propagate(gjToolbox.referenceJ2(), [0 N * 30], r0, v0, ...
    opts);
sol.report();

%% Measure the nodal regression from the trajectory
h = cross(sol.R, sol.V, 2);
raan = unwrap(atan2(h(:, 1), -h(:, 2)));
measured = (raan(end) - raan(1)) / (sol.T(end) - sol.T(1));

%% And compare it with the first-order analytic rate
rates = gjToolbox.referenceJ2Secular(a, 0, inc);
fprintf('nodal rate measured %.4f deg/day, first-order theory %.4f\n', ...
    rad2deg(measured) * 86400, rad2deg(rates.RaanDot) * 86400);
fprintf('agreement %.2f%% - the theory is first order in J2, so this is\n', ...
    100 * abs(measured / rates.RaanDot - 1));
fprintf('as close as a WEAK truth gets, and close enough to catch a sign.\n');
