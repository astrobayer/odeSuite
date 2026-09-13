classdef ReferenceProblem < gjToolbox.DynamicsSource
%REFERENCEPROBLEM The three analytic test problems, as one dynamics source.
%   TEST FIXTURES, NOT A FORCE LIBRARY (rule R9). Exactly three problems,
%   each with an analytic gradient and a companion truth, built through
%   gjToolbox.referenceOscillator, gjToolbox.referenceTwoBody and
%   gjToolbox.referenceJ2 (the L3.2 prompt's three files, flattened per
%   D-24). No data, no I/O, no configuration; real gravity fields, drag,
%   tides and empirical accelerations belong in the force-model toolbox.
%
%     "oscillator"  a = -omega.^2 .* r                 truth: closed form
%     "twoBody"     a = -mu r / |r|^3                  truth: universal-
%                                                      variable Kepler
%     "j2"          two-body + J2 (the zonal term only) truth: none; the
%                                                      secular rates of
%                                                      Omega, omega, M are
%                                                      a WEAK truth
%
%   Fully vectorised over n-by-m columns (this is the reference for what
%   Binding = "vectorized" means); value semantics; no handle state.
%
%   SYNTAX
%     src = gjToolbox.referenceTwoBody(mu)          % see the three constructors
%     [R, V] = src.truth(t, r0, v0)
%     E = src.energy(R, V)
%     H = src.angularMomentum(R, V)
%     rates = src.secularRates(r0, v0)              % j2 only
%     c = gjToolbox.ReferenceProblem.constants()
%
%   PROPERTIES
%     Kind       string  [1 x 1]  "oscillator" | "twoBody" | "j2".
%     Mu         double  [1 x 1]  GM, m^3/s^2 (twoBody, j2).
%     Re         double  [1 x 1]  Equatorial radius, m (j2).
%     J2         double  [1 x 1]  Zonal coefficient, 1 (j2).
%     Omega      double  [1 x 3]  Angular frequencies, rad/s (oscillator).
%     StateSize  double  [1 x 1]  3.
%     ParameterRule       string  "none".
%
%   METHODS
%     prepare          Materialises an empty ParameterSpec. OUTPUT the copy.
%     accel            INPUTS t, R, V [3 x m]. OUTPUT A [3 x m], m/s^2.
%     hasGradient      OUTPUT true.
%     gradient         INPUTS t, r, v [3 x 1]. OUTPUTS Gr [3 x 3] analytic,
%                      Gv zeros(3), Gp zeros(3, 0).
%     truth            INPUTS t double [1 x K] offsets s, r0 and v0 [3 x 1].
%                      OUTPUTS R, V [3 x K]. Oscillator: closed form.
%                      twoBody: universal variables with Stumpff series
%                      and argument reduction, ~1e-13 relative. j2:
%                      error gjToolbox:reference:noTruth.
%     energy           INPUTS R, V [3 x m]. OUTPUT [1 x m], J/kg: v^2/2 -
%                      mu/r (twoBody, j2: the J2 potential is included for
%                      j2), or v^2/2 + sum omega^2 r^2 / 2 (oscillator).
%     angularMomentum  INPUTS R, V [3 x m]. OUTPUT cross(R, V) [3 x m].
%     secularRates     INPUTS r0, v0 [3 x 1]. OUTPUT struct .OmegaDot
%                      .omegaDot .MDot (rad/s), the first-order J2 secular
%                      rates from the osculating elements of (r0, v0); j2
%                      only, else gjToolbox:reference:noTruth.
%     kepler           (Static) INPUTS mu, r0, v0 [3 x 1], dt double [1x1].
%                      OUTPUTS r, v [3 x 1]: the universal-variable solver
%                      behind the twoBody truth, for gjToolbox.modelEncke.
%     constants        (Static) OUTPUT struct .mu 3.986004418e14 (IERS
%                      Conventions 2010, Table 1.1, TT-compatible GM), .Re
%                      6378136.3, .J2 1.0826359e-3 (the EGM96-era values
%                      the L3.2 prompt fixes; test fixtures, not a
%                      standard).
%
%   ERRORS
%     gjToolbox:reference:kind       Kind is not one of the three.
%     gjToolbox:reference:noTruth    truth or secularRates asked of a
%                                    problem that has none.
%     gjToolbox:reference:kepler     The universal-variable iteration did
%                                    not converge in 60 steps (a degenerate
%                                    state: r0 = 0, or v0 parallel to r0
%                                    with e = 1 exactly).
%
%   ALGORITHM
%     twoBody truth: Vallado (2013) Algorithm 8. alpha = 2/r0 - v0^2/mu;
%     Newton on the universal anomaly chi with the Stumpff functions c2, c3
%     evaluated by their power series for |psi| < 1 (twelve terms, all
%     below eps) and by the closed forms otherwise; f, g, fdot, gdot from
%     chi. J2 gradient: differentiate a_i = k x_i (5 z^2 r^-7 - c_i r^-5),
%     k = 1.5 J2 mu Re^2, c = [1 1 3], which gives k [delta_ij (5 z^2 r^-7
%     - c_i r^-5) + x_i (10 z delta_jz r^-7 - 35 z^2 x_j r^-9 + 5 c_i x_j
%     r^-7)], plus the two-body mu (3 r r' / r^5 - I / r^3). Secular
%     rates: Vallado (2013) eq. 9-37 to 9-41.
%
%   EXAMPLE
%     src = gjToolbox.referenceTwoBody();
%     r0 = [7e6; 0; 0]; v0 = [0; 7.5e3; 1e3];
%     [R, V] = src.truth(0:60:3600, r0, v0);
%     max(abs(src.energy(R, V) - src.energy(r0, v0)))    % ~1e-16 relative
%
%   REFERENCES
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and
%     Applications, 4th ed., Microcosm Press. Algorithm 8, section 9.6.
%     IERS Conventions (2010), Technical Note 36, Table 1.1.
%
%   See also GJTOOLBOX.REFERENCEOSCILLATOR, GJTOOLBOX.REFERENCETWOBODY,
%   GJTOOLBOX.REFERENCEJ2, GJTOOLBOX.DYNAMICSSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 10:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
        Kind (1, 1) string = "twoBody"
        Mu (1, 1) double = 3.986004418e14
        Re (1, 1) double = 6378136.3
        J2 (1, 1) double = 1.0826359e-3
        Omega (1, 3) double = [1 1 1]
    end

    methods
        function obj = ReferenceProblem(kind, options)
            %REFERENCEPROBLEM Build one of the three problems.
            arguments
                kind (1, 1) string
                options.Mu (1, 1) double {mustBePositive} = ...
                    gjToolbox.ReferenceProblem.constants().mu
                options.Re (1, 1) double {mustBePositive} = ...
                    gjToolbox.ReferenceProblem.constants().Re
                options.J2 (1, 1) double = gjToolbox.ReferenceProblem.constants().J2
                options.Omega (1, :) double {mustBePositive} = [1 1 1]
            end
            if ~any(kind == ["oscillator", "twoBody", "j2"])
                error('gjToolbox:reference:kind', ...
                    'Kind must be "oscillator", "twoBody" or "j2"; got "%s".', kind);
            end
            obj.Kind = kind;
            obj.Mu = options.Mu;
            obj.Re = options.Re;
            obj.J2 = options.J2;
            if isscalar(options.Omega)
                obj.Omega = options.Omega * [1 1 1];
            else
                obj.Omega = options.Omega(1:3);
            end
        end

        function obj = prepare(obj, ~)
            %PREPARE Nothing depends on the arc.
            obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec( ...
                zeros(1, 0), zeros(1, 0), "reference-" + obj.Kind);
            obj.IsPrepared = true;
        end

        function A = accel(obj, ~, R, ~)
            %ACCEL Vectorised over columns.
            switch obj.Kind
                case "oscillator"
                    A = -(obj.Omega.^2).' .* R;
                case "twoBody"
                    r = sqrt(sum(R.^2, 1));
                    A = -obj.Mu * R ./ r.^3;
                otherwise
                    r2 = sum(R.^2, 1);
                    r = sqrt(r2);
                    k = 1.5 * obj.J2 * obj.Mu * obj.Re^2;
                    z2 = R(3, :).^2;
                    A = -obj.Mu * R ./ r.^3 ...
                        + k * R .* (5 * z2 ./ r.^7 - [1; 1; 3] ./ r.^5);
            end
        end

        function tf = hasGradient(~)
            %HASGRADIENT Always analytic.
            tf = true;
        end

        function [Gr, Gv, Gp] = gradient(obj, ~, r, ~)
            %GRADIENT Analytic da/dr; da/dv is zero for all three.
            switch obj.Kind
                case "oscillator"
                    Gr = -diag(obj.Omega.^2);
                case "twoBody"
                    n = norm(r);
                    Gr = obj.Mu * (3 * (r * r.') / n^5 - eye(3) / n^3);
                otherwise
                    n = norm(r);
                    Gr = obj.Mu * (3 * (r * r.') / n^5 - eye(3) / n^3);
                    k = 1.5 * obj.J2 * obj.Mu * obj.Re^2;
                    z = r(3);
                    c = [1; 1; 3];
                    d = 5 * z^2 / n^7 - c / n^5;                  % 3 x 1
                    % row i scaled by c_i, column j by x_j in the last term
                    Gj = diag(d) + (-35 * z^2 / n^9) * (r * r.') ...
                        + (5 / n^7) * (c .* r) * r.';
                    Gj(:, 3) = Gj(:, 3) + 10 * z / n^7 * r;
                    Gr = Gr + k * Gj;
            end
            Gv = zeros(3);
            Gp = zeros(3, 0);
        end

        function [R, V] = truth(obj, t, r0, v0)
            %TRUTH Closed form (oscillator) or universal-variable Kepler (twoBody).
            arguments
                obj
                t (1, :) double
                r0 (3, 1) double
                v0 (3, 1) double
            end
            switch obj.Kind
                case "oscillator"
                    w = obj.Omega.';
                    R = r0 .* cos(w .* t) + (v0 ./ w) .* sin(w .* t);
                    V = -r0 .* w .* sin(w .* t) + v0 .* cos(w .* t);
                case "twoBody"
                    K = numel(t);
                    R = zeros(3, K); V = zeros(3, K);
                    for k = 1:K
                        [R(:, k), V(:, k)] = iKepler(obj.Mu, r0, v0, t(k));
                    end
                otherwise
                    error('gjToolbox:reference:noTruth', ...
                        'The J2 problem has no closed-form truth; use secularRates.');
            end
        end

        function E = energy(obj, R, V)
            %ENERGY Specific energy per column, J/kg.
            r = sqrt(sum(R.^2, 1));
            switch obj.Kind
                case "oscillator"
                    E = 0.5 * sum(V.^2, 1) + 0.5 * sum((obj.Omega.^2).' .* R.^2, 1);
                case "twoBody"
                    E = 0.5 * sum(V.^2, 1) - obj.Mu ./ r;
                otherwise
                    z2 = R(3, :).^2;
                    P2 = 0.5 * (3 * z2 ./ r.^2 - 1);
                    U = obj.Mu ./ r .* (1 - obj.J2 * (obj.Re ./ r).^2 .* P2);
                    E = 0.5 * sum(V.^2, 1) - U;
            end
        end

        function H = angularMomentum(~, R, V)
            %ANGULARMOMENTUM cross(R, V) per column, m^2/s.
            H = cross(R, V, 1);
        end

        function rates = secularRates(obj, r0, v0)
            %SECULARRATES First-order J2 secular rates from (r0, v0); j2 only.
            arguments
                obj
                r0 (3, 1) double
                v0 (3, 1) double
            end
            if obj.Kind ~= "j2"
                error('gjToolbox:reference:noTruth', ...
                    'secularRates is the J2 problem''s weak truth only.');
            end
            mu = obj.Mu;
            h = cross(r0, v0);
            r = norm(r0);
            ev = cross(v0, h) / mu - r0 / r;
            e = norm(ev);
            a = 1 / (2 / r - dot(v0, v0) / mu);
            inc = acos(h(3) / norm(h));
            n = sqrt(mu / a^3);
            p = a * (1 - e^2);
            f = 1.5 * n * obj.J2 * (obj.Re / p)^2;      % Vallado eq. 9-37 ff.
            rates = struct( ...
                'OmegaDot', -f * cos(inc), ...
                'omegaDot', f * (2 - 2.5 * sin(inc)^2), ...
                'MDot', n + f * sqrt(1 - e^2) * (1 - 1.5 * sin(inc)^2), ...
                'a', a, 'e', e, 'i', inc, 'n', n);
        end
    end

    methods (Static)
        function [r, v] = kepler(mu, r0, v0, dt)
            %KEPLER Universal-variable two-body propagation, one state, one dt.
            %   The solver behind truth("twoBody"), exposed for
            %   gjToolbox.modelEncke's reference conic.
            [r, v] = iKepler(mu, r0, v0, dt);
        end

        function c = constants()
            %CONSTANTS The one place the fixture constants live.
            c = struct('mu', 3.986004418e14, ...   % IERS 2010 Table 1.1, m^3/s^2
                       'Re', 6378136.3, ...        % L3.2 prompt, m
                       'J2', 1.0826359e-3);        % L3.2 prompt, EGM96-era
        end
    end
end

% =========================================================================
function [r, v] = iKepler(mu, r0, v0, dt)
%IKEPLER Universal-variable propagation (Vallado 2013, Algorithm 8).
if dt == 0
    r = r0; v = v0;
    return
end
n0 = norm(r0);
vr0 = dot(r0, v0) / n0;
alpha = 2 / n0 - dot(v0, v0) / mu;                  % 1/a
sm = sqrt(mu);
if alpha > 1e-12 * abs(2 / n0)                      % elliptic
    chi = sm * dt * alpha;
elseif alpha < -1e-12 * abs(2 / n0)                 % hyperbolic
    a = 1 / alpha;
    chi = sign(dt) * sqrt(-a) * log(-2 * mu * alpha * dt / ...
        (dot(r0, v0) + sign(dt) * sqrt(-mu * a) * (1 - n0 * alpha)));
else                                                % parabolic
    h = norm(cross(r0, v0));
    p = h^2 / mu;
    s = 0.5 * acot(3 * sqrt(mu / p^3) * dt);
    w = atan(tan(s)^(1/3));
    chi = sqrt(p) * 2 * cot(2 * w);
end
for it = 1:60
    psi = chi^2 * alpha;
    [c2, c3] = iStumpff(psi);
    rr = chi^2 * c2 + vr0 * n0 / sm * chi * (1 - psi * c3) + n0 * (1 - psi * c2);
    dchi = (sm * dt - chi^3 * c3 - vr0 * n0 / sm * chi^2 * c2 ...
        - n0 * chi * (1 - psi * c3)) / rr;
    chi = chi + dchi;
    % 4 eps relative: the Newton step below the resolution of chi itself
    if abs(dchi) <= 4 * eps * max(abs(chi), 1)
        break
    end
end
if it == 60
    error('gjToolbox:reference:kepler', ...
        'Universal-variable iteration did not converge (|dchi| = %g).', abs(dchi));
end
psi = chi^2 * alpha;
[c2, c3] = iStumpff(psi);
f = 1 - chi^2 / n0 * c2;
g = dt - chi^3 / sm * c3;
r = f * r0 + g * v0;
nr = norm(r);
gdot = 1 - chi^2 / nr * c2;
fdot = sm / (nr * n0) * chi * (psi * c3 - 1);
v = fdot * r0 + gdot * v0;
end

% -------------------------------------------------------------------------
function [c2, c3] = iStumpff(psi)
%ISTUMPFF c2, c3 by series near zero, closed forms away from it.
if abs(psi) < 1
    % Series: c2 = sum (-psi)^k / (2k+2)!, c3 = sum (-psi)^k / (2k+3)!;
    % twelve terms leave a tail below 1e-20 for |psi| < 1.
    c2 = 0; c3 = 0; term2 = 0.5; term3 = 1 / 6;
    for k = 0:11
        c2 = c2 + term2; c3 = c3 + term3;
        term2 = -term2 * psi / ((2 * k + 3) * (2 * k + 4));
        term3 = -term3 * psi / ((2 * k + 4) * (2 * k + 5));
    end
elseif psi > 0
    s = sqrt(psi);
    c2 = (1 - cos(s)) / psi;
    c3 = (s - sin(s)) / (s * psi);
else
    s = sqrt(-psi);
    c2 = (1 - cosh(s)) / psi;
    c3 = (sinh(s) - s) / (s * (-psi));
end
end
