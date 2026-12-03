classdef tReference < matlab.unittest.TestCase
%TREFERENCE Tests for the three analytic reference problems and the oracle.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE ORACLE IS THE SUBJECT, NOT THE INSTRUMENT. Every long-arc accuracy
%   claim in this toolbox is measured against gjToolbox.referenceKepler, so
%   an oracle wrong at 1e-10 silently caps every measurement at 1e-10 with
%   nothing anywhere that looks like a failure - the tests would simply
%   agree with each other. It is therefore checked against quantities it
%   never uses: energy and angular momentum are exact constants of the
%   motion and the universal-variable solver touches neither.
%
%   SYNTAX
%     results = runtests('tReference')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     The gradient tests use the same central-difference rule
%     gjToolbox.Dynamics validates with, at states chosen to have no
%     symmetry - a state on an axis makes several wrong gradients look
%     right.
%
%   EXAMPLE
%     runtests('tReference', 'Tag', 'precision')
%
%   See also GJTOOLBOX.REFERENCEKEPLER, GJTOOLBOX.REFERENCETWOBODY,
%   GJTOOLBOX.REFERENCEJ2.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 15:30 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        States = {[6.878e6; 0; 0], [6.878e6; 1e5; 2e5], ...
            [3e6; -5e6; 4e6], [0; 0; 7e6], [4.2164e7; 0; 0]};
    end

    properties (TestParameter)
        % e = 1 IS IN THE LIST BECAUSE IT WAS NOT. The parabolic case is
        % the one the universal formulation exists to make ordinary, and
        % it was the one case never exercised - it round-tripped 4e5
        % relative out, undetected, until the conic classification was
        % put on a dimensionless number (decision D-59).
        eccentricity = {0, 0.1, 0.9, 1, 1.5};
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tKeplerConservesItsInvariants(tc, eccentricity)
            % [PRECISION] Two exact constants the solver never uses.
            [r0, v0] = tReference.initialState(eccentricity);
            times = [1, 60, 3600, 86400, 5 * 86400];
            [r, v] = gjToolbox.referenceKepler(r0, v0, [0 times], ...
                tReference.Mu);
            inv = gjToolbox.referenceInvariants(r, v, tReference.Mu);
            % ENERGY IS JUDGED AGAINST ITS OWN SCALE, NOT AGAINST ITSELF.
            % EnergyDrift divides by |E(1)|, and a PARABOLA has E = 0 - it
            % arrives as 7e-9 J/kg, the roundoff of a difference of two
            % numbers near 5.8e7, so the relative drift is 1.0 and means
            % nothing. The scale that is actually available is mu/rp, the
            % size of the two terms E is the difference of, and the claim
            % "energy is conserved" is a claim about that.
            scale = tReference.Mu / 6.878e6;
            tc.verifyLessThan(max(abs(inv.Energy - inv.Energy(1))), ...
                1e-13 * scale, sprintf('e = %g: energy', eccentricity));
            tc.verifyLessThan(max(inv.MomentumDrift), 1e-12, ...
                sprintf('e = %g: angular momentum', eccentricity));
        end

        function tKeplerRoundTrips(tc, eccentricity)
            % [PRECISION] Propagate dt, then -dt, and arrive where you
            %   left. Metamorphic in form - it needs no truth value at all,
            %   which is why it is the strongest thing available for the
            %   hyperbolic case - but judged by a tolerance on a measured
            %   error, so it is tagged and classed as precision.
            [r0, v0] = tReference.initialState(eccentricity);
            for dt = [60, 3600, 86400, 5 * 86400]
                [r1, v1] = gjToolbox.referenceKepler(r0, v0, dt, ...
                    tReference.Mu);
                [r2, ~] = gjToolbox.referenceKepler(r1, v1, -dt, ...
                    tReference.Mu);
                % 5e-11, AND THE BOUND IS THE STUMPFF CANCELLATION.
                % Going out and back is not symmetric in conditioning: the
                % return leg starts far from perigee, where sigma0 is
                % large and the residual is a difference of terms of size
                % sqrt(mu)*dt, so chi can only be resolved to a few ulp
                % (decision D-59). Measured over five days: 8.5e-14 at
                % e = 0, 3.3e-13 at e = 0.1, 7.7e-14 at e = 0.9, 5.6e-14
                % at e = 1 and 4.7e-12 at e = 1.5 in the mirror, and
                % 1.8e-11 at e = 1.5 in MATLAB, whose Stumpff series and
                % library cosh differ in the last bits. The bound is the
                % worst of those with room, not the best of them.
                tc.verifyLessThan(norm(r2 - r0) / norm(r0), 5e-11, ...
                    sprintf('e = %g, dt = %g', eccentricity, dt));
            end
        end

        function tKeplerConservesEnergyJustShortOfAWholePeriod(tc)
            % [PRECISION] Energy, at negative dt and at dt just below k*P.
            %   ORACLE: the specific energy, an exact constant the solver
            %   never uses. The reduction used to be FLOOR(dt/P), which takes
            %   dt = -185000 s at e = 0.9 (dt/P = -1.0037) to -2 periods and
            %   tRed = 0.9963 P, and g = tRed - chi^3 S /
            %   sqrt(mu) then cancelled two terms of size P: 1.41e-12
            %   relative drift over this sweep. Nearest-period reduction and
            %   the cancellation-free g give 8.3e-15 (decision D-266).
            %   2e-14 IS THE EVALUATION'S OWN FLOOR, not a margin on the
            %   solver: v^2/2 - mu/r at the periapsis of e = 0.9 is a
            %   difference of terms 2(1+e)/(1-e) = 38 times the energy, so
            %   a few ulp of each is 1e-14 of the result.
            mu = tReference.Mu;
            e = 0.9;
            r0 = [7e6; 0; 0];
            v0 = [0; sqrt(mu * (1 + e) / 7e6); 0];
            [r, v] = gjToolbox.referenceKepler(r0, v0, ...
                linspace(-1e6, 1e6, 2001), mu);
            inv = gjToolbox.referenceInvariants(r, v, mu);
            tc.verifyLessThanOrEqual(max(abs(inv.EnergyDrift)), 2e-14);
        end

        function tKeplerMatchesTruthBackwardsAtHighEccentricity(tc)
            % [PRECISION] e = 0.999, negative dt, against 110-digit truth.
            %   ORACLE: states computed in 110-digit decimal arithmetic by
            %   two independent formulations (universal variables without
            %   reduction, and the eccentric-anomaly Kepler equation), which
            %   agree to 1e-85, from these exact double inputs (numerics
            %   review of 45478e1, probe testKeplerNegativeTimeHighEcc.).
            %   Measured 4.4e-12 relative before decision D-266, 6.0e-15
            %   after it, 2.2e-15 after D-270, and since D-308, which
            %   finishes a closed conic in double-double, 0: both states
            %   are the 110-digit truth rounded to double. 5e-16 is a
            %   relative rounding of each component with room, and four
            %   times below the D-270 value it now separates from.
            rows = [ ...
                -294000, -512687660.67546552, -118338913.37008078, ...
                1200.3741605298358, 131.40073477320428; ...
                -290000, -507874873.26064956, -117810699.9766033, ...
                1206.0366356626271, 132.71099895020492];
            r0 = [7e6; 0; 0];
            v0 = [0; 10669.062638958896; 0];
            for k = 1:size(rows, 1)
                [r, v] = gjToolbox.referenceKepler(r0, v0, rows(k, 1), ...
                    tReference.Mu);
                rt = [rows(k, 2:3).'; 0];
                vt = [rows(k, 4:5).'; 0];
                tc.verifyLessThanOrEqual(norm(r - rt) / norm(rt), 5e-16, ...
                    sprintf('position at dt = %g', rows(k, 1)));
                tc.verifyLessThanOrEqual(norm(v - vt) / norm(vt), 5e-16, ...
                    sprintf('velocity at dt = %g', rows(k, 1)));
            end
        end

        function tKeplerHoldsALeoDayToNanometres(tc)
            % [PRECISION] The 6878 km circular arc, against 35-digit truth.
            %   ORACLE: two-body states integrated in 35-digit arithmetic
            %   (mpmath Taylor series, tolerance 1e-33) from these exact
            %   double inputs, each coordinate stored as hi + lo (numerics
            %   review of 45478e1, probes_alt.truthAt), at 1/8, 1/4, 1/2 and
            %   1 period and at one day. With alpha and the period in plain
            %   double the oracle drifted with the arc - 2.0e-8 m at one
            %   period, 2.6e-7 m at one day, more than a Gauss-Jackson run's
            %   own error there. In double-double it is 2.0e-9 m at worst and
            %   does not grow (decision D-270). Since D-308 the oracle is
            %   the 45-digit closed form rounded to double, and this truth
            %   is 3.4e-9 m from that at one day (3.5e-9 m measured): the
            %   bound now measures the truth more than the oracle. 5e-9 m
            %   is kept, fifty times below the defect at one day.
            mu = tReference.Mu;
            r0 = [6878000; 0; 0];
            v0 = [0; 7612.6839890225301; 0];
            % [t, x hi, x lo, y hi, y lo]
            truth = [ ...
                709.60105209112498, 4863480.441001074, ...
                -3.5751823760986326e-10, 4863480.441001074, ...
                -4.554722376098633e-10; ...
                1419.20210418225, 2.712148402796937e-10, 0, ...
                6878000.000000001, -4.0358257461547854e-10; ...
                2838.4042083644999, -6878000.000000001, ...
                -1.2415842538452148e-10, 3.4146594431348973e-09, 0; ...
                5676.8084167289999, 6878000.0, 0.0, ...
                -6.068050487367542e-09, 0; ...
                86400, 1296465.9301312228, 7.926254660797119e-11, ...
                6754706.514128426, -3.2071385064697266e-10];
            for k = 1:size(truth, 1)
                r = gjToolbox.referenceKepler(r0, v0, truth(k, 1), mu);
                err = norm([(r(1) - truth(k, 2)) - truth(k, 3); ...
                    (r(2) - truth(k, 4)) - truth(k, 5); r(3)]);
                tc.verifyLessThan(err, 5e-9, sprintf('t = %.10g s: %.3g m', ...
                    truth(k, 1), err));
            end
        end

        function tJ2SecularNodeRateIsAsGoodAsItsHelpSays(tc)
            % [PRECISION] The stated accuracy, for both kinds of input.
            %   ORACLE: the nodal rate fitted to a converged one-day J2 arc
            %   (order 10, h = 20 s; integration error far below 1e-6 of
            %   the rate). The help used to say 1e-3 over a day without
            %   saying of what; with the OSCULATING start elements its own
            %   example passes it is 4.2e-3 (51.6 deg) and 4.7e-3 (89 deg),
            %   and with the day-averaged a, e, i - standing in for mean
            %   elements - 7.8e-4 and 9.2e-4 (decision D-271). The bounds
            %   are the stated "about 5e-3" and "about 1e-3" with room for
            %   "about", 6e-3 and 1.5e-3; a wrong factor, sign or power of
            %   Re lands far outside both.
            mu = tReference.Mu;
            a = 6878e3;
            src = gjToolbox.referenceJ2();
            for incDeg = [51.6 89]
                inc = deg2rad(incDeg);
                sol = gjToolbox.propagate(src, [0 86400], [a; 0; 0], ...
                    sqrt(mu / a) * [0; cos(inc); sin(inc)], ...
                    gjToolbox.Options(Order = 10, Step = 20));
                R = sol.R.';
                V = sol.V.';
                H = cross(R, V);
                raan = unwrap(atan2(H(1, :), -H(2, :))).';
                fit = polyfit(sol.T(:), raan, 1);
                osc = gjToolbox.referenceJ2Secular(a, 0, inc);
                % Day-averaged elements, from the same arc.
                aMean = mean(-mu ./ (vecnorm(V) .^ 2 - 2 * mu ./ vecnorm(R)));
                eVec = cross(V, H) / mu - R ./ vecnorm(R);
                iMean = mean(acos(H(3, :) ./ vecnorm(H)));
                avg = gjToolbox.referenceJ2Secular(aMean, ...
                    mean(vecnorm(eVec)), iMean);
                tc.verifyLessThan(abs(fit(1) / osc.RaanDot - 1), 6e-3, ...
                    sprintf('osculating, i = %g deg', incDeg));
                tc.verifyLessThan(abs(fit(1) / avg.RaanDot - 1), 1.5e-3, ...
                    sprintf('day-averaged, i = %g deg', incDeg));
            end
        end

        function tOscillatorTruthIsExact(tc)
            % [PRECISION] The closed form satisfies its own equation.
            omega = [1; 2.5; 0.3];
            r0 = [1; -2; 3];
            v0 = [0.5; 0.25; -1];
            t = linspace(0, 20, 51);
            [r, v, a] = gjToolbox.referenceTruthOscillator(omega, r0, ...
                v0, t);
            tc.verifyEqual(a, -(omega .^ 2) .* r, 'AbsTol', 1e-15);
            % The energy of each component is separately conserved.
            e = 0.5 * v .^ 2 + 0.5 * (omega .^ 2) .* r .^ 2;
            drift = max(abs(e - e(:, 1)), [], 2) ./ e(:, 1);
            tc.verifyLessThan(max(drift), 1e-14);
        end

        function tOscillatorHandlesTheFreeParticle(tc)
            % [PRECISION] omega = 0 is the limit, not a division by zero.
            [r, v] = gjToolbox.referenceTruthOscillator([0; 1; 0], ...
                [1; 1; 1], [2; 0; 0], [0 1 10]);
            tc.verifyEqual(r(1, :), [1 3 21], 'AbsTol', 1e-12);
            tc.verifyEqual(v(1, :), [2 2 2], 'AbsTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tAnalyticGradientsMatchCentralDifferences(tc)
            % [PROPERTY] Eight digits is P-10's criterion; 10 is measured.
            %   The states include one ON AN AXIS and one far out, because
            %   an axis state makes several wrong gradients look right.
            sources = {gjToolbox.referenceTwoBody(tReference.Mu), ...
                gjToolbox.referenceJ2()};
            for s = 1:numel(sources)
                % PREPARED FIRST. accel() before prepare() is refused by the
                % interface, and rightly: a source that allowed it would be
                % one doing lazy initialisation.
                src = sources{s}.prepare(struct());
                for k = 1:numel(tReference.States)
                    r = tReference.States{k};
                    v = [1e2; 7.6e3; 3e2];
                    [Gr, ~] = src.gradient(0, r, v);
                    Fr = tReference.centralDifference( ...
                        @(x) src.accel(0, x, v), r);
                    relative = norm(Gr - Fr, 'fro') / norm(Fr, 'fro');
                    tc.verifyLessThan(relative, 1e-8, sprintf( ...
                        '%s at state %d: %.3g relative', class(src), k, ...
                        relative));
                end
            end
        end

        function tKeplerConvergesAtEveryTimeOfAnEccentricOrbit(tc)
            % [PROPERTY] No refusal anywhere on a valid elliptic orbit.
            %   ORACLE: existence and uniqueness - the universal Kepler
            %   residual is strictly increasing in chi (its derivative is
            %   |r| > 0), so a root exists for every dt and an oracle that
            %   refuses one is wrong, not cautious. Unguarded Newton cycled
            %   and refused 27 of these 301 times at e = 0.99 and 6 at
            %   e = 0.999; with the bracket it refuses none (decision D-267).
            %   THE ITERATION BOUND IS THE MEASURED WORST, 12 here, with one
            %   step of room: what it guards is a bisection that never hands
            %   back to Newton, which would read as thirty or more.
            mu = tReference.Mu;
            for e = [0.99 0.999]
                v0 = [0; sqrt(mu * (1 + e) / 7e6); 0];
                refused = 0;
                worst = 0;
                for dt = linspace(-3e5, 3e5, 301)
                    try
                        [~, ~, info] = gjToolbox.referenceKepler( ...
                            [7e6; 0; 0], v0, dt, mu);
                        worst = max(worst, info.Iterations);
                    catch
                        refused = refused + 1;
                    end
                end
                tc.verifyEqual(refused, 0, sprintf('e = %g: refusals', e));
                tc.verifyLessThanOrEqual(worst, 13, ...
                    sprintf('e = %g: Newton steps', e));
            end
        end

        function tKeplerConvergesOnAHyperbolaAwayFromPeriapsis(tc)
            % [PROPERTY] No refusal on an open orbit started off periapsis.
            %   ORACLE: existence and uniqueness of the root, as above. The
            %   hyperbolic starter added sigma0*sqrt(mu), in m^2/s, to a
            %   term in m^(1/2); from periapsis sigma0 = 0 hid it, and from
            %   80 % of the way to the asymptote, inbound or outbound, the
            %   oracle refused 15 of these 30 cases and took 15 to 34
            %   Newton steps on the rest (18 refused with the bracket of
            %   D-267 alone, so it is the starter). With the starter in consistent
            %   units it refuses none and takes 3 to 7 (decision D-268).
            %   The bound, 10, is that measured worst with three of room.
            mu = tReference.Mu;
            rp = 7e6;
            refused = 0;
            worst = 0;
            for e = [1.5 3 10]
                p = rp * (1 + e);
                h = sqrt(mu * p);
                for nu = [-0.8 0.8] * acos(-1 / e)
                    r0 = p / (1 + e * cos(nu)) * [cos(nu); sin(nu); 0];
                    v0 = mu / h * [-sin(nu); e + cos(nu); 0];
                    for dt = [-2.592e6 -1e6 -1e3 1e3 1e6]
                        try
                            [~, ~, info] = gjToolbox.referenceKepler( ...
                                r0, v0, dt, mu);
                            worst = max(worst, info.Iterations);
                        catch
                            refused = refused + 1;
                        end
                    end
                end
            end
            tc.verifyEqual(refused, 0, 'refusals on a valid hyperbola');
            tc.verifyLessThanOrEqual(worst, 10, 'Newton steps');
        end

        function tTwoBodyGradientIsSymmetric(tc)
            % [PROPERTY] Gr = d(-mu r/|r|^3)/dr is a Hessian, so symmetric.
            %   Asymmetry at 1e-12 would be invisible in an accuracy test
            %   and would break the symplecticity check downstream, which
            %   is the one that is asserted at 1e-12.
            src = gjToolbox.referenceTwoBody(tReference.Mu);
            for k = 1:numel(tReference.States)
                [Gr, Gv] = src.gradient(0, tReference.States{k}, ...
                    [1e2; 7.6e3; 3e2]);
                tc.verifyEqual(Gr, Gr.', 'AbsTol', 0);
                tc.verifyEqual(Gv, zeros(3), 'AbsTol', 0);
            end
        end

        function tSourcesAreVectorised(tc)
            % [PROPERTY] The batch equals N scalar calls, bitwise.
            %   These three are the reference for what Binding =
            %   "vectorized" means, and the force-model toolbox will
            %   pattern-match them, so the claim is asserted rather than
            %   asserted-in-the-help.
            sources = {gjToolbox.referenceOscillator(1), ...
                gjToolbox.referenceTwoBody(tReference.Mu), ...
                gjToolbox.referenceJ2()};
            R = [tReference.States{1:3}];
            V = 1e3 * [0.1 1 -2; 7.6 5 3; 0.3 -4 6];
            for s = 1:numel(sources)
                src = sources{s}.prepare(struct());
                batch = src.accel(0, R, V);
                for j = 1:3
                    tc.verifyEqual(batch(:, j), ...
                        src.accel(0, R(:, j), V(:, j)), 'AbsTol', 0, ...
                        sprintf('%s column %d', class(src), j));
                end
            end
        end

        function tJ2SecularRatesHaveTheRightSigns(tc)
            % [PROPERTY] A prograde orbit regresses; the critical
            %   inclination is where the apsides stop rotating.
            rates = gjToolbox.referenceJ2Secular(6.878e6, 0.001, ...
                deg2rad(51.6));
            tc.verifyLessThan(rates.RaanDot, 0);
            tc.verifyGreaterThan(rates.ArgPerigeeDot, 0);

            retrograde = gjToolbox.referenceJ2Secular(6.878e6, 0.001, ...
                deg2rad(120));
            tc.verifyGreaterThan(retrograde.RaanDot, 0);

            critical = gjToolbox.referenceJ2Secular(6.878e6, 0.001, ...
                acos(sqrt(1 / 5)));
            tc.verifyLessThan(abs(critical.ArgPerigeeDot), ...
                1e-6 * abs(rates.ArgPerigeeDot));
        end

        function tJ2SecularMagnitudeIsPlausible(tc)
            % [PROPERTY] A sun-synchronous orbit precesses one degree a day.
            %   The definition of sun-synchronous is a nodal rate of
            %   360 degrees per year, which is 0.9856 degrees per day, and
            %   it happens at about 98 degrees inclination for a 700 km
            %   orbit. A wrong factor of two or a wrong power of Re shows
            %   up here immediately.
            a = 6378136.3 + 700e3;
            rates = gjToolbox.referenceJ2Secular(a, 0.001, deg2rad(98.2));
            perDay = rad2deg(rates.RaanDot) * 86400;
            tc.verifyGreaterThan(perDay, 0.90);
            tc.verifyLessThan(perDay, 1.06);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tKeplerRefusesDegenerateInput(tc)
            % [CONTRACT] Every documented refusal.
            v0 = [0; 7.6e3; 0];
            tc.verifyError(@() gjToolbox.referenceKepler([0; 0], v0, 1), ...
                'gjToolbox:reference:size');
            tc.verifyError(@() gjToolbox.referenceKepler( ...
                [0; 0; 0], v0, 1), 'gjToolbox:reference:degenerate');
            tc.verifyError(@() gjToolbox.referenceKepler( ...
                [NaN; 0; 0], v0, 1), 'gjToolbox:reference:degenerate');
        end

        function tKeplerRefusesANonPositiveMu(tc)
            % [CONTRACT] mu <= 0, NaN or Inf is refused as mu, not solved.
            %   The same refusal gjToolbox.referenceTwoBody makes. A
            %   negative mu used to return a finite state silently, and zero
            %   or NaN came back as noConvergence, which blamed the
            %   iteration for an input with no orbit (decision D-269).
            r0 = [7e6; 0; 0];
            v0 = [0; 7.5e3; 0];
            for mu = [-tReference.Mu, 0, NaN, Inf]
                tc.verifyError(@() gjToolbox.referenceKepler(r0, v0, 60, ...
                    mu), 'gjToolbox:reference:mu', sprintf('mu = %g', mu));
            end
        end

        function tJ2FixtureConstantsArePinned(tc)
            % [CONTRACT] The default mu, Re and J2, to the last bit.
            %   A J2 changed by 1e-6 relative passed the whole gate (numerics
            %   review of 45478e1, finding L-003): every J2 test compares the
            %   fixture with itself or with a converged run of itself, and
            %   the secular-rate tests are 1e-3 truths. So the defaults are
            %   pinned here against literals, bitwise, in the source and in
            %   referenceJ2Secular, which must use the same set (decision
            %   D-272). THE LITERALS AND WHERE THEY COME FROM:
            %     mu = 3.986004418e14 m^3/s^2, IERS Conventions (2010),
            %       table 1.1, GM of the Earth;
            %     J2 = 1.0826359e-3, the same table's dynamical form factor,
            %       zero tide;
            %     Re = 6378136.6 m, the same table's a_E, zero tide.
            %   One set from one table (decision D-297). Until that decision
            %   Re was EGM2008's 6378136.3 m and the help credited J2 to
            %   EGM2008, whose own J2 differs (review S-002).
            mu = 3.986004418e14;
            Re = 6378136.6;
            J2 = 1.0826359e-3;
            pinned = gjToolbox.referenceJ2(mu, Re, J2).prepare(struct());
            fixture = gjToolbox.referenceJ2().prepare(struct());
            R = [6878e3 1234e3 -2345e3; 1e3 2e3 6.9e6; 4e7 -3e7 1e7].';
            % The acceleration sees mu and the product J2 Re^2, and a
            % bitwise match at three unrelated states pins both.
            tc.verifyEqual(fixture.accel(0, R, zeros(3)), ...
                pinned.accel(0, R, zeros(3)), 'AbsTol', 0);
            tc.verifyEqual(gjToolbox.referenceJ2Secular(6878e3, 0.001, 1), ...
                gjToolbox.referenceJ2Secular(6878e3, 0.001, 1, mu, Re, J2));
        end

        function tKeplerRefusesAnUnconvergedAnswer(tc)
            % [CONTRACT] An oracle never returns something it did not solve.
            [r0, v0] = tReference.initialState(0.9);
            tc.verifyError(@() gjToolbox.referenceKepler(r0, v0, 3600, ...
                tReference.Mu, MaxIter = 1), ...
                'gjToolbox:reference:noConvergence');
        end

        function tReferenceConstantsAreRefusedWhenAbsurd(tc)
            % [CONTRACT] mu and Re must be positive; omega must be finite.
            tc.verifyError(@() gjToolbox.referenceTwoBody(-1), ...
                'gjToolbox:reference:mu');
            tc.verifyError(@() gjToolbox.referenceJ2(1, -1, 0), ...
                'gjToolbox:reference:mu');
            tc.verifyError(@() gjToolbox.referenceOscillator([]), ...
                'gjToolbox:reference:omega');
            tc.verifyError(@() gjToolbox.referenceOscillator(Inf), ...
                'gjToolbox:reference:omega');
            tc.verifyError(@() gjToolbox.referenceJ2Secular(-1, 0, 0), ...
                'gjToolbox:reference:elements');
            tc.verifyError(@() gjToolbox.referenceJ2Secular(7e6, 1.5, 0), ...
                'gjToolbox:reference:elements');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tKeplerArgumentReductionBoundsTheIteration(tc)
            % [UNIT] A thirty-day arc must not cost more Newton steps
            %   than a short one.
            %   Without the reduction the universal anomaly passes 1e5 and
            %   Newton starts a whole revolution from the answer. The bound
            %   is the evidence that the reduction works.
            [r0, v0] = tReference.initialState(0.9);
            [~, ~, short] = gjToolbox.referenceKepler(r0, v0, 60, ...
                tReference.Mu);
            [~, ~, long] = gjToolbox.referenceKepler(r0, v0, ...
                30 * 86400, tReference.Mu);
            tc.verifyLessThanOrEqual(long.Iterations, ...
                max(short.Iterations, 8));
            % THE COUNT IS DERIVED, NOT GUESSED. It used to demand more
            % than 100 revolutions, which is simply the wrong arithmetic:
            % e = 0.9 from a 6878 km perigee has a = 68.78 Mm and a period
            % of 1.79e5 s, so thirty days is fourteen revolutions and not
            % a hundred. The claim worth making is that the reduction
            % removed exactly the whole revolutions that are there.
            a = 6.878e6 / (1 - 0.9);
            period = 2 * pi * sqrt(a ^ 3 / tReference.Mu);
            % ROUND, the nearest whole period, is what the reduction
            % removes (decision D-266); here 14.44 periods, so 14.
            tc.verifyEqual(long.Revolutions, round(30 * 86400 / period));
            tc.verifyGreaterThan(long.Revolutions, 1, ...
                'the reduction never fired, so this proves nothing');
        end

        function tKeplerZeroTimeIsTheIdentity(tc)
            % [UNIT] dt = 0 returns the input, bit for bit.
            [r0, v0] = tReference.initialState(0.1);
            [r, v] = gjToolbox.referenceKepler(r0, v0, 0, tReference.Mu);
            tc.verifyEqual(r, r0, 'AbsTol', 0);
            tc.verifyEqual(v, v0, 'AbsTol', 0);
        end

        function tInvariantsReportEccentricityFromTheVector(tc)
            % [UNIT] The near-circular case, where the energy form fails.
            [r0, v0] = tReference.initialState(0);
            [r, v] = gjToolbox.referenceKepler(r0, v0, 0:600:6000, ...
                tReference.Mu);
            inv = gjToolbox.referenceInvariants(r, v, tReference.Mu);
            tc.verifyLessThan(max(inv.Eccentricity), 1e-12);
            tc.verifyEqual(mean(inv.SemiMajorAxis), 6.878e6, ...
                'RelTol', 1e-12);
        end
    end

    % =====================================================================
    methods (Static)

        function [r0, v0] = initialState(e)
            %INITIALSTATE A state at perigee with the requested eccentricity.
            %   e = 1.5 gives a hyperbola, which is a supported case and
            %   not an error - the universal formulation is chosen exactly
            %   so that the open cases are not special cases of the code.
            rp = 6.878e6;
            r0 = [rp; 0; 0];
            v0 = [0; sqrt(tReference.Mu / rp * (1 + e)); 0];
        end

        function G = centralDifference(accel, r)
            %CENTRALDIFFERENCE The same rule gjToolbox.Dynamics validates
            %   with, so a disagreement here means the gradient and not the
            %   differencing.
            n = numel(r);
            step = nthroot(eps, 3);
            G = zeros(n);
            for j = 1:n
                h = step * max(abs(r(j)), norm(r) / n);
                rp = r;
                rm = r;
                rp(j) = rp(j) + h;
                rm(j) = rm(j) - h;
                G(:, j) = (accel(rp) - accel(rm)) / (2 * h);
            end
        end
    end
end
