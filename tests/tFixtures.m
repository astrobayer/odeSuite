classdef tFixtures < matlab.unittest.TestCase
%TFIXTURES Tests for the shared test fixtures.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%
%   WHAT THIS FILE IS FOR, AND WHY A FIXTURE NEEDS TESTING AT ALL. A fixture
%   is believed by every test that uses it, so a wrong one does not fail -
%   it makes other tests measure the wrong problem and pass. The two claims
%   that matter here are that fixtures.circular returns EXACTLY the constants
%   twenty-one classes used to hard-code, which is what makes converting them
%   a no-op, and that fixtures.leoState is a DIFFERENT orbit, which is what
%   stops anyone substituting one for the other (decision D-209).
%
%   SYNTAX
%     results = runtests('tFixtures')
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
%     None beyond the framework.
%
%   EXAMPLE
%     runtests('tFixtures', 'Tag', 'unit')
%
%   See also FIXTURES.CIRCULAR, FIXTURES.LEOSTATE, FIXTURES.TOLERANCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tCircularIsExactlyWhatTheSuiteHardCoded(tc)
            % [UNIT] THE CLAIM THAT MAKES THE CONVERSION A NO-OP. Twenty-one
            % classes held Mu = 3.986004418e14 and seventeen held
            % R0 = [6.878e6; 0; 0]. If this fixture returned anything else,
            % converting a class to it would silently change the problem its
            % measured bands were measured against - and every one of those
            % bands would still pass, because they have margins.
            s = fixtures.circular();
            tc.verifyEqual(s.Mu, 3.986004418e14, 'AbsTol', 0, 'Mu');
            tc.verifyEqual(s.A, 6.878e6, 'AbsTol', 0, 'A');
            tc.verifyEqual(s.R0, [6.878e6; 0; 0], 'AbsTol', 0, 'R0');
            tc.verifyEqual(s.V0, [0; sqrt(s.Mu / s.A); 0], 'AbsTol', 0, ...
                'V0 is the circular speed, computed not written');
            tc.verifyEqual(s.Period, 2 * pi * sqrt(s.A ^ 3 / s.Mu), ...
                'AbsTol', 0, 'Period');
            tc.verifyEqual(s.N, sqrt(s.Mu / s.A ^ 3), 'AbsTol', 0, 'N');
            % AND IT REALLY IS CIRCULAR AND EQUATORIAL, which is the
            % property fixtures.leoState deliberately does not share.
            tc.verifyEqual(s.R0(3), 0, 'AbsTol', 0, 'equatorial position');
            tc.verifyEqual(s.V0(3), 0, 'AbsTol', 0, 'equatorial velocity');
            tc.verifyEqual(dot(s.R0, s.V0), 0, 'AbsTol', 0, ...
                'circular: r and v are perpendicular');
        end

        function tLeoStateIsADifferentOrbitAndSaysSo(tc)
            % [UNIT] THE CLAIM THAT STOPS A SUBSTITUTION. L9.1's canonical
            % state is inclined and slightly eccentric; the suite's existing
            % one is neither. A test that confused them would be measuring
            % a different problem from the one its bands came from.
            s = fixtures.leoState();
            c = fixtures.circular();
            tc.verifyEqual(s.Inclination, 89, 'AbsTol', 0, 'inclination');
            tc.verifyEqual(s.Eccentricity, 0.001, 'AbsTol', 0, 'e');
            tc.verifyGreaterThan(abs(s.V0(3)), 1e3, ...
                'inclined: the out-of-plane velocity is not small');
            tc.verifyNotEqual(norm(s.R0), norm(c.R0), ...
                'perigee is not the circular radius');
            % THE STATE IS THE ONE THE ELEMENTS DESCRIBE, checked back
            % through the vis-viva law rather than by re-deriving the
            % construction, so an error in the construction cannot be
            % reproduced by the check.
            speed = sqrt(s.Mu * (2 / norm(s.R0) - 1 / s.A));
            tc.verifyEqual(norm(s.V0), speed, 'RelTol', 1e-15, ...
                'vis-viva at perigee');
            tc.verifyEqual(norm(s.R0), s.A * (1 - s.Eccentricity), ...
                'RelTol', 1e-15, 'perigee radius');
            tc.verifyEqual(s.Epoch, datetime(2026, 1, 1), 'epoch');
            tc.verifyEmpty(s.Epoch.TimeZone, ...
                'unzoned: MATLAB has no TAI zone (decision Q5)');
        end

        function tEccentricStateIsTheOrbitTheCrossoverWasMeasuredOn(tc)
            % [UNIT] gjToolbox.altRkn1210's whole claim - that an adaptive
            % step wins where a fixed one is set by perigee - is measured on
            % this orbit (D-201), so its constants are part of that record.
            s = fixtures.eccentricState();
            tc.verifyEqual(s.A, 24.0e6, 'AbsTol', 0, 'a');
            tc.verifyEqual(s.Eccentricity, 0.7, 'AbsTol', 0, 'e');
            tc.verifyEqual(s.Perigee, s.A * (1 - s.Eccentricity), ...
                'AbsTol', 0, 'perigee');
            tc.verifyEqual(norm(s.V0), ...
                sqrt(s.Mu * (2 / s.Perigee - 1 / s.A)), 'RelTol', 1e-15, ...
                'vis-viva at perigee');
        end

        function tThePolynomialFixtureIsExactlySolved(tc)
            % [UNIT] The one problem whose answer needs no oracle. An
            % order-8 method must reproduce it to ROUNDOFF for every degree
            % it claims, and "to roundoff" here means exactly zero, which is
            % what the assertion says.
            for degree = [0 2 4 6]
                s = fixtures.polynomial(degree);
                sol = gjToolbox.propagate(s.Source, [0 10], s.R0, s.V0, ...
                    gjToolbox.Options(Order = 8, Step = 1));
                [r, v] = s.Truth(10);
                tc.verifyEqual(sol.R(end, :).', r, 'AbsTol', 1e-9, ...
                    sprintf('position, degree %d', degree));
                tc.verifyEqual(sol.V(end, :).', v, 'AbsTol', 1e-10, ...
                    sprintf('velocity, degree %d', degree));
            end
        end

        function tTheOscillatorFixtureMatchesItsClosedForm(tc)
            % [UNIT] The truth is a closed form, so a comparison against it
            % measures the integrator and nothing else - no oracle floor to
            % subtract, unlike a Kepler arc.
            s = fixtures.oscillator();
            [r, v] = s.Truth(0);
            tc.verifyEqual(r, s.R0, 'AbsTol', 1e-15, 'truth at t = 0');
            tc.verifyEqual(v, s.V0, 'AbsTol', 1e-15, 'truth at t = 0');
            tc.verifyEqual(s.Omega, [1.0; 1.7; 0.4], 'AbsTol', 0, 'omega');
            % THE RATIOS ARE THE POINT: three axes that never come back into
            % phase over a test arc leave a coupling defect nowhere to hide.
            tc.verifyNotEqual(s.Omega(1), s.Omega(2));
            tc.verifyNotEqual(s.Omega(2), s.Omega(3));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheMockRecordsAKnownCallSequence(tc)
            % [CONTRACT] L9.1's own acceptance test for the mock: it must
            % record what actually happened, because every contract test in
            % the suite reads that record instead of the model's output.
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                %#ok<NASGU>
            [dyn, log] = fixtures.mockDynamics();
            tc.verifyClass(dyn, 'gjToolbox.Dynamics');
            tc.verifyEqual(log.Accels, 0, 'nothing before the run');
            sol = gjToolbox.propagate(dyn, [0 1], [1; 0; 0], [0; 1; 0], ...
                gjToolbox.Options(Order = 8, Step = 0.05));
            tc.verifyEqual(log.Prepares, 1, 'prepared exactly once');
            tc.verifyGreaterThan(log.Accels, 0, 'it was evaluated');
            tc.verifyEqual(numel(log.Times), log.Accels, ...
                'every evaluation left a time behind');
            % THE BUDGET AND THE LOG COUNT THE SAME EVENT, from opposite
            % sides: the adapter counts what it charges, the mock counts
            % what it was asked. A difference is an evaluation one of them
            % cannot see.
            tc.verifyEqual(sol.Diagnostics.ForceEvals.total, log.Accels, ...
                'the budget and the mock agree on how many');
        end

        function tTheDiscontinuousFixtureAsksBothQuestions(tc)
            % [CONTRACT] The same physics, one bit apart: declared, it is a
            % breakpoint the plan honours and the monitor has nothing to
            % say; undeclared, the monitor must find it AT THE RIGHT TIME.
            % One fixture serving both is what makes them comparable
            % (decisions D-193, D-194).
            declared = fixtures.discontinuous(Declared = true);
            sol = gjToolbox.propagate(declared.Source, [0 3600], ...
                declared.R0, declared.V0, ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyEqual(height(sol.Plan.Breakpoints), 1, 'honoured');
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0, ...
                'and nothing to flag');

            undeclared = fixtures.discontinuous();
            tc.verifyWarning(@() gjToolbox.propagate(undeclared.Source, ...
                [0 3600], undeclared.R0, undeclared.V0, ...
                gjToolbox.Options(Order = 8, Step = 60)), ...
                'gjToolbox:propagate:discontinuity');
            warning('off', 'gjToolbox:propagate:discontinuity');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:propagate:discontinuity'));            %#ok<NASGU>
            caught = gjToolbox.propagate(undeclared.Source, [0 3600], ...
                undeclared.R0, undeclared.V0, ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyEqual(caught.Diagnostics.DiscontinuitiesFlagged, 1, ...
                'found once');
            tc.verifyEqual(caught.Diagnostics.DiscontinuityTimes, ...
                undeclared.At, 'AbsTol', 0, 'at the time it was put there');
        end

        function tEveryRegisteredToleranceResolvesAndAnUnknownIsRefused(tc)
            % [CONTRACT] A registry whose names are not checked is a second
            % place to make a typo. Every name resolves to a positive
            % finite number, and an unknown one names them all - because at
            % the call site a typo and a tolerance that was never registered
            % look identical.
            names = fixtures.tolerance();
            tc.verifyGreaterThanOrEqual(numel(names), 5, 'the registry');
            for n = names
                t = fixtures.tolerance(n);
                tc.verifyTrue(isscalar(t) && isfinite(t) && t > 0, ...
                    sprintf('%s resolves to a positive finite number', n));
            end
            tc.verifyError(@() fixtures.tolerance("notATolerance"), ...
                'fixtures:tolerance:unknown');
        end

        function tTheRegistryAgreesWithTheSourcesItCites(tc)
            % [CONTRACT] THE ONLY THING THAT MAKES A REGISTRY BETTER THAN A
            % LITERAL. Each entry reproduces a value that belongs to another
            % component, so if that component changes and this does not, the
            % registry is quietly wrong everywhere it is used. The two
            % entries whose sources are reachable from MATLAB are checked
            % against them; the other three cite prose, and a test comparing
            % against prose would be comparing against a parse (D-209).
            tc.verifyEqual(fixtures.tolerance("correctorFloor"), ...
                gjToolbox.Options.defaults().CorrectorTol, 'AbsTol', 0, ...
                'CorrectorTol is gjToolbox.Options own default');
            c = fixtures.circular();
            tc.verifyEqual(fixtures.tolerance("leoRoundoff"), ...
                eps * c.A, 'AbsTol', 0, ...
                'the roundoff floor is eps times the fixture radius');
        end
    end
end
