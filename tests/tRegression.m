classdef tRegression < matlab.unittest.TestCase
%TREGRESSION The frozen answers of component L9.6.
%   Class map (every test declares its class in its own H1 comment):
%     [REGRESSION]  an answer this toolbox produced before and must keep
%                   producing
%
%   WHAT A FROZEN FIXTURE IS FOR, AND WHY THESE ARE EXACT. Every other class
%   in this suite asserts a PROPERTY: an order, a bound, an identity. A
%   property test passes for a whole family of answers, so a change that
%   moves the answer while keeping the property is invisible to all of them.
%   These hold the ANSWER ITSELF, and they are the only tests that fail when
%   the toolbox starts producing a different one for a reason nobody chose.
%
%   THE VALUES ARE HELD TO A ROUNDOFF BAND, AND BOTH ITS EDGES ARE MEASURED
%   (decision D-244, which amends D-220). On ONE machine every answer is
%   reproducible to the bit, in one session and across CLEAR CLASSES. On
%   another CPU it is not: MKL picks its kernels, and with them the
%   summation order, by CPU, and a second Windows host on the same MATLAB
%   release moved the one-day position by 1.35e-7 m. So each band sits
%   between two measurements: above what a different CPU does to the same
%   code, and below the smallest deliberate change tried (another Startup,
%   another Order). Each test names both numbers beside its band.
%
%   WHEN ONE OF THESE FAILS, READ THE DIAGNOSTIC BEFORE TOUCHING THE NUMBER.
%   It prints what changed and by how much, and says what the procedure is:
%   a deliberate change gets a CHANGELOG entry naming it, and only then does
%   the frozen value move. Editing the number to make the test green is the
%   one response that destroys the instrument.
%
%   SYNTAX
%     results = runtests('tRegression')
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
%     The frozen values are held as literals in this file rather than in a
%     .mat: a number a reviewer can see in the diff is a number a reviewer
%     can question, and a binary fixture changes silently in a pull request.
%
%   EXAMPLE
%     runtests('tRegression', 'Tag', 'regression')
%
%   See also TEXTERNAL, FIXTURES.PUBLISHEDGJ8, TCOEFFICIENTPROPERTIES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-17 11:00 UTC by Claude (Anthropic).

    properties (Constant)
        % THE PROCEDURE, IN ONE PLACE, so every diagnostic below says the
        % same thing and none of them has to remember it.
        Procedure = ['If this change was deliberate, add a CHANGELOG.md ' ...
            'entry naming what moved and why, and update the frozen value ' ...
            'in the same commit. If it was not, the toolbox is producing ' ...
            'a different answer than it did and nobody asked it to.']
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    methods (Static)
        function d = drifted(tc, got, want, band, what)
            %DRIFTED Report a frozen value that moved past its band.
            %   The distance is the 2-norm of the difference, so a vector
            %   is judged as one point and not component by component.
            d = norm(got(:) - want(:));
            tc.verifyLessThanOrEqual(d, band, sprintf( ...
                ['%s moved by %.4g, band %.4g: frozen %.17g, ' ...
                 'now %.17g.\n%s'], ...
                what, d, band, want(1), got(1), tRegression.Procedure));
        end

        function b = trajectoryBand(steps, want)
            %TRAJECTORYBAND One eps per step, relative to the frozen size.
            %   The scale of a roundoff difference that a change of
            %   summation order can leave after STEPS steps. The tests
            %   that use it name its distance from both measurements.
            b = steps * eps * norm(want);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'regression'})

        function tTheOneDayLeoArcIsTheOneItWas(tc)
            % [REGRESSION] The frozen one-day arc. Order 8, h = 60 s, the
            % shared LEO fixture, 1440 steps.
            %
            % BAND: 1440 steps x eps x |R|, 2.2e-6 m, and 2.4e-9 m/s on V.
            % A second CPU moved R by 1.35e-7 m and V by 1.4e-10 m/s (16 and
            % 17 x inside); Startup = "onesided" moves them by 4.1e-5 m and
            % 4.6e-8 m/s, Order = 10 by 1.9e-5 m and 2.2e-8 m/s (9 x
            % outside). A one-ulp nudge to R0 moves R by 5.3e-7 m: inside,
            % as roundoff should be. The component text allows 1e-9 m
            % relative to nothing; that would fail on a second CPU.
            s = fixtures.leoState();
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 86400], s.R0, s.V0, gjToolbox.Options(Order = 8, ...
                Step = 60, OutputSelection = "final"));
            R = [1282952.4351841456 117907.99265364367 6754944.3750871113];
            V = [-7479.0291494739986 24.919814386429955 1427.6552100442175];
            tRegression.drifted(tc, sol.R(end, :), R, ...
                tRegression.trajectoryBand(1440, R), ...
                'the one-day arc final position');
            tRegression.drifted(tc, sol.V(end, :), V, ...
                tRegression.trajectoryBand(1440, V), ...
                'the one-day arc final velocity');
        end

        function tTheFiveDayEnergyHistoryIsTheOneItWas(tc)
            % [REGRESSION] The five-day energy drift, frozen at its worst.
            %
            % THE MAXIMUM AND NOT THE WHOLE HISTORY, deliberately. Freezing
            % 7201 numbers would fail on a change to the OUTPUT POLICY as
            % readily as on a change to the arithmetic, and the failure would
            % not say which. The worst drift is one number that moves when
            % the integration moves and stays put when only the reporting
            % does.
            s = fixtures.leoState();
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 432000], s.R0, s.V0, gjToolbox.Options(Order = 8, ...
                Step = 60, OutputSelection = "all"));
            E = 0.5 * sum(sol.V .^ 2, 2) - s.Mu ./ vecnorm(sol.R, 2, 2);
            drift = max(abs((E - E(1)) / abs(E(1))));
            tc.verifyEqual(numel(sol.T), 7201, sprintf( ...
                'the five-day arc should have 7201 nodes, has %d.\n%s', ...
                numel(sol.T), tRegression.Procedure));
            % BAND: 32 eps, 7.1e-15, in the same relative-energy units as
            % the drift. NOT a band relative to the drift: the drift is
            % itself roundoff, so its last digits are what a CPU changes.
            % A second CPU moved it by 1.03e-15 (7 x inside); Startup =
            % "onesided" moves it by 4.3e-14 (6 x outside).
            tRegression.drifted(tc, drift, 1.8962977648365985e-13, ...
                32 * eps, 'the five-day worst energy drift');
        end

        function tTheStateTransitionMatrixAtOneOrbitIsTheOneItWas(tc)
            % [REGRESSION] The STM after exactly one orbit, frozen through
            % two scalars that depend on every entry.
            %
            % THE DETERMINANT AND THE CONDITION NUMBER, not the 36 entries.
            % det is 1 for an exact Hamiltonian flow, so its departure from 1
            % - measured 7.25e-12 - is the accumulated numerical error of the
            % whole variational integration in one number. cond catches a
            % change that leaves det alone, which a pure rotation of the
            % error would. Freezing 36 entries would catch the same things
            % and produce a diagnostic nobody reads.
            %
            % THE STEP DIVIDES THE PERIOD EXACTLY, 94 of them. The grid
            % refuses a span that is not a whole number of steps and names
            % two that would work, which is where this one came from.
            s = fixtures.leoState();
            h = s.Period / 94;
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(s.Mu), ...
                [0 s.Period], s.R0, s.V0, gjToolbox.Options(Order = 8, ...
                Step = h, Variational = "stm", OutputSelection = "all"));
            P = sol.stm(0, s.Period);
            tc.verifyEqual(size(P), [6 6], sprintf( ...
                'the STM should be 6 by 6.\n%s', tRegression.Procedure));
            % BAND: 64 eps, 1.4e-14, against a departure from 1 of 7.25e-12.
            % A second CPU moved det by 1.78e-15, 8 eps (8 x inside); Order =
            % 10 moves it by 7.4e-12 and Startup = "onesided" by 1.1e-11
            % (over 500 x outside).
            tRegression.drifted(tc, det(P), 0.99999999999274769, ...
                64 * eps, 'the one-orbit STM determinant');
        end

        function tTheCarriedParameterPathIsTheOneItWas(tc)
            % [REGRESSION] A run with Variational = "stm+params", BECAUSE
            % THAT IS THE PATH MOST LIKELY TO BREAK SILENTLY, and the
            % component text says so in as many words. It carries columns
            % that open and close during the arc, it restarts at every
            % window edge, and none of its numbers appear in the trajectory
            % a user reads - so an error in it survives every test that
            % looks at the orbit.
            %
            % FROZEN THROUGH THE COLUMN COUNT AND THE FINAL POSITION, which
            % between them cover the schedule and the integration. A change
            % to which parameters are carried moves the first; a change to
            % the arithmetic moves the second.
            mu = 3.986004418e14;
            src = bucketDynamicsSource(Buckets = 4, Seconds = 900, ...
                Only = 0, Mu = mu);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            sol = gjToolbox.propagate(dyn, [0 3600], [6.878e6; 0; 0], ...
                [0; sqrt(mu / 6.878e6); 0], gjToolbox.Options(Order = 8, ...
                Step = 60, Startup = "onesided", ...
                Variational = "stm+params", OutputSelection = "all"));
            tc.verifyEqual(size(sol.RColumns, 2), 10, sprintf( ...
                ['the carried column count should be 10, is %d.\n%s'], ...
                size(sol.RColumns, 2), tRegression.Procedure));
            tc.verifyEqual(numel(sol.T), 61, sprintf( ...
                'the node count should be 61, is %d.\n%s', ...
                numel(sol.T), tRegression.Procedure));
            % BAND: 60 steps x eps x the frozen size - 9.4e-9 on the block,
            % 9.2e-8 m on R. A second CPU left the block bitwise and moved R
            % by 1.35e-8 m (7 x inside); Order = 10 moves the block by
            % 1.0e-5 and R by 7.6e-7 m (8 x outside).
            Y = sol.RColumns(:, :, end);
            block = 709306.76791924704;
            R = [-4575696.9124556175 -5135161.3183371946 0];
            tRegression.drifted(tc, norm(reshape(Y(:, 8:10), [], 1)), ...
                block, tRegression.trajectoryBand(60, block), ...
                'the carried parameter block at the last node');
            tRegression.drifted(tc, sol.R(end, :), R, ...
                tRegression.trajectoryBand(60, R), ...
                'the stm+params final position');
        end

        function tTheProcedureIsWhereTheDiagnosticsSayItIs(tc)
            % [REGRESSION] The instruction every diagnostic above prints
            % points at CHANGELOG.md. If that file were renamed or removed
            % the instruction would send the next reader nowhere, and the
            % failure they are reading would be the worst moment to discover
            % it.
            here = fileparts(mfilename('fullpath'));
            tc.verifyTrue(isfile(fullfile(fileparts(here), 'CHANGELOG.md')), ...
                'the frozen-fixture procedure names CHANGELOG.md');
            tc.verifyTrue(contains(tRegression.Procedure, 'CHANGELOG.md'), ...
                'and the procedure must actually name it');
        end
    end
end
