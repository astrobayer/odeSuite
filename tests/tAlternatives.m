classdef tAlternatives < matlab.unittest.TestCase
%TALTERNATIVES The L8 acceptance gate: substitutability and the crossovers.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%
%   WHAT THIS FILE IS FOR. L8's gate text is one sentence: "All alternatives
%   are drop-in substitutable (except stormerCowell, deliberately excluded);
%   irkGauss is symplectic to 1e-14; work-precision crossovers measured and
%   documented." The middle clause is tIrkGauss's (decision D-203). The other
%   two are here, and they are ASSERTED rather than recorded, because a gate
%   sentence that no test re-checks is true only on the day it was written.
%
%   MEASURING IT BEFORE WRITING IT FOUND IT FALSE. gjToolbox.altMcpi put its
%   Chebyshev degree in Solution.Coefficients.Order, which is the field
%   gjToolbox.Solution.eval builds the Gauss-Jackson stencil from - so eval
%   refused on a DEFAULT run. Decision D-207 has the fix and the reasoning;
%   what matters here is that the sweeps below cover the settings that broke
%   it, because the defect was invisible at the one setting the per-component
%   tests happened to use.
%
%   THE CROSSOVERS COME FROM gjToolbox.workPrecision, not from a second
%   comparison written here. That function drives every method through one
%   gjToolbox.Budget, so both halves of a ratio are counted by the same
%   instrument, and it refuses to extrapolate across the roundoff bend. The
%   alternatives join it through Custom, which its own error message reserves
%   for exactly them.
%
%   MEASURED ON TIER A, one circular LEO day, force evaluations to reach a
%   stated accuracy - the only comparison that survives a change of machine:
%
%     series            1e-3 m     1e-5 m
%     GJ-8                2087       3230
%     rkn1210             2464       3460
%     mcpi                8361       8795
%     irk-gauss          16597      20091
%
%   AND THAT TABLE CORRECTS A NUMBER THIS TOOLBOX WAS ABOUT TO BELIEVE.
%   gjToolbox.altMcpi's help headlines 8.59x the summed kernel's cost, which
%   is a FIXED-SETTING ratio: one MCPI configuration against one GJ-8
%   configuration, at accuracies that differ by 2.6x. At EQUAL ACCURACY it is
%   2.7x. Both are true and they answer different questions; the help now
%   says which is which (decision D-208).
%
%   SYNTAX
%     results = runtests('tAlternatives')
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
%     The substitutable set is gjToolbox.propagate, altIrkGauss, altRkn1210
%     and altMcpi. gjToolbox.altStormerCowell is excluded BY NAME and the
%     exclusion is asserted, so that "deliberately excluded" is something the
%     suite states rather than something a gate text claims.
%
%   EXAMPLE
%     runtests('tAlternatives', 'Tag', 'contract')
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.ALTRKN1210, GJTOOLBOX.ALTMCPI,
%   GJTOOLBOX.ALTIRKGAUSS, GJTOOLBOX.WORKPRECISION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 06:40 UTC by Claude (Anthropic).

    properties (Constant)
        % FROM tests/+fixtures (decision D-209).
        Mu = fixtures.circular().Mu;
        A = fixtures.circular().A;
        R0 = fixtures.circular().R0;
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

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEverySubstitutableIntegratorReturnsTheSameThing(tc)
            % [CONTRACT] L8's gate clause and L9.3 item 4, asserted: the same
            % inputs, a gjToolbox.Solution out, and the same methods
            % responding with the same shapes.
            %
            % THE ARC IS FINE-STEPPED ON PURPOSE. eval builds the
            % Gauss-Jackson stencil from M rows, so a three-node arc cannot
            % be evaluated from ANY integrator - that precondition belongs to
            % the interpolant and not to any method, and a gate that used a
            % coarse arc would report a shared limitation as a failure.
            runs = tAlternatives.substitutable();
            for k = 1:numel(runs)
                name = runs(k).Name;
                sol = runs(k).Run();
                tc.verifyClass(sol, 'gjToolbox.Solution', name);
                tc.verifyEqual(height(sol.R), 21, name + ": rows");
                tc.verifyEqual(sol.Nodes(:).', 0:20, name + ": nodes");
                tc.verifySize(sol.T, [21 1], name + ": T");
                tc.verifySize(sol.R, [21 3], name + ": R");
                tc.verifySize(sol.V, [21 3], name + ": V");
                tc.verifySize(sol.A, [21 3], name + ": A");
                % THE ONE NAMED EXCEPTION (decision D-303, amending D-207):
                % a Chebyshev-Picard solution refuses eval, because the
                % stencil through its segment boundaries is not its
                % interpolant; it answers through Options.OutputTimes.
                if string(sol.Sums.Formulation) == "picard"
                    tc.verifyError(@() sol.eval(630), ...
                        'gjToolbox:solution:formulation', name + ": eval");
                else
                    [r, v, a] = sol.eval(630);
                    tc.verifySize(r, [1 3], name + ": eval r");
                    tc.verifySize(v, [1 3], name + ": eval v");
                    tc.verifySize(a, [1 3], name + ": eval a");
                end
                text = evalc('sol.report()');
                tc.verifyNotEmpty(text, name + ": report");
                tc.verifyGreaterThan( ...
                    sol.Diagnostics.ForceEvals.total, 0, name + ": budget");
            end
        end

        function tTheyAllAgreeOnTheSameArc(tc)
            % [CONTRACT] Substitutable means the answers are interchangeable,
            % not merely the shapes. Every one of them against the exact
            % circular orbit over 1200 s, at the settings the shape test
            % uses: the worst is 1.2e-07 m, so the band is 1e-4 m, which no
            % integrator that had actually gone wrong could slip through.
            runs = tAlternatives.substitutable();
            truth = gjToolbox.referenceKepler(tAlternatives.R0, ...
                tAlternatives.velocity(), 1200, tAlternatives.Mu);
            for k = 1:numel(runs)
                sol = runs(k).Run();
                err = norm(sol.R(end, :).' - truth(:));
                tc.verifyLessThan(err, 1e-4, sprintf( ...
                    '%s: %.3e m after 1200 s', runs(k).Name, err));
            end
        end

        function tTheExcludedOneIsExcludedByName(tc)
            % [CONTRACT] "Deliberately excluded" is a claim, so the suite
            % makes it rather than the gate text asserting it.
            % gjToolbox.altStormerCowell IS a Solution-returning integrator
            % and it IS in tSolution's shared list - what it is not is
            % substitutable, because it refuses the features the others
            % implement. The exclusion is therefore about the OPTIONS it
            % refuses, and that is what is asserted.
            sc = @(o) gjToolbox.altStormerCowell(gjToolbox.referenceTwoBody( ...
                tAlternatives.Mu), [0 1200], tAlternatives.R0, ...
                tAlternatives.velocity(), o);
            base = gjToolbox.Options('Order', 8, 'Step', 60);
            tc.verifyClass(sc(base), 'gjToolbox.Solution', ...
                'it still returns the shared type');
            tc.verifyError(@() sc(gjToolbox.Options(base, ...
                'Variational', "stm")), ...
                'gjToolbox:altStormerCowell:unsupported', 'variational');
            tc.verifyError(@() sc(gjToolbox.Options(base, ...
                'Events', @(t, r, v) r(1))), ...
                'gjToolbox:altStormerCowell:unsupported', 'events');
        end

        function tTheOneDocumentedExceptionIsAssertedAsAnException(tc)
            % [CONTRACT] gjToolbox.altIrkGauss at s = 8 reports order 16, and
            % eval cannot build a Gauss-Jackson stencil above 14, so it
            % refuses - deliberately, with its own identifier, and
            % tIrkGauss.tEvalRefusesAnOrderTheStencilCannotBeBuiltFor owns
            % that claim.
            %
            % IT IS ASSERTED HERE TOO, AND THAT IS THE POINT OF A GATE. A
            % gate that quietly narrowed its own claim - "substitutable,
            % except where it is not" - would be worth nothing. This names
            % the exception, so the sentence "all alternatives are drop-in
            % substitutable" is read against something exact (decision
            % D-207).
            [~, orderMax] = gjToolbox.orderRange();
            model = gjToolbox.referenceTwoBody(tAlternatives.Mu);
            o = gjToolbox.Options('Order', 8, 'Step', 60);
            for s = 2:8
                sol = gjToolbox.altIrkGauss(model, [0 1200], ...
                    tAlternatives.R0, tAlternatives.velocity(), o, Stages = s);
                if sol.Coefficients.Order <= orderMax
                    tc.verifySize(sol.eval(630), [1 3], sprintf( ...
                        's = %d evaluates', s));
                else
                    tc.verifyError(@() sol.eval(630), ...
                        'gjToolbox:solution:formulation', sprintf( ...
                        's = %d refuses, by name', s));
                end
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tTheCrossoversAreWhereTheyAreMeasured(tc)
            % [COST] L8's third clause. Force evaluations to reach a stated
            % accuracy on one circular LEO day, every method counted by the
            % same gjToolbox.Budget, no extrapolation across the roundoff
            % bend.
            %
            % Measured: GJ-8 2087 and 3230 at 1e-3 and 1e-5 m; rkn1210 2464
            % and 3460; mcpi 8361 and 8795; irk-gauss 16597 and 20091. The
            % bands assert the ORDER of the four and a factor-of-two margin
            % on the ratios, because a ratio is a machine's and the ordering
            % is the claim.
            study = tAlternatives.crossoverStudy();
            at = @(series, target) study.Targets.ForceEvals( ...
                study.Targets.Series == series & ...
                abs(study.Targets.Target - target) < target / 2);
            for target = [1e-3 1e-5]
                gj = at("GJ-8", target);
                rkn = at("rkn1210", target);
                mcpi = at("mcpi", target);
                irk = at("irk-gauss", target);
                tc.verifyNotEmpty(gj, 'GJ-8 must bracket the target');
                tc.verifyNotEmpty(rkn, 'rkn1210 must bracket the target');
                tc.verifyNotEmpty(mcpi, 'mcpi must bracket the target');
                tc.verifyNotEmpty(irk, 'irk-gauss must bracket the target');
                % THE SUMMED KERNEL IS THE CHEAPEST ON A CIRCULAR ORBIT,
                % which is the whole reason it is the default.
                tc.verifyLessThan(gj, rkn * 1.2, sprintf( ...
                    'at %g m: GJ-8 %.0f against rkn1210 %.0f', ...
                    target, gj, rkn));
                tc.verifyLessThan(gj, mcpi, sprintf( ...
                    'at %g m: GJ-8 %.0f against mcpi %.0f', ...
                    target, gj, mcpi));
                tc.verifyLessThan(gj, irk, sprintf( ...
                    'at %g m: GJ-8 %.0f against irk-gauss %.0f', ...
                    target, gj, irk));
                % AND MCPI COSTS A FEW TIMES GJ-8 AT EQUAL ACCURACY, not the
                % order of magnitude a fixed-setting comparison suggests.
                tc.verifyLessThan(mcpi / gj, 6, sprintf( ...
                    'at %g m: mcpi is %.2fx GJ-8', target, mcpi / gj));
                tc.verifyGreaterThan(mcpi / gj, 1.5, sprintf( ...
                    'at %g m: mcpi is %.2fx GJ-8', target, mcpi / gj));
            end
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            %VELOCITY The circular speed at R0, from the fixture.
            v0 = fixtures.circular().V0;
        end

        function runs = substitutable()
            %SUBSTITUTABLE The four, on ONE arc with one option set.
            %   gjToolbox.altStormerCowell is not here, by L8's own words.
            model = gjToolbox.referenceTwoBody(tAlternatives.Mu);
            span = [0 1200];
            r0 = tAlternatives.R0;
            v0 = tAlternatives.velocity();
            o = gjToolbox.Options('Order', 8, 'Step', 60);
            runs = struct( ...
                'Name', {"propagate", "altIrkGauss", "altRkn1210", ...
                    "altMcpi"}, ...
                'Run', {@() gjToolbox.propagate(model, span, r0, v0, o), ...
                    @() gjToolbox.altIrkGauss(model, span, r0, v0, o, Stages = 4), ...
                    @() gjToolbox.altRkn1210(model, span, r0, v0, o), ...
                    @() gjToolbox.altMcpi(model, span, r0, v0, o, Degree = 16)});
        end

        function study = crossoverStudy()
            %CROSSOVERSTUDY The L8 work-precision study, one place.
            %   EVERY RUNNER READS THE SPAN FROM THE PROBLEM rather than
            %   hard-coding one. A runner over the wrong span returns a
            %   well-shaped state at the wrong time and the study reports a
            %   plausible error in metres that means nothing - which is what
            %   happened on the first use of Custom (decision D-207).
            %
            %   THE SWEEP CONTROL FOLLOWS THE METHOD, because the methods do
            %   not share one. Gauss-Jackson and Stormer-Cowell sweep the
            %   STEP, altRkn1210 the TOLERANCE - and its reporting step must
            %   be coarse enough for the tolerance to bind, or every internal
            %   step is clipped to a node and the control controls nothing -
            %   altMcpi the DEGREE and altIrkGauss the STAGE COUNT.
            r0 = tAlternatives.R0;
            v0 = tAlternatives.velocity();
            model = @() gjToolbox.referenceTwoBody(tAlternatives.Mu);
            done = @(sol) struct('R', sol.R(end, :).', ...
                'V', sol.V(end, :).', ...
                'ForceEvals', sol.Diagnostics.ForceEvals.total);
            opts = @(varargin) gjToolbox.Options('Order', 8, varargin{:});
            custom = struct( ...
                'Name', {"rkn1210", "mcpi", "irk-gauss"}, ...
                'ControlName', {"RelTol", "degree", "stages"}, ...
                'Controls', {[1e-6 1e-9 1e-12], [10 12 14 16], [3 4 6]}, ...
                'Run', { ...
                    @(tol, p) done(gjToolbox.altRkn1210(model(), p.Span, ...
                        r0, v0, opts('Step', 5400, 'RelTol', tol, ...
                        'AbsTol', tol * 1e3))), ...
                    @(N, p) done(gjToolbox.altMcpi(model(), p.Span, r0, ...
                        v0, opts('Step', 2700), Degree = N)), ...
                    @(s, p) done(gjToolbox.altIrkGauss(model(), p.Span, ...
                        r0, v0, opts('Step', 120), Stages = s))});
            study = gjToolbox.workPrecision('Methods', "gauss-jackson", ...
                'Orders', 8, 'Steps', [120 60 30], ...
                'Targets', [1e-3 1e-5], 'Custom', custom);
        end
    end
end
