classdef EnckeSource < gjToolbox.DynamicsSource
%ENCKESOURCE Deviation from an osculating conic, as a dynamics source.
%   Built by gjToolbox.modelEncke, which is the documented entry point; this
%   class is the machinery behind it and is public only because the
%   namespace is one flat level.
%
%   THE VARIABLE THAT IS INTEGRATED IS d = r - r_ref(t), not r. The
%   reference conic r_ref(t) is propagated ANALYTICALLY by
%   gjToolbox.referenceKepler, so it costs no force evaluation, and what the
%   kernel carries is a quantity three to five orders of magnitude smaller
%   than the trajectory. A multistep truncation error proportional to the
%   high derivatives of the carried variable is therefore proportional to
%   the high derivatives of d, which for a near-Keplerian arc are dominated
%   by the perturbation rather than by the central term.
%
%   THE CENTRAL DIFFERENCE IN DOUBLE-DOUBLE (decision D-308). Subtracting
%   the two central terms in double,
%       -mu (r/|r|^3 - r_ref/|r_ref|^3),
%   subtracts two nearly equal vectors of magnitude 8 m/s^2 to get a
%   difference of order 1e-5 m/s^2 and throws away eleven digits doing it.
%   Here r = d + r_ref is formed exactly as a double-double, each term
%   mu x/|x|^3 is carried to about 1e-31 of 8 m/s^2, and the difference is
%   rounded once: nothing cancels, at any |d|. (The Python mirror uses the
%   equivalent cancellation-free f(q) form, Battin section 11.4.)
%
%   WHY SUB-ULP ERRORS MATTER IN ENCKE AND NOT IN COWELL (decision D-308).
%   The right-hand side depends on time through the conic. An error in
%   any term built from r_ref - the conic's own evaluation, or a biased
%   |r_ref|^3 - is a force about the CONIC's position rather than the
%   orbit's. While d is small the two coincide and the error only shows
%   as itself; once d is a sizeable fraction of the radius it has a
%   component along the track, does work, and the error grows as t^2 to
%   t^3. Cowell's roundoff of the same size depends on the position alone
%   and does no such work. That is why both the conic
%   (gjToolbox.referenceKepler) and this difference are finished in
%   double-double: never rectified, order 12, h = 30 s, the twelve-orbit
%   RMS after 30 days is 4.7e-5 m against Cowell's 3.0e-5 m (the table in
%   gjToolbox.modelEncke; the plain-double figures are in D-308).
%
%   WHAT THE GRADIENT IS. r_ref(t) does not depend on the state, so
%   d'' = r'' - r_ref''(t) has the SAME partial derivatives as r'': the
%   Encke system's gradient is the underlying model's gradient evaluated at
%   the TOTAL state. For Perturbation = "direct", where the model supplies
%   only the perturbing acceleration, the point-mass Jacobian
%   mu (3 r r'/|r|^5 - I/|r|^3) is added back. Nothing here is a new
%   derivation that could drift from the model's own.
%
%   RECTIFICATION IS ANALYTIC AND COSTS NOTHING (decision D-63). When
%   |d|/|r_ref| passes Tolerance the conic is re-osculated at the CURRENT
%   node, and the stored window is carried across in closed form:
%       A_new(t_j) = A_old(t_j) + a_refOld(t_j) - a_refNew(t_j)
%   with the two running sums SHIFTED by the summed relations of the same
%   change of reference, written at the window's centred node (decision
%   D-278). The node does not move, no force model is called, and the
%   TOTAL trajectory is continuous across it - so a rectification is not a
%   breakpoint and needs no restart. Measured on the mirror: identical
%   force-evaluation counts with rectification on and off, 2958 against
%   2958.
%
%   RECTIFICATION IS NOT ACCURACY-NEUTRAL (D-278, D-298). Each
%   re-osculation freezes the two conics' evaluations into the trajectory,
%   so FEWER rectifications are better - until the deviation, left alone,
%   grows toward the size of the orbit and the method loses what it exists
%   for. The shift is still the best way to carry the table: a
%   force-evaluating restart at the same node, measured in its place, is
%   worse (D-278). DefaultTolerance, 0.05, is the measured compromise; the
%   table over 1, 7 and 30 days at three tolerances, and the argument, are
%   in gjToolbox.modelEncke (decision D-298).
%
%   SYNTAX
%     src = gjToolbox.EnckeSource(dyn, mu, conicTime, r0, v0, tol, mode)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, from the inner dynamics; 3.
%     ParameterRule  any     [1 x 1]  Carried through from the inner source.
%     Inner          gjToolbox.Dynamics [1 x 1]  The wrapped model. It does
%                                     the counting, because it is what calls
%                                     the force model.
%     Mu             double  [1 x 1]  Gravitational parameter of the conic,
%                                     m^3/s^2.
%     Perturbation   string  [1 x 1]  "derived" - INNER returns the total
%                                     acceleration and the point-mass term
%                                     is removed here; "direct" - INNER
%                                     returns the perturbation alone.
%     ConicTime      double  [1 x 1]  Time, s, at which the conic
%                                     osculates: an OFFSET on the axis of
%                                     opts.Epoch - the same clock accel()
%                                     is given (D-159) - and not a
%                                     datetime (D-316). Moves on
%                                     rectification. The old name Epoch
%                                     stays readable as a hidden alias.
%     ConicR         double  [3 x 1]  Conic position at ConicTime, m.
%     ConicV         double  [3 x 1]  Conic velocity at ConicTime, m/s.
%     Tolerance      double  [1 x 1]  Rectification threshold on
%                                     |d|/|r_ref|, dimensionless.
%     DefaultTolerance double [1 x 1] (Constant) 0.05, the threshold
%                                     gjToolbox.modelEncke uses when none
%                                     is given; chosen by measurement over
%                                     1, 7 and 30 days (decision D-298).
%     Rectifications double  [1 x 1]  How many have happened so far.
%
%   METHODS
%     EnckeSource  Constructor, all seven inputs REQUIRED and positional
%                  (gjToolbox.modelEncke fills them from its options).
%                  INPUTS dyn gjToolbox.Dynamics [1x1], the model, n = 3;
%                  mu double [1x1], m^3/s^2, positive; conicTime double
%                  [1x1], s, the offset at which the conic osculates;
%                  r0 double [3x1], m, and v0 double [3x1], m/s, the
%                  state it osculates; tol double [1x1], positive, the
%                  rectification threshold on |d|/|r_ref|; mode string
%                  [1x1], "derived" or "direct" (see Perturbation; any
%                  other word is refused by the arguments block, D-321).
%                  OUTPUT src.
%     prepare      Prepare the inner dynamics; carry its spec upward.
%                  INPUT context struct [1x1]. OUTPUT src.
%     accel        The Encke right-hand side. INPUTS t double [1x1], D
%                  double [n x m] deviations, DV double [n x m]. OUTPUT A
%                  double [n x m], m/s^2. EVERY column is a deviation from
%                  the SAME conic.
%     hasGradient  True when the inner dynamics has an ANALYTIC gradient.
%                  INPUTS none. OUTPUT tf logical [1x1].
%     gradient     The inner gradient at the total state. INPUTS t double
%                  [1x1] s, d, dv double [3x1] deviations. OUTPUTS Gr, Gv
%                  double [3x3]; Gp double [3 x p].
%     reference    The conic. INPUT t double [1 x K] offsets, s. OUTPUTS
%                  rRef, vRef, aRef double [3 x K].
%     declaresKinkChange  The inner source's answer. INPUTS none. OUTPUT tf
%                  logical [1x1].
%     kinkChange   The inner source's change of the force formula at a
%                  "kink", at the total state (D-334). INPUTS t double
%                  [1x1]; D, DV double [n x 1], deviations; tKink double
%                  [1x1]. OUTPUTS the inner source's.
%     toTotal      Add the conic back to column 1. INPUTS R, V, A double
%                  [n x m x K], t double [1 x K]. OUTPUTS the same, total.
%     toDeviation  Remove the conic from column 1. INPUTS R, V double
%                  [n x m], t double [1x1]. OUTPUTS the same, deviations.
%     scaleFloor   The scale the right-hand side is differenced at, for
%                  the startup's convergence test. INPUTS none. OUTPUT
%                  aScale double [1x1], m/s^2. Formerly roundoffFloor,
%                  which stays as a hidden alias for one release (D-318).
%     triggered    Is |d|/|r_ref| past Tolerance. INPUTS t double [1x1], R
%                  double [n x m]. OUTPUT tf logical [1x1].
%     rectify      Re-osculate and carry the table across. INPUTS
%                  state struct [1x1], the kernel state of
%                  gjToolbox.internal.coreStep - fields read: M, n, m, h,
%                  Node, Slot, Aw, S, sHalf, R, V; grid gjToolbox.Grid;
%                  coeff struct [1x1], the gjToolbox.coeffTables row -
%                  fields read: nodes, aSummed, bSummed. OUTPUTS obj, and
%                  state with Aw, S, sHalf shifted and the reported
%                  deviation R(:,1), V(:,1) zeroed.
%     release      Tear down the inner dynamics too. INPUTS none. OUTPUT
%                  src.
%     locate       (Static) The EnckeSource inside a possibly wrapped
%                  dynamics. INPUT dyn. OUTPUT src, empty when there is none.
%     outputHook   (Static) The kernel's per-step hook: it asks for a
%                  rectification and hands the caller's own OutputFcn the
%                  TOTAL state. INPUTS src (may be empty), userFcn. OUTPUT
%                  fcn, the caller's own when SRC is empty.
%     eventHook    (Static) The event function in total coordinates. INPUTS
%                  src (may be empty), userFcn. OUTPUT fcn.
%     rebind       (Static) Put a re-osculated source back into a dynamics,
%                  through any wrapper. INPUTS dyn, src. OUTPUT dyn.
%     withConic    This source carrying another's conic, and nothing else
%                  of it, with its ConicTime moved SHIFT seconds earlier.
%                  INPUTS other gjToolbox.EnckeSource [1x1], shift double
%                  [1x1] s. OUTPUT obj.
%
%   ERRORS
%     gjToolbox:encke:dimension    The inner dynamics is not
%                                  three-dimensional. A conic is a
%                                  three-dimensional object and there is no
%                                  useful two-dimensional reduction that the
%                                  universal-variable solver would accept.
%     gjToolbox:encke:degenerate   The total position passed through the
%                                  centre of attraction, so |r| is zero and
%                                  r/|r|^3 is not defined. Refused rather than
%                                  returned as Inf, because an Inf here
%                                  propagates into the sums and the arc
%                                  fails several steps later with no
%                                  attribution back to the cause.
%     gjToolbox:dynamics:notPrepared  accel() before prepare().
%
%   ALGORITHM
%     d'' = a_pert(t, r_ref + d, v_ref + dv) - mu (r/|r|^3 - r_ref/|r_ref|^3),
%     the difference in double-double about r = r_ref + d formed exactly
%     (decision D-308). One Kepler solve per
%     evaluation, which is NOT charged to the force budget because it calls
%     no force model; the budget is this toolbox's machine-independent count
%     of force evaluations per step and a conic evaluation is neither.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     edyn = gjToolbox.modelEncke(gjToolbox.referenceJ2(), mu, ...
%         R0 = r0, V0 = v0);
%     sol = gjToolbox.propagate(edyn, [0 86400], r0, v0, ...
%         gjToolbox.Options(Order = 8, Step = 60));
%
%   REFERENCES
%     Battin, R. H. (1999). An Introduction to the Mathematics and Methods
%     of Astrodynamics, revised ed., section 11.4, for the Encke
%     decomposition (and the f(q) form the Python mirror uses).
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 4.2.
%     Knuth, D. E. (1997). The Art of Computer Programming, vol. 2, 3rd
%     ed., section 4.2, part 2 ("Accuracy of floating point
%     arithmetic"), for the error-free sum (TwoSum).
%     Dekker, T. J. (1971). A floating-point technique for extending the
%     available precision. Numer. Math. 18, 224-242, for the error-free
%     product and Veltkamp's split (TwoProd, Split).
%
%   See also GJTOOLBOX.MODELENCKE, GJTOOLBOX.REFERENCEKEPLER,
%   GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 06:10 UTC by Claude (Anthropic).

    properties (SetAccess = protected)
        StateSize
        ParameterRule
    end

    properties (Constant)
        % THE ONE PLACE THE DEFAULT RECTIFICATION THRESHOLD LIVES (guide
        % rule G1); gjToolbox.modelEncke reads it from here. 0.05, chosen by
        % measurement over 1, 7 and 30 days (decision D-298): the help's
        % table carries the numbers it was chosen on.
        DefaultTolerance = 0.05
    end

    properties (SetAccess = private)
        Inner
        Mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
        Perturbation (1, 1) string = "derived"
        ConicTime (1, 1) double = 0
        ConicR (3, 1) double = [1; 0; 0]
        ConicV (3, 1) double = [0; 1; 0]
        Tolerance (1, 1) double = gjToolbox.EnckeSource.DefaultTolerance
        Rectifications (1, 1) double = 0
    end

    methods
        function obj = EnckeSource(dyn, mu, conicTime, r0, v0, tol, mode)
            %ENCKESOURCE Bind a model to an osculating conic.
            arguments
                dyn (1, 1) gjToolbox.Dynamics
                mu (1, 1) double {mustBePositive, mustBeFinite}
                conicTime (1, 1) double {mustBeFinite}
                r0 (:, 1) double
                v0 (:, 1) double
                tol (1, 1) double {mustBePositive, mustBeFinite}
                mode (1, 1) string {mustBeMember(mode, ["derived", "direct"])}
            end
            if dyn.StateSize ~= 3 || numel(r0) ~= 3 || numel(v0) ~= 3
                error('gjToolbox:encke:dimension', ...
                    ['Encke needs a three-dimensional state: the ' ...
                     'dynamics declares n = %d and the osculating state ' ...
                     'has %d and %d elements. The reference is a conic ' ...
                     'and gjToolbox.referenceKepler is three-dimensional ' ...
                     'by construction.'], dyn.StateSize, numel(r0), ...
                    numel(v0));
            end
            obj.Inner = dyn;
            obj.Mu = mu;
            obj.ConicTime = conicTime;
            obj.ConicR = r0;
            obj.ConicV = v0;
            obj.Tolerance = tol;
            obj.Perturbation = mode;
            obj.StateSize = dyn.StateSize;
            obj.ParameterRule = dyn.Source.ParameterRule;
            % THE KINDS TRAVEL WITH THE TIMES (guide rule G2). Carrying one
            % without the other silently demotes every "interpolate" the
            % inner source declared back to a restart, which costs
            % evaluations and produces a trajectory rather than an error.
            obj.Breakpoints = dyn.Source.Breakpoints;
            obj.BreakpointKinds = dyn.Source.BreakpointKinds;
        end

        function obj = prepare(obj, context)
            %PREPARE Prepare the inner dynamics; carry its spec upward.
            arguments
                obj (1, 1) gjToolbox.EnckeSource
                context struct = struct()
            end
            obj.Inner = obj.Inner.prepare(context);
            obj.ParameterSpec = obj.Inner.Source.ParameterSpec;
            obj.Breakpoints = obj.Inner.Source.Breakpoints;
            obj.BreakpointKinds = obj.Inner.Source.BreakpointKinds;
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, D, DV)
            %ACCEL The Encke right-hand side, for every column at once.
            obj.requirePrepared();
            [rRef, vRef] = obj.reference(t);
            R = D + rRef;
            V = DV + vRef;
            rn2 = sum(R .^ 2, 1);
            if any(rn2 == 0) || ~all(isfinite(rn2))
                error('gjToolbox:encke:degenerate', ...
                    ['The total position |r| is %s at t = %.17g s. There ' ...
                     'is no Encke decomposition through the centre of ' ...
                     'attraction: r/|r|^3 is not defined and returning Inf here ' ...
                     'would surface several steps later with no ' ...
                     'attribution back to this evaluation.'], ...
                    gjToolbox.valueSummary(sqrt(rn2)), t);
            end
            aInner = obj.Inner.accel(t, R, V);
            if obj.Perturbation == "derived"
                % THE POINT MASS COMES OFF HERE, and the digits it costs are
                % the ones the model's own evaluation had already spent:
                % both terms carry a roundoff of order eps*|a_central|, so
                % this subtraction adds nothing that Cowell does not already
                % pay. Perturbation = "direct" avoids it entirely for a
                % model that can supply the perturbation on its own.
                aPert = aInner + obj.Mu * R ./ rn2 .^ 1.5;
            else
                aPert = aInner;
            end
            % THE CENTRAL DIFFERENCE IN DOUBLE-DOUBLE, about r = D + rRef
            % formed exactly (decision D-308). See the class help.
            [Rh, Rl] = iTwoSum(D, rRef);
            A = aPert - iCentralDifference(Rh, Rl, rRef, obj.Mu);
        end

        function tf = declaresKinkChange(obj)
            %DECLARESKINKCHANGE The inner source's answer.
            tf = obj.Inner.Source.declaresKinkChange();
        end

        function varargout = kinkChange(obj, t, D, DV, tKink)
            %KINKCHANGE The inner source's, at the total state (D-334).
            %   The reference conic has no kink, so the change is the model's.
            [rRef, vRef] = obj.reference(t);
            [varargout{1:max(nargout, 1)}] = ...
                obj.Inner.Source.kinkChange(t, D + rRef, DV + vRef, tKink);
        end

        function tf = hasGradient(obj)
            %HASGRADIENT Only when the inner gradient is ANALYTIC.
            %   A finite-differenced inner gradient is declared absent here
            %   so that gjToolbox.Dynamics differences the ENCKE system
            %   instead: differencing the total acceleration and calling the
            %   result the deviation system's gradient would be right only
            %   by accident of the two being equal, which is a statement
            %   worth making in one place rather than relying on twice.
            tf = obj.Inner.GradientMode == "analytic";
        end

        function [Gr, Gv, Gp] = gradient(obj, t, d, dv)
            %GRADIENT The inner gradient at the TOTAL state.
            [rRef, vRef] = obj.reference(t);
            r = d + rRef;
            v = dv + vRef;
            [Gr, Gv, Gp] = obj.Inner.Source.gradient(t, r, v);
            if obj.Perturbation == "direct"
                rn = norm(r);
                Gr = Gr + obj.Mu * (3 * (r * r.') / rn ^ 5 - ...
                    eye(numel(r)) / rn ^ 3);
            end
        end

        function [rRef, vRef, aRef] = reference(obj, t)
            %REFERENCE The conic at one or many offsets.
            [rRef, vRef] = gjToolbox.referenceKepler(obj.ConicR, ...
                obj.ConicV, t - obj.ConicTime, obj.Mu);
            if nargout > 2
                aRef = -obj.Mu * rRef ./ vecnorm(rRef) .^ 3;
            end
        end

        function [R, V, A] = toTotal(obj, R, V, A, t)
            %TOTOTAL Add the conic back to column 1 of a history block.
            arguments
                obj (1, 1) gjToolbox.EnckeSource
                R double
                V double
                A double
                t (1, :) double
            end
            if isempty(t)
                return
            end
            [rRef, vRef, aRef] = obj.reference(t);
            n = size(R, 1);
            R(:, 1, :) = R(:, 1, :) + reshape(rRef, n, 1, []);
            V(:, 1, :) = V(:, 1, :) + reshape(vRef, n, 1, []);
            if ~isempty(A)
                A(:, 1, :) = A(:, 1, :) + reshape(aRef, n, 1, []);
            end
        end

        function [R, V] = toDeviation(obj, R, V, t)
            %TODEVIATION Remove the conic from column 1 of a state.
            arguments
                obj (1, 1) gjToolbox.EnckeSource
                R double
                V double
                t (1, 1) double
            end
            [rRef, vRef] = obj.reference(t);
            R(:, 1) = R(:, 1) - rRef;
            V(:, 1) = V(:, 1) - vRef;
        end

        function aScale = scaleFloor(obj)
            %SCALEFLOOR The scale the Encke acceleration is DIFFERENCED at.
            %   THE STARTUP'S CONVERGENCE TEST NEEDS IT. The test is
            %   max|a_new - a_old| <= Tol * max(|a|, Floor), and for Encke
            %   |a| is the PERTURBATION - 1.5e-2 m/s^2 for J2 at LEO - while
            %   the arithmetic that produced it passed through terms of size
            %   mu/|r|^2, which is 8.4. The residual is therefore either
            %   exactly at a floating-point fixed point, where it is
            %   essentially zero, or one ulp away from one, where it is
            %   eps*8.4 = 1.9e-15. There is nothing in between, and
            %   1.9e-15 is forty times the zero-floor tolerance of
            %   8 eps * 1.5e-2 = 4.3e-17. An arc whose iteration lands in a
            %   two-cycle rather than on a fixed point would exhaust its
            %   twelve passes and die in the startup with a message about
            %   the step being too large - which it would not be.
            %
            %   MEASURED, so that the cost of the insurance is known rather
            %   than assumed: on the mirror the floor removes exactly one
            %   startup iteration and leaves the one-day error at order 4
            %   and order 8 unchanged to five figures, 13.92 m and
            %   0.01023 m either way. It is not a loosened tolerance - it
            %   is the statement of what a difference of two 8.4 m/s^2
            %   terms can resolve at all.
            aScale = obj.Mu / (obj.ConicR.' * obj.ConicR);
        end

        function tf = triggered(obj, t, R)
            %TRIGGERED Has the deviation outgrown Tolerance.
            rRef = obj.reference(t);
            tf = norm(R(:, 1)) > obj.Tolerance * norm(rRef);
        end

        function [obj, state] = rectify(obj, state, grid, coeff)
            %RECTIFY Re-osculate, and carry the table across in closed form.
            %   NO FORCE EVALUATION AND NO MOVED NODE. The window is shifted
            %   by the difference of the two conics' own accelerations, and
            %   the two running sums are SHIFTED, not re-seeded: they move
            %   by the summed relations of that same difference, written at
            %   the CENTRED node of the window (decision D-278). The total
            %   trajectory is continuous across this, which is why it is not
            %   a breakpoint.
            %
            %   WHY NOT RE-SEED FROM THE TOP NODE. The state the kernel
            %   reports at the newest node comes from the corrector row,
            %   the one-sided end of the stencil, and its velocity is the
            %   least accurate thing the table knows: at order 8, h = 120 s
            %   on two-body it is 3.1e-8 m/s off where the centred row is
            %   1.4e-9 m/s off. Re-seeding the sums from it would freeze
            %   that error into the new conic at every rectification, and
            %   a velocity error grows along track for the rest of the
            %   arc: 0.44 m against 0.021 m
            %   with none on a J2 day at order 8, h = 120 s, Tolerance
            %   1e-4. Shifting the sums keeps everything the table has
            %   accumulated and adds only the change of reference, which is
            %   analytic.
            %
            %   WHY THE ENERGY OF BOTH STATES AT THE CENTRED NODE IS TAKEN
            %   FROM THE CONIC'S OSCULATING STATE. The shift freezes both conics'
            %   evaluations at that node into the trajectory, rounding
            %   included, and of their errors the energy is the one that
            %   grows - as along-track drift, (3/2) n (delta a) t, about
            %   1e-7 m over a LEO day per unit roundoff of the energy. Each
            %   conic's energy is fixed by its osculating state, so each velocity
            %   is moved along itself onto it, with the energy gap formed in
            %   double-double and the correction added to the velocity
            %   DIFFERENCE rather than to either velocity, so that it is not
            %   rounded away again. The window's acceleration difference is
            %   formed the cancellation-free way accel() uses. Measured at
            %   order 10, h = 60 s, RMS over twelve orbits: 1.1e-6 m, where
            %   plain double gives 1.8e-6 m and no energy step 3.4e-6 m.
            arguments
                obj (1, 1) gjToolbox.EnckeSource
                state (1, 1) struct
                grid (1, 1) gjToolbox.Grid
                coeff (1, 1) struct
            end
            M = state.M;
            n = state.n;
            m = state.m;
            h = state.h;
            nodes = state.Node - (M - 1):state.Node;
            tNodes = grid.offset(nodes);

            % BOTH CONICS ARE READ BEFORE EITHER IS REPLACED. Taking the
            % velocity after ConicR has been overwritten would osculate the
            % new conic against itself, which reproduces the old trajectory
            % exactly at the top node and nowhere else.
            j0 = find(coeff.nodes == 0, 1);            % the centred node
            [rOld, vOld] = obj.reference(tNodes);
            gapOld = iEnergyGap(obj, rOld(:, j0), vOld(:, j0));
            obj.ConicR = state.R(:, 1) + rOld(:, end);
            obj.ConicV = state.V(:, 1) + vOld(:, end);
            obj.ConicTime = tNodes(end);
            obj.Rectifications = obj.Rectifications + 1;
            [rNew, vNew] = obj.reference(tNodes);
            gapNew = iEnergyGap(obj, rNew(:, j0), vNew(:, j0));

            % THE TWO CONICS' DIFFERENCE, without cancellation. The
            % accelerations a_refOld - a_refNew are differenced in
            % double-double as accel() does (decision D-308), so the shifted
            % window is what accel() would have built on the new conic; the
            % energy corrections are added to the velocity difference, where
            % they are not rounded away against a 7.6 km/s velocity.
            dr = rOld - rNew;
            dA = -iCentralDifference(rOld, zeros(size(rOld)), rNew, obj.Mu);
            dv = (vOld(:, j0) - vNew(:, j0)) + ...
                (gapOld * vOld(:, j0) - gapNew * vNew(:, j0));

            % THE WINDOW KEEPS ITS ROTATION: the sums are carried, not
            % rebuilt, so the slot order they were accumulated in stands.
            % ONLY COLUMN 1. A variational column is a partial derivative
            % with respect to the state, and the conic does not depend on
            % the state, so those columns are untouched by a change of
            % reference.
            slots = mod(state.Slot + (0:M - 1), M) + 1;   % oldest first
            state.Aw(1:n, slots) = state.Aw(1:n, slots) + dA;

            % THE SHIFT OF THE SUMS, written at the centred node j0 by the
            % relations coreStartup uses for a centred stencil, applied to
            % the change of reference alone, then carried to the newest
            % node by the sums' own recursion.
            dS = dr(:, j0) / h ^ 2 - dA * coeff.aSummed(j0, :).';
            ds = dv / h - dA * coeff.bSummed(j0, :).';
            for j = j0 + 1:M
                dS = dS + ds + dA(:, j - 1) / 2;
                ds = ds + (dA(:, j - 1) + dA(:, j)) / 2;
            end
            shiftS = zeros(n, m);
            shiftHalf = zeros(n, m);
            shiftS(:, 1) = dS;
            shiftHalf(:, 1) = ds - dA(:, M) / 2;
            state.S = gjToolbox.compensated.add(state.S, shiftS);
            state.sHalf = gjToolbox.compensated.add(state.sHalf, shiftHalf);

            % THE REPORTED DEVIATION AT THE NODE IS ZERO, because the new
            % conic was built through the total there. It is a report, not
            % state: the sums carry the deviation, and the half-ulp the new
            % conic's state was rounded by is in them already. An exact
            % zero is also what the startup's resolution guard reads as
            % "no scale to judge a step against", which a resumed arc
            % starting here relies on.
            state.R(:, 1) = 0;
            state.V(:, 1) = 0;
        end

        function obj = withConic(obj, other, shift)
            %WITHCONIC This source, carrying ANOTHER'S conic, SHIFT later.
            %   Only the conic travels: Inner, Mu, Tolerance and
            %   Perturbation stay as they are. gjToolbox.Solution.restart
            %   needs the conic the stored sums belong to, and needs it on
            %   the LIVE dynamics the caller supplied - taking the stored
            %   source whole would resume the arc against a snapshot's
            %   budget and report zero force evaluations for it.
            %
            %   SHIFT IS FOR A CALLER WHO MOVES A CONIC BETWEEN AXES, and is
            %   0 otherwise. Every run's times are on the axis of opts.Epoch
            %   (D-159), so a conic carried into the continuation of its own
            %   arc means the same thing there and restart() passes none
            %   (D-65).
            arguments
                obj (1, 1) gjToolbox.EnckeSource
                other (1, 1) gjToolbox.EnckeSource
                shift (1, 1) double {mustBeFinite} = 0
            end
            obj.ConicTime = other.ConicTime - shift;
            obj.ConicR = other.ConicR;
            obj.ConicV = other.ConicV;
            obj.Rectifications = other.Rectifications;
        end

        function obj = release(obj)
            %RELEASE Tear down the inner dynamics too.
            obj.Inner = obj.Inner.release();
            obj.IsPrepared = false;
        end
    end

    properties (Dependent, Hidden, SetAccess = private)
        % The old name of ConicTime, readable for one release (D-316). It
        % was a double offset in seconds where every other Epoch in the
        % toolbox is a datetime.
        Epoch
    end

    methods
        function t = get.Epoch(obj)
            t = obj.ConicTime;
        end
    end

    methods (Hidden)
        function aScale = roundoffFloor(obj)
            %ROUNDOFFFLOOR Deprecated name of scaleFloor (decision D-318).
            %   It returned a SCALE, about 8.4 m/s^2 in LEO, never a roundoff
            %   floor. Kept for one release; call scaleFloor.
            aScale = obj.scaleFloor();
        end
    end

    methods (Static)
        function dyn = rebind(dyn, src)
            %REBIND Put a re-osculated source back where the kernel calls it.
            %   A source is a VALUE (interface rule 5), so a conic that
            %   changes during a run comes back as a new copy. One level
            %   when the run is plain, two when gjToolbox.modelVariational
            %   sits above it. ONE AUTHORITY: gjToolbox.propagate uses this
            %   after a rectification and gjToolbox.Solution.restart uses it
            %   to put the conic the stored sums belong to onto the dynamics
            %   the caller supplies.
            arguments
                dyn (1, 1) gjToolbox.Dynamics
                src (1, 1) gjToolbox.EnckeSource
            end
            if isa(dyn.Source, 'gjToolbox.VariationalSource')
                inner = gjToolbox.EnckeSource.rebind( ...
                    dyn.Source.Inner, src);
                dyn = dyn.withSource(dyn.Source.withInner(inner));
            else
                dyn = dyn.withSource(src);
            end
        end

        function fcn = outputHook(src, userFcn)
            %OUTPUTHOOK The per-step hook, with the rectification trigger.
            %   THE USER'S OWN FUNCTION STILL SEES THE TOTAL STATE. It is
            %   the one place a caller observes the arc from inside the
            %   kernel, and handing it a deviation would make an Encke run
            %   silently mean something else.
            if isempty(src)
                fcn = userFcn;
                return
            end
            fcn = @(t, R, V, A) iStep(src, userFcn, t, R, V, A);
        end

        function fcn = eventHook(src, userFcn)
            %EVENTHOOK The event function, given the TOTAL state.
            if isempty(src) || isempty(userFcn)
                fcn = userFcn;
                return
            end
            fcn = @(t, r, v) iEvent(src, userFcn, t, r, v);
        end

        function src = locate(dyn)
            %LOCATE The EnckeSource inside a possibly wrapped dynamics.
            src = gjToolbox.EnckeSource.empty(0, 1);
            if ~isa(dyn, 'gjToolbox.Dynamics')
                return
            end
            if isa(dyn.Source, 'gjToolbox.EnckeSource')
                src = dyn.Source;
            elseif isa(dyn.Source, 'gjToolbox.VariationalSource')
                src = gjToolbox.EnckeSource.locate(dyn.Source.Inner);
            end
        end
    end
end

% =========================================================================
function stop = iStep(src, userFcn, t, R, V, A)
%ISTEP One per-step hook call: trigger first, then the caller's own.
stop = src.triggered(t, R);
if stop || isempty(userFcn)
    return
end
[R, V, A] = src.toTotal(R, V, A, t);
stop = userFcn(t, R, V, A);
end

% =========================================================================
function varargout = iEvent(src, userFcn, t, r, v)
%IEVENT Shift one event evaluation into total coordinates.
[rRef, vRef] = src.reference(t);
[varargout{1:nargout}] = userFcn(t, r + rRef, v + vRef);
end

% =========================================================================
function gap = iEnergyGap(src, r, v)
%IENERGYGAP How far along itself V must move to sit on SRC's energy.
%   Returns x with E(r, v (1 + x)) = E(ConicR, ConicV) to first order, the
%   two energies formed in double-double so that the gap is not the
%   roundoff of two 3e7 J/kg numbers (decision D-278).
[eHi, eLo] = iEnergy(src.ConicR, src.ConicV, src.Mu);
[fHi, fLo] = iEnergy(r, v, src.Mu);
[s, sLo] = iTwoSum(eHi, -fHi);
gap = (s + (sLo + eLo - fLo)) / (v.' * v);
end

% =========================================================================
function [hi, lo] = iEnergy(r, v, mu)
%IENERGY v'v/2 - mu/|r| as an unevaluated double-double sum.
[vv, vvLo] = iSquareSum(v);
[rr, rrLo] = iSquareSum(r);
rn = sqrt(rr);
[p, pLo] = iTwoProd(rn, rn);
rnLo = ((rr - p) - pLo + rrLo) / (2 * rn);
recip = mu / rn;
[p, pLo] = iTwoProd(recip, rn);
recipLo = ((mu - p) - pLo - recip * rnLo) / rn;
[hi, lo] = iTwoSum(vv / 2, -recip);
lo = lo + vvLo / 2 - recipLo;
end

% =========================================================================
function [s, e] = iSquareSum(x)
%ISQUARESUM sum(x.^2) as a double-double.
s = 0;
e = 0;
for k = 1:numel(x)
    [p, pLo] = iTwoProd(x(k), x(k));
    [s, t] = iTwoSum(s, p);
    e = e + t + pLo;
end
end

% =========================================================================
function [s, e] = iTwoSum(a, b)
%ITWOSUM s + e = a + b exactly (Knuth).
s = a + b;
bb = s - a;
e = (a - (s - bb)) + (b - bb);
end

% =========================================================================
function [p, e] = iTwoProd(a, b)
%ITWOPROD p + e = a .* b exactly (Dekker, by splitting), elementwise.
p = a .* b;
[aHi, aLo] = iSplit(a);
[bHi, bLo] = iSplit(b);
e = ((aHi .* bHi - p) + aHi .* bLo + aLo .* bHi) + aLo .* bLo;
end

% =========================================================================
function C = iCentralDifference(Rh, Rl, rRef, mu)
%ICENTRALDIFFERENCE mu (r/|r|^3 - rRef/|rRef|^3) in double-double.
%   r = Rh + Rl is double-double, one column per state; rRef is one double
%   column or one per state. Every term is carried to about 1e-31 of the
%   central acceleration and the result is rounded once (decision D-308).
[ah, al] = iMuOverCube(Rh, Rl, mu);
[bh, bl] = iMuOverCube(rRef, zeros(size(rRef)), mu);
[s, e] = iTwoSum(ah, -bh);
C = s + (e + (al - bl));
end

% =========================================================================
function [h, l] = iMuOverCube(xh, xl, mu)
%IMUOVERCUBE mu x / |x|^3 for each column of a double-double x.
[p, pe] = iTwoProd(xh, xh);
pe = pe + 2 * xh .* xl;
sh = zeros(1, size(xh, 2));
sl = sh;
for k = 1:size(xh, 1)
    [sh, t] = iTwoSum(sh, p(k, :));
    sl = sl + t + pe(k, :);
end
[sh, sl] = iTwoSum(sh, sl);
r = sqrt(sh);                                   % |x|
[p, pe] = iTwoProd(r, r);
rl = ((sh - p) - pe + sl) ./ (2 * r);
[ch, cl] = iMulDd(sh, sl, r, rl);              % |x|^3
q = mu ./ ch;                                   % mu / |x|^3
[p, pe] = iTwoProd(q, ch);
ql = ((mu - p) - pe - q .* cl) ./ ch;
[h, l] = iMulDd(xh, xl, q, ql);
end

% =========================================================================
function [h, l] = iMulDd(ah, al, bh, bl)
%IMULDD (ah + al) .* (bh + bl), elementwise with implicit expansion.
[h, l] = iTwoProd(ah, bh);
l = l + (ah .* bl + al .* bh);
[h, l] = iTwoSum(h, l);
end

% =========================================================================
function [hi, lo] = iSplit(a)
%ISPLIT Veltkamp's split into two 26-bit halves.
c = 134217729 * a;                      % 2^27 + 1
hi = c - (c - a);
lo = a - hi;
end
