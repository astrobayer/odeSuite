classdef frames
%FRAMES Radial / along-track / cross-track geometry, for DIAGNOSTICS only.
%   THE INTEGRATOR IS FRAME-AGNOSTIC (project decision Q8). No kernel, no
%   planner and no driver in this toolbox rotates anything or asks what
%   frame it is in: accelerations enter and leave in whatever inertial frame
%   the dynamics source works in, and every rotation a force model needs -
%   body-fixed gravity, instrument-frame accelerometry, RTN empirical
%   directions - happens inside the force-model toolbox on the other side of
%   gjToolbox.DynamicsSource.
%
%   SO THIS MODULE EXISTS FOR EXACTLY TWO REASONS:
%     1 DIAGNOSTICS. A position difference in XYZ is three numbers an orbit
%       analyst cannot interpret; the same difference in radial, along-track
%       and cross-track is three numbers they can read at a glance, and it
%       is what gjToolbox.compare reports.
%     2 A SHARED GEOMETRIC UTILITY. RTN construction is pure geometry with
%       no physics in it, so the force-model toolbox may reuse this rather
%       than write it a second time.
%
%   NOTHING INSIDE THE INTEGRATOR'S OWN CALL PATH INVOKES IT. If you find a
%   kernel calling this module, that is a design error: report it rather
%   than working around it.
%
%   THE CONVENTION, STATED UNAMBIGUOUSLY BECAUSE GETTING IT WRONG SILENTLY
%   ROTATES EVERY ERROR PLOT IN THE PROJECT:
%     R = r/|r|                 radial, positive OUTWARD
%     N = (r x v)/|r x v|       cross-track, along the orbit normal
%     T = N x R                 along-track, completing the right-handed
%                               triad and lying in the orbital plane
%   This is RTN, also called RSW. T is the TRANSVERSE direction, not the
%   velocity direction: the two coincide only for a circular orbit.
%
%   THE TWO NEIGHBOURING CONVENTIONS THIS IS NOT:
%     VNC  velocity-normal-conormal, whose first axis is v/|v| rather than
%          r/|r|. For an eccentric orbit the two differ by the flight-path
%          angle, which is tens of degrees at perigee of a transfer orbit.
%     NTW / QSW  the same three axes in a different ORDER. A result rotated
%          with the right triad and read with the wrong ordering is wrong by
%          a permutation, which looks like a sign error in one component and
%          is the hardest kind of mistake to see in a plot.
%
%   THE TRIAD IS BUILT FROM THE REFERENCE TRAJECTORY, NOT FROM THE
%   DIFFERENCE. When toRtn rotates a difference vector dr, the (r, v) it is
%   given must be the REFERENCE solution's state, because the frame is a
%   property of where the satellite is, not of how wrong the other solution
%   was. Passing the difference's own (r, v) is the classic misuse and
%   produces a decomposition that rotates with the error.
%
%   SYNTAX
%     M    = gjToolbox.frames.rtn(r, v)
%     drtn = gjToolbox.frames.toRtn(dr, r, v)
%     dxyz = gjToolbox.frames.fromRtn(drtn, r, v)
%
%   PROPERTIES
%     (none) A namespace for three static methods; it holds no state.
%
%   METHODS
%     rtn       (Static) The rotation whose ROWS are the triad. INPUTS r, v
%               double [3 x N]. OUTPUT M double [3 x 3 x N], mapping an
%               inertial vector to RTN as M(:,:,k) * x.
%     toRtn     (Static) Rotate a history of vectors into RTN. INPUTS dr
%               double [3 x N], r, v double [3 x N] - the REFERENCE state.
%               OUTPUT drtn double [3 x N].
%     fromRtn   (Static) The inverse rotation. INPUTS drtn, r, v double
%               [3 x N]. OUTPUT dxyz double [3 x N].
%
%   ERRORS
%     gjToolbox:frames:size        R, V or the vector history is not 3-by-N,
%                                  or the three disagree in N.
%     gjToolbox:frames:degenerate  |r| is zero, or r and v are parallel so
%                                  that r x v vanishes and the orbit normal
%                                  is undefined. A radial trajectory has no
%                                  along-track direction, and returning NaN
%                                  for it would put NaN into an error plot
%                                  with nothing to say where it came from.
%
%   ALGORITHM
%     Vectorised over N throughout, with no loop: the triad is three 3-by-N
%     normalisations and two cross products, assembled into a 3-by-3-by-N
%     page array, and applied with pagemtimes. fromRtn uses pagetranspose
%     rather than a second assembly, because the inverse of a rotation is
%     its transpose and computing it twice is how the two drift apart.
%
%   EXAMPLE
%     r = [6878e3; 0; 0];
%     v = [0; 7.613e3; 0];
%     M = gjToolbox.frames.rtn(r, v);
%     radialOffset = gjToolbox.frames.toRtn([10; 0; 0], r, v)   % [10; 0; 0]
%
%   REFERENCES
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and Applications,
%     4th ed., section 3.4, for RSW and its neighbours.
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 7.1.
%
%   See also GJTOOLBOX.COMPARE, GJTOOLBOX.INVARIANTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 15:55 UTC by Claude (Anthropic).

    methods (Static)

        function M = rtn(r, v)
            %RTN The inertial-to-RTN rotation, one page per sample.
            [r, v] = gjToolbox.frames.check(r, v);
            n = size(r, 2);

            rn = vecnorm(r);
            h = cross(r, v);
            hn = vecnorm(h);
            bad = rn == 0 | hn == 0 | ~isfinite(rn) | ~isfinite(hn);
            if any(bad)
                k = find(bad, 1);
                error('gjToolbox:frames:degenerate', ...
                    ['Sample %d has |r| = %g and |r x v| = %g. A radial ' ...
                     'trajectory has no along-track direction and no ' ...
                     'orbit normal, so the RTN triad does not exist ' ...
                     'there. This refuses rather than returning NaN, ' ...
                     'because a NaN reaching an error plot carries no ' ...
                     'record of where it came from.'], k, rn(k), hn(k));
            end

            R = r ./ rn;
            N = h ./ hn;
            T = cross(N, R);

            % ROWS, not columns: M(:,:,k) * x maps an inertial x into RTN,
            % so the first row must be the radial direction.
            M = zeros(3, 3, n);
            M(1, :, :) = reshape(R, 1, 3, n);
            M(2, :, :) = reshape(T, 1, 3, n);
            M(3, :, :) = reshape(N, 1, 3, n);
        end

        function drtn = toRtn(dr, r, v)
            %TORTN Rotate a difference history into RTN.
            dr = gjToolbox.frames.checkOne(dr, 'DR');
            M = gjToolbox.frames.rtn(r, v);
            if size(dr, 2) ~= size(M, 3)
                error('gjToolbox:frames:size', ...
                    ['DR has %d samples and the reference state has %d; ' ...
                     'they must match, because each difference is ' ...
                     'rotated by the triad at ITS OWN time.'], ...
                    size(dr, 2), size(M, 3));
            end
            drtn = reshape(pagemtimes(M, reshape(dr, 3, 1, [])), 3, []);
        end

        function dxyz = fromRtn(drtn, r, v)
            %FROMRTN The inverse rotation, by transpose rather than re-derivation.
            drtn = gjToolbox.frames.checkOne(drtn, 'DRTN');
            M = gjToolbox.frames.rtn(r, v);
            if size(drtn, 2) ~= size(M, 3)
                error('gjToolbox:frames:size', ...
                    'DRTN has %d samples and the reference state has %d.', ...
                    size(drtn, 2), size(M, 3));
            end
            dxyz = reshape(pagemtimes(pagetranspose(M), ...
                reshape(drtn, 3, 1, [])), 3, []);
        end
    end

    methods (Static, Access = private)

        function [r, v] = check(r, v)
            %CHECK Both states are 3-by-N and agree in N.
            r = gjToolbox.frames.checkOne(r, 'R');
            v = gjToolbox.frames.checkOne(v, 'V');
            if size(r, 2) ~= size(v, 2)
                error('gjToolbox:frames:size', ...
                    'R has %d samples and V has %d; they must match.', ...
                    size(r, 2), size(v, 2));
            end
        end

        function x = checkOne(x, name)
            %CHECKONE One 3-by-N history, or a clear refusal.
            if size(x, 1) ~= 3 || ~ismatrix(x) || ~isnumeric(x)
                error('gjToolbox:frames:size', ...
                    ['%s must be a numeric 3-by-N history; got %s. RTN ' ...
                     'is three-dimensional geometry and there is no ' ...
                     'meaningful reduction of it.'], name, ...
                    gjToolbox.valueSummary(x));
            end
            x = double(x);
        end
    end
end
