classdef tFrames < matlab.unittest.TestCase
%TFRAMES Tests for the RTN triad, including which convention it is NOT.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE CONVENTION TEST IS THE ONE THAT MATTERS. Orthonormality and a
%   round trip are satisfied by ALL THREE of RTN, VNC and NTW - they are
%   properties of any right-handed orthonormal triad, so a test suite
%   containing only those would pass with the axes permuted or with the
%   velocity direction in place of the radial one. Every error plot in the
%   project would then be silently rotated. tTriadIsRtnAndNotVnc and
%   tAxisOrderIsRadialAlongCross pin the thing the other tests cannot see.
%
%   SYNTAX
%     results = runtests('tFrames')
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
%     The eccentric fixture is chosen so that r and v are NOT perpendicular:
%     for a circular orbit the RTN and VNC first axes coincide and the
%     convention test would pass either way.
%
%   EXAMPLE
%     runtests('tFrames', 'Tag', 'property')
%
%   See also GJTOOLBOX.FRAMES, GJTOOLBOX.COMPARE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 16:10 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tAxisOrderIsRadialAlongCross(tc)
            % [UNIT] The triad, pinned on a state whose answer is by eye.
            M = gjToolbox.frames.rtn([7e6; 0; 0], [0; 7.5e3; 0]);
            tc.verifyEqual(M(1, :), [1 0 0], 'AbsTol', 1e-15, ...
                'row 1 must be radial');
            tc.verifyEqual(M(2, :), [0 1 0], 'AbsTol', 1e-15, ...
                'row 2 must be along-track');
            tc.verifyEqual(M(3, :), [0 0 1], 'AbsTol', 1e-15, ...
                'row 3 must be cross-track');
        end

        function tRadialOffsetMapsToRadialComponent(tc)
            % [UNIT] A purely radial offset is [d 0 0] and nothing else.
            [r, v] = tFrames.eccentricState();
            d = 12.5 * r / norm(r);
            tc.verifyEqual(gjToolbox.frames.toRtn(d, r, v), ...
                [12.5; 0; 0], 'AbsTol', 1e-10);
        end

        function tTriadIsRtnAndNotVnc(tc)
            % [UNIT] The first axis is r/|r|, NOT v/|v|.
            %   On a circular orbit the two coincide and this test would
            %   pass with the wrong convention, so the fixture is eccentric
            %   and away from apsis: r and v are 25 degrees from
            %   perpendicular there, which is the whole margin the test has.
            [r, v] = tFrames.eccentricState();
            M = gjToolbox.frames.rtn(r, v);
            tc.verifyEqual(M(1, :).', r / norm(r), 'AbsTol', 1e-14);
            angle = acosd(abs(dot(M(1, :).', v / norm(v))));
            tc.verifyGreaterThan(abs(90 - angle), 5, ...
                ['the fixture is too close to circular to tell RTN from ' ...
                 'VNC, so this test proves nothing as written']);
            % The along-track axis lies in the plane and is NOT the velocity
            % direction away from apsis.
            tc.verifyGreaterThan(norm(M(2, :).' - v / norm(v)), 1e-3, ...
                'T coincided with v/|v|, which is VNC, not RTN');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tOrthonormalRightHanded(tc)
            % [PROPERTY] M M' = I and det M = +1, for random states.
            rng(20260911);
            r = 7e6 * (rand(3, 200) - 0.5);
            v = 7e3 * (rand(3, 200) - 0.5);
            M = gjToolbox.frames.rtn(r, v);
            I = pagemtimes(M, pagetranspose(M));
            tc.verifyEqual(I, repmat(eye(3), 1, 1, 200), 'AbsTol', 1e-14);
            for k = 1:size(M, 3)
                tc.verifyEqual(det(M(:, :, k)), 1, 'AbsTol', 1e-14);
            end
        end

        function tRoundTripIsTheIdentity(tc)
            % [PROPERTY] fromRtn(toRtn(d)) == d to 1e-15 relative.
            rng(20260912);
            n = 500;
            r = 7e6 * (rand(3, n) - 0.5);
            v = 7e3 * (rand(3, n) - 0.5);
            d = 1e3 * (rand(3, n) - 0.5);
            back = gjToolbox.frames.fromRtn( ...
                gjToolbox.frames.toRtn(d, r, v), r, v);
            % 1e-15 RELATIVE to the offsets' own scale: an absolute bound
            % here would be a statement about the fixture's magnitude.
            tc.verifyLessThan(max(vecnorm(back - d)) / max(vecnorm(d)), 1e-15);
        end

        function tRotationPreservesLength(tc)
            % [PROPERTY] A rotation changes the decomposition, not the size.
            rng(20260913);
            n = 300;
            r = 7e6 * (rand(3, n) - 0.5);
            v = 7e3 * (rand(3, n) - 0.5);
            d = 1e3 * (rand(3, n) - 0.5);
            drtn = gjToolbox.frames.toRtn(d, r, v);
            tc.verifyEqual(vecnorm(drtn), vecnorm(d), 'RelTol', 1e-14);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tParallelStateIsRefused(tc)
            % [CONTRACT] A radial trajectory has no along-track direction.
            tc.verifyError(@() gjToolbox.frames.rtn([7e6; 0; 0], ...
                [7e3; 0; 0]), 'gjToolbox:frames:degenerate');
            tc.verifyError(@() gjToolbox.frames.rtn([0; 0; 0], ...
                [0; 7e3; 0]), 'gjToolbox:frames:degenerate');
        end

        function tShapesAreRefused(tc)
            % [CONTRACT] 3-by-N, and the three histories agree in N.
            tc.verifyError(@() gjToolbox.frames.rtn([1; 2], [1; 2]), ...
                'gjToolbox:frames:size');
            tc.verifyError(@() gjToolbox.frames.rtn(zeros(3, 4), ...
                zeros(3, 5)), 'gjToolbox:frames:size');
            [r, v] = tFrames.eccentricState();
            tc.verifyError(@() gjToolbox.frames.toRtn(zeros(3, 4), r, v), ...
                'gjToolbox:frames:size');
        end

        function tVectorisedOverHistory(tc)
            % [CONTRACT] N samples in, N pages out, and each page is its own.
            rng(20260914);
            n = 50;
            r = 7e6 * (rand(3, n) - 0.5);
            v = 7e3 * (rand(3, n) - 0.5);
            M = gjToolbox.frames.rtn(r, v);
            tc.verifySize(M, [3 3 n]);
            for k = [1 17 n]
                one = gjToolbox.frames.rtn(r(:, k), v(:, k));
                tc.verifyEqual(M(:, :, k), one, 'AbsTol', 0, ...
                    'a page differs from the same state computed alone');
            end
        end
    end

    % =====================================================================
    methods (Static)

        function [r, v] = eccentricState()
            %ECCENTRICSTATE Away from apsis, so r and v are not perpendicular.
            mu = 3.986004418e14;
            a = 8.0e6;
            r = [7.0e6; 2.5e6; 1.2e6];
            speed = sqrt(mu * (2 / norm(r) - 1 / a));
            dir = [0.35; 0.90; 0.26];
            v = speed * dir / norm(dir);
        end
    end
end
