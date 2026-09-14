classdef tColumns < matlab.unittest.TestCase
%TCOLUMNS Tests for gjToolbox.coreColumns.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
        end
    end

    methods (Access = private)
        function [state, map] = filled(~, pMax)
            % a synthetic order-4 state with n = 2, stm columns and pMax
            % parameter slots, every entry a distinct value
            n = 2; M = 5;
            map = struct('n', n, 'mode', "stm+params", 'trajectory', 1, ...
                'stmPosition', 2:3, 'stmVelocity', 4:5, 'params', 5 + (1:pMax), ...
                'pMax', pMax, 'm', 5 + pMax);
            m = map.m;
            state = struct('order', 4, 'M', M, 'half', 2, 'top', 2, 'nodes', -2:2, ...
                'h', 1, 'n', n, 'm', m, 'node', 7, 'head', 3);
            k = 0;
            for f = {'r', 'v', 's', 'sc', 'S', 'Sc'}
                k = k + 1;
                state.(f{1}) = reshape(1:n * m, n, m) + 100 * k;
            end
            state.A = reshape(1:n * m * M, n * m, M) + 1000;
        end
    end

    methods (Test, TestTags = {'unit'})

        function tCloseDropsTheSlotAndShiftsHigherOnesDown(tc)
            % [UNIT] Closing slot 2 of 3 returns its [r; v] and the Phi of
            % the node, moves slot 3 into slot 2 in every field and the
            % ring, and zeroes the last slot everywhere.
            [st, map] = tc.filled(3);
            before = st;
            [st2, closed] = gjToolbox.coreColumns(st, map, 2, []);
            c2 = map.params(2); c3 = map.params(3);
            tc.verifyEqual(closed.slot, 2);
            tc.verifyEqual(closed.S, [before.r(:, c2); before.v(:, c2)]);
            tc.verifyEqual(closed.Phi, ...
                gjToolbox.VariationalSource.stmFromColumns(map, before.r, before.v));
            for f = {'r', 'v', 's', 'sc', 'S', 'Sc'}
                x = st2.(f{1}); x0 = before.(f{1});
                tc.verifyEqual(x(:, 1:c2 - 1), x0(:, 1:c2 - 1), f{1});
                tc.verifyEqual(x(:, c2), x0(:, c3), f{1});
                tc.verifyEqual(x(:, c3), zeros(2, 1), f{1});
            end
            ring0 = reshape(before.A, 2, map.m, 5); ring = reshape(st2.A, 2, map.m, 5);
            tc.verifyEqual(ring(:, c2, :), ring0(:, c3, :));
            tc.verifyEqual(ring(:, c3, :), zeros(2, 1, 5));
            tc.verifyEqual(ring(:, 1:c2 - 1, :), ring0(:, 1:c2 - 1, :));
            tc.verifyEqual(size(st2.A), size(before.A));
        end

        function tOpenInsertsAZeroColumnAndCloseThenOpenRoundTrips(tc)
            % [UNIT] Opening slot 1 shifts the occupied slots up; closing
            % all three and opening three leaves three zero columns with
            % the trajectory and STM columns untouched; opening into a
            % full block is refused, as are bad slots.
            [st, map] = tc.filled(3);
            [st1, ~] = gjToolbox.coreColumns(st, map, 3, []);   % free the last slot
            st2 = gjToolbox.coreColumns(st1, map, [], 1);
            p = map.params;
            tc.verifyEqual(st2.r(:, p(1)), zeros(2, 1));
            tc.verifyEqual(st2.r(:, p(2)), st.r(:, p(1)));
            tc.verifyEqual(st2.r(:, p(3)), st.r(:, p(2)));
            tc.verifyEqual(st2.r(:, 1:5), st.r(:, 1:5));
            [st3, closed] = gjToolbox.coreColumns(st, map, [1 2 3], [1 2 3]);
            tc.verifyEqual(numel(closed), 3);
            tc.verifyEqual([closed.slot], [1 2 3]);
            tc.verifyEqual(st3.r(:, p), zeros(2, 3));
            ring0 = reshape(st.A, 2, map.m, 5);
            expected = cat(2, ring0(:, 1:5, :), zeros(2, 3, 5));
            tc.verifyEqual(st3.A, reshape(expected, 2 * map.m, 5));
            tc.verifyError(@() gjToolbox.coreColumns(st, map, [], 1), ...
                'gjToolbox:columns:slot');
            tc.verifyError(@() gjToolbox.coreColumns(st, map, 4, []), ...
                'gjToolbox:columns:slot');
            tc.verifyError(@() gjToolbox.coreColumns(st, map, [1 1], []), ...
                'gjToolbox:columns:slot');
            tc.verifyError(@() gjToolbox.coreColumns(st1, map, [], [2 1]), ...
                'gjToolbox:columns:slot');
        end

    end

    methods (Test, TestTags = {'contract'})

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Documented equals raised, both directions.
            file = string(which('gjToolbox.coreColumns'));
            lines = readlines(file);
            [~, ~, block] = gjToolboxBuild.helpBlock(file);
            pat = 'gjToolbox:columns:[a-zA-Z]\w*';
            documented = unique(string(regexp(strjoin(block, newline), pat, 'match')));
            code = lines(~startsWith(strtrim(lines), "%"));
            thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
            tc.verifyEqual(sort(documented(:)), sort(thrown(:)));
        end

    end
end
