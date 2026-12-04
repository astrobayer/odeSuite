classdef Phase < uint8
%PHASE Enumerate the force-evaluation phases counted by gjToolbox.Budget.
%   The enumeration derives from UINT8 so that DOUBLE(gjToolbox.Phase.Predictor)
%   is the index of that phase in the Budget counter vector. That is the whole
%   point: the budget counter is a fixed-size double vector indexed by an
%   integer, never a containers.Map and never a dynamic field, because it sits
%   next to the force model in the hot loop (design rule R6).
%
%   The recommended hot-loop idiom resolves the index ONCE before the loop:
%
%     iPred = double(gjToolbox.Phase.Predictor);
%     for k = 1:N
%         budget.count(iPred);
%     end
%
%   SYNTAX
%     p   = gjToolbox.Phase.Predictor
%     idx = double(gjToolbox.Phase.Predictor)
%     nm  = gjToolbox.Phase.names()
%     n   = gjToolbox.Phase.numPhases()
%
%   PROPERTIES
%     (enumeration members; the underlying uint8 value is the counter index)
%     Startup       [1 x 1]  1  Evaluations inside the startup iteration,
%                                and inside every reseed (a declared
%                                restart rebuilds its stencil here).
%     Predictor     [1 x 1]  2  The P of PECE: one evaluation per step.
%     Corrector     [1 x 1]  3  Each C of PECE / PECEC.
%     Event         [1 x 1]  4  Evaluations spent locating an event.
%     Interpolant   [1 x 1]  5  Evaluations forced by dense output.
%     User          [1 x 1]  6  Evaluations a caller made outside the kernel.
%
%   METHODS
%     names       (Static) OUTPUT string [6 x 1] lowercase names, index order.
%     numPhases   (Static) OUTPUT double [1 x 1] number of phases, 6.
%
%   ERRORS
%     (none) Enumeration membership is enforced by MATLAB itself; the
%     string-to-index resolution that can fail lives in gjToolbox.Budget.indexOf
%     and throws gjToolbox:budget:phase.
%
%   ALGORITHM
%     Values are consecutive from 1 so that they can index a vector directly;
%     do not renumber them without changing gjToolbox.Budget.
%
%   EXAMPLE
%     b = gjToolbox.Budget();
%     b.count(gjToolbox.Phase.Predictor);
%     b.total   % 1
%
%   See also GJTOOLBOX.BUDGET.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

    enumeration
        Startup     (1)
        Predictor   (2)
        Corrector   (3)
        Event       (4)
        Interpolant (5)
        User        (6)
    end

    methods (Static)
        function nm = names()
            %NAMES Lowercase phase names in counter-index order.
            nm = ["startup"; "predictor"; "corrector"; "event"; ...
                  "interpolant"; "user"];
        end

        function n = numPhases()
            %NUMPHASES Number of phases, i.e. the length of the counter vector.
            n = 6;
        end
    end
end
