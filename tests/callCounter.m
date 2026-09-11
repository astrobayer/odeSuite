classdef callCounter < handle
%CALLCOUNTER A call counter for an OutputFcn, and nothing else.
%   A handle object rather than a closure over a captured variable, because
%   a closure in MATLAB captures by VALUE: a counter incremented inside an
%   anonymous function is invisible to the test that created it, which is
%   the sort of test that passes forever and measures nothing.
%
%   NOT NAMED WITH A t PREFIX, and that is the whole reason for the name.
%   The runner discovers every tests/t*.m classdef as a suite, so a fixture
%   called tStepCounter would be run as a test class with no tests in it -
%   which is the silent nothing-ran failure the runner exists to catch,
%   caused by the test tree rather than by the code.
%
%   SYNTAX
%     counter = callCounter()
%     stop = counter.tick()
%
%   PROPERTIES
%     Count   double  [1 x 1]  Calls made so far.
%     StopAt  double  [1 x 1]  Return true from tick() at this count.
%
%   METHODS
%     callCounter   Constructor. INPUT stopAt double [1x1], default 5.
%                   OUTPUT counter.
%     tick          Count one call. INPUTS none. OUTPUT stop logical [1x1].
%
%   ERRORS
%     (none)
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     counter = callCounter(3);
%     counter.tick();
%
%   See also TSTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    properties
        Count = 0
        StopAt = 5
    end

    methods
        function obj = callCounter(stopAt)
            %CALLCOUNTER Construct a counter that stops at STOPAT.
            arguments
                stopAt (1, 1) double = 5
            end
            obj.StopAt = stopAt;
        end

        function stop = tick(obj)
            %TICK Count one call and say whether to stop.
            obj.Count = obj.Count + 1;
            stop = obj.Count >= obj.StopAt;
        end
    end
end
