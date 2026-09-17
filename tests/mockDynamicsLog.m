classdef mockDynamicsLog < handle
%MOCKDYNAMICSLOG The recorder a mock DynamicsSource writes its history into.
%   A separate handle object so that the SOURCE can keep value semantics,
%   which the interface requires (rule 5) and which the parfor-safety test
%   checks. A test reads the history without the source ever having handle
%   semantics of its own.
%
%   SYNTAX
%     log = mockDynamicsLog()
%
%   PROPERTIES
%     Prepares  double  [1 x 1]  prepare() calls
%     Accels    double  [1 x 1]  accel() calls
%     Releases  double  [1 x 1]  release() calls
%     Times     double  [1 x K]  every t the source was evaluated at, in
%                                the order it happened - which is what makes
%                                the non-monotonic-call prohibition
%                                checkable against behaviour rather than
%                                against a reading of the documentation
%     Columns   double  [1 x K]  the column count of each evaluation
%     NonFinite double  [1 x 1]  how many evaluations were handed a NaN or
%                                an Inf in t, R or V. A force model is
%                                entitled to assume its arguments are
%                                numbers; handing it a NaN and reading the
%                                NaN back out of the result is how a bad
%                                step hides as a plausible-looking answer,
%                                so the count is kept rather than the
%                                values (L9.3 item 5)
%
%   METHODS
%     mockDynamicsLog  Constructor. INPUTS none. OUTPUT log.
%     reset            Clear the history. INPUTS none. OUTPUT none.
%
%   ERRORS
%     (none)
%
%   ALGORITHM
%     None. This is a fixture.
%
%   EXAMPLE
%     log = mockDynamicsLog();
%     log.reset();
%
%   See also MOCKDYNAMICSSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 15:30 UTC by Claude Opus 5 (Anthropic).

    properties
        Prepares = 0
        Accels = 0
        NonFinite = 0
        Releases = 0
        Times = zeros(1, 0)
        Columns = zeros(1, 0)
    end

    methods
        function reset(obj)
            %RESET Clear the recorded history.
            obj.Prepares = 0;
            obj.Accels = 0;
            obj.NonFinite = 0;
            obj.Releases = 0;
            obj.Times = zeros(1, 0);
            obj.Columns = zeros(1, 0);
        end
    end
end
