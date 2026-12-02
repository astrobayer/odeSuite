function [dyn, log] = mockDynamics(varargin)
%MOCKDYNAMICS A gjToolbox.Dynamics that RECORDS every call, ready to use.
%   IT WRAPS mockDynamicsSource RATHER THAN REPLACING IT. That class is 214
%   lines, is referenced by name from nine test classes, and is the backbone
%   of every contract test in the suite. A second mock would be worse than
%   none: the next reader could not tell which one is authoritative
%   (decision D-209). What this fixture adds is the two lines every caller
%   was writing for itself - the wrap into a gjToolbox.Dynamics and the
%   handle on the log.
%
%   THE LOG IS RETURNED SEPARATELY because the source keeps VALUE semantics,
%   which the interface requires and which the parfor-safety test checks. A
%   caller reads the history through the returned handle without the source
%   ever having handle semantics of its own.
%
%   SYNTAX
%     [dyn, log] = fixtures.mockDynamics()
%     [dyn, log] = fixtures.mockDynamics(Name = value, ...)
%
%   INPUTS
%     Name-value pairs, passed through to mockDynamicsSource unchanged:
%     StateSize, Accel, Gradient, Gp, ClaimsGradient, AvailableFrom,
%     ParametersPerBucket, BucketSeconds, Breakpoints, BreakpointKinds,
%     NativeEntry, EnforceSpan. They are NOT re-documented here, because a
%     second copy of that list is a second thing to keep in step; see
%     mockDynamicsSource.
%
%   OUTPUTS
%     dyn  gjToolbox.Dynamics [1 x 1]  prepared is the CALLER's business:
%          gjToolbox.internal.corePlan prepares it, so a fixture that prepared it
%          would hide a lifecycle step the contract tests exist to check.
%     log  mockDynamicsLog [1 x 1]  the recorder, a handle. .Prepares,
%          .Accels, .Releases, .Times, .Columns.
%
%   ERRORS
%     Every identifier mockDynamicsSource and gjToolbox.Dynamics document is
%     reachable through this function and is not restated here.
%
%   ACCURACY
%     Not applicable: the default acceleration is a(t, r, v) = -r, a unit
%     harmonic oscillator chosen to be CHEAP rather than physical, because
%     L9.1 requires the mock to be usable inside performance tests.
%
%   ALGORITHM
%     None. A constructor call, a wrap, and the log handle.
%
%   EXAMPLE
%     [dyn, log] = fixtures.mockDynamics(Breakpoints = 1800);
%     gjToolbox.propagate(dyn, [0 3600], [1; 0; 0], [0; 1; 0], ...
%         gjToolbox.Options(Step = 60));
%     log.Accels                      % how many evaluations it really made
%
%   LIMITATIONS
%     FiniteDifferenceFallback is left at its default. A test that wants the
%     "no partials at all" path asks for it, because turning it off here
%     would silently change what nine existing classes see.
%
%   See also MOCKDYNAMICSSOURCE, MOCKDYNAMICSLOG, FIXTURES.DISCONTINUOUS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

src = mockDynamicsSource(varargin{:});
log = src.Log;
dyn = gjToolbox.Dynamics(src);
end
