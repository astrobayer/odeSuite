function t = tolerance(name)
%TOLERANCE The registry of tolerances that are SHARED between test classes.
%   WHAT IS IN HERE AND WHAT IS DELIBERATELY NOT (decision D-209, approved by
%   the owner 2026-09-16). L9.1 asks for a registry so that there are "no
%   bare magic numbers anywhere in the suite". Taken literally that is about
%   three hundred edits across forty files, and it would make the suite worse
%   in one specific way: most of those literals already carry their origin in
%   a comment on the line above them - "measured 1.22e-16, asserted at 1e-15
%   with a margin of eight" - and moving the number into a registry puts the
%   number and its justification in different files.
%
%   THE RULE'S PURPOSE IS THAT A TOLERANCE CARRIES ITS ORIGIN, and a comment
%   beside the assertion serves that better than an indirection. So:
%
%     IN HERE      a tolerance that encodes a fact SEVERAL classes depend on.
%                  Those are one fact, and one fact must not be written down
%                  twice and allowed to drift.
%     NOT IN HERE  a band measured once, for one assertion. It stays beside
%                  that assertion, where its measurement already is.
%
%   EVERY ENTRY CITES A SOURCE IN THE SHIPPED CODE, not a preference. If a
%   source changes, the test that checks this registry against it fails,
%   which is the point of having it.
%
%   SYNTAX
%     t = fixtures.tolerance(name)
%     names = fixtures.tolerance()
%
%   INPUTS
%     name  string [1 x 1]  One of the names in OUTPUTS. Omit to get them all.
%
%   OUTPUTS
%     t  double [1 x 1]  The tolerance, or, when called with no argument, a
%                        string [1 x K] of every registered name.
%
%     The registry:
%       "keplerOracle"    1e-8 m     gjToolbox.workPrecision's ACCURACY
%                                    section: on a 7e6 m orbit an error
%                                    below this is at gjToolbox.
%                                    referenceKepler's own floor and says
%                                    more about the oracle than about the
%                                    integrator.
%       "keplerAnomaly"   1e-14      gjToolbox.referenceKepler's documented
%                                    default Tol on the universal anomaly.
%       "fdGradient"      1e-8       gjToolbox.Dynamics's fallback warning:
%                                    central differences reach about this,
%                                    which caps any state transition matrix
%                                    built from them (decision Q2).
%       "correctorFloor"  8 * eps    gjToolbox.Options's documented
%                                    CorrectorTol default: the relative
%                                    floor every kernel iterates to.
%       "leoRoundoff"     eps * 6.878e6, about 1.53e-9 m
%                                    The last-bit resolution of a position
%                                    on the circular fixture's orbit. A
%                                    difference below it is arithmetic, not
%                                    integration.
%
%   ERRORS
%     fixtures:tolerance:unknown  The name is not registered. The message
%                                 lists every name, because a typo and a
%                                 tolerance that was never registered look
%                                 identical at the call site.
%
%   ACCURACY
%     Not applicable: these are the documented values of other components,
%     reproduced here so that several classes cannot each hold their own
%     copy. tFixtures asserts each against its source where the source is
%     reachable from MATLAB.
%
%   ALGORITHM
%     A lookup. The values are literals rather than reads of the sources
%     they cite, because two of the sources are prose in a help block and a
%     test comparing against prose would be comparing against a parse.
%
%   EXAMPLE
%     tc.verifyLessThan(err, fixtures.tolerance("keplerOracle"));
%
%   LIMITATIONS
%     Five entries, and it should stay small. A registry that grows to hold
%     every band in the suite is the literal reading this decision declined.
%
%   See also FIXTURES.CIRCULAR, FIXTURES.LEOSTATE, GJTOOLBOX.OPTIONS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

arguments
    name string {mustBeScalarOrEmpty} = string.empty
end

registry = struct( ...
    'keplerOracle', 1e-8, ...
    'keplerAnomaly', 1e-14, ...
    'fdGradient', 1e-8, ...
    'correctorFloor', 8 * eps, ...
    'leoRoundoff', eps * 6.878e6);

if isempty(name)
    t = string(fieldnames(registry)).';
    return
end

if ~isfield(registry, name)
    error('fixtures:tolerance:unknown', ...
        ['"%s" is not a registered tolerance. The registry holds %s. A ' ...
         'band measured once for one assertion is NOT registered here ' ...
         'by design - it belongs beside that assertion, with its ' ...
         'measurement (decision D-209).'], name, ...
        strjoin(string(fieldnames(registry)).', ", "));
end
t = registry.(name);
end
