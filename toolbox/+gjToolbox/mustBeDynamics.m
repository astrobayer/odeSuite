function mustBeDynamics(d)
%MUSTBEDYNAMICS Validate that a value is a dynamics source for the integrator.
%   Accepts a gjToolbox.Dynamics object. Because this validator is written at level L0
%   and gjToolbox.Dynamics is built at level L3, it DEGRADES GRACEFULLY: if the class
%   is not yet on the path, anything that could plausibly become one (an
%   object or a function handle) is accepted, so that L0 is usable before L3
%   exists. Once gjToolbox.Dynamics is on the path the check is strict. The degraded
%   branch is a build-order accommodation, not a permanent hole - L3 adds a
%   test that asserts the strict branch is the live one.
%
%   SYNTAX
%     gjToolbox.mustBeDynamics(d)
%     arguments, d {gjToolbox.mustBeDynamics}, end
%
%   INPUTS
%     d   gjToolbox.Dynamics  [1 x 1]   The bound dynamics source. Before L3 exists,
%                               any scalar object or function_handle.
%
%   OUTPUTS
%     (none) Returns silently if D is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:dynamics   D is not a gjToolbox.Dynamics object
%                             or is neither object nor function handle
%                             (degraded branch).
%
%   ALGORITHM
%     EXIST(...,'class') distinguishes "not a Dynamics object" from "Dynamics
%     does not exist yet", which are different failures and must not produce
%     the same diagnosis.
%
%   EXAMPLE
%     gjToolbox.mustBeDynamics(@(t,r,v) -3.986004418e14*r/norm(r)^3);
%
%   See also GJTOOLBOX.MUSTBEFINITEHANDLE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if isa(d, 'gjToolbox.Dynamics') && isscalar(d)
    return
end

if exist('gjToolbox.Dynamics', 'class') == 8
    error('gjToolbox:validator:dynamics', ...
        ['Dynamics must be a scalar gjToolbox.Dynamics object; got ' ...
         '%s. Wrap a force ' ...
         'model or a function handle with gjToolbox.Dynamics(...) first.'], ...
        gjToolbox.valueSummary(d));
end

% Degraded branch: gjToolbox.Dynamics (level L3) is not on the path yet.
%
% ISOBJECT IS NOT THE TEST IT LOOKS LIKE. It returns TRUE for a string, and
% the first MATLAB run caught exactly that: mustBeDynamics("kepler") was
% accepted. MATLAB's fundamental types are objects too, so the container
% types have to be named and refused explicitly.
isPlainData = isnumeric(d) || islogical(d) || ischar(d) || isstring(d) || ...
    iscell(d) || isstruct(d) || istable(d) || iscategorical(d) || ...
    isdatetime(d) || isduration(d);
if isPlainData || ~(isscalar(d) && (isobject(d) || isa(d, 'function_handle')))
    error('gjToolbox:validator:dynamics', ...
        ['Dynamics must be a scalar object or function handle; got %s. ' ...
         '(gjToolbox.Dynamics is not on the path, so only the weak check ran.)'], ...
        gjToolbox.valueSummary(d));
end
end
