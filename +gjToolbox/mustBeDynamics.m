function mustBeDynamics(d)
%MUSTBEDYNAMICS Validate a scalar gjToolbox.Dynamics.
%   Accepts a scalar gjToolbox.Dynamics object - the adapter, not a
%   gjToolbox.DynamicsSource and not a bare function handle; wrap either
%   with gjToolbox.Dynamics(...) first.
%
%   WHO IT IS FOR. No toolbox entry point uses it: gjToolbox.propagate
%   accepts a handle, a source or a Dynamics and wraps what it is given.
%   It is offered for callers and force-model authors whose own functions
%   take an already wrapped dynamics, in an arguments block.
%
%   SYNTAX
%     gjToolbox.mustBeDynamics(d)
%     arguments, d {gjToolbox.mustBeDynamics}, end
%
%   INPUTS
%     d   gjToolbox.Dynamics  [1 x 1]   The value to validate.
%
%   OUTPUTS
%     (none) Returns silently if D is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:dynamics   D is not a scalar gjToolbox.Dynamics.
%
%   ALGORITHM
%     One ISA and one ISSCALAR test.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     gjToolbox.mustBeDynamics(dyn);          % ok
%     try
%         gjToolbox.mustBeDynamics(@(t, r, v) -r);   % a bare handle
%     catch err
%         disp(err.identifier)                % gjToolbox:validator:dynamics
%     end
%
%   See also GJTOOLBOX.MUSTBEFINITEHANDLE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if isa(d, 'gjToolbox.Dynamics') && isscalar(d)
    return
end

error('gjToolbox:validator:dynamics', ...
    ['Dynamics must be a scalar gjToolbox.Dynamics object; got ' ...
     '%s. Wrap a force ' ...
     'model or a function handle with gjToolbox.Dynamics(...) first.'], ...
    gjToolbox.valueSummary(d));
end
