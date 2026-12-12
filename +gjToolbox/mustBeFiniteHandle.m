function mustBeFiniteHandle(f, nIn)
%MUSTBEFINITEHANDLE Validate a resolvable function handle of a given arity.
%   "Finite" here means RESOLVABLE - the handle points at a function that
%   exists and can be called - not numeric finiteness. A handle to a deleted
%   or shadowed function is the classic way an arc dies 40 minutes into a
%   30-day propagation, so the check is made once, up front.
%
%   WHO IT IS FOR. No toolbox entry point calls it:
%   gjToolbox.FunctionHandleSource checks a handle's arity itself, with its
%   own identifier. It is offered for callers and force-model authors who
%   take an acceleration handle in their own arguments blocks.
%
%   SYNTAX
%     gjToolbox.mustBeFiniteHandle(f)
%     gjToolbox.mustBeFiniteHandle(f, nIn)
%     arguments, f {gjToolbox.mustBeFiniteHandle(f, 3)}, end
%
%   INPUTS
%     f     function_handle [1 x 1]  The handle to validate. The toolbox
%                                    default signature is @(t, r, v) -> a.
%     nIn   double         [1 x 1]   Required number of inputs. Optional;
%                                    default 3. A handle declaring VARARGIN
%                                    (negative NARGIN) satisfies any NIN.
%
%   OUTPUTS
%     (none) Returns silently if F is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:finiteHandle   F is not a scalar function_handle, does not
%                                 resolve to an existing function, returns
%                                 nothing, or takes the wrong number of
%                                 inputs.
%
%   ALGORITHM
%     NARGIN(F) throws for an unresolvable handle; that throw is caught and
%     re-issued with the toolbox identifier so callers have one identifier to
%     match on. NARGOUT(F) == 0 is rejected because an acceleration function
%     that returns nothing cannot be integrated.
%
%   EXAMPLE
%     gjToolbox.mustBeFiniteHandle(@(t, r, v) -mu * r / norm(r)^3, 3);
%
%   See also GJTOOLBOX.MUSTBEDYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if nargin < 2
    nIn = 3;    % the @(t, r, v) convention of decision Q1
end

if ~(isa(f, 'function_handle') && isscalar(f))
    error('gjToolbox:validator:finiteHandle', ...
        'Expected a scalar function handle; got %s.', gjToolbox.valueSummary(f));
end

try
    na = nargin(f);
    no = nargout(f);
catch ME
    error('gjToolbox:validator:finiteHandle', ...
        ['Function handle %s does not resolve to an existing function ' ...
         '(%s). Check that the function is on the path.'], ...
        gjToolbox.valueSummary(f), ME.message);
end

if no == 0
    error('gjToolbox:validator:finiteHandle', ...
        ['Function handle %s returns no output; an acceleration function ' ...
         'must return a value.'], gjToolbox.valueSummary(f));
end

if na >= 0 && na ~= nIn
    error('gjToolbox:validator:finiteHandle', ...
        ['Function handle %s takes %d input(s); %d are required. The ' ...
         'toolbox calls acceleration functions as a = f(t, r, v).'], ...
        gjToolbox.valueSummary(f), na, nIn);
end
end
