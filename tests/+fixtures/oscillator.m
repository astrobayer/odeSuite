function s = oscillator()
%OSCILLATOR The unit-scale harmonic oscillator, exactly solvable.
%   omega = [1.0; 1.7; 0.4], which is deliberately IRRATIONAL IN RATIO so
%   that the three axes never come back into phase over a test arc: a defect
%   that couples them has nowhere to hide behind a coincidence.
%
%   WHY IT IS THE RIGHT PROBLEM FOR SOME CLAIMS AND THE WRONG ONE FOR
%   OTHERS. Its Jacobian is the CONSTANT -diag(omega.^2), so the one-step map
%   of any Runge-Kutta method on it is linear and its Jacobian IS the map -
%   which is what lets tIrkGauss assemble Phi exactly, with no differencing
%   (decision D-96). The same property makes it blind to anything that
%   depends on the Jacobian VARYING: a Phi built from a frozen Jacobian is
%   identical here and wrong by nine per cent on two-body, which is why the
%   two-body symplecticity test exists (decision D-202).
%
%   SYNTAX
%     s = fixtures.oscillator()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     s  struct [1 x 1]  Fields:
%       .Omega   double [3 x 1]  [1.0; 1.7; 0.4] rad/s
%       .R0      double [3 x 1]  [1; 0.3; -0.2], a state with no symmetry
%       .V0      double [3 x 1]  [0; 0.5; 0.1]
%       .Source  gjToolbox.DynamicsSource [1 x 1]  the shipped reference
%       .Truth   function_handle  [r, v] = Truth(t), the closed form
%
%   ERRORS
%     (none) This function takes no input.
%
%   ACCURACY
%     The truth is CLOSED FORM, not an integration:
%     gjToolbox.referenceTruthOscillator. So a test against it measures the
%     integrator alone, with no oracle error to subtract - which is what
%     makes this problem worth having beside a Kepler arc, where the oracle
%     has a floor near 1e-8 m.
%
%   ALGORITHM
%     None. The constants and two shipped functions.
%
%   EXAMPLE
%     s = fixtures.oscillator();
%     [r, v] = s.Truth(0.05);
%
%   LIMITATIONS
%     Unit scale and linear. It says nothing about an orbit, and its
%     constant Jacobian is a blind spot, named above.
%
%   See also FIXTURES.CIRCULAR, GJTOOLBOX.REFERENCEOSCILLATOR,
%   GJTOOLBOX.REFERENCETRUTHOSCILLATOR.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 07:50 UTC by Claude (Anthropic).

omega = [1.0; 1.7; 0.4];
s = struct( ...
    'Omega', omega, ...
    'R0', [1; 0.3; -0.2], ...
    'V0', [0; 0.5; 0.1], ...
    'Source', gjToolbox.referenceOscillator(omega), ...
    'Truth', @(t) iTruth(omega, t));
end

% =========================================================================
function varargout = iTruth(omega, t)
%ITRUTH The closed form, from the state this fixture documents.
[r, v] = gjToolbox.referenceTruthOscillator(omega, [1; 0.3; -0.2], ...
    [0; 0.5; 0.1], t);
varargout = {r, v};
end
