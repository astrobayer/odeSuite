function [vdyn, map] = modelVariational(dyn, mode, options)
%MODELVARIATIONAL Extend a dynamics with the state transition matrix and sensitivities.
%   Turns a gjToolbox.Dynamics whose source has a gradient into the EXTENDED
%   second-order system whose extra columns are the state transition matrix
%   and the parameter sensitivities (handover L3.3, design rule R4). This is
%   the capability v1.8 lacked, and it is what orbit determination needs
%   from an integrator.
%
%   THEORY. With a = a(t, r, v, p), Phi = d[r; v]/d[r0; v0] and S =
%   d[r; v]/dp, the position blocks Phi_r, S_r obey the SECOND-ORDER
%   variational equations
%       Phi_r'' = Gr Phi_r + Gv Phi_r'
%       S_r''   = Gr S_r   + Gv S_r'   + Gp
%   with Gr = da/dr, Gv = da/dv, Gp = da/dp and Phi_r(t0) = [I 0],
%   Phi_r'(t0) = [0 I], S_r(t0) = 0, S_r'(t0) = 0. They have the SAME form
%   as the trajectory, so the same Gauss-Jackson kernel integrates them on
%   the same grid as extra columns of the n-by-m state: no separate
%   integrator, no first-order stacking. Gr, Gv, Gp are evaluated once per
%   call at the trajectory column and applied to all other columns with one
%   matrix multiply; the columns are LINEAR in the state, so a corrector
%   never needs to iterate on them past the trajectory column (L4 exploits
%   this under CorrectorIters = "auto").
%
%   TIME-WINDOWED SENSITIVITY COLUMNS (decision Q3, D-37 I9). A windowed
%   parameter's sensitivity is identically zero before its window opens;
%   while the window is open it is propagated under the inhomogeneous
%   equation with Gp; when it closes, Gp is zero and the column is simply
%   transported by Phi, so the driver stores the 2n-vector at the closing
%   node together with Phi(t_j, t0) and reconstructs any later value as
%       d[r; v]/dp_j (t) = Phi(t, t0) Phi(t_j, t0)^-1 d[r; v]/dp_j (t_j).
%   Net effect: m = 1 + 2n + pMax with pMax the LARGEST NUMBER OF
%   SIMULTANEOUSLY ACTIVE parameters (3 or 6 for empirical accelerations),
%   not 1 + 2n + p: a 1-day arc with 15-minute buckets carries ~10 columns
%   instead of 295, and the stored closed-bucket data is B (2n + (2n)^2)
%   doubles - trivial. GLOBAL parameters (windows (-Inf, +Inf)) are never
%   columns: their sensitivities are the force-model toolbox's business
%   through the variation-of-parameters integral over the Phi this system
%   delivers. Memory: n-by-m per node, so 10 columns at n = 3 is 30 doubles
%   per node for R and again for V.
%
%   SYNTAX
%     vdyn = gjToolbox.modelVariational(dyn, mode)
%     [vdyn, map] = gjToolbox.modelVariational(dyn, mode, Name = Value)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  Unprepared or prepared; its source
%                                     must have a gradient (Q2) unless
%                                     AllowFiniteDifferences is true.
%     mode  string  [1 x 1]           "none" | "stm" | "params" |
%                                     "stm+params". "params" REQUIRES the
%                                     STM (the reconstruction needs it) and
%                                     is an error, not silently upgraded.
%
%   OPTIONS
%     MaxActive               double  [1 x 1]  pMax, the parameter slots.
%                                              Default: computed from the
%                                              prepared ParameterSpec as the
%                                              maximum number of windowed
%                                              parameters active at any
%                                              instant, when dyn is
%                                              prepared; else required for
%                                              "stm+params".
%     AllowFiniteDifferences  logical [1 x 1]  Accept a source without a
%                                              gradient and use the
%                                              adapter's central-difference
%                                              fallback (~1e-8 relative,
%                                              which caps Phi). Default
%                                              false.
%
%   OUTPUTS
%     vdyn  gjToolbox.Dynamics [1 x 1]  Wraps a gjToolbox.VariationalSource;
%                                     shares dyn's Budget; for mode "none"
%                                     it is dyn itself.
%     map   struct  [1 x 1]           The ColumnMap: .n, .m, .mode,
%                                     .trajectory, .stmPosition,
%                                     .stmVelocity, .params, .pMax. Also
%                                     vdyn.Source.ColumnMap.
%
%   ERRORS
%     gjToolbox:variational:mode           mode is not one of the four.
%     gjToolbox:variational:paramsNeedStm  mode "params" without "stm".
%     gjToolbox:variational:noGradient     dyn's source has no gradient and
%                                          AllowFiniteDifferences is false.
%     gjToolbox:variational:maxActive      "stm+params" with an unprepared
%                                          dyn and no MaxActive.
%
%   ALGORITHM
%     See gjToolbox.VariationalSource. pMax from a spec: sweep the window
%     edges and take the maximum count of open half-open windows.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
%     [vdyn, map] = gjToolbox.modelVariational(dyn, "stm");
%     g = gjToolbox.Grid(0, 5, 100);
%     ctx = gjToolbox.DynamicsSource.context(g, StateSize = 3, MaxColumns = map.m);
%     vdyn.prepare(ctx);
%     r0 = [7e6; 0; 0]; v0 = [0; 7.5e3; 0];
%     [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, r0, v0);
%     A = vdyn.accel(0, R0, V0);         % columns 2:4 are Gr, columns 5:7 are Gv
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, Springer,
%     section 7.3 (variational equations).
%
%   See also GJTOOLBOX.VARIATIONALSOURCE, GJTOOLBOX.DYNAMICS,
%   GJTOOLBOX.DYNAMICSSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    mode (1, 1) string
    options.MaxActive double = []
    options.AllowFiniteDifferences (1, 1) logical = false
end

if ~any(mode == ["none", "stm", "params", "stm+params"])
    error('gjToolbox:variational:mode', ...
        'mode must be "none", "stm", "params" or "stm+params"; got "%s".', mode);
end
if mode == "params"
    error('gjToolbox:variational:paramsNeedStm', ...
        ['mode "params" needs the state transition matrix for the windowed ' ...
         'reconstruction; ask for "stm+params".']);
end
if mode == "none"
    vdyn = dyn;
    map = struct('n', dyn.Source.StateSize, 'mode', "none", 'trajectory', 1, ...
        'stmPosition', zeros(1, 0), 'stmVelocity', zeros(1, 0), ...
        'params', zeros(1, 0), 'pMax', 0, 'm', 1);
    return
end
if ~dyn.HasGradient && ~options.AllowFiniteDifferences
    error('gjToolbox:variational:noGradient', ...
        ['%s declares no analytic gradient. Pass AllowFiniteDifferences = true ' ...
         'to accept the adapter''s central-difference fallback (~1e-8 relative, ' ...
         'which caps the accuracy of Phi), or implement gradient().'], ...
        class(dyn.Source));
end

pMax = 0;
if mode == "stm+params"
    if ~isempty(options.MaxActive)
        pMax = options.MaxActive;
    elseif dyn.IsPrepared
        pMax = iMaxActive(dyn.ParameterSpec);
    else
        error('gjToolbox:variational:maxActive', ...
            ['"stm+params" on an unprepared dynamics needs MaxActive (the ' ...
             'parameter slots); prepare it first or pass the number.']);
    end
end

src = gjToolbox.VariationalSource(dyn, mode, pMax);
vdyn = gjToolbox.Dynamics(src, Budget = dyn.Budget);
map = src.ColumnMap;
end

% -------------------------------------------------------------------------
function pMax = iMaxActive(spec)
%IMAXACTIVE Largest number of windowed parameters open at one instant.
w = ~gjToolbox.DynamicsSource.isGlobal(spec);
if ~any(w)
    pMax = 0;
    return
end
from = spec.ActiveFrom(w);
to = spec.ActiveTo(w);
edges = unique([from, to]);
pMax = 0;
for e = edges
    pMax = max(pMax, nnz(from <= e & e < to));
end
end
