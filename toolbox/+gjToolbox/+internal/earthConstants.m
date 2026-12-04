function c = earthConstants()
%EARTHCONSTANTS Earth's gravity constants, the one copy every default reads.
%   The reference problems and the analysis tools default to Earth. The
%   default gravitational parameter was written out in eight places and the
%   J2 pair in two (decision D-323, rule R1: one authority per fact); every
%   default now reads it here. The values are the IERS 2010 conventions
%   (D-297); this toolbox models no gravity field (R9), so these are DEFAULTS
%   for test problems and examples, never a force model.
%
%   SYNTAX
%     c = gjToolbox.internal.earthConstants()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     c  struct [1 x 1]  Fields:
%          .Mu  double [1 x 1]  GM of the Earth, m^3/s^2 (3.986004418e14)
%          .Re  double [1 x 1]  Equatorial radius, m (6378136.6)
%          .J2  double [1 x 1]  Unnormalised zonal coefficient (1.0826359e-3)
%
%   ERRORS
%     (none) It takes no arguments and returns constants.
%
%   ALGORITHM
%     None. Three literals, in the only place they appear.
%
%   EXAMPLE
%     c = gjToolbox.internal.earthConstants();
%     period = 2*pi*sqrt((c.Re + 500e3)^3 / c.Mu)     % about 5677 s
%
%   REFERENCES
%     Petit, G. and Luzum, B. (eds.) (2010). IERS Conventions (2010). IERS
%     Technical Note 36, Table 1.1.
%
%   See also GJTOOLBOX.REFERENCEJ2, GJTOOLBOX.REFERENCETWOBODY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-04 10:00 UTC by Claude Opus 5.5 (Anthropic).

c = struct('Mu', 3.986004418e14, 'Re', 6378136.6, 'J2', 1.0826359e-3);
end
