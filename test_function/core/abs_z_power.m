function res = abs_z_power(alpha, x, y, z)
%ABS_Z_POWER  Zonal power law |z|^alpha on S^2.
%
%   res = abs_z_power(alpha, x, y, z)
%
% Inputs
%   alpha : exponent with alpha > -1
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : |z|^alpha
%
%   Exact integral: 4*pi/(alpha + 1) for alpha > -1.

res = abs(z) .^ alpha;

end
