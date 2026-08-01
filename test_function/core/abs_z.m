function res = abs_z(a, x, y, z)
%ABS_Z  Zonal power law |z|^a on S^2.
%
%   res = abs_z(a, x, y, z)
%
% Inputs
%   a : nonnegative exponent
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : |z|^a
%
%   Exact integral: (4*pi)/(1 + a) for a > -1.

    res = abs(z).^a;
end

% I = (4π) / (1 + a)
