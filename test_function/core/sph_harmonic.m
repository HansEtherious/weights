function res = sph_harmonic(ell, k, x, y, z)
%SPH_HARMONIC  Real spherical harmonic Y_{ell,k} using repo normalization.
%
%   res = sph_harmonic(ell, k, x, y, z)
%
% Inputs
%   ell : degree
%   k : order
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : Y_{ell,k}(x)

res = Y_lk(ell, k, x, y, z);

end
