function res = Y_lk(l, k, x, y, z)
%Y_LK  Real spherical harmonic via ylm on S^2.
%
%   res = Y_lk(l, k, x, y, z)
%
% Inputs
%   l : degree
%   k : order
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : Y_{l,k}(x)

theta = acos(z); phi = atan2(y, x);
res = ylm(l, k, theta, phi, 0, 1e-12, 0, 1);
res = res(:);

end
