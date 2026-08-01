function res = compute_sh_residuals(point_set_name, w, degree)
%COMPUTE_SH_RESIDUALS  Spherical-harmonic integration residuals of weights.
%
%   res = compute_sh_residuals(point_set_name, w, degree)
%
% Inputs
%   point_set_name : node-set identifier passed to spharm
%   w              : quadrature weight vector
%   degree         : maximum spherical-harmonic degree
%
% Outputs
%   res : residual vector Y*w - b for the exactness system

Y = spharm(point_set_name, degree);
b = zeros(size(Y, 1), 1); b(1) = sqrt(4*pi);
res = Y * w - b;
end
