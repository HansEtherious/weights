function res = zonal_legendre(degree, x, y, z)
%ZONAL_LEGENDRE  Zonal field P_l(n·x) on S^2.
%
%   res = zonal_legendre(degree, x, y, z)
%
% Inputs
%   degree : Legendre degree l
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : P_degree(n·x)
%
%   Pole n = [1, 2, 3]/sqrt(14).
%   Exact integral: 0 for degree > 0; 4*pi for P_0.

n = [1; 2; 3] / sqrt(14);
u = x * n(1) + y * n(2) + z * n(3);
% Numeric Legendre P_l(u) — avoid Symbolic Toolbox legendreP/sym path conflicts.
P = legendre(degree, u);
res = reshape(P(1, :), size(u));

end
