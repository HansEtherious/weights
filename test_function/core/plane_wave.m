function res = plane_wave(lambda, direction, x, y, z)
%PLANE_WAVE  Cosine plane wave cos(lambda * n·x) on S^2.
%
%   res = plane_wave(lambda, direction, x, y, z)
%
% Inputs
%   lambda : angular frequency
%   direction : propagation direction (normalized internally)
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : cos(lambda * n·x)
%
%   Exact integral: 4*pi*sin(lambda)/lambda.

d = direction(:) / norm(direction);
res = cos(lambda * (x * d(1) + y * d(2) + z * d(3)));

end
