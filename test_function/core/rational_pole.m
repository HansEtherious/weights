function res = rational_pole(a, direction, x, y, z)
%RATIONAL_POLE  Pole-free rational 1/(a - n·x) on S^2 for a > 1.
%
%   res = rational_pole(a, direction, x, y, z)
%
% Inputs
%   a : pole parameter with a > 1
%   direction : pole direction (normalized internally)
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : 1/(a - n·x)
%
%   Exact integral: 2*pi*ln((a+1)/(a-1)).

d = direction(:) / norm(direction);
X = [x(:), y(:), z(:)];
res = 1 ./ (a - X * d);
res = reshape(res, size(x));

end
