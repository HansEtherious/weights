function res = rat(a, p, x, y, z)
%RAT  Pole-free rational 1/(a - p·x) on S^2 for a > 1.
%
%   res = rat(a, p, x, y, z)
%
% Inputs
%   a : pole parameter with a > 1
%   p : unit pole direction (3-by-1)
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : 1/(a - p·x)
%
%   Exact integral: 2*pi*ln((a+1)/(a-1)).

X = [x, y, z];
res = 1 ./ (a - X * p);

end


% I = 2π ln((a+1)/(a-1))
