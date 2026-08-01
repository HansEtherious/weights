function res = reduced_regularity(x, y, z)
%REDUCED_REGULARITY  FTest function with lower global regularity
%
%   res = reduced_regularity(a, x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : 1/2 * |x^2-cos(5xy)/2+sin(5z)|^3
%

    res = abs(x.^2-cos(5*x.*y)/2+sin(5*z)).^3 / 2;
end
