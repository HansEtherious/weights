function res = renka3(x, y, z)
%RENKA3  Renka test function f3 on S^2.
%
%   res = renka3(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : test function value
%
%   General-purpose test function. Integration exact value is recorded in
%   integration/legacy/renka_integrals.json.

res = (1.25 + cos(5.4*y)) .* cos(6*z) ./ (6 + 6*(3*x - 1).^2);

end
