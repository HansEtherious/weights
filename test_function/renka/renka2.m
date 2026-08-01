function res = renka2(x, y, z)
%RENKA2  Renka test function f2 on S^2.
%
%   res = renka2(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : test function value
%
%   General-purpose test function. Integration exact value is recorded in
%   integration/legacy/renka_integrals.json.

res = (tanh(9*z - 9*x - 9*y) + 1) / 9;

end
