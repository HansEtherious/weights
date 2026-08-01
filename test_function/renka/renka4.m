function res = renka4(x, y, z)
%RENKA4  Renka-type Gaussian bump on S^2.
%
%   res = renka4(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : test function value
%
%   General-purpose test function. Integration exact value is recorded in
%   integration/legacy/renka_integrals.json.

res = exp(-81/16 * ((x - 0.5).^2 + (y - 0.5).^2 + (z - 0.5).^2)) / 3;

end
