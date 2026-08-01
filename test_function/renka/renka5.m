function res = renka5(x, y, z)
%RENKA5  Renka-type Gaussian bump (tighter) on S^2.
%
%   res = renka5(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : test function value
%
%   General-purpose test function. Integration exact value is recorded in
%   integration/legacy/renka_integrals.json.

res = exp(-81/4 * ((x - 0.5).^2 + (y - 0.5).^2 + (z - 0.5).^2)) / 3;

end
