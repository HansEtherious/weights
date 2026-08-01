function res = franke(x, y, z)
%FRANKE  Renka test function f1 on S^2 (historical Franke-type benchmark).
%
%   res = franke(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates on S^2
%
% Outputs
%   res : test function value
%
%   General-purpose test function for interpolation, integration, and
%   visualization. Integration exact value is recorded separately in
%   integration/legacy/renka_integrals.json.

res = ...
    .75 * exp(-((9*x-2).^2 + (9*y-2).^2 + (9*z-2).^2)/4) + ...
    .75 * exp(-((9*x+1).^2/49 - (9*y+1)/10 - (9*z+1)/10)) + ...
    .5 * exp(-((9*x-7).^2 + (9*y-3).^2 + (9*z-5).^2)/4) - ...
    .2 * exp(-(9*x-4).^2 - (9*y-7).^2 - (9*z-5).^2);

end
