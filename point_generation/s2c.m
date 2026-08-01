function [x, y, z] = s2c(theta, phi)
%S2C  Spherical to Cartesian coordinates on the unit sphere.
%
%   [x, y, z] = s2c(theta, phi)
%
% Inputs
%   theta : colatitude
%   phi   : longitude
%
% Outputs
%   x, y, z : unit-sphere Cartesian coordinates
x = sin(theta) .* cos(phi);
y = sin(theta) .* sin(phi);
z = cos(theta);
end