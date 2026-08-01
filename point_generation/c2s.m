function [theta, phi] = c2s(x, y, z)
%C2S  Cartesian to spherical coordinates on the unit sphere.
%
%   [theta, phi] = c2s(x, y, z)
%
% Inputs
%   x, y, z : Cartesian coordinates
%
% Outputs
%   theta : colatitude in [0, pi]
%   phi   : longitude in [0, 2*pi)
theta = acos(z);
phi = atan2(y, x);
phi(phi<0) = phi(phi<0) + 2 * pi;
end