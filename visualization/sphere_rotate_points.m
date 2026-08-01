function [x2, y2, z2] = sphere_rotate_points(x, y, z, tilt_deg, azimuth_deg)
%SPHERE_ROTATE_POINTS  Rotate unit-sphere samples before field evaluation.
%
%   [x2, y2, z2] = sphere_rotate_points(x, y, z, tilt_deg, azimuth_deg)
%
%   Applies R = Rx(tilt) * Rz(azimuth) to each (x, y, z). Used by
%   plot_sphere_mollweide to reorient the displayed field.
%
% Inputs
%   x, y, z      : unit-sphere Cartesian coordinates
%   tilt_deg     : rotation about x (default 0)
%   azimuth_deg  : rotation about z (default 0)
%
% Outputs
%   x2, y2, z2 : rotated coordinates

if nargin < 4 || isempty(tilt_deg)
    tilt_deg = 0;
end
if nargin < 5 || isempty(azimuth_deg)
    azimuth_deg = 0;
end

if abs(tilt_deg) < 1e-12 && abs(azimuth_deg) < 1e-12
    x2 = x;
    y2 = y;
    z2 = z;
    return;
end

tilt = tilt_deg * pi / 180;
az = azimuth_deg * pi / 180;

Rx = [1, 0, 0; ...
      0, cos(tilt), -sin(tilt); ...
      0, sin(tilt),  cos(tilt)];
Rz = [cos(az), -sin(az), 0; ...
      sin(az),  cos(az), 0; ...
      0,        0,       1];
R = Rx * Rz;

sz = size(x);
v = R * [x(:)'; y(:)'; z(:)'];
x2 = reshape(v(1, :), sz);
y2 = reshape(v(2, :), sz);
z2 = reshape(v(3, :), sz);

end
