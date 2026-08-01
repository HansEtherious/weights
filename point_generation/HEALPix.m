function [theta, phi] = HEALPix(S)
%HEALPIX  HEALPix grid in RING scheme.
%
%   [theta, phi] = HEALPix(S)
%
% Inputs
%   S : grid resolution parameter (positive integer)
%
% Outputs
%   theta, phi : colatitude and longitude (column vectors)
k = (1:S-1)';
theta_north = acos(1 - k.^2 ./ (3 * S^2));
n_max = 4 * k - 1;
phi_north = zeros(sum(n_max + 1), 1);
offsets = [0; cumsum(n_max + 1)];

for i = 1:length(k)
    idx = offsets(i)+1:offsets(i+1);
    phi_north(idx) = pi * ((0:4*k(i)-1)'+0.5) / (2*k(i));
end
theta_north = repelem(theta_north, n_max+1);

k = (S-1:-1:1)';
theta_south = acos(1 - k.^2 ./ (3 * S^2));
n_max = 4 * k - 1;
phi_south = zeros(sum(n_max + 1), 1);
offsets = [0; cumsum(n_max + 1)];

for i = 1:length(k)
    idx = offsets(i)+1:offsets(i+1);
    phi_south(idx) = pi * ((0:4*k(i)-1)'+0.5) / (2*k(i));
end
theta_south = repelem(theta_south, n_max+1);

% EQUATORIAL
k = (S:3*S)';
theta = acos((4*S-2*k)/(3*S));
delta = repelem(pi* 0.5 * (~mod(k+S,2)) / (2*S), 4*S);
phi = repmat(pi * (0:4*S-1)' / (2*S), 2*S+1, 1);
phi = phi + delta;

theta = repelem(theta, 4*S);

theta = [theta_north(:); theta(:); pi-theta_south(:)];
phi = [phi_north(:); phi(:); phi_south(:)];

end