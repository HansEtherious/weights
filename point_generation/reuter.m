function [theta, phi] = reuter(S)
%REUTER  Reuter grid on the unit sphere.
%
%   [theta, phi] = reuter(S)
%
%   Example 7.1.9 in Constructive Approximation on the Sphere with
%   Applications to Geomathematics (Freeden, Gervens, Schreiner, 1998).
%
% Inputs
%   S : grid resolution parameter (positive integer)
%
% Outputs
%   theta, phi : colatitude and longitude (column vectors)
    theta = (1:S-1) * (pi / S);
    gamma = floor(2 * pi ./ acos((cos(pi/S) - cos(theta).^2)./sin(theta).^2));
    theta = repelem(theta, gamma);
    phi = [];
    for i = 1:length(gamma)
        phi = [phi, ((1:gamma(i))-1/2)*2*pi/gamma(i)];
    end
    theta = [0, theta, pi];
    phi = [0, phi, 0];

    theta = theta(:); phi = phi(:);
end
