function [theta, phi] = equidistribute(S)
%EQUIDISTRIBUTE  Equidistribution grid on the unit sphere.
%
%   [theta, phi] = equidistribute(S)
%
%   Example 7.1.11 in Constructive Approximation on the Sphere with
%   Applications to Geomathematics (Freeden, Gervens, Schreiner, 1998).
%
% Inputs
%   S : grid resolution parameter (positive integer)
%
% Outputs
%   theta, phi : colatitude and longitude (column vectors)
    theta = (1:S-1) * (pi / S);
    gamma = [4*(1:floor(S/2)), 4*(S-(floor(S/2)+1:S-1))];
    theta = repelem(theta, gamma);
    phi = [];
    for i = 1:length(gamma)
        phi = [phi, ((1:gamma(i))-1/2)*2*pi/gamma(i)];
    end
    theta = [0, theta, pi];
    phi = [0, phi, 0];

    theta = theta(:); phi = phi(:);
end

