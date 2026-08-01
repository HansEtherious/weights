function plot_on_sphere_voronoi(theta, phi, d)
%PLOT_ON_SPHERE_VORONOI  Theta-phi scatter colored by Voronoi cell area.
%
%   plot_on_sphere_voronoi(theta, phi, d)
%
% Inputs
%   theta : colatitude coordinates
%   phi   : longitude coordinates
%   d     : Voronoi cell areas (weights)
figure;
scatter(phi, theta, 15, d, 'filled');
xlim([0, 2*pi]), ylim([0, pi]);
axis padded;
xticks([0, pi, 2*pi]);
xticklabels({'0', '\pi', '2\pi'});
yticks([0, pi]);
yticklabels({'0', '\pi'});
colorbar;
end