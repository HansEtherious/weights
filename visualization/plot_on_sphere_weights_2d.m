function plot_on_sphere_weights_2d(w, theta, phi)
%PLOT_ON_SPHERE_WEIGHTS_2D  Theta-phi scatter colored by quadrature weight.
%
%   plot_on_sphere_weights_2d(w, theta, phi)
%
% Inputs
%   w     : quadrature weights
%   theta : colatitude coordinates
%   phi   : longitude coordinates
scatter(phi, theta, 15, w, 'filled');
xlim([0, 2*pi]), ylim([0, pi]);
axis padded;
xticks([0, pi, 2*pi]);
xticklabels({'0', '\pi', '2\pi'});

yticks([0, pi]);
yticklabels({'0', '\pi'});

colorbar('Location', 'eastoutside');
colormap(parula);
end