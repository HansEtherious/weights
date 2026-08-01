function plot_gram_matrix(point_set_name, w, degree, log_limits)
%PLOT_GRAM_MATRIX  Log-scale heatmap of |Y diag(w) Y'| for a weight vector.
%
%   plot_gram_matrix(point_set_name, w, degree)
%   plot_gram_matrix(point_set_name, w, degree, log_limits)
%
% Inputs
%   point_set_name : node-set identifier passed to spharm
%   w              : quadrature weight vector
%   degree         : maximum spherical-harmonic degree
%   log_limits     : [min_exp, max_exp] color limits (default [-15, 1])
Y = spharm(point_set_name, degree);
w = w(:);

if size(Y, 2) ~= numel(w)
	error('plot_gram_matrix:DimensionMismatch', ...
		'Weight vector length (%d) must match number of points in Y (%d).', ...
		numel(w), size(Y, 2));
end

G = abs(Y .* w' * Y');

figure;
x_coords = 1:size(G, 2);
y_coords = 1:size(G, 1);
h = imagesc(x_coords, y_coords, G);
set(h, 'AlphaData', ~isnan(G) & (G > 0));

cb = colorbar;
colormap(jet);
set(gca, 'ColorScale', 'log');
if nargin > 3 && ~isempty(log_limits)
    lower_limit = 10^log_limits(1);
    upper_limit = 10^log_limits(2);
    clim([lower_limit, upper_limit]); 
else
    clim([1e-15, 1e1]);
end

xlabel('Basis index');
ylabel('Basis index');

axis tight equal;
set(gca, 'YDir', 'normal');
set(gca, 'TickLabelInterpreter', 'latex');
set(gca, 'Color', 'none');
end