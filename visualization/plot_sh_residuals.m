function fig = plot_sh_residuals(residuals, log_limits, font_size)
%PLOT_SH_RESIDUALS  Pyramid heatmap of |spherical-harmonic integration residuals|.
%
%   plot_sh_residuals(residuals)
%   plot_sh_residuals(residuals, log_limits)
%   fig = plot_sh_residuals(residuals, log_limits, font_size)
%
% Inputs
%   residuals  : vector of SH integration residuals, length (L_max+1)^2
%   log_limits : [min_exp, max_exp] color scale 10^min .. 10^max (optional)
%   font_size  : axis/label font size (default 16)
%
% Outputs
%   fig : figure handle (when requested)

if nargin < 3 || isempty(font_size)
    font_size = 16;
end

N = length(residuals);
L_max = sqrt(N) - 1;
if abs(round(L_max) - L_max) > 1e-10
    error('Input vector length must be a perfect square (L_max+1)^2.');
end
L_max = round(L_max);

num_rows = L_max + 1;
max_cols = 2 * L_max + 1;
sh_grid = nan(num_rows, max_cols);

current_idx = 1;
for l = 0:L_max
    num_orders = 2 * l + 1;
    deg_res = residuals(current_idx:current_idx + num_orders - 1);
    col_start = (L_max + 1) - l;
    col_end = (L_max + 1) + l;
    sh_grid(l + 1, col_start:col_end) = abs(deg_res);
    current_idx = current_idx + num_orders;
end

panel_w = 900;
panel_h = round(panel_w * 0.72);
fig = figure('Color', 'w', 'Position', [80, 80, panel_w, panel_h]);
ax = axes(fig);

x_coords = -L_max:L_max;
y_coords = 0:L_max;
h = imagesc(ax, x_coords, y_coords, sh_grid);
set(h, 'AlphaData', ~isnan(sh_grid));
colormap(ax, jet);

set(ax, 'ColorScale', 'log');
if nargin > 1 && ~isempty(log_limits)
    e_clim = [10^log_limits(1), 10^log_limits(2)];
else
    e_clim = [1e-15, 1e1];
end
clim(ax, e_clim);

cb = colorbar(ax);
style_sphere_log_error_colorbar(cb, e_clim, font_size);

xlabel(ax, 'Order $k$', 'Interpreter', 'latex', 'FontSize', font_size + 1);
ylabel(ax, 'Degree $\ell$', 'Interpreter', 'latex', 'FontSize', font_size + 1);

axis(ax, 'tight');
axis(ax, 'equal');
set(ax, 'YDir', 'reverse');
set(ax, 'Color', 'none', 'Box', 'on', 'LineWidth', 0.8, ...
    'FontSize', font_size, 'TickLabelInterpreter', 'latex', 'Layer', 'top');

n_ticks = min(7, max(5, floor(L_max / 15) + 1));
xticks(ax, round(linspace(-L_max, L_max, n_ticks)));
yticks(ax, round(linspace(0, L_max, n_ticks)));

end
