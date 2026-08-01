function h = plot_on_sphere_weights_2d_3d(w, theta, phi, varargin)
%PLOT_ON_SPHERE_WEIGHTS_2D_3D  Theta-phi map and 3D sphere weight panels.
%
%   h = plot_on_sphere_weights_2d_3d(w, theta, phi)
%   h = plot_on_sphere_weights_2d_3d(w, theta, phi, 'Name', value, ...)
%   h = plot_on_sphere_weights_2d_3d(w, theta, phi, title_string)   % legacy
%
%   Side-by-side panels share one colormap and color limits: a longitude-
%   colatitude scatter on the left and equal-size nodes on a semi-transparent
%   unit sphere on the right (as in the legacy helper, with experiment styling).
%
% Inputs
%   w     : quadrature weights
%   theta : colatitude (radians)
%   phi   : longitude (radians)
%
% Name-Value options
%   'Figure'                 : figure handle (default: new figure)
%   'Title'                  : LaTeX figure title (default '')
%   'View'                   : 3D view [az el] (default [40 15])
%   'MarkerSize'             : marker area in points^2 (default 36)
%   'SphereAlpha'            : 3D sphere face alpha (default 0.50)
%   'Colormap'               : colormap name or array (default 'jet')
%   'ColorCenter'            : reference weight for symmetric limits (default [])
%   'FontSize'               : tick-label size (default 14)
%   'ColorbarLabelFontSize'  : colorbar label size (default FontSize + 2)
%
% Outputs
%   h : struct with figure, axes2d, axes3d, colorbar handles

% Legacy API: plot_on_sphere_weights_2d_3d(w, theta, phi, title_string)
if nargin == 4 && (ischar(varargin{1}) || isstring(varargin{1}))
    varargin = {'Title', varargin{1}};
end

p = inputParser;
p.FunctionName = 'plot_on_sphere_weights_2d_3d';
addParameter(p, 'Figure', [], @(v) isempty(v) || ishandle(v));
addParameter(p, 'Title', '', @(v) ischar(v) || isstring(v));
addParameter(p, 'View', [40, 15], @(v) isnumeric(v) && numel(v) == 2);
addParameter(p, 'MarkerSize', 36, @(v) isscalar(v) && v > 0);
addParameter(p, 'SphereAlpha', 0.50, @(v) isscalar(v) && v >= 0 && v <= 1);
addParameter(p, 'Colormap', 'jet', @(v) ischar(v) || isstring(v) || isnumeric(v));
addParameter(p, 'ColorCenter', [], @(v) isempty(v) || (isscalar(v) && isfinite(v)));
addParameter(p, 'FontSize', 14, @(v) isscalar(v) && v > 0);
addParameter(p, 'ColorbarLabelFontSize', [], @(v) isempty(v) || (isscalar(v) && v > 0));
parse(p, varargin{:});
opts = p.Results;

w = w(:);
theta = theta(:);
phi = phi(:);
x = sin(theta) .* cos(phi);
y = sin(theta) .* sin(phi);
z = cos(theta);

if isempty(opts.Figure)
    fig = figure('Color', 'w', 'Renderer', 'opengl', ...
        'Units', 'inches', 'Position', [2, 2, 10.0, 4.2]);
else
    fig = figure(opts.Figure);
    set(fig, 'Color', 'w', 'Renderer', 'opengl');
end

ax2d = axes(fig, 'Position', [0.06, 0.14, 0.42, 0.78]);
ax3d = axes(fig, 'Position', [0.52, 0.10, 0.34, 0.82]);

cmap = resolve_sphere_weight_colormap(opts.Colormap);
[clo, chi] = sphere_weight_clim(w, opts.ColorCenter);
cbar_label = 'quadrature weight $w_j$';

plot_on_sphere_weights_2d_panel(ax2d, phi, theta, w, opts);
plot_on_sphere_weights_3d_panel(ax3d, x, y, z, w, opts);

colormap(fig, cmap);
clim(ax2d, [clo, chi]);
clim(ax3d, [clo, chi]);

cb = colorbar(ax3d, 'Location', 'eastoutside');
cb.Label.String = cbar_label;
cb.Label.Interpreter = 'latex';
cb.TickLabelInterpreter = 'latex';
cb.FontSize = opts.FontSize;
if isempty(opts.ColorbarLabelFontSize)
    cb.Label.FontSize = opts.FontSize + 2;
else
    cb.Label.FontSize = opts.ColorbarLabelFontSize;
end
cb.Units = 'normalized';
cb.Position = [0.88, 0.14, 0.025, 0.74];

if strlength(string(opts.Title)) > 0
    sgtitle(fig, string(opts.Title), 'Interpreter', 'latex', ...
        'FontSize', opts.FontSize + 4);
end

try
    ax2d.Toolbar.Visible = 'off';
    ax3d.Toolbar.Visible = 'off';
catch
end

h = struct('figure', fig, 'axes2d', ax2d, 'axes3d', ax3d, 'colorbar', cb);
end

function plot_on_sphere_weights_2d_panel(ax, phi, theta, w, opts)
axes(ax); %#ok<LAXES>
scatter(ax, phi, theta, opts.MarkerSize, w, 'filled', ...
    'MarkerEdgeColor', [0.15, 0.15, 0.15], 'LineWidth', 0.2);
xlim(ax, [0, 2 * pi]);
ylim(ax, [0, pi]);
axis(ax, 'equal');
axis(ax, 'padded');
set(ax, 'Box', 'on', 'LineWidth', 0.8, 'FontSize', opts.FontSize, ...
    'TickLabelInterpreter', 'latex', 'Layer', 'top');
xticks(ax, [0, pi, 2 * pi]);
xticklabels(ax, {'$0$', '$\pi$', '$2\pi$'});
yticks(ax, [0, pi]);
yticklabels(ax, {'$0$', '$\pi$'});
xlabel(ax, 'Longitude $\varphi$', 'Interpreter', 'latex', 'FontSize', opts.FontSize);
ylabel(ax, 'Colatitude $\theta$', 'Interpreter', 'latex', 'FontSize', opts.FontSize);
grid(ax, 'off');
end

function plot_on_sphere_weights_3d_panel(ax, x, y, z, w, opts)
axes(ax); %#ok<LAXES>
hold(ax, 'on');
if isprop(ax, 'SortMethod')
    ax.SortMethod = 'depth';
end

[sx, sy, sz] = sphere(60);
r = 0.998;
surf(ax, r * sx, r * sy, r * sz, ...
    'FaceColor', [0.80, 0.80, 0.82], ...
    'FaceAlpha', opts.SphereAlpha, ...
    'EdgeColor', 'none', ...
    'FaceLighting', 'gouraud', ...
    'AmbientStrength', 0.45, ...
    'DiffuseStrength', 0.70);

scatter3(ax, x, y, z, opts.MarkerSize, w, 'Marker', 'o', 'MarkerEdgeColor', 'none');

camlight('headlight');
axis(ax, 'equal');
axis(ax, 'tight');
axis(ax, 'off');
xlim(ax, [-1.05, 1.05]);
ylim(ax, [-1.05, 1.05]);
zlim(ax, [-1.05, 1.05]);
view(ax, opts.View(1), opts.View(2));
hold(ax, 'off');
end

function cmap = resolve_sphere_weight_colormap(spec)
if isnumeric(spec) && size(spec, 2) == 3
    cmap = spec;
    return;
end
try
    cmap = feval(char(spec));
catch
    cmap = jet(256);
end
end

function [clo, chi] = sphere_weight_clim(cdata, color_center)
clo = min(cdata);
chi = max(cdata);
if isempty(color_center)
    if chi - clo < 1e-12
        pad = max(1e-12, 0.05 * max(1, abs(clo)));
        clo = clo - pad;
        chi = chi + pad;
    end
    return;
end

center = color_center;
half_width = max(abs([clo, chi] - center));
if half_width < 1e-12
    half_width = max(1e-12, 0.05 * max(1, abs(center)));
end
clo = center - half_width;
chi = center + half_width;
end
