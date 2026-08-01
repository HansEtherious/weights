function h = plot_on_sphere_weights(x, y, z, w, varargin)
%PLOT_ON_SPHERE_WEIGHTS  3D sphere scatter colored by quadrature weight.
%
%   h = plot_on_sphere_weights(x, y, z, w)
%   h = plot_on_sphere_weights(..., 'Name', Value)
%
%   Equal-size filled square markers on a softly lit, semi-transparent unit
%   sphere.
%
% Inputs
%   x, y, z : unit-sphere node coordinates
%   w       : quadrature weights
%
% Name-Value options
%   'Figure'      : figure handle (default: new figure)
%   'Title'       : LaTeX title string (default '')
%   'View'        : [az el] (default [40 15])
%   'ColorBy'     : 'weight' | 'absweight' (default 'weight')
%   'MarkerSize'  : marker area in points^2 (default 22)
%   'Marker'      : marker shape (default 's')
%   'ScaleSize'   : scale marker area by |w| (default false)
%   'SphereStyle' : 'backdrop' | 'none' (default 'backdrop')
%   'SphereAlpha' : translucent sphere face alpha (default 0.30)
%   'SphereColor' : sphere face RGB color (default [0.55 0.72 0.90])
%   'Colormap'    : colormap name or n-by-3 array (default 'turbo')
%   'ColorCenter' : reference weight for symmetric limits (default [])
%   'MarkerEdgeColor' : marker outline color (default [0.08 0.08 0.08])
%   'MarkerLineWidth' : marker outline width (default 0.65)
%   'FontSize'    : colorbar tick-label size (default 14)
%
% Outputs
%   h : graphics handles struct

p = inputParser;
p.FunctionName = 'plot_on_sphere_weights';
addParameter(p, 'Figure', [], @(v) isempty(v) || ishandle(v));
addParameter(p, 'Title', '', @(v) ischar(v) || isstring(v));
addParameter(p, 'View', [40, 15], @(v) isnumeric(v) && numel(v) == 2);
addParameter(p, 'ColorBy', 'weight', @(v) any(strcmpi(string(v), ["weight", "absweight"])));
addParameter(p, 'MarkerSize', 22, @(v) isscalar(v) && v > 0);
addParameter(p, 'Marker', 's', @(v) ischar(v) || isstring(v));
addParameter(p, 'ScaleSize', false, @(v) islogical(v) && isscalar(v));
addParameter(p, 'SphereStyle', 'backdrop', @(v) any(strcmpi(string(v), ...
    ["backdrop", "none", "wireframe", "subtle"])));
addParameter(p, 'SphereAlpha', 0.30, @(v) isscalar(v) && v >= 0 && v <= 1);
addParameter(p, 'SphereColor', [0.55, 0.72, 0.90], ...
    @(v) isnumeric(v) && numel(v) == 3 && all(v >= 0) && all(v <= 1));
addParameter(p, 'Colormap', 'turbo', @(v) ischar(v) || isstring(v) || isnumeric(v));
addParameter(p, 'ColorCenter', [], @(v) isempty(v) || (isscalar(v) && isfinite(v)));
addParameter(p, 'MarkerEdgeColor', [0.08, 0.08, 0.08], ...
    @(v) isnumeric(v) && numel(v) == 3 && all(v >= 0) && all(v <= 1));
addParameter(p, 'MarkerLineWidth', 0.65, @(v) isscalar(v) && v >= 0);
addParameter(p, 'FontSize', 14, @(v) isscalar(v) && v > 0);
addParameter(p, 'ColorbarLabelFontSize', [], @(v) isempty(v) || (isscalar(v) && v > 0));
parse(p, varargin{:});
opts = p.Results;

x = x(:); y = y(:); z = z(:); w = w(:);
color_by = lower(string(opts.ColorBy));

if isempty(opts.Figure)
    fig = figure('Color', 'w', 'Renderer', 'opengl', ...
        'Units', 'inches', 'Position', [2, 2, 6.2, 4.8]);
else
    fig = figure(opts.Figure);
    set(fig, 'Color', 'w', 'Renderer', 'opengl');
end
ax = axes('Parent', fig);
hold(ax, 'on');

plot_on_sphere_weights_reference(ax, opts);

if color_by == "absweight"
    cdata = abs(w);
    cbar_label = 'weight magnitude $|w_j|$';
else
    cdata = w;
    cbar_label = 'quadrature weight $w_j$';
end

sizes = opts.MarkerSize * ones(size(w));
if opts.ScaleSize
    wn = abs(w);
    wmax = max(wn);
    if wmax > 0
        sizes = 0.25 * opts.MarkerSize + 0.75 * opts.MarkerSize * sqrt(wn / wmax);
    end
end

colormap(ax, resolve_sphere_weight_colormap(opts.Colormap));
[clo, chi] = sphere_weight_clim(cdata, opts.ColorCenter);
clim(ax, [clo, chi]);

h_scatter = scatter3(ax, x, y, z, sizes, cdata, 'filled', ...
    'Marker', char(opts.Marker), ...
    'MarkerFaceColor', 'flat', ...
    'MarkerEdgeColor', opts.MarkerEdgeColor, ...
    'LineWidth', opts.MarkerLineWidth, ...
    'MarkerFaceAlpha', 1);

cb = colorbar(ax);
cb.Label.String = cbar_label;
cb.Label.Interpreter = 'latex';
cb.TickLabelInterpreter = 'latex';
cb.FontSize = opts.FontSize;
if isempty(opts.ColorbarLabelFontSize)
    cb.Label.FontSize = opts.FontSize + 2;
else
    cb.Label.FontSize = opts.ColorbarLabelFontSize;
end

axis(ax, 'equal');
axis(ax, 'tight');
axis(ax, 'off');
xlim(ax, [-1.05, 1.05]); ylim(ax, [-1.05, 1.05]); zlim(ax, [-1.05, 1.05]);
view(ax, opts.View(1), opts.View(2));

set(ax, 'Units', 'normalized', 'Position', [0.02, 0.04, 0.758, 0.92]);
set(cb, 'Units', 'normalized');
cb.Position = [0.79, 0.13, 0.035, 0.74];

if strlength(string(opts.Title)) > 0
    title(ax, string(opts.Title), 'Interpreter', 'latex');
end

try
    ax.Toolbar.Visible = 'off';
catch
end

hold(ax, 'off');

h = struct('figure', fig, 'axes', ax, 'scatter', h_scatter, 'colorbar', cb);
end

function plot_on_sphere_weights_reference(ax, opts)
    style = lower(string(opts.SphereStyle));
    if style == "none"
        return;
    end

    [sx, sy, sz] = sphere(80);
    hs = surf(ax, sx, sy, sz, ...
        'FaceColor', opts.SphereColor, ...
        'FaceAlpha', opts.SphereAlpha, ...
        'EdgeColor', 'none', ...
        'FaceLighting', 'gouraud', ...
        'AmbientStrength', 0.72, ...
        'DiffuseStrength', 0.32, ...
        'SpecularStrength', 0.12, ...
        'SpecularExponent', 18, ...
        'BackFaceLighting', 'reverselit');
    lighting(ax, 'gouraud');
    camlight(ax, 'headlight');

    % A soft secondary light separates the lower-left contour without
    % producing the dark hemisphere of a single strongly directional light.
    light(ax, 'Position', [-3, -2, 1.5], ...
        'Style', 'infinite', 'Color', [0.35, 0.42, 0.50]);

    % Keep the surface handle alive for renderers that defer lighting setup.
    set(hs, 'Visible', 'on');
end

function cmap = resolve_sphere_weight_colormap(spec)
    if isnumeric(spec) && size(spec, 2) == 3
        cmap = spec;
        return;
    end
    try
        cmap = feval(char(spec));
    catch
        cmap = parula(256);
    end
end

function [clo, chi] = sphere_weight_clim(cdata, color_center)
    clo = min(cdata);
    chi = max(cdata);
    if isempty(color_center)
        pad = 1e-15 * max(1, max(abs([clo, chi])));
        clo = clo - pad;
        chi = chi + pad;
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
