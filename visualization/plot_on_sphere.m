function h = plot_on_sphere(x, y, z, varargin)
%PLOT_ON_SPHERE  Plot points on a sphere with optional background highlights.
%
%   plot_on_sphere(x, y, z)
%   plot_on_sphere(x, y, z, 'Name', Value, ...)
%   h = plot_on_sphere(...)
%
%   Plots points on a unit sphere with the standard plot style from the
%   existing visualization pipeline. If background coordinates and an optional
%   highlight index set are provided, the function places background points in
%   light grey and draws highlighted points on top.
%
% Inputs
%   x, y, z : Cartesian coordinates of primary points on the unit sphere.
%
% Name-Value options
%   'x_bg', 'y_bg', 'z_bg' : background point coordinates
%   'highlight_idx'        : indices into the background set to remove
%   'highlight_color'      : default 'black'
%   'highlight_size'       : default 10
%   'highlight_marker'     : default '*'
%   'bg_color'             : default [0.7 0.7 0.7]
%   'bg_size'              : default 5
%   'bg_marker'            : default '.'
%   'sphere_resolution'    : default 200
%   'sphere_alpha'         : default 0.2
%   'figure_handle'        : optional figure handle
%   'view_angle'           : default [40 15]
%
% Outputs
%   h : struct with figure and graphics handles

% Parse inputs
p = inputParser;
addRequired(p, 'x', @isvector);
addRequired(p, 'y', @isvector);
addRequired(p, 'z', @isvector);
addParameter(p, 'x_bg', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'y_bg', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'z_bg', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'highlight_idx', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'highlight_color', 'black', @(x) ischar(x) || isstring(x) || isnumeric(x));
addParameter(p, 'highlight_size', 10, @isnumeric);
addParameter(p, 'highlight_marker', '*', @ischar);
addParameter(p, 'bg_color', [0.7 0.7 0.7], @(x) ischar(x) || isstring(x) || isnumeric(x));
addParameter(p, 'bg_size', 5, @isnumeric);
addParameter(p, 'bg_marker', '.', @ischar);
addParameter(p, 'bg_alpha', 0.6, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
addParameter(p, 'sphere_resolution', 200, @isnumeric);
addParameter(p, 'sphere_alpha', 0.2, @isnumeric);
addParameter(p, 'figure_handle', [], @(x) isempty(x) || ishandle(x));
addParameter(p, 'view_angle', [40, 15], @isvector);
parse(p, x, y, z, varargin{:});

x = p.Results.x(:);
y = p.Results.y(:);
z = p.Results.z(:);

x_bg = p.Results.x_bg(:);
y_bg = p.Results.y_bg(:);
z_bg = p.Results.z_bg(:);
highlight_idx = p.Results.highlight_idx;

hl_color = p.Results.highlight_color;
hl_size = p.Results.highlight_size;
hl_marker = p.Results.highlight_marker;

bg_color = p.Results.bg_color;
bg_size = p.Results.bg_size;
bg_marker = p.Results.bg_marker;
bg_alpha = p.Results.bg_alpha;

sphere_res = p.Results.sphere_resolution;
sphere_alpha = p.Results.sphere_alpha;
fig_handle = p.Results.figure_handle;
view_angles = p.Results.view_angle;

% Remove highlighted indices from background if requested
if ~isempty(highlight_idx) && ~isempty(x_bg) && ~isempty(y_bg) && ~isempty(z_bg)
    highlight_idx = unique(highlight_idx(:));
    n_bg = numel(x_bg);
    if any(highlight_idx < 1) || any(highlight_idx > n_bg)
        error('highlight_idx must contain valid indices into the background point set.');
    end
    mask = true(n_bg, 1);
    mask(highlight_idx) = false;
    x_bg = x_bg(mask);
    y_bg = y_bg(mask);
    z_bg = z_bg(mask);
end

% Create or use existing figure (painters avoids WebGL failures on large sets)
if isempty(fig_handle)
    fig_handle = figure('Renderer', 'painters');
else
    figure(fig_handle);
    set(fig_handle, 'Renderer', 'painters');
end
ax = gca;
hold(ax, 'on');

% Plot the sphere surface
[sphere_x, sphere_y, sphere_z] = sphere(sphere_res);
h_sphere = surf(ax, sphere_x, sphere_y, sphere_z, ...
    'FaceAlpha', sphere_alpha, ...
    'FaceColor', 'interp', ...
    'EdgeColor', 'none' ...
);
colormap(fig_handle, bone(1024));
clim(ax, [-1 1]);

% Plot background points if provided
h_bg_scatter = plot_on_sphere_points(ax, x_bg, y_bg, z_bg, ...
    bg_marker, bg_size, bg_color, bg_alpha);

% Plot primary/highlighted points
h_hl_scatter = plot_on_sphere_points(ax, x, y, z, ...
    hl_marker, hl_size, hl_color, 1);

% Configure axes and view
axis(ax, 'equal');
axis(ax, 'tight');
axis(ax, 'off');
view(ax, view_angles(1), view_angles(2));

% Return handles
h.figure = fig_handle;
h.sphere = h_sphere;
h.bg_scatter = h_bg_scatter;
h.highlight_scatter = h_hl_scatter;
end

function h = plot_on_sphere_points(ax, x, y, z, marker, pt_size, color, alpha)
if isempty(x)
    h = gobjects(0);
    return;
end
h = plot3(ax, x, y, z, 'LineStyle', 'none', 'Marker', marker, ...
    'Color', color, 'MarkerSize', pt_size);
if alpha < 1
    h.MarkerFaceAlpha = alpha;
    h.MarkerEdgeAlpha = alpha;
end
end