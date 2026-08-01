function h = plot_on_sphere_2d(theta, phi, varargin)
%PLOT_ON_SPHERE_2D  Scatter plot in spherical coordinates with optional highlights.
%
%   plot_on_sphere_2d(theta, phi)
%   plot_on_sphere_2d(theta, phi, 'Name', Value, ...)
%   h = plot_on_sphere_2d(...)
%
%   Scatter plot in the theta-phi plane (phi on the horizontal axis, theta on
%   the vertical), consistent with NODE_PROFILE-style maps. Optional background
%   coordinates plus highlight_idx mirror PLOT_ON_SPHERE: highlighted indices are
%   removed from the background set so the primary theta, phi can be drawn on
%   top without duplication.
%
% Inputs
%   theta, phi : colatitude and longitude of primary points (vectors).
%
% Name-Value options
%   'theta_bg', 'phi_bg' : background point coordinates (vectors)
%   'highlight_idx'      : indices into the background set to omit from BG
%   'highlight_color'    : default 'black'
%   'highlight_size'     : default 10
%   'highlight_marker'   : default '*'
%   'bg_color'           : default [0.7 0.7 0.7]
%   'bg_size'            : default 5
%   'bg_marker'          : default '.'
%   'figure_handle'      : optional figure handle
%   'font_size'          : axis/tick label size (default 16)
%   'axis_padding'       : fractional pad on phi/theta limits (default 0.03)
%
% Outputs
%   h : struct with figure and scatter handles

p = inputParser;
addRequired(p, 'theta', @isvector);
addRequired(p, 'phi', @isvector);
addParameter(p, 'theta_bg', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'phi_bg', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'highlight_idx', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'highlight_color', 'black', @(x) ischar(x) || isstring(x) || isnumeric(x));
addParameter(p, 'highlight_size', 10, @isnumeric);
addParameter(p, 'highlight_marker', '*', @ischar);
addParameter(p, 'bg_color', [0.7 0.7 0.7], @(x) ischar(x) || isstring(x) || isnumeric(x));
addParameter(p, 'bg_size', 5, @isnumeric);
addParameter(p, 'bg_marker', '.', @ischar);
addParameter(p, 'bg_alpha', 0.6, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
addParameter(p, 'figure_handle', [], @(x) isempty(x) || ishandle(x));
addParameter(p, 'font_size', 16, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'axis_padding', 0.03, @(x) isnumeric(x) && isscalar(x) && x >= 0);
parse(p, theta, phi, varargin{:});

theta = p.Results.theta(:);
phi = p.Results.phi(:);

theta_bg = p.Results.theta_bg(:);
phi_bg = p.Results.phi_bg(:);
highlight_idx = p.Results.highlight_idx;

hl_color = p.Results.highlight_color;
hl_size = p.Results.highlight_size;
hl_marker = p.Results.highlight_marker;

bg_color = p.Results.bg_color;
bg_size = p.Results.bg_size;
bg_marker = p.Results.bg_marker;
bg_alpha = p.Results.bg_alpha;

fig_handle = p.Results.figure_handle;
pad_frac = p.Results.axis_padding;
font_size = p.Results.font_size;

if ~isempty(highlight_idx) && ~isempty(theta_bg) && ~isempty(phi_bg)
    highlight_idx = unique(highlight_idx(:));
    n_bg = numel(theta_bg);
    if any(highlight_idx < 1) || any(highlight_idx > n_bg)
        error('highlight_idx must contain valid indices into the background point set.');
    end
    mask = true(n_bg, 1);
    mask(highlight_idx) = false;
    theta_bg = theta_bg(mask);
    phi_bg = phi_bg(mask);
end

if isempty(fig_handle)
    fig_handle = figure('Renderer', 'painters');
else
    figure(fig_handle);
    set(fig_handle, 'Renderer', 'painters');
end
ax = gca;
hold(ax, 'on');
box(ax, 'on');

h_bg_scatter = plot_on_sphere_2d_points(ax, phi_bg, theta_bg, ...
    bg_marker, bg_size, bg_color, bg_alpha);

h_hl_scatter = plot_on_sphere_2d_points(ax, phi, theta, ...
    hl_marker, hl_size, hl_color, 1);

x_pad = 2 * pi * pad_frac;
y_pad = pi * pad_frac;
xlim(ax, [0 - x_pad, 2 * pi + x_pad]);
ylim(ax, [0 - y_pad, pi + y_pad]);
xticks(ax, [0, pi, 2 * pi]);
xticklabels(ax, {'$0$', '$\pi$', '$2\pi$'});
yticks(ax, [0, pi]);
yticklabels(ax, {'$0$', '$\pi$'});
xlabel(ax, '$\phi$', 'Interpreter', 'latex', 'FontSize', font_size + 2);
ylabel(ax, '$\theta$', 'Interpreter', 'latex', 'FontSize', font_size + 2);
set(ax, 'FontSize', font_size, 'TickLabelInterpreter', 'latex');
grid(ax, 'on');

h.figure = fig_handle;
h.bg_scatter = h_bg_scatter;
h.highlight_scatter = h_hl_scatter;
end

function h = plot_on_sphere_2d_points(ax, phi, theta, marker, pt_size, color, alpha)
if isempty(phi)
    h = gobjects(0);
    return;
end
h = plot(ax, phi, theta, 'LineStyle', 'none', 'Marker', marker, ...
    'Color', color, 'MarkerSize', pt_size);
if alpha < 1
    h.MarkerFaceAlpha = alpha;
    h.MarkerEdgeAlpha = alpha;
end
end
