%EQUATORIAL_POINTS  Voronoi vs near-optimal equatorial partitions.
%
% Renders two figures for the equatorial point-set example: Voronoi longitudinal
% lunes and the zigzag partition obtained by perturbing a geometric prior with
% amplitude epsilon.
%
% Requirements
%   - None beyond init (self-contained visualization)
%
% Usage
%   init
%   run('numerical_experiments/equatorial_points.m')
%
% Parameters
%   cfg.N         - even number of equatorial nodes (default 12)
%   cfg.epsilon   - zigzag amplitude (default 0.12)

clearvars; close all; clc;

%% Configuration
cfg.N = 12;
cfg.epsilon = 0.12;
cfg.sphere_resolution = 200;
cfg.figure_resolution = 300;
cfg.view = [40, 20];
cfg.export_figures = true;

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'equatorial_points', 'figures');
if cfg.export_figures && ~isfolder(out_dir)
    mkdir(out_dir);
end

fprintf('Equatorial points: N = %d, epsilon = %.2f\n\n', cfg.N, cfg.epsilon);

%% Equatorial nodes
N = cfg.N;
phi = (0:N-1) * (2 * pi / N);
xx = cos(phi);
yy = sin(phi);
zz = zeros(1, N);

[sx, sy, sz] = sphere(cfg.sphere_resolution);
cmap = bone(1024);
t = linspace(0, 2 * pi, 360);

%% Voronoi partition (longitudinal lunes)
fig_vor = equatorial_new_figure('Equatorial: Voronoi partition', [100 100 560 480]);
equatorial_draw_sphere(fig_vor, sx, sy, sz, cmap);
hold(fig_vor.CurrentAxes, 'on');
equatorial_draw_equator(fig_vor.CurrentAxes, t);
equatorial_draw_voronoi_meridians(fig_vor.CurrentAxes, N);
scatter3(fig_vor.CurrentAxes, xx, yy, zz, 36, 'k', '*');
hold(fig_vor.CurrentAxes, 'off');
equatorial_style_axes(fig_vor.CurrentAxes, cfg.view);

if cfg.export_figures
    exportgraphics(fig_vor, fullfile(out_dir, 'equatorial_vor.png'), ...
        'Resolution', cfg.figure_resolution);
end

%% Near-optimal zigzag partition
fig_opt = equatorial_new_figure('Equatorial: zigzag partition', [700 100 560 480]);
equatorial_draw_sphere(fig_opt, sx, sy, sz, cmap);
hold(fig_opt.CurrentAxes, 'on');
equatorial_draw_equator(fig_opt.CurrentAxes, t);
equatorial_draw_zigzag(fig_opt.CurrentAxes, phi, N, cfg.epsilon);
scatter3(fig_opt.CurrentAxes, xx, yy, zz, 36, 'k', '*');
hold(fig_opt.CurrentAxes, 'off');
equatorial_style_axes(fig_opt.CurrentAxes, cfg.view);

if cfg.export_figures
    exportgraphics(fig_opt, fullfile(out_dir, 'equatorial_opt.png'), ...
        'Resolution', cfg.figure_resolution);
    fprintf('Figures saved to %s\n', out_dir);
end

%% Local helpers
function fig = equatorial_new_figure(name, pos)
fig = figure('Name', name, 'Color', 'w', 'NumberTitle', 'off', 'Position', pos);
axes(fig);
end

function equatorial_draw_sphere(fig, sx, sy, sz, cmap)
ax = fig.CurrentAxes;
surf(ax, sx, sy, sz, 'FaceAlpha', 0.25, 'FaceColor', 'interp', 'EdgeColor', 'none');
colormap(fig, cmap);
clim(ax, [-1 1]);
end

function equatorial_draw_equator(ax, t)
plot3(ax, cos(t), sin(t), zeros(size(t)), ...
    'Color', [0.5 0.5 0.5], 'LineStyle', '--', 'LineWidth', 0.5);
end

function equatorial_draw_voronoi_meridians(ax, N)
theta_lin = linspace(0, pi, 200);
for j = 1:N
    phi_bound = (j - 1) * (2 * pi / N) + pi / N;
    plot3(ax, sin(theta_lin) * cos(phi_bound), sin(theta_lin) * sin(phi_bound), ...
        cos(theta_lin), 'k', 'LineWidth', 0.5);
end
end

function equatorial_draw_zigzag(ax, phi, N, epsilon)
phi_dense = linspace(0, 2 * pi, 2000);
theta_z = pi / 2 - epsilon * cos((N / 2) * phi_dense);
plot3(ax, sin(theta_z) .* cos(phi_dense), sin(theta_z) .* sin(phi_dense), ...
    cos(theta_z), 'k', 'LineWidth', 1);

for j = 1:N
    phi_j = phi(j);
    theta_curve = pi / 2 - epsilon * cos((N / 2) * phi_j);
    if mod(j - 1, 2) == 0
        theta_m = linspace(0, theta_curve, 100);
    else
        theta_m = linspace(theta_curve, pi, 100);
    end
    plot3(ax, sin(theta_m) * cos(phi_j), sin(theta_m) * sin(phi_j), cos(theta_m), ...
        'k', 'LineWidth', 0.5);
end
end

function equatorial_style_axes(ax, view_angles)
axis(ax, 'equal');
axis(ax, 'tight');
axis(ax, 'off');
view(ax, view_angles);
end
