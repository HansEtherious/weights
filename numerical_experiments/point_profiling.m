%POINT_PROFILING  Halton and MAGSAT mesh-quality profiling.
%
% Builds Halton and MAGSAT samples at fixed N; reports mesh norm h, separation
% distance q, and mesh ratio rho; and exports 3D sphere views plus 2D
% (phi, theta) scatter plots for visual comparison of point-set geometry.
%
% Requirements
%   - sphere_points (Halton/MAGSAT generation)
%
% Usage
%   init
%   run('numerical_experiments/point_profiling.m')
%
% Parameters
%   cfg.n   - number of nodes in each working set (default 1024)

clearvars; close all; clc;

%% Configuration
cfg.n = 1024;
cfg.export_figures = true;
cfg.figure_resolution = 300;
cfg.view_angle = [40, 15];
cfg.sphere_alpha = 0.2;
cfg.font_size = 18;                 % Mollweide axis labels (override shared default)

cfg.marker = '.';
cfg.marker_size = 10;
cfg.point_color = [0 0.447 0.741];

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'point_profiling', 'figures');
if cfg.export_figures && ~isfolder(out_dir)
    mkdir(out_dir);
end
cfg = experiment_figure_fonts(cfg);

plot_opts = { ...
    'highlight_marker', cfg.marker, ...
    'highlight_size', cfg.marker_size, ...
    'highlight_color', cfg.point_color, ...
    'sphere_alpha', cfg.sphere_alpha, ...
    'view_angle', cfg.view_angle};

plot_opts_2d = { ...
    'highlight_marker', cfg.marker, ...
    'highlight_size', cfg.marker_size, ...
    'highlight_color', cfg.point_color, ...
    'font_size', cfg.font_size};

fprintf('Point profiling: N = %d\n\n', cfg.n);

%% Halton
[x_h, y_h, z_h, theta_h, phi_h, ~, ~, n_h, ~] = sphere_points('halton', cfg.n, 'verbose', 0);
X_h = [x_h, y_h, z_h];
[h_h, sep_h, ratio_h] = mesh_quality(X_h');

fprintf('Halton (n=%d) metrics:\n', n_h);
fprintf('  mesh norm = %.8f\n', h_h);
fprintf('  separation = %.8f\n', sep_h);
fprintf('  mesh ratio = %.8f\n', ratio_h);

fig_h3 = plot_on_sphere(x_h, y_h, z_h, plot_opts{:});
export_point_profile_figure(fig_h3, cfg, out_dir, sprintf('halton%d.png', cfg.n));

fig_h2 = plot_on_sphere_2d(theta_h, phi_h, plot_opts_2d{:});
export_point_profile_figure(fig_h2, cfg, out_dir, sprintf('halton%d_2d.png', cfg.n));

%% MAGSAT
[x_m, y_m, z_m, theta_m, phi_m, ~, ~, n_m, ~] = ...
    sphere_points('magsat', cfg.n, 'sampling', 'round', 'verbose', 0);
[h_m, sep_m, ratio_m] = mesh_quality([x_m, y_m, z_m]');

fprintf('\nMAGSAT (n=%d) metrics:\n', n_m);
fprintf('  mesh norm = %.8f\n', h_m);
fprintf('  separation = %.8f\n', sep_m);
fprintf('  mesh ratio = %.8f\n', ratio_m);

fig_m3 = plot_on_sphere(x_m, y_m, z_m, plot_opts{:});
export_point_profile_figure(fig_m3, cfg, out_dir, sprintf('magsat%d.png', cfg.n));

fig_m2 = plot_on_sphere_2d(theta_m, phi_m, plot_opts_2d{:});
export_point_profile_figure(fig_m2, cfg, out_dir, sprintf('magsat%d_2d.png', cfg.n));

if cfg.export_figures
    fprintf('\nFigures saved to %s\n', out_dir);
end

function export_point_profile_figure(h, cfg, out_dir, filename)
if ~cfg.export_figures
    return;
end
drawnow;
exportgraphics(h.figure, fullfile(out_dir, filename), ...
    'Resolution', cfg.figure_resolution);
end
