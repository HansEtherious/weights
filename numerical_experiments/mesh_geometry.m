%MESH_GEOMETRY  Mesh norm and separation distance vs. cardinality.
%
% Sweeps N on the same cardinality grids as numerical_integration.m; loads point
% sets from point_set/ when available or generates them via sphere_points; and
% tabulates geometric measures h_{X_N} and q_{X_N} for Halton and MAGSAT.
%
% Requirements
%   - Point sets halton{N}, magsat{N} (optional; generated on miss)
%
% Usage
%   init
%   run('numerical_experiments/mesh_geometry.m')

clearvars; close all; clc;

%% Configuration
cfg.point_sets.halton = [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 11585];
cfg.point_sets.magsat = [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 10443];

cfg.families = {'halton', 'magsat'};
%% Configuration — run control
cfg.experiment_slug = 'mesh_geometry';
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.save_results = true;
cfg.figure_resolution = 300;
cfg.fig_pos = [2, 2, 6.2, 4.0];

cfg.colors.halton = [0, 0.447, 0.741];
cfg.colors.magsat = [0.850, 0.325, 0.098];
cfg.markers.halton = 'o';
cfg.markers.magsat = 's';
cfg.line_width = 1.5;
cfg.marker_size = 5;
cfg.axis_pad = 0.12;

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'mesh_geometry');
cfg = experiment_figure_fonts(cfg);
cfg.output.result_mat = fullfile(out_dir, 'mesh_geometry.mat');
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');
experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('Mesh geometry experiment\n\n');

%% Compute metrics
rows = table('Size', [0 6], ...
    'VariableTypes', {'string', 'double', 'string', 'double', 'double', 'double'}, ...
    'VariableNames', {'family', 'N', 'point_set_name', 'mesh_norm', 'separation', 'mesh_ratio'});

for f = 1:numel(cfg.families)
    family = cfg.families{f};
    N_list = cfg.point_sets.(family);
    for k = 1:numel(N_list)
        N = N_list(k);
        point_set_name = sprintf('%s%d', family, N);
        [ok, x, y, z, err_msg] = mesh_geometry_load_points(family, N);
        if ~ok
            fprintf('  [!] Skip %s: %s\n', point_set_name, err_msg);
            continue;
        end
        [h, sep, ratio] = mesh_quality([x, y, z]');
        rows = [rows; {string(family), N, string(point_set_name), h, sep, ratio}]; %#ok<AGROW>
        fprintf('  %s: h = %.6f, q = %.6f, rho = %.4f\n', point_set_name, h, sep, ratio);
    end
end

if isempty(rows)
    error('mesh_geometry:NoData', 'No point sets were loaded.');
end

rows = sortrows(rows, {'family', 'N'});

%% Export table
csv_path = fullfile(cfg.output.tables, 'mesh_geometry_long.csv');
writetable(rows, csv_path);
fprintf('\nTable saved: %s\n', csv_path);

%% Figure
fig = figure('Color', 'w', 'Position', [100 100  cfg.fig_pos(3)*96  cfg.fig_pos(4)*96]);
ax = axes(fig);
hold(ax, 'on');

for f = 1:numel(cfg.families)
    family = cfg.families{f};
    grp = rows(rows.family == string(family), :);
    if isempty(grp)
        continue;
    end
    grp = sortrows(grp, 'N');
    color = cfg.colors.(family);
    marker = cfg.markers.(family);

    loglog(ax, grp.N, grp.mesh_norm, ['-' marker], ...
        'Color', color, 'LineWidth', cfg.line_width, ...
        'MarkerSize', cfg.marker_size, 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', 'w', 'HandleVisibility', 'off');

    loglog(ax, grp.N, grp.separation, ['--' marker], ...
        'Color', color, 'LineWidth', cfg.line_width, ...
        'MarkerSize', cfg.marker_size, 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', 'w', 'HandleVisibility', 'off');
end

pad_log_limits_from_data(ax, rows, cfg.axis_pad);
style_mesh_geometry_axes(ax, cfg);
xlabel(ax, '$N$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
ylabel(ax, 'Geometric measure', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);

p_hh = plot(ax, nan, nan, '-', 'Color', cfg.colors.halton, 'LineWidth', cfg.line_width);
p_hq = plot(ax, nan, nan, '--', 'Color', cfg.colors.halton, 'LineWidth', cfg.line_width);
p_mh = plot(ax, nan, nan, '-', 'Color', cfg.colors.magsat, 'LineWidth', cfg.line_width);
p_mq = plot(ax, nan, nan, '--', 'Color', cfg.colors.magsat, 'LineWidth', cfg.line_width);
set(p_hh, 'Marker', cfg.markers.halton, 'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', cfg.colors.halton, 'MarkerEdgeColor', 'w');
set(p_hq, 'Marker', cfg.markers.halton, 'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', cfg.colors.halton, 'MarkerEdgeColor', 'w');
set(p_mh, 'Marker', cfg.markers.magsat, 'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', cfg.colors.magsat, 'MarkerEdgeColor', 'w');
set(p_mq, 'Marker', cfg.markers.magsat, 'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', cfg.colors.magsat, 'MarkerEdgeColor', 'w');
legend(ax, [p_hh, p_hq, p_mh, p_mq], ...
    {'Halton, $h_{X_N}$', 'Halton, $q_{X_N}$', 'MAGSAT, $h_{X_N}$', 'MAGSAT, $q_{X_N}$'}, ...
    'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);

hold(ax, 'off');

if cfg.export_figures
    fig_path = experiment_figure_path(cfg, 'mesh_measures');
    exportgraphics(fig, fig_path, 'Resolution', cfg.figure_resolution);
    fprintf('Figure saved: %s\n', fig_path);
end

if cfg.save_results
    results = struct();
    results.config = cfg;
    results.metrics = rows;
    results.generated_at = datetime('now');
    save(cfg.output.result_mat, 'results', '-v7.3');
    fprintf('Results saved: %s\n', cfg.output.result_mat);
end

fprintf('\nDone.\n');

%% Local functions
function [ok, x, y, z, err_msg] = mesh_geometry_load_points(family, N)
point_set_name = sprintf('%s%d', family, N);
try
    [x, y, z] = load_point_set(point_set_name);
    ok = true;
    err_msg = "";
    return;
catch
end
try
    switch family
        case 'halton'
            [x, y, z] = sphere_points('halton', N, 'verbose', 0);
        case 'magsat'
            [x, y, z] = sphere_points('magsat', N, 'sampling', 'round', 'verbose', 0);
        otherwise
            error('Unknown family: %s', family);
    end
    ok = true;
    err_msg = "";
catch ME
    ok = false;
    x = []; y = []; z = [];
    err_msg = string(ME.message);
end
end

function pad_log_limits_from_data(ax, rows, pad_frac)
x_min = min(rows.N);
x_max = max(rows.N);
y_vals = [rows.mesh_norm; rows.separation];
y_min = min(y_vals);
y_max = max(y_vals);
log_x = log10([x_min, x_max]);
log_y = log10([y_min, y_max]);
dx = diff(log_x) * pad_frac;
dy = diff(log_y) * pad_frac;
xlim(ax, 10.^[log_x(1) - dx, log_x(2) + dx]);
ylim(ax, 10.^[log_y(1) - dy, log_y(2) + dy]);
end

function style_mesh_geometry_axes(ax, cfg)
if nargin < 2 || isempty(cfg)
    cfg = experiment_figure_fonts();
end
set(ax, ...
    'Box', 'on', ...
    'LineWidth', 0.8, ...
    'FontSize', cfg.font_size, ...
    'XScale', 'log', ...
    'YScale', 'log', ...
    'TickLabelInterpreter', 'latex', ...
    'Layer', 'top');
grid(ax, 'off');
end
