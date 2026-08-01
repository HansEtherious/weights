%N_PLUS_GEOMETRY  Critical exactness degree n_+ vs. cardinality.
%
% Sweeps N on the integration-experiment cardinality grids for Halton and MAGSAT;
% reads n_+ from n_plus/n_plus_table.csv and computes missing entries when the
% corresponding point-set file exists. Exports n_+ versus N curves used by the
% L2-plus exactness protocol in integration and collocation experiments.
%
% Requirements
%   - Point sets halton{N}, magsat{N} in point_set/
%   - n_plus/n_plus_table.csv (optional; built on demand)
%
% Usage
%   init
%   run('numerical_experiments/n_plus_geometry.m')

clearvars; close all; clc;

%% Configuration
cfg.experiment_slug = 'n_plus_geometry';
cfg.point_sets.halton = [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 11585];
cfg.point_sets.magsat = [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 10443];

cfg.families = {'halton', 'magsat'};
cfg.compute_on_miss = true;
cfg.update_cache_on_compute = true;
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
cfg.line_width_dashed = 0.8;
cfg.marker_size = 5;
cfg.axis_pad = 0.12;
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
point_set_dir = fullfile(root, 'point_set');
out_dir = fullfile(root, 'numerical_experiments', 'results', 'n_plus_geometry');
cfg.output.result_mat = fullfile(out_dir, 'n_plus_geometry.mat');
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');
experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('n_+ geometry experiment\n\n');

%% Resolve n_+
rows = table('Size', [0 4], ...
    'VariableTypes', {'string', 'double', 'string', 'double'}, ...
    'VariableNames', {'family', 'N', 'point_set_name', 'n_plus'});

for f = 1:numel(cfg.families)
    family = cfg.families{f};
    N_list = cfg.point_sets.(family);
    for k = 1:numel(N_list)
        N = N_list(k);
        point_set_name = sprintf('%s%d', family, N);
        mat_path = fullfile(point_set_dir, [point_set_name, '.mat']);
        if ~isfile(mat_path)
            fprintf('  [!] Skip %s: point set file not found\n', point_set_name);
            continue;
        end

        try
            n_plus = resolve_n_plus(point_set_name, cfg.compute_on_miss, ...
                cfg.update_cache_on_compute);
            rows = [rows; {string(family), N, string(point_set_name), n_plus}]; %#ok<AGROW>
            fprintf('  %s: n_+ = %d\n', point_set_name, n_plus);
        catch ME
            fprintf('  [!] Skip %s: %s\n', point_set_name, ME.message);
        end
    end
end

if isempty(rows)
    error('n_plus_geometry:NoData', 'No n_+ values were resolved.');
end

rows = sortrows(rows, {'family', 'N'});

%% Export table
csv_path = fullfile(cfg.output.tables, 'n_plus_geometry_long.csv');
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
    semilogx(ax, grp.N, grp.n_plus, ['-' marker], ...
        'Color', color, 'LineWidth', cfg.line_width, ...
        'MarkerSize', cfg.marker_size, 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', 'w', 'HandleVisibility', 'off');
end

N_capacity = logspace(log10(min(rows.N)), log10(max(rows.N)), 300);
capacity_degree = sqrt(N_capacity) - 1;
semilogx(ax, N_capacity, capacity_degree, 'k--', ...
    'LineWidth', cfg.line_width, 'HandleVisibility', 'off');

pad_semilog_limits(ax, rows, cfg.axis_pad, N_capacity, capacity_degree);
style_n_plus_geometry_axes(ax, cfg);

for f = 1:numel(cfg.families)
    family = cfg.families{f};
    grp = rows(rows.family == string(family), :);
    if isempty(grp)
        continue;
    end
    grp = sortrows(grp, 'N');
    if strcmp(family, 'halton')
        placement = 'above';
    else
        placement = 'below';
    end
    add_n_plus_point_labels(ax, grp, cfg.colors.(family), placement, cfg.point_label_font_size);
end

xlabel(ax, '$N$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
ylabel(ax, 'Critical degree $n^+$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);

p_halton = plot(ax, nan, nan, ['-' cfg.markers.halton], ...
    'Color', cfg.colors.halton, 'LineWidth', cfg.line_width, ...
    'MarkerSize', cfg.marker_size, 'MarkerFaceColor', cfg.colors.halton, 'MarkerEdgeColor', 'w');
p_magsat = plot(ax, nan, nan, ['-' cfg.markers.magsat], ...
    'Color', cfg.colors.magsat, 'LineWidth', cfg.line_width, ...
    'MarkerSize', cfg.marker_size, 'MarkerFaceColor', cfg.colors.magsat, 'MarkerEdgeColor', 'w');
p_capacity = plot(ax, nan, nan, 'k--', 'LineWidth', cfg.line_width_dashed);
legend(ax, [p_halton, p_magsat, p_capacity], {'Halton', 'MAGSAT', '$\sqrt{N} - 1$'}, ...
    'Interpreter', 'latex', ...
    'Location', 'northwest', 'FontSize', cfg.legend_font_size);

hold(ax, 'off');

if cfg.export_figures
    fig_path = experiment_figure_path(cfg, 'critical_degree');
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
function pad_semilog_limits(ax, rows, pad_frac, x_extra, y_extra)
if nargin < 4
    x_extra = [];
    y_extra = [];
end
x_min = min(rows.N);
x_max = max(rows.N);
x_vals = [rows.N; x_extra(:)];
y_vals = [rows.n_plus; y_extra(:)];
y_min = min(y_vals);
y_max = max(y_vals);
log_x = log10([x_min, x_max]);
dx = diff(log_x) * pad_frac;
dy = diff([y_min, y_max]) * pad_frac;
label_dy = max(dy, 1.5);
xlim(ax, 10.^[log_x(1) - dx, log_x(2) + dx]);
ylim(ax, [y_min - label_dy, y_max + label_dy]);
end

function add_n_plus_point_labels(ax, grp, color, placement, font_size)
yl = ylim(ax);
offset = 0.02 * diff(yl);
for k = 1:height(grp)
    x = grp.N(k);
    y = grp.n_plus(k);
    lbl = sprintf('%d', round(y));
    switch placement
        case 'above'
            text(ax, x, y + offset, lbl, 'Color', color, 'FontSize', font_size, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        case 'below'
            text(ax, x, y - offset, lbl, 'Color', color, 'FontSize', font_size, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
end
end

function style_n_plus_geometry_axes(ax, cfg)
if nargin < 2 || isempty(cfg)
    cfg = experiment_figure_fonts();
end
set(ax, ...
    'Box', 'on', ...
    'LineWidth', 0.8, ...
    'FontSize', cfg.font_size, ...
    'XScale', 'log', ...
    'YScale', 'linear', ...
    'TickLabelInterpreter', 'latex', ...
    'Layer', 'top');
grid(ax, 'off');
end
