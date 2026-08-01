%MZ_TDESIGN_HIERARCHY  Stability-hierarchy MZ constants on spherical t-designs.
%
% Builds three quadrature families of MZ degree n on S^2 from Womersley
% spherical t-designs and computes their one-sided MZ constants:
%
%   q1  Spherical t-design quadratures      t = n,     w_j = 4*pi/N
%   q2  Dirac-like quadratures              t = n,     w   = e_1
%   q3  Perturbed quadratures               t = 2n+2,  w_j = (4*pi/N)(1 + Y_{n+1,0})
%
% Reported constants (per rule, vs degree n):
%   polya  = ||w||_1                  Polya constant
%   c1     = mz.c1_lower              L^1 MZ constant (smooth Manopt)
%   C      = mz.c12_lower             L^1--L^2 MZ constant (smooth Manopt)
%   c2     = mz.B = lambda_max(G|w|)  L^2 MZ constant (upper one-sided)
%
% Requirements
%   - Womersley spherical t-designs in point_generation/sf
%   - Manopt (L^1 and L^1--L^2 MZ estimates)
%
% Usage
%   init
%   run('numerical_experiments/mz_tdesign_hierarchy.m')
%
% Override example (define before running):
%   mz_tdesign_override.degrees = [3 5];
%   mz_tdesign_override.rules = {'q2'};

mz_tdesign_override_saved = [];
if exist('mz_tdesign_override', 'var')
    mz_tdesign_override_saved = mz_tdesign_override;
end
clearvars -except mz_tdesign_override_saved;
close all; clc;
if ~isempty(mz_tdesign_override_saved)
    mz_tdesign_override = mz_tdesign_override_saved;
end
clear mz_tdesign_override_saved;

%% Configuration
cfg.experiment_slug = 'mz_tdesign_hierarchy';
cfg.rules = {'q1', 'q2', 'q3'};
cfg.rule_labels.q1 = 'Benchmark t-design';
cfg.rule_labels.q2 = '$Q_n^1$ (Dirac at pole)';
cfg.rule_labels.q3 = '$Q_n^3$ (oscillatory weights)';
cfg.degrees = 2:40;

% MZ computation options.
cfg.mz.include_l1 = true;
cfg.mz.include_l1_l2 = true;
cfg.mz.reference_point_count = 5810;   % Lebedev degree 131 for the L^1 norm
cfg.mz.l1_max_iter = 60;
cfg.mz.l1_num_starts = 8;
cfg.mz.l1_smoothing_epsilon = 1e-6;
cfg.mz.l1_manopt_solver = 'conjugategradient';
cfg.mz.l12_max_iter = 60;
cfg.mz.l12_num_starts = 8;
cfg.mz.l12_smoothing_epsilon = 1e-6;
cfg.mz.l12_manopt_solver = 'conjugategradient';

cfg.run_sweep = false;
cfg.run_plots = true;
cfg.render_sphere_views = true;       % 3D node plots colored by weight
cfg.sphere_degree = 12;               % MZ degree used for the sphere illustrations
cfg.sphere_rules = {'q1', 'q2', 'q3'};
cfg.sphere_view = [40, 15];
cfg.sphere_marker_size = 34;
cfg.sphere_alpha = 0.30;
cfg.sphere_fig_pos = [2, 2, 6.2, 4.8];
cfg.sphere_font_size = 18;
cfg.sphere_colorbar_label_font_size = 20;
cfg.save_results = true;
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.figure_resolution = 300;
cfg.fig_pos = [2, 2, 12, 4];
cfg.line_width = 1.4;
cfg.trend_line_width = 1.2;
cfg.axes_line_width = 1.2;
cfg.marker_size = 6;
cfg.markers_per_line = numel(cfg.degrees); % mark every computed degree
cfg.labels_per_line = 12;
cfg.font_size = 15;
cfg.label_font_size = 17;
cfg.legend_font_size = 14;
cfg.point_label_font_size = 10;
cfg.log_y_rules = {'q2', 'q3'};
cfg.colors.polya = [0.5, 0.5, 0.5];
cfg.colors.c1 = [0, 0.447, 0.741];
cfg.colors.C = [0.850, 0.325, 0.098];
cfg.colors.c2 = [0.466, 0.674, 0.188];

if exist('mz_tdesign_override', 'var')
    cfg = experiment_merge_structs(cfg, mz_tdesign_override);
end
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', cfg.experiment_slug);
cfg.output.result_mat = fullfile(out_dir, sprintf('%s.mat', cfg.experiment_slug));
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');
experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('MZ t-design stability hierarchy\n');
fprintf('  rules   : %s\n', strjoin(cfg.rules, ', '));
fprintf('  degrees : %s\n', mat2str(cfg.degrees));
fprintf('  result  : %s\n\n', cfg.output.result_mat);

%% Sweep
if cfg.run_sweep
    rows = init_hierarchy_table();
    for irule = 1:numel(cfg.rules)
        rule = cfg.rules{irule};
        for in = 1:numel(cfg.degrees)
            n = cfg.degrees(in);
            fprintf('  %-6s n=%-2d ... ', rule, n);
            started = tic;
            try
                [point_set_name, w, N, binfo] = build_mz_tdesign_rule(rule, n);
                mz = mz_l2(w, point_set_name, n, ...
                    'IncludeL1', cfg.mz.include_l1, ...
                    'IncludeL1L2', cfg.mz.include_l1_l2, ...
                    'ReferencePointCount', cfg.mz.reference_point_count, ...
                    'L1MaxIter', cfg.mz.l1_max_iter, ...
                    'L1NumStarts', cfg.mz.l1_num_starts, ...
                    'L1SmoothingEpsilon', cfg.mz.l1_smoothing_epsilon, ...
                    'L1ManoptSolver', cfg.mz.l1_manopt_solver, ...
                    'L12MaxIter', cfg.mz.l12_max_iter, ...
                    'L12NumStarts', cfg.mz.l12_num_starts, ...
                    'L12ManoptSolver', cfg.mz.l12_manopt_solver, ...
                    'L12SmoothingEpsilon', cfg.mz.l12_smoothing_epsilon, ...
                    'Quiet', true);
                rows = [rows; hierarchy_row(rule, n, binfo.t_design, N, w, mz, ...
                    "success", toc(started))]; %#ok<AGROW>
                fprintf('N=%-4d polya=%.3f c1=%.3f C=%.3f c2=%.3f\n', ...
                    N, norm(w, 1), mz.c1_lower, mz.c12_lower, mz.B);
            catch ME
                rows = [rows; hierarchy_failure_row(rule, n, ME.message, ...
                    toc(started))]; %#ok<AGROW>
                fprintf('failed: %s\n', ME.message);
            end
        end
    end
    rows = sortrows(rows, {'rule', 'n'});
else
    rows = readtable(fullfile(cfg.output.tables, [cfg.experiment_slug, '_long.csv']));
    rows = normalize_mz_hierarchy_rules(rows);
end

%% Export table
csv_path = fullfile(cfg.output.tables, [cfg.experiment_slug, '_long.csv']);
writetable(rows, csv_path);
fprintf('\nTable saved: %s\n', csv_path);

%% Plots
figs = [];
if cfg.run_plots
    figs = plot_mz_hierarchy_lines(rows, cfg);
end

%% Sphere illustrations (3D nodes colored by weight)
sphere_figs = struct('rule', {}, 'n', {}, 'figure', {}, 'path', {});
if cfg.render_sphere_views
    for irule = 1:numel(cfg.sphere_rules)
        rule = cfg.sphere_rules{irule};
        ns = cfg.sphere_degree;
        try
            [psname, wq] = build_mz_tdesign_rule(rule, ns);
            [xq, yq, zq] = load_point_set(psname);
            fig = figure('Color', 'w', 'Renderer', 'opengl', ...
                'Units', 'inches', 'Position', cfg.sphere_fig_pos, 'Visible', 'off');
            design_weight = 4 * pi / numel(wq);
            plot_args = [{'Figure', fig, ...
                'View', cfg.sphere_view, ...
                'FontSize', cfg.sphere_font_size, ...
                'ColorbarLabelFontSize', cfg.sphere_colorbar_label_font_size}, ...
                sphere_plot_options(rule, design_weight, cfg)];
            hs = plot_on_sphere_weights(xq, yq, zq, wq, plot_args{:});
            spath = "";
            if cfg.export_figures
                spath = string(experiment_figure_path(cfg, 'sphere', rule, sprintf('n%d', ns)));
                exportgraphics(hs.figure, spath, 'Resolution', cfg.figure_resolution);
            end
            sphere_figs(end + 1) = struct('rule', string(rule), 'n', ns, ...
                'figure', hs.figure, 'path', spath); %#ok<AGROW>
            fprintf('  sphere view: %s\n', spath);
        catch ME
            fprintf('  sphere view failed for %s n=%d: %s\n', rule, ns, ME.message);
        end
    end
end

%% Save
if cfg.save_results
    results = struct();
    results.config = cfg;
    results.table = rows;
    if ~isempty(figs)
        results.figures = rmfield(figs, 'figure');   % drop handles to keep .mat small
    else
        results.figures = figs;
    end
    if ~isempty(sphere_figs)
        results.sphere_figures = rmfield(sphere_figs, 'figure');
    else
        results.sphere_figures = sphere_figs;
    end
    results.generated_at = datetime('now');
    save(cfg.output.result_mat, 'results', '-v7.3');
    fprintf('Results saved: %s\n', cfg.output.result_mat);
end

fprintf('\nDone.\n');

%% Local functions
function T = init_hierarchy_table()
T = table('Size', [0 12], ...
    'VariableTypes', {'string', 'double', 'double', 'double', ...
    'double', 'double', 'double', 'double', ...
    'string', 'string', 'double', 'string'}, ...
    'VariableNames', {'rule', 'n', 't_design', 'N', ...
    'polya', 'c1', 'C', 'c2', ...
    'c1_status', 'c12_status', 'cpu_time', 'status'});
end

function row = hierarchy_row(rule, n, t_design, N, w, mz, status, cpu_time)
row = table(string(rule), n, t_design, N, ...
    norm(w, 1), mz.c1_lower, mz.c12_lower, mz.B, ...
    string(mz.c1_status), string(mz.c12_status), cpu_time, string(status), ...
    'VariableNames', init_hierarchy_table().Properties.VariableNames);
end

function row = hierarchy_failure_row(rule, n, msg, cpu_time)
row = table(string(rule), n, NaN, NaN, ...
    NaN, NaN, NaN, NaN, ...
    "", "", cpu_time, "failed: " + string(msg), ...
    'VariableNames', init_hierarchy_table().Properties.VariableNames);
end

function T = normalize_mz_hierarchy_rules(T)
% Legacy CSV rows used bench / q1 / q3 before the paper naming q1 / q2 / q3.
orig = string(T.rule);
if ~any(orig == "bench")
    return;
end
new_rules = orig;
new_rules(orig == "bench") = "q1";
new_rules(orig == "q1") = "q2";
T.rule = new_rules;
end

function opts = sphere_plot_options(rule, design_weight, cfg)
opts = {'MarkerSize', cfg.sphere_marker_size, 'SphereAlpha', cfg.sphere_alpha, ...
    'SphereColor', [0.55, 0.72, 0.90], ...
    'MarkerEdgeColor', [0.08, 0.08, 0.08], 'MarkerLineWidth', 0.65, ...
    'Colormap', 'turbo'};
if any(strcmp(char(rule), {'q1', 'q3'}))
    opts(end + 1:end + 2) = {'ColorCenter', design_weight};
end
end
