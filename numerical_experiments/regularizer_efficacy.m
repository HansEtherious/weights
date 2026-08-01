%REGULARIZER_EFFICACY  Geometric regularizer and MZ-constant validation.
%
% Part A traces MZ constants along the deformation path
% w(alpha) = (1-alpha)*v + alpha*w_l2 at n_+. Part B compares Voronoi weights
% with l2, vorI, vorII, and vorIII regularized recoveries at n_+ on each point
% set. Exports deterioration curves and regularizer comparison tables.
%
% Requirements
%   - Point sets halton1024, magsat1024
%   - n_plus/n_plus_table.csv (or set cfg.compute_n_plus_on_miss = true)
%   - CVX + MOSEK (Part B)
%
% Usage
%   init
%   run('numerical_experiments/regularizer_efficacy.m')

clearvars; close all; clc;

%% Configuration — run control
cfg.experiment_slug = 'regularizer_efficacy';
cfg.run_part_a = true;
cfg.run_part_b = true;
cfg.run_plots = true;
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.save_results = true;

%% Configuration — problem data
cfg.bound.point_set = 'halton1024';
cfg.bound.alpha = linspace(0, 5, 500);

cfg.compare.point_sets = {'halton1024', 'magsat1024'};
cfg.compare.regularizers = {'l2', 'vorI', 'vorII', 'vorIII'};

cfg.compute_n_plus_on_miss = true;
cfg.update_n_plus_cache = false;
cfg.cvx_solver = 'mosek';
cfg.mz.include_l1 = false;
cfg.mz.include_l1_l2 = false;
cfg.mz.reference_point_count = [];
cfg.mz.l1_max_iter = 8;
cfg.mz.l1_num_starts = 4;
cfg.mz.l1_smoothing_epsilon = 1e-6;
cfg.mz.l1_manopt_solver = 'conjugategradient';
cfg.mz.l12_max_iter = 30;
cfg.mz.l12_num_starts = 8;
cfg.mz.l12_manopt_solver = 'conjugategradient';
cfg.mz.l12_smoothing_epsilon = 1e-6;
cfg.axis_pad = 0.12;
cfg.line_width = 1.25;

cfg.fig_pos = [2, 2, 6.2, 4.0];
cfg.colors.blue = [0, 0.447, 0.741];
cfg.colors.orange = [0.850, 0.325, 0.098];
cfg.colors.green = [0.466, 0.674, 0.188];
cfg.colors.gray = [0.5, 0.5, 0.5];
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'regularizer_efficacy');
cfg.output.figures = fullfile(out_dir, 'figures');
if cfg.save_results || cfg.export_figures
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end
    if ~isfolder(cfg.output.figures)
        mkdir(cfg.output.figures);
    end
end

fprintf('Regularizer efficacy experiment\n');
if cfg.run_part_b
    fprintf('  CVX solver : %s\n', cfg.cvx_solver);
end
fprintf('\n');

fig_bound = [];
fig_bound_chi2 = [];

%% Part A: deformation path and MZ constants
if cfg.run_part_a
    fprintf('=== Part A: MZ deterioration along deformation path ===\n');
    n_plus_bound = resolve_n_plus(cfg.bound.point_set, cfg.compute_n_plus_on_miss, ...
        cfg.update_n_plus_cache);
    cfg_bound = cfg.bound;
    cfg_bound.mz = cfg.mz;
    bound = deformation_path_study(cfg_bound, n_plus_bound, cfg.cvx_solver);
    if cfg.run_plots
        fig_bound = plot_deformation_mz_constants(bound, cfg, ...
            bound.distortion, ...
            'Distortion $\|\mathbf{w}\|_{\mathcal{V}, 1}$', ...
            bound.signed_weight_distortion);
        fig_bound_chi2 = plot_deformation_mz_constants(bound, cfg, ...
            bound.chi2, ...
            '$\chi^2$-divergence $\|\mathbf{w}\|_{\mathcal{V},2}$', ...
            bound.signed_weight_chi2);
    end
    fprintf('  point set   : %s\n', cfg.bound.point_set);
    fprintf('  n_+         : %d\n', n_plus_bound);
    fprintf('  max distortion : %.4f\n', max(bound.distortion));
    fprintf('  max chi^2-divergence : %.4f\n\n', max(bound.chi2));
end

%% Part B: regularizer comparison table
if cfg.run_part_b
    fprintf('=== Part B: regularizer comparison ===\n');
    setup_cvx_solver(cfg.cvx_solver);
    comparison = cell(numel(cfg.compare.point_sets), 1);
    for ip = 1:numel(cfg.compare.point_sets)
        point_set = cfg.compare.point_sets{ip};
        n_plus = resolve_n_plus(point_set, cfg.compute_n_plus_on_miss, ...
            cfg.update_n_plus_cache);
        fprintf('  %s: n_+ = %d\n', point_set, n_plus);
        cfg_ps = cfg.compare;
        cfg_ps.point_set = point_set;
        cfg_ps.n_plus = n_plus;
        cfg_ps.mz = cfg.mz;
        cfg_ps.cvx_solver = cfg.cvx_solver;
        comparison{ip} = regularizer_comparison_study(cfg_ps);
        print_comparison_table(comparison{ip});
    end
end

%% Save / export
results = struct('config', cfg, 'generated_at', datetime('now'));
if cfg.run_part_a
    results.bound = bound;
end
if cfg.run_part_b
    results.comparison = comparison;
end

if cfg.save_results
    save(fullfile(out_dir, 'regularizer_efficacy.mat'), 'results', '-v7.3');
    fprintf('\nSaved results: %s\n', fullfile(out_dir, 'regularizer_efficacy.mat'));
end

if cfg.export_figures && cfg.run_part_a && cfg.run_plots
    if isgraphics(fig_bound)
        exportgraphics(fig_bound, ...
            experiment_figure_path(cfg, 'mz_deterioration', 'distortion'), 'Resolution', 300);
        fprintf('Exported figure: %s\n', ...
            experiment_figure_path(cfg, 'mz_deterioration', 'distortion'));
    end
    if isgraphics(fig_bound_chi2)
        exportgraphics(fig_bound_chi2, ...
            experiment_figure_path(cfg, 'mz_deterioration', 'chi2'), 'Resolution', 300);
        fprintf('Exported figure: %s\n', ...
            experiment_figure_path(cfg, 'mz_deterioration', 'chi2'));
    end
end

fprintf('\nDone.\n');

%% Local functions
function bound = deformation_path_study(cfg, n_plus, cvx_solver)
    Y = spharm(cfg.point_set, n_plus);
    r = load_point_set(cfg.point_set);

    setup_cvx_solver(cvx_solver);
    w_l2 = solve_l2_weights(Y);

    n_alpha = numel(cfg.alpha);
    A = zeros(n_alpha, 1);
    B = zeros(n_alpha, 1);
    c = zeros(n_alpha, 1);
    eta = zeros(n_alpha, 1);
    distortion = zeros(n_alpha, 1);
    chi2 = zeros(n_alpha, 1);
    min_weight = zeros(n_alpha, 1);

    for i = 1:n_alpha
        alpha = cfg.alpha(i);
        w = (1 - alpha) * r + alpha * w_l2;
        [A(i), B(i), eta(i)] = l2_mz_const(w, cfg.point_set, n_plus, 'Basis', Y);
        c(i) = l2_mz_condition(w, cfg.point_set, n_plus, 'Basis', Y);
        distortion(i) = norm(w - r, 1);
        chi2(i) = chi2_divergence(w, r);
        min_weight(i) = min(w);
    end

    bound.point_set = cfg.point_set;
    bound.n_plus = n_plus;
    bound.alpha = cfg.alpha(:);
    bound.distortion = distortion;
    bound.chi2 = chi2;
    bound.min_weight = min_weight;
    bound.signed_weight_distortion = signed_weight_onset(distortion, min_weight);
    bound.signed_weight_chi2 = signed_weight_onset(chi2, min_weight);
    bound.A = A;
    bound.B = B;
    bound.c = c;
    bound.eta = eta;
end

function comparison = regularizer_comparison_study(cfg)
    n_plus = cfg.n_plus;
    Y_mz = spharm(cfg.point_set, n_plus);
    r = load_point_set(cfg.point_set);
    n_reg = numel(cfg.regularizers);

    rows = struct('label', {}, 'exactness', {}, 'A', {}, 'B', {}, 'c', {}, ...
        'eta', {}, 'l1_norm', {}, 'regularizer', {});

    rows(end + 1) = build_comparison_row(Y_mz, r, 'Vor r', NaN, 'voronoi', cfg);

    for ir = 1:n_reg
        reg = cfg.regularizers{ir};
        [w, ~] = recovery(cfg.point_set, n_plus, ...
            'Regularizer', reg, 'Solver', '', 'Quiet', true);
        rows(end + 1) = build_comparison_row(Y_mz, w, ...
            regularizer_label(reg), n_plus, reg, cfg); %#ok<AGROW>
    end

    comparison.point_set = cfg.point_set;
    comparison.n_plus = n_plus;
    comparison.rows = rows;
end

function row = build_comparison_row(Y_mz, w, label, exactness, reg, cfg)
    [A, B, eta] = l2_mz_const(w, cfg.point_set, cfg.n_plus, 'Basis', Y_mz);
    c = l2_mz_condition(w, cfg.point_set, cfg.n_plus, 'Basis', Y_mz);
    row.label = label;
    row.exactness = exactness;
    row.A = A;
    row.B = B;
    row.c = c;
    row.eta = eta;
    row.l1_norm = norm(w, 1);
    row.regularizer = reg;
end

function w = solve_l2_weights(Y)
    [m, n] = size(Y);
    b = zeros(m, 1);
    b(1) = sqrt(4 * pi);
    cvx_begin quiet
        variable w(n)
        minimize(norm(w, 2))
        subject to
            Y * w == b
    cvx_end
    check_cvx_status(cvx_status);
end

function fig = plot_deformation_mz_constants(bound, cfg, x, xlabel_tex, signed_onset)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos);
    ax = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    lw = cfg.line_width;
    lw_sep = 0.75;
    pA = plot(ax, x, bound.A, '-', ...
        'Color', cfg.colors.blue, 'LineWidth', lw);
    pB = plot(ax, x, bound.B, '-', ...
        'Color', cfg.colors.orange, 'LineWidth', lw);
    pc = plot(ax, x, bound.c, '-', ...
        'Color', cfg.colors.green, 'LineWidth', lw);

    if ~isnan(signed_onset)
        xline(ax, signed_onset, '--', ...
            'Color', 'k', 'LineWidth', lw_sep, ...
            'HandleVisibility', 'off');
    end

    pad_linear_limits(ax, x, cfg.axis_pad, bound.A, bound.B, bound.c);
    style_regularizer_axes(ax, cfg);
    if ~isnan(signed_onset)
        xl = xlim(ax);
        yl = ylim(ax);
        x_text = signed_onset + 0.02 * diff(xl);
        y_text = yl(1) + 0.92 * diff(yl);
        text(ax, x_text, y_text, '← first negative weight', ...
            'FontSize', cfg.font_size, ...
            'Color', 'k', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'top', 'Clipping', 'off');
    end
    xlabel(ax, xlabel_tex, 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel(ax, 'MZ constants (eigenvalues)', 'Interpreter', 'latex', ...
        'FontSize', cfg.label_font_size);
    legend(ax, [pA, pB, pc], {'$A$', '$B$', '$c$'}, ...
        'Location', 'best', 'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);
    hold(ax, 'off');
end

function chi2 = chi2_divergence(w, r)
    chi2 = norm((w - r) ./ sqrt(r), 2);
end

function onset = signed_weight_onset(x, min_weight)
    tol = 1e-12;
    idx = find(min_weight < -tol, 1, 'first');
    if isempty(idx)
        onset = NaN;
    elseif idx == 1
        onset = x(1);
    else
        t = min_weight(idx - 1) / (min_weight(idx - 1) - min_weight(idx));
        onset = x(idx - 1) + t * (x(idx) - x(idx - 1));
    end
end

function print_comparison_table(comparison)
    fprintf('\nPoint set: %s, n_+ = %d\n', ...
        comparison.point_set, comparison.n_plus);
    fprintf('%-22s %8s %10s %10s %10s %10s %10s\n', ...
        'Regularizer', 'Exactness', 'A', 'B', 'c', 'eta', '||w||_1');
    fprintf('%s\n', repmat('-', 1, 84));
    for k = 1:numel(comparison.rows)
        row = comparison.rows(k);
        if isnan(row.exactness)
            exact_str = repmat(' ', 1, 8);
            exact_str(1) = '-';
        else
            exact_str = sprintf('%8d', row.exactness);
        end
        fprintf('%-22s %s %10.4f %10.4f %10.4f %10.4f %10.4f\n', ...
            row.label, exact_str, row.A, row.B, row.c, row.eta, row.l1_norm);
    end
    fprintf('\n');
end

function label = regularizer_label(reg)
    switch lower(string(reg))
        case "l2"
            label = '||w||_2';
        case "vori"
            label = '||w||_{R,inf}';
        case "vorii"
            label = '||w||_{R,1}';
        case "voriii"
            label = '||w||_{R,2}';
        otherwise
            label = char(reg);
    end
end

function style_regularizer_axes(ax, cfg)
    style_experiment_axes(ax, cfg);
    grid(ax, 'off');
end

function pad_linear_limits(ax, x_vals, pad_frac, varargin)
    x_vals = x_vals(:);
    y_all = [];
    for k = 1:numel(varargin)
        y_all = [y_all; varargin{k}(:)]; %#ok<AGROW>
    end

    x_fin = x_vals(isfinite(x_vals));
    y_fin = y_all(isfinite(y_all));
    if isempty(x_fin) || isempty(y_fin)
        return;
    end

    x_min = min(x_fin);
    x_max = max(x_fin);
    y_min = min(y_fin);
    y_max = max(y_fin);

    dx = max(x_max - x_min, eps) * pad_frac;
    dy = max(y_max - y_min, eps) * pad_frac;

    xlim(ax, [x_min - dx, x_max + dx]);
    ylim(ax, [y_min - dy, y_max + dy]);
end

function check_cvx_status(status)
    if ~strcmpi(status, 'Solved')
        error('regularizer_efficacy:CVXFailed', ...
            'CVX did not solve successfully (status: %s).', status);
    end
end
