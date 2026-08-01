%DISCREPANCY_VERIFICATION  Discrepancy-matrix spectral stability.
%
% Part A plots extremal eigenvalues and cond(K_s) versus s on Halton and MAGSAT
% at N = 1024. Part B measures relative weight error ||w_s - w_l2||/||w_l2||
% on MAGSAT at n_+ as s approaches zero. Exports stability and convergence
% figures for the TD recovery family.
%
% Requirements
%   - Point sets halton1024, magsat1024
%   - n_plus/n_plus_table.csv (or set cfg.compute_n_plus_on_miss = true)
%   - CVX + MOSEK
%
% Usage
%   init
%   run('numerical_experiments/discrepancy_verification.m')
%
% Run control (cfg.run_mode): 'recompute' | 'resume'
%   - 'recompute' : rerun enabled parts and refresh cached results
%   - 'resume'    : load discrepancy_verification.mat and skip computation

clearvars; close all; clc;

%% Configuration
cfg.experiment_slug = 'discrepancy_verification';
cfg.run_part_a = true;
cfg.run_part_b = true;
cfg.run_plots = true;
cfg.run_mode = '';
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.save_results = true;
cfg.figure_resolution = 300;
cfg.verbosity = 1;
cfg.halton_name = 'halton1024';
cfg.magsat_name = 'magsat1024';
cfg.s_vals = 0.05:0.05:1.95;
cfg.compute_n_plus_on_miss = true;
cfg.update_n_plus_cache = false;
cfg.cvx_solver = 'mosek';
cfg.axis_pad = 0.12;
cfg.figure_weight_error_ylim_min = 1e-5;

cfg.fig_pos = [2, 2, 6, 3.53];
cfg.fig_pos_weights = [2, 2, 6, 3];
cfg.colors.blue = [0, 0.447, 0.741];
cfg.colors.orange = [0.850, 0.325, 0.098];
cfg.colors.gray = [0.5, 0.5, 0.5];
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', cfg.experiment_slug);
cfg.output.result_mat = fullfile(out_dir, 'discrepancy_verification.mat');
cfg.output.figures = fullfile(out_dir, 'figures');
experiment_ensure_dirs({out_dir, cfg.output.figures});

fprintf('Discrepancy verification experiment\n');
fprintf('  Halton point set : %s\n', cfg.halton_name);
fprintf('  MAGSAT point set : %s\n', cfg.magsat_name);
fprintf('  s grid           : %.2f to %.2f (step %.2f)\n', ...
    cfg.s_vals(1), cfg.s_vals(end), cfg.s_vals(2) - cfg.s_vals(1));
fprintf('  result MAT       : %s\n\n', cfg.output.result_mat);

run_mode = resolve_discrepancy_run_mode(cfg);

if strcmp(run_mode, 'recompute')
    results = run_discrepancy_experiment(cfg);
    if cfg.save_results
        save_discrepancy_results(cfg, results);
    end
else
    results = load_discrepancy_results(cfg);
    if cfg.verbosity >= 1
        fprintf('Loaded cached results from %s\n\n', cfg.output.result_mat);
    end
end

if cfg.run_plots || cfg.export_figures
    results.figures = export_discrepancy_figures(cfg, results);
    if cfg.save_results
        save_discrepancy_results(cfg, results);
    end
end

fprintf('\nDone.\n');

%% Local functions
function run_mode = resolve_discrepancy_run_mode(cfg)
    if isfield(cfg, 'run_mode') && strlength(string(cfg.run_mode)) > 0
        run_mode = char(cfg.run_mode);
        if ~ismember(run_mode, {'recompute', 'resume'})
            error('discrepancy_verification:InvalidRunMode', ...
                'cfg.run_mode must be ''recompute'' or ''resume''.');
        end
        if strcmp(run_mode, 'recompute') && isfile(cfg.output.result_mat)
            if cfg.verbosity >= 1
                fprintf('Recompute: clearing saved results.\n\n');
            end
            delete(cfg.output.result_mat);
        end
        return;
    end

    if ~isfile(cfg.output.result_mat)
        run_mode = 'recompute';
        return;
    end

    fprintf('Existing results: %s\n', cfg.output.result_mat);
    fprintf('  [1] Recompute\n');
    fprintf('  [2] Use cached results\n');
    run_mode = '';
    while isempty(run_mode)
        answer = strtrim(input('Choose [1/2]: ', 's'));
        if strcmp(answer, '1')
            run_mode = 'recompute';
        elseif strcmp(answer, '2')
            run_mode = 'resume';
        else
            fprintf('Invalid choice. Please enter 1 or 2.\n');
        end
    end

    if strcmp(run_mode, 'recompute')
        if cfg.verbosity >= 1
            fprintf('Recompute: clearing saved results.\n\n');
        end
        delete(cfg.output.result_mat);
    end
end

function results = run_discrepancy_experiment(cfg)
    n_plus_halton = resolve_n_plus(cfg.halton_name, cfg.compute_n_plus_on_miss, ...
        cfg.update_n_plus_cache);
    n_plus_magsat = resolve_n_plus(cfg.magsat_name, cfg.compute_n_plus_on_miss, ...
        cfg.update_n_plus_cache);
    fprintf('  n_+ (Halton)     : %d\n', n_plus_halton);
    fprintf('  n_+ (MAGSAT)     : %d  (Part B collocation exactness)\n\n', n_plus_magsat);

    spectral = struct();
    weights = struct();

    if cfg.run_part_a
        fprintf('=== Part A: discrepancy matrix spectra ===\n');
        spectral.halton = discrepancy_spectral_sweep(cfg.halton_name, cfg.s_vals);
        fprintf('\n');
        spectral.magsat = discrepancy_spectral_sweep(cfg.magsat_name, cfg.s_vals);
    end

    if cfg.run_part_b
        fprintf('\n=== Part B: kernel collocation weight sweep (CVX) ===\n');
        setup_cvx_solver(cfg.cvx_solver);
        weights = discrepancy_weight_sweep(cfg.magsat_name, cfg.s_vals, n_plus_magsat);
    end

    results = struct();
    results.config = cfg;
    results.n_plus_halton = n_plus_halton;
    results.n_plus_magsat = n_plus_magsat;
    results.spectral = spectral;
    results.weights = weights;
    results.generated_at = datetime('now');
end

function results = load_discrepancy_results(cfg)
    if ~isfile(cfg.output.result_mat)
        error('discrepancy_verification:MissingResults', ...
            'No saved results at %s', cfg.output.result_mat);
    end

    loaded = load(cfg.output.result_mat, 'results');
    if ~isfield(loaded, 'results')
        error('discrepancy_verification:InvalidResults', ...
            'Saved file at %s does not contain a results struct.', cfg.output.result_mat);
    end
    results = loaded.results;
end

function figs = export_discrepancy_figures(cfg, results)
    figs = struct();
    if ~cfg.run_plots
        return;
    end

    if has_discrepancy_spectral_data(results.spectral)
        s_vals = results.spectral.halton.s_vals;
        [s_plot, lambda_max_h, lambda_min_h] = insert_regime_break(s_vals, ...
            results.spectral.halton.lambda_max, results.spectral.halton.lambda_min);
        [~, lambda_max_m, lambda_min_m] = insert_regime_break(s_vals, ...
            results.spectral.magsat.lambda_max, results.spectral.magsat.lambda_min);

        fig_eigen = plot_discrepancy_eigenvalues(s_plot, ...
            lambda_max_h, lambda_min_h, lambda_max_m, lambda_min_m, cfg);
        fig_cond = plot_discrepancy_condition(s_plot, ...
            lambda_max_h ./ lambda_min_h, lambda_max_m ./ lambda_min_m, cfg);

        if cfg.export_figures
            figs.eigenvalues = experiment_figure_path(cfg, 'eigenvalues');
            figs.condition_number = experiment_figure_path(cfg, 'condition_number');
            exportgraphics(fig_eigen, figs.eigenvalues, 'Resolution', cfg.figure_resolution);
            exportgraphics(fig_cond, figs.condition_number, 'Resolution', cfg.figure_resolution);
            close(fig_eigen);
            close(fig_cond);
        end
    end

    if has_discrepancy_weight_data(results.weights)
        s_vals = results.weights.s_vals;
        [s_w, rel_err_plot] = insert_regime_break(s_vals, results.weights.rel_err);
        fig_weights = plot_weight_convergence(s_w, rel_err_plot, cfg);

        if cfg.export_figures
            figs.weight_convergence = experiment_figure_path(cfg, 'weight_convergence');
            exportgraphics(fig_weights, figs.weight_convergence, 'Resolution', cfg.figure_resolution);
            close(fig_weights);
        end
    end

    if cfg.export_figures && ~isempty(fieldnames(figs))
        fprintf('Exported figures to: %s\n', cfg.output.figures);
    end
end

function save_discrepancy_results(cfg, results)
    save(cfg.output.result_mat, 'results', '-v7.3');
    fprintf('Saved results: %s\n', cfg.output.result_mat);
end

function tf = has_discrepancy_spectral_data(spectral)
    tf = isstruct(spectral) && isfield(spectral, 'halton') && isfield(spectral, 'magsat') ...
        && isfield(spectral.halton, 'lambda_max') && isfield(spectral.magsat, 'lambda_max');
end

function tf = has_discrepancy_weight_data(weights)
    tf = isstruct(weights) && isfield(weights, 'rel_err') && ~isempty(weights.rel_err);
end

function stats = discrepancy_spectral_sweep(point_set_name, s_vals)
    [x, y, z] = load_point_set(point_set_name);
    X = [x, y, z];
    n = size(X, 1);

    fprintf('Point set %s (N = %d)\n', point_set_name, n);

    lambda_min = zeros(numel(s_vals), 1);
    lambda_max = zeros(numel(s_vals), 1);
    truncation_L = zeros(numel(s_vals), 1);

    for i = 1:numel(s_vals)
        s = s_vals(i);
        [K, meta] = build_discrepancy_matrix(X, s);
        truncation_L(i) = meta.L;
        e = eig(K);
        lambda_min(i) = min(e);
        lambda_max(i) = max(e);
        fprintf('  s = %.2f : lambda_1 = %.4e, lambda_N = %.4e, L = %d\n', ...
            s, lambda_min(i), lambda_max(i), meta.L);
    end

    stats.point_set_name = point_set_name;
    stats.n = n;
    stats.s_vals = s_vals(:);
    stats.lambda_min = lambda_min;
    stats.lambda_max = lambda_max;
    stats.truncation_L = truncation_L;
end

function weights = discrepancy_weight_sweep(point_set_name, s_vals, n_plus)
    [x, y, z] = load_point_set(point_set_name);
    X = [x, y, z];
    n = size(X, 1);

    Y = spharm(point_set_name, n_plus);
    b = zeros(size(Y, 1), 1);
    b(1) = sqrt(4 * pi);

    w_l2 = solve_l2_collocation(Y, b);
    w_l2_norm = norm(w_l2);
    if ~(isfinite(w_l2_norm) && w_l2_norm > 0)
        error('discrepancy_verification:ZeroL2Baseline', ...
            'l2 baseline weight vector has zero norm.');
    end

    rel_err = zeros(numel(s_vals), 1);

    for i = 1:numel(s_vals)
        s = s_vals(i);
        [K, ~] = build_discrepancy_matrix(X, s);
        w = solve_discrepancy_collocation(K, Y, b);
        rel_err(i) = norm(w - w_l2) / w_l2_norm;
        fprintf('  s = %.2f : rel err = %.4e\n', s, rel_err(i));
    end

    fprintf('  l2 baseline: ||w||_2 = %.4e\n', w_l2_norm);

    weights.point_set_name = point_set_name;
    weights.n = n;
    weights.n_plus = n_plus;
    weights.s_vals = s_vals(:);
    weights.rel_err = rel_err;
    weights.w_l2 = w_l2;
    weights.w_l2_norm = w_l2_norm;
end

function [K, meta] = build_discrepancy_matrix(X, s)
    X = normalize_rows(X);
    n = size(X, 1);

    G = X * X';
    G = max(min(G, 1), -1);
    dist = sqrt(max(2 - 2 * G, 0));

    q = separation_distance(X);
    L = ceil(55 / q);

    if s > 1
        const = 2^(2 * s - 2) / s;
        K = const - dist.^(2 * s - 2);
    else
        coeffs = ((0:L) + 1/2).^(1 - 2 * s) / (2 * pi);
        coeffs = coeffs(:);
        K = legendre_sum(G, L, coeffs);
    end

    K = (K + K') / 2;

    meta.q = q;
    meta.L = L;
    meta.regime = ternary(s > 1, 'closed-form', 'truncated');
end

function w = solve_discrepancy_collocation(K, Y, b)
    n = size(K, 1);
    cvx_begin quiet
        variable w(n)
        minimize(quad_form(w, K))
        subject to
            Y * w == b
    cvx_end
    check_cvx_status(cvx_status);
end

function w = solve_l2_collocation(Y, b)
    n = size(Y, 2);
    cvx_begin quiet
        variable w(n)
        minimize(norm(w, 2))
        subject to
            Y * w == b
    cvx_end
    check_cvx_status(cvx_status);
end

function [s_out, varargout] = insert_regime_break(s_vals, varargin)
    s_vals = s_vals(:);
    idx = find(abs(s_vals - 1) < 1e-12, 1, 'first');
    if isempty(idx)
        s_out = s_vals;
        for k = 1:numel(varargin)
            varargout{k} = varargin{k}(:);
        end
        return;
    end

    s_out = [s_vals(1:idx); NaN; s_vals(idx + 1:end)];
    varargout = cell(1, numel(varargin));
    for k = 1:numel(varargin)
        data = varargin{k}(:);
        varargout{k} = [data(1:idx); NaN; data(idx + 1:end)];
    end
end

function fig = plot_discrepancy_eigenvalues(s_vals, ...
        lambda_max_h, lambda_min_h, lambda_max_m, lambda_min_m, cfg)

    fig = figure('Units', 'inches', 'Position', cfg.fig_pos);
    semilogy(s_vals, lambda_max_h, '-', 'Color', cfg.colors.blue, 'LineWidth', 1);
    hold on;
    semilogy(s_vals, lambda_min_h, '--', 'Color', cfg.colors.blue, 'LineWidth', 1);
    semilogy(s_vals, lambda_max_m, '-', 'Color', cfg.colors.orange, 'LineWidth', 1);
    semilogy(s_vals, lambda_min_m, '--', 'Color', cfg.colors.orange, 'LineWidth', 1);

    ax = gca;
    pad_semilogy_limits(ax, s_vals, cfg.axis_pad, ...
        lambda_max_h, lambda_min_h, lambda_max_m, lambda_min_m);
    style_discrepancy_axes(ax, cfg);
    xlabel('$s$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel('Eigenvalues', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);

    h_halton = plot(NaN, NaN, 'Color', cfg.colors.blue, 'LineWidth', 2);
    h_magsat = plot(NaN, NaN, 'Color', cfg.colors.orange, 'LineWidth', 2);
    h_max = plot(NaN, NaN, 'k-', 'LineWidth', 1.5);
    h_min = plot(NaN, NaN, 'k--', 'LineWidth', 1.5);
    legend([h_halton, h_magsat, h_max, h_min], ...
        {'Halton', 'MAGSAT', '$\lambda_{N}$', '$\lambda_{1}$'}, ...
        'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);

    text(1.7, 15e-1, '$\leftarrow$ Spectral Gap $\rightarrow$', ...
        'Interpreter', 'latex', 'Rotation', 90, ...
        'FontSize', cfg.annotation_font_size, 'HorizontalAlignment', 'center');
end

function fig = plot_discrepancy_condition(s_vals, cond_h, cond_m, cfg)
    fig = figure('Units', 'inches', 'Position', cfg.fig_pos);
    semilogy(s_vals, cond_h, '-o', 'Color', cfg.colors.blue, ...
        'LineWidth', 1, 'MarkerSize', 2.5);
    hold on;
    semilogy(s_vals, cond_m, '-s', 'Color', cfg.colors.orange, ...
        'LineWidth', 1, 'MarkerSize', 2.5);

    ax = gca;
    pad_semilogy_limits(ax, s_vals, cfg.axis_pad, cond_h, cond_m);
    style_discrepancy_axes(ax, cfg);
    xlabel('$s$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel('Condition Number', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    legend({'Halton', 'MAGSAT'}, 'Location', 'northwest', ...
        'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);
end

function fig = plot_weight_convergence(s_vals, rel_err, cfg)
    fig = figure('Units', 'inches', 'Position', cfg.fig_pos_weights);
    semilogy(s_vals, rel_err, '-o', 'Color', cfg.colors.blue, ...
        'LineWidth', 1, 'MarkerSize', 2.5);

    ax = gca;
    pad_semilogy_limits(ax, s_vals, cfg.axis_pad, rel_err);
    apply_weight_error_ylim(ax, cfg);
    set_discrepancy_log_yticks(ax);
    set_discrepancy_weight_s_ticks(ax, s_vals);
    style_discrepancy_axes(ax, cfg);
    set(ax, 'XDir', 'reverse');
    xlabel('$s$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel('$\|\mathbf{w}_s - \mathbf{w}_{\ell_2}\| / \|\mathbf{w}_{\ell_2}\|$', ...
        'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
end

function style_discrepancy_axes(ax, cfg)
    style_experiment_axes(ax, cfg);
    grid(ax, 'off');
end

function apply_weight_error_ylim(ax, cfg)
    if nargin < 2 || ~isfield(cfg, 'figure_weight_error_ylim_min') ...
            || isempty(cfg.figure_weight_error_ylim_min) ...
            || ~isfinite(cfg.figure_weight_error_ylim_min) ...
            || cfg.figure_weight_error_ylim_min <= 0
        return;
    end
    yl = ylim(ax);
    yl(1) = max(yl(1), cfg.figure_weight_error_ylim_min);
    if yl(2) <= yl(1)
        yl(2) = yl(1) * 10;
    end
    ylim(ax, yl);
end

function set_discrepancy_log_yticks(ax)
    yl = ylim(ax);
    if yl(1) <= 0 || yl(2) <= yl(1)
        return;
    end

    p_lo = floor(log10(yl(1)));
    p_hi = ceil(log10(yl(2)));
    exponents = p_lo:p_hi;
    ticks = 10.^exponents;
    labels = arrayfun(@(p) sprintf('$10^{%d}$', p), exponents, 'UniformOutput', false);
    ax.YTick = ticks;
    ax.YTickLabel = labels;
    ax.TickLabelInterpreter = 'latex';
end

function set_discrepancy_weight_s_ticks(ax, s_vals)
    xl = xlim(ax);
    s_lo = min(xl);
    s_hi = max(xl);

    major_step = 0.25;
    major = (ceil(s_lo / major_step * 100) / 100):major_step:(floor(s_hi / major_step * 100) / 100);
    major = major(major >= s_lo - 1e-12 & major <= s_hi + 1e-12);
    ax.XTick = major;

    s_vals = s_vals(isfinite(s_vals));
    if numel(s_vals) >= 2
        minor_step = s_vals(2) - s_vals(1);
    else
        minor_step = 0.05;
    end
    minor = (ceil(s_lo / minor_step * 1000) / 1000):minor_step:(floor(s_hi / minor_step * 1000) / 1000);
    minor = minor(minor >= s_lo - 1e-12 & minor <= s_hi + 1e-12);
    minor = setdiff(minor, major, 'stable');
    if isprop(ax, 'XAxis') && isprop(ax.XAxis, 'MinorTickValues')
        ax.XAxis.MinorTickValues = minor;
        ax.XAxis.MinorTick = 'on';
    else
        set(ax, 'XMinorTick', 'on');
    end
end

function X = normalize_rows(X)
    X = X ./ vecnorm(X, 2, 2);
end

function check_cvx_status(status)
    if nargin < 1 || isempty(status)
        error('discrepancy_verification:CVXUnavailable', ...
            ['CVX did not return a status. Ensure CVX is installed, on path, ', ...
            'and setup_cvx_solver was called before Part B.']);
    end
    if ~strcmpi(status, 'Solved')
        error('discrepancy_verification:CVXFailed', ...
            'CVX did not solve successfully (status: %s).', status);
    end
end

function out = ternary(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end
