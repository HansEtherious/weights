%TD_S_SENSITIVITY  TD quadrature: error and conditioning vs. Sobolev index s.
%
% Sweeps the Sobolev index s on fixed point sets; integrates benchmark functions;
% and exports panels of relative integration error, discrepancy-matrix condition
% number, and weight L^1 norm. cfg.s_vals sets both the sweep grid (when
% run_sweep is true) and the plotted s range.
%
% Requirements
%   - Point sets in cfg.point_sets (default halton2048)
%   - n_plus/n_plus_table.csv (resolve_n_plus)
%   - CVX + MOSEK
%   - integration/exact_integrals.json
%
% Usage
%   init
%   run('numerical_experiments/td_s_sensitivity.m')
%
% Run control (cfg.run_mode): 'recompute' | 'resume' | 'recompute_point_set'
% Replot only: td_s_override.run_sweep = false; td_s_override.run_plots = true;
%
% Figure export names: {experiment_slug}__{panel}__... .png via experiment_figure_path.

td_s_override_saved = [];
if exist('td_s_override', 'var')
    td_s_override_saved = td_s_override;
end
clearvars -except td_s_override_saved;
close all; clc;
if ~isempty(td_s_override_saved)
    td_s_override = td_s_override_saved;
end
clear td_s_override_saved;

%% Configuration
cfg.experiment_slug = 'td_s_sensitivity';
cfg.point_sets = {'halton2048'};
cfg.test_functions = {'franke'};
cfg.s_vals = 1.1:0.1:3.5;

cfg.kernel.td_name = 'legendre';
cfg.kernel.td_scale = 55;
cfg.cvx_solver = 'mosek';
cfg.mosek_presolve = false;
cfg.solver_nonnegative = false;
cfg.compute_n_plus_on_miss = true;

cfg.run_sweep = true;
cfg.run_plots = true;
cfg.save_results = true;
cfg.run_mode = '';
cfg.recompute_point_set = '';
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.figure_resolution = 300;

% Publication layout (aligned with numerical_integration.m).
cfg.fig_pos = [2, 2, 6.2, 4.0];
cfg.axis_pad = 0.12;
cfg.line_width = 1.2;
cfg.marker_size = 4;
cfg.figure_error_ylim_max = 1e-4;   % cap relative-error axis (log scale)
cfg.verbosity = 1;

cfg.colors.blue = [0, 0.447, 0.741];
cfg.colors.orange = [0.850, 0.325, 0.098];
cfg.colors.green = [0.466, 0.674, 0.188];
cfg.colors.purple = [0.494, 0.184, 0.556];
cfg.colors.gray = [0.15, 0.15, 0.15];

if exist('td_s_override', 'var')
    cfg = merge_td_s_cfg(cfg, td_s_override);
end
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'td_s_sensitivity');
cfg.input.exact_integrals_json = fullfile(root, 'integration', 'exact_integrals.json');
cfg.output.result_mat = fullfile(out_dir, 'td_s_sensitivity.mat');
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');

experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('TD smoothness sensitivity experiment\n');
fprintf('  n_+ source : n_plus/n_plus_table.csv (resolve_n_plus)\n');
fprintf('  s grid       : %.2f to %.2f (step %.2f, %d values)\n', ...
    cfg.s_vals(1), cfg.s_vals(end), cfg.s_vals(2) - cfg.s_vals(1), numel(cfg.s_vals));
fprintf('  test funcs   : %s\n', strjoin(cfg.test_functions, ', '));
fprintf('  point sets   : %s\n\n', strjoin(cfg.point_sets, ', '));

[exact_subset, func_names] = resolve_test_functions(cfg);

if cfg.run_sweep
    [run_mode, recompute_point_set] = resolve_td_s_run_mode(cfg);
else
    run_mode = 'resume';
    recompute_point_set = '';
end

results = struct();
results.config = cfg;
results.exact_subset = exact_subset;
results.func_names = func_names;
results.generated_at = datetime('now');

prior_sweep = load_td_s_prior_sweep(cfg, run_mode, recompute_point_set);

if cfg.run_sweep
    fprintf('Sweep mode: %s\n\n', run_mode);
    results.sweep = run_td_s_sweep(cfg, exact_subset, func_names, run_mode, prior_sweep);
    if cfg.save_results
        save_td_s_results(cfg, results);
    end
else
    if isfile(cfg.output.result_mat)
        loaded = load(cfg.output.result_mat, 'results');
        results = loaded.results;
        if isfield(results, 'sweep') && isfield(results.sweep, 'long_table')
            results.sweep.long_table = drop_legacy_n_plus_column(results.sweep.long_table);
        end
    else
        error('td_s_sensitivity:MissingResults', ...
            'No saved results at %s', cfg.output.result_mat);
    end
end

if cfg.run_plots
    if isfield(results, 'sweep')
        results.sweep = sync_td_s_sweep_blocks(results.sweep, results.func_names, cfg);
    end
    figs = export_td_s_figures(cfg, results);
    results.figures = figs;
    if cfg.save_results
        save_td_s_results(cfg, results);
    end
end

fprintf('\nDone.\n');

%% Local functions
function cfg = merge_td_s_cfg(cfg, override)
    fields = fieldnames(override);
    for k = 1:numel(fields)
        cfg.(fields{k}) = override.(fields{k});
    end
end

function [run_mode, recompute_point_set] = resolve_td_s_run_mode(cfg)
    recompute_point_set = '';
    if isfield(cfg, 'recompute_point_set') && strlength(string(cfg.recompute_point_set)) > 0
        recompute_point_set = char(cfg.recompute_point_set);
    end

    if isfield(cfg, 'run_mode') && strlength(string(cfg.run_mode)) > 0
        run_mode = char(cfg.run_mode);
        if strcmp(run_mode, 'recompute_point_set')
            if strlength(recompute_point_set) == 0
                error('td_s_sensitivity:MissingPointSet', ...
                    'Set cfg.recompute_point_set when run_mode is ''recompute_point_set''.');
            end
            if ~ismember(recompute_point_set, cfg.point_sets)
                error('td_s_sensitivity:InvalidPointSet', ...
                    'recompute_point_set must be one of: %s', strjoin(cfg.point_sets, ', '));
            end
        elseif strcmp(run_mode, 'recompute') && isfile(cfg.output.result_mat)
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
    fprintf('  [1] Recompute all\n');
    fprintf('  [2] Resume (skip completed s values)\n');
    fprintf('  [3] Recompute specific point set\n');
    run_mode = '';
    while isempty(run_mode)
        answer = strtrim(input('Choose [1/2/3]: ', 's'));
        if strcmp(answer, '1')
            run_mode = 'recompute';
        elseif strcmp(answer, '2')
            run_mode = 'resume';
        elseif strcmp(answer, '3')
            run_mode = 'recompute_point_set';
            fprintf('Available point sets: %s\n', strjoin(cfg.point_sets, ', '));
            while strlength(recompute_point_set) == 0
                recompute_point_set = strtrim(input('Enter point set to recompute: ', 's'));
                if ~ismember(recompute_point_set, cfg.point_sets)
                    fprintf('Invalid point set. Choose from: %s\n', ...
                        strjoin(cfg.point_sets, ', '));
                    recompute_point_set = '';
                end
            end
        else
            fprintf('Invalid choice. Please enter 1, 2, or 3.\n');
        end
    end

    if strcmp(run_mode, 'recompute')
        if cfg.verbosity >= 1
            fprintf('Recompute: clearing saved results.\n\n');
        end
        delete(cfg.output.result_mat);
    end
end

function prior_sweep = load_td_s_prior_sweep(cfg, run_mode, recompute_point_set)
    prior_sweep = [];
    if ~isfile(cfg.output.result_mat)
        return;
    end
    if ~strcmp(run_mode, 'resume') && ~strcmp(run_mode, 'recompute_point_set')
        return;
    end

    loaded = load(cfg.output.result_mat, 'results');
    if ~isfield(loaded.results, 'sweep')
        return;
    end
    prior_sweep = loaded.results.sweep;
    if isfield(prior_sweep, 'long_table')
        prior_sweep.long_table = drop_legacy_n_plus_column(prior_sweep.long_table);
    end

    if strcmp(run_mode, 'recompute_point_set')
        block_name = matlab.lang.makeValidName(recompute_point_set);
        if isfield(prior_sweep, block_name)
            prior_sweep = rmfield(prior_sweep, block_name);
        end
        if isfield(prior_sweep, 'long_table') && ~isempty(prior_sweep.long_table)
            mask = string(prior_sweep.long_table.point_set_name) ~= string(recompute_point_set);
            prior_sweep.long_table = prior_sweep.long_table(mask, :);
        end
    end
end

function save_td_s_results(cfg, results)
    save(cfg.output.result_mat, 'results', '-v7.3');
    if isfield(results, 'sweep') && isfield(results.sweep, 'long_table')
        writetable(results.sweep.long_table, ...
            fullfile(cfg.output.tables, 'td_s_sensitivity_long.csv'));
    end
    if cfg.verbosity >= 1
        fprintf('Saved results: %s\n', cfg.output.result_mat);
    end
end

function sweep = run_td_s_sweep(cfg, exact_subset, func_names, run_mode, prior_sweep)
    if nargin < 4 || isempty(run_mode)
        run_mode = 'recompute';
    end
    if nargin < 5
        prior_sweep = [];
    end

    if isfield(cfg, 'mosek_presolve')
        setup_cvx_solver(cfg.cvx_solver, 'MosekPresolve', cfg.mosek_presolve);
    else
        setup_cvx_solver(cfg.cvx_solver);
    end
    Y_cache = [];
    b_rhs = [];

    s_vals = cfg.s_vals(:);
    n_s = numel(s_vals);
    n_f = numel(func_names);

    long_records = init_td_s_long_table();
    if ~isempty(prior_sweep) && isfield(prior_sweep, 'long_table')
        long_records = drop_legacy_n_plus_column(prior_sweep.long_table);
    end

    sweep = struct();
    if ~isempty(prior_sweep)
        prior_fields = fieldnames(prior_sweep);
        for k = 1:numel(prior_fields)
            fname = prior_fields{k};
            if ~ismember(fname, {'long_table', 'func_names'})
                sweep.(fname) = prior_sweep.(fname);
            end
        end
    end

    for pidx = 1:numel(cfg.point_sets)
        point_set_name = char(cfg.point_sets{pidx});
        block_name = matlab.lang.makeValidName(point_set_name);

        [x, y, z] = load_point_set(point_set_name);
        N = numel(x);
        X = [x, y, z];
        q = separation_distance(X);
        L_kernel = ceil(cfg.kernel.td_scale / q);
        L_exact = resolve_n_plus(point_set_name, cfg.compute_n_plus_on_miss, false);

        Y_cache = spharm(point_set_name, L_exact);
        b_rhs = zeros(size(Y_cache, 1), 1);
        b_rhs(1) = sqrt(4 * pi);

        if cfg.verbosity >= 1
            fprintf('=== %s (N=%d, n_+=%d, L_kernel=%d, q=%.4g) ===\n', ...
                point_set_name, N, L_exact, L_kernel, q);
        end

        [cond_K, lambda_min_K, rel_err, status, w_l1, w_l2] = ...
            td_s_arrays_from_block(td_s_block_from_long_table( ...
            long_records, point_set_name, func_names, s_vals));

        for si = 1:n_s
            s = s_vals(si);
            if td_s_should_skip_s(run_mode, long_records, point_set_name, s, status(si))
                if cfg.verbosity >= 1
                    fprintf('  s=%.2f : cached\n', s);
                end
                continue;
            end

            [K, ~] = build_td_discrepancy_matrix(X, L_kernel, s);
            eK = eig(K);
            lambda_min_K(si) = min(eK);
            cond_K(si) = max(eK) / max(min(eK), eps);

            try
                w = solve_td_discrepancy_collocation(K, Y_cache, b_rhs);
                qobj = Quadrature(w, 'Name', sprintf('TD-%s-s%.2f', point_set_name, s), ...
                    'PointSetName', point_set_name, 'Degree', L_exact);
                w_l1(si) = qobj.sum_abs_weights;
                w_l2(si) = norm(w, 2);
                status(si) = "ok";

                for fi = 1:n_f
                    fname = func_names{fi};
                    exact_val = exact_subset(fi).exact_integral;
                    num_val = qobj.integrate(load_test_function(fname));
                    rel_err(si, fi) = td_s_relative_error(num_val, exact_val);
                end

                if cfg.verbosity >= 1
                    franke_idx = find(strcmp(func_names, 'franke'), 1, 'first');
                    if isempty(franke_idx)
                        franke_err = NaN;
                    else
                        franke_err = rel_err(si, franke_idx);
                    end
                    fprintf('  s=%.2f : cond=%.2e, franke=%.2e\n', ...
                        s, cond_K(si), franke_err);
                end
            catch ME
                status(si) = "failed";
                if exist('cvx_clear', 'file') == 2
                    cvx_clear;
                end
                if cfg.verbosity >= 1
                    fprintf('  s=%.2f : FAILED (%s)\n', s, ME.message);
                end
            end

            long_records = upsert_td_s_long_rows(long_records, point_set_name, N, s, ...
                L_kernel, cond_K(si), lambda_min_K(si), func_names, ...
                rel_err(si, :), status(si), w_l1(si), w_l2(si));

            if cfg.save_results
                sweep.(block_name) = struct( ...
                    'point_set_name', point_set_name, ...
                    'N', N, 'q', q, 'L_kernel', L_kernel, ...
                    's_vals', s_vals, 'cond_K', cond_K, 'lambda_min_K', lambda_min_K, ...
                    'relative_error', rel_err, 'status', status, ...
                    'w_l1', w_l1, 'w_l2', w_l2);
                sweep.long_table = long_records;
                sweep.func_names = func_names;
                checkpoint = struct('config', cfg, 'exact_subset', exact_subset, ...
                    'func_names', func_names, 'generated_at', datetime('now'), ...
                    'sweep', sweep);
                save_td_s_results(cfg, checkpoint);
            end
        end

        sweep.(block_name) = td_s_block_from_long_table( ...
            long_records, point_set_name, func_names, s_vals);
    end

    sweep.long_table = long_records;
    sweep.func_names = func_names;
    sweep = sync_td_s_sweep_blocks(sweep, func_names, cfg);
end

function T = init_td_s_long_table()
    T = table('Size', [0, 11], ...
        'VariableTypes', {'string', 'double', 'double', 'double', ...
        'double', 'double', 'string', 'double', 'string', 'double', 'double'}, ...
        'VariableNames', {'point_set_name', 'N', 's', 'L_kernel', ...
        'cond_K', 'lambda_min_K', 'func_name', 'relative_error', 'status', ...
        'w_l1', 'w_l2'});
end

function T = drop_legacy_n_plus_column(T)
    if ~isempty(T) && ismember('n_plus', T.Properties.VariableNames)
        T = removevars(T, 'n_plus');
    end
end

function [cond_K, lambda_min_K, rel_err, status, w_l1, w_l2] = ...
        td_s_arrays_from_block(block)
    cond_K = block.cond_K;
    lambda_min_K = block.lambda_min_K;
    rel_err = block.relative_error;
    status = block.status;
    w_l1 = block.w_l1;
    w_l2 = block.w_l2;
end

function sweep = sync_td_s_sweep_blocks(sweep, func_names, cfg)
    if ~isfield(sweep, 'long_table') || isempty(sweep.long_table)
        return;
    end
    point_sets = td_s_point_sets_in_sweep(sweep, cfg);
    for pidx = 1:numel(point_sets)
        point_set_name = char(point_sets{pidx});
        s_vals = td_s_plot_s_vals(cfg, sweep.long_table, point_set_name);
        block_name = matlab.lang.makeValidName(point_set_name);
        sweep.(block_name) = td_s_block_from_long_table( ...
            sweep.long_table, point_set_name, func_names, s_vals);
    end
end

function point_sets = td_s_point_sets_in_sweep(sweep, cfg)
    point_sets = {};
    if isfield(sweep, 'long_table') && ~isempty(sweep.long_table)
        names = unique(string(sweep.long_table.point_set_name), 'stable');
        point_sets = cellstr(names);
    end
    if isfield(cfg, 'point_sets')
        for k = 1:numel(cfg.point_sets)
            name = char(cfg.point_sets{k});
            if ~any(strcmp(point_sets, name))
                point_sets{end + 1} = name; %#ok<AGROW>
            end
        end
    end
end

function s_vals = td_s_plot_s_vals(cfg, ~, ~)
    % Plot/summary grid is cfg.s_vals only (cached sweeps may cover a wider range).
    if ~isfield(cfg, 's_vals') || isempty(cfg.s_vals)
        error('td_s_sensitivity:MissingS', 'cfg.s_vals is required.');
    end
    s_vals = cfg.s_vals(:);
end

function block = td_s_block_from_long_table(long_table, point_set_name, func_names, s_vals)
    s_vals = s_vals(:);
    n_s = numel(s_vals);
    n_f = numel(func_names);

    cond_K = NaN(n_s, 1);
    lambda_min_K = NaN(n_s, 1);
    rel_err = NaN(n_s, n_f);
    status = strings(n_s, 1);
    w_l1 = NaN(n_s, 1);
    w_l2 = NaN(n_s, 1);
    N = NaN;
    L_kernel = NaN;
    q = NaN;

    if ~isempty(long_table)
        pmask = string(long_table.point_set_name) == string(point_set_name);
        for si = 1:n_s
            s = s_vals(si);
            smask = pmask & abs(long_table.s - s) < 1e-12;
            rows = long_table(smask, :);
            if isempty(rows)
                continue;
            end
            st = string(rows.status);
            if all(st == "ok")
                status(si) = "ok";
            else
                status(si) = st(1);
            end
            cond_K(si) = rows.cond_K(1);
            lambda_min_K(si) = rows.lambda_min_K(1);
            w_l1(si) = td_s_read_weight_l1(rows);
            w_l2(si) = rows.w_l2(1);
            N = rows.N(1);
            L_kernel = rows.L_kernel(1);
            for fi = 1:n_f
                fmask = smask & string(long_table.func_name) == string(func_names{fi});
                frows = long_table(fmask, :);
                if ~isempty(frows)
                    rel_err(si, fi) = frows.relative_error(1);
                end
            end
        end
    end

    if isfinite(N)
        try
            [x, y, z] = load_point_set(point_set_name);
            q = separation_distance([x, y, z]);
        catch %#ok<CTCH>
        end
    end

    block = struct( ...
        'point_set_name', point_set_name, ...
        'N', N, ...
        'q', q, ...
        'L_kernel', L_kernel, ...
        's_vals', s_vals, ...
        'cond_K', cond_K, ...
        'lambda_min_K', lambda_min_K, ...
        'relative_error', rel_err, ...
        'status', status, ...
        'w_l1', w_l1, ...
        'w_l2', w_l2);
end

function tf = td_s_should_skip_s(run_mode, long_table, point_set_name, s, cached_status)
    tf = false;
    if ~strcmp(run_mode, 'resume')
        return;
    end
    if strlength(string(cached_status)) > 0 && cached_status == "ok"
        tf = true;
        return;
    end
    if isempty(long_table)
        return;
    end
    hit = long_table(string(long_table.point_set_name) == string(point_set_name) ...
        & abs(long_table.s - s) < 1e-12, :);
    if isempty(hit)
        return;
    end
    tf = all(string(hit.status) == "ok");
end

function long_records = upsert_td_s_long_rows(long_records, point_set_name, N, s, ...
        L_kernel, cond_K, lambda_min_K, func_names, rel_row, status, ...
        w_l1, w_l2)
    if ~isempty(long_records)
        drop = string(long_records.point_set_name) == string(point_set_name) ...
            & abs(long_records.s - s) < 1e-12;
        long_records = long_records(~drop, :);
    end
    for fi = 1:numel(func_names)
        long_records = [long_records; {string(point_set_name), N, s, ...
            L_kernel, cond_K, lambda_min_K, string(func_names{fi}), ...
            rel_row(fi), status, w_l1, w_l2}]; %#ok<AGROW>
    end
end

function w = solve_td_discrepancy_collocation(K, Y, b)
    n = size(K, 1);
    cvx_begin quiet
        variable w(n)
        minimize(quad_form(w, K))
        subject to
            Y * w == b
    cvx_end
    if ~contains(string(cvx_status), "Solved")
        if exist('cvx_clear', 'file') == 2
            cvx_clear;
        end
        error('td_s_sensitivity:CVXStatus', 'CVX status: %s', cvx_status);
    end
    w = w(:);
end

function [K, meta] = build_td_discrepancy_matrix(X, L_kernel, s)
    D = X * X';
    D = min(max(D, -1), 1);
    coeffs = ((0:L_kernel) + 1/2).^(1 - 2 * s) / (2 * pi);
    K = legendre_sum(D, L_kernel, coeffs);
    K = (K + K') / 2;
    meta = struct('L_kernel', L_kernel, 's', s);
end

function err = td_s_relative_error(numerical_value, exact_value)
    if abs(exact_value) > eps
        err = abs((numerical_value - exact_value) / exact_value);
    else
        err = abs(numerical_value - exact_value);
    end
end

function figs = export_td_s_figures(cfg, results)
    if ~cfg.export_figures
        figs = struct();
        return;
    end

    func_names = results.func_names;
    n_f = numel(func_names);
    colors = td_s_function_colors(cfg, n_f);

    figs = struct();
    point_sets = td_s_point_sets_in_sweep(results.sweep, cfg);
    for pidx = 1:numel(point_sets)
        point_set_name = char(point_sets{pidx});
        tag = matlab.lang.makeValidName(point_set_name);
        s_vals = td_s_plot_s_vals(cfg, results.sweep.long_table, point_set_name);
        block = td_s_block_from_long_table( ...
            results.sweep.long_table, point_set_name, func_names, s_vals);
        if ~any(isfinite(block.relative_error(:))) && ~any(isfinite(block.cond_K))
            if cfg.verbosity >= 1
                fprintf('Skip figure (no plottable data): %s\n', point_set_name);
            end
            continue;
        end
        cond_K = block.cond_K;

        fig_cond = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos);
        ax_cond = axes(fig_cond);
        yyaxis(ax_cond, 'left');
        semilogy(ax_cond, s_vals, cond_K, '-s', ...
            'Color', cfg.colors.orange, ...
            'LineWidth', cfg.line_width, ...
            'MarkerSize', cfg.marker_size);
        ylabel(ax_cond, '$\mathrm{cond}(\mathbf{K}_s^L)$', 'Interpreter', 'latex', ...
            'FontSize', cfg.label_font_size);
        set(ax_cond, 'YColor', cfg.colors.orange);

        yyaxis(ax_cond, 'right');
        w_plot = block.w_l1;
        w_plot(~isfinite(w_plot) | w_plot <= 0) = NaN;
        semilogy(ax_cond, s_vals, w_plot, '-^', ...
            'Color', cfg.colors.purple, ...
            'LineWidth', cfg.line_width, ...
            'MarkerSize', cfg.marker_size);
        ylabel(ax_cond, '$\|\mathbf{w}\|_1$', 'Interpreter', 'latex', ...
            'FontSize', cfg.label_font_size);
        set(ax_cond, 'YScale', 'log', 'YColor', cfg.colors.purple);

        yyaxis(ax_cond, 'left');
        set(ax_cond, 'YScale', 'log', 'YColor', cfg.colors.orange);
        yyaxis(ax_cond, 'left');
        pad_semilogy_limits(ax_cond, s_vals, cfg.axis_pad, cond_K);
        yyaxis(ax_cond, 'right');
        pad_semilogy_limits(ax_cond, s_vals, cfg.axis_pad, w_plot);
        style_td_s_axes(ax_cond, cfg);
        td_s_set_s_ticks(ax_cond, s_vals);
        xlabel(ax_cond, '$s$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
        panel_layout = td_s_capture_panel_layout(ax_cond);

        cond_path = experiment_figure_path(cfg, 'condition', point_set_name);
        exportgraphics(fig_cond, cond_path, 'Resolution', cfg.figure_resolution);
        close(fig_cond);

        fig_err = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos);
        ax_err = axes(fig_err);
        hold(ax_err, 'on');
        for fi = 1:n_f
            y = block.relative_error(:, fi);
            y(~isfinite(y) | y <= 0) = NaN;
            color = colors(fi, :);
            semilogy(ax_err, s_vals, y, '-o', ...
                'Color', color, ...
                'LineWidth', cfg.line_width, ...
                'MarkerSize', cfg.marker_size, ...
                'MarkerFaceColor', color, ...
                'MarkerEdgeColor', 'w', ...
                'DisplayName', td_s_function_label(func_names{fi}));
        end
        pad_semilogy_limits(ax_err, s_vals, cfg.axis_pad, block.relative_error(:));
        td_s_cap_error_ylim(ax_err, cfg);
        style_td_s_axes(ax_err, cfg);
        td_s_set_s_ticks(ax_err, s_vals);
        set(ax_err, 'YScale', 'log');
        xlabel(ax_err, '$s$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
        ylabel(ax_err, 'Relative error $e(Q,f)$', 'Interpreter', 'latex', ...
            'FontSize', cfg.label_font_size);
        if n_f > 1
            legend(ax_err, 'Location', 'best', 'Interpreter', 'latex', ...
                'FontSize', cfg.legend_font_size);
        end
        td_s_align_error_axes(ax_err, panel_layout);
        hold(ax_err, 'off');

        err_path = experiment_figure_path(cfg, 'error', point_set_name);
        exportgraphics(fig_err, err_path, 'Resolution', cfg.figure_resolution);
        close(fig_err);

        figs.(tag) = struct('error', err_path, 'condition', cond_path);
        fprintf('Exported figures: %s\n          %s\n', err_path, cond_path);
    end
end

function colors = td_s_function_colors(cfg, n_f)
    base = [cfg.colors.blue; cfg.colors.orange; cfg.colors.green; cfg.colors.purple; cfg.colors.gray];
    if n_f <= size(base, 1)
        colors = base(1:n_f, :);
    else
        colors = lines(n_f);
    end
end

function label = td_s_function_label(fname)
    switch lower(string(fname))
        case "franke"
            label = 'Franke';
        otherwise
            label = char(fname);
    end
end

function layout = td_s_capture_panel_layout(ax)
    ax.Units = 'normalized';
    layout.position = ax.Position;
    layout.inner = ax.InnerPosition;
end

function td_s_align_error_axes(ax_err, layout)
    % Same outer axes box as the twin-yyaxis panel; same inner plot box so
    % blank space remains on the right inside the axes when stacked.
    ax_err.Units = 'normalized';
    if isprop(ax_err, 'ActivePositionProperty')
        ax_err.ActivePositionProperty = 'position';
    end
    ax_err.Position = layout.position;
    ax_err.InnerPosition = layout.inner;
end

function w_l1 = td_s_read_weight_l1(rows)
    if ismember('w_l1', rows.Properties.VariableNames)
        w_l1 = rows.w_l1(1);
        return;
    end
    w_l1 = NaN;
end

function style_td_s_axes(ax, cfg)
    style_experiment_axes(ax, cfg);
    grid(ax, 'off');
end

function td_s_set_s_ticks(ax, s_vals)
    s_vals = s_vals(:);
    s_lo = min(s_vals);
    s_hi = max(s_vals);
    major_step = 0.5;
    major = ceil(s_lo / major_step) * major_step:major_step:floor(s_hi / major_step) * major_step;
    major = major(major >= s_lo - 1e-12 & major <= s_hi + 1e-12);
    if numel(s_vals) >= 2
        minor_step = s_vals(2) - s_vals(1);
    else
        minor_step = 0.1;
    end
    minor = (ceil(s_lo / minor_step * 1000) / 1000):minor_step:(floor(s_hi / minor_step * 1000) / 1000);
    minor = minor(minor >= s_lo - 1e-12 & minor <= s_hi + 1e-12);
    minor = setdiff(minor, major, 'stable');
    set(ax, 'XTick', major);
    if isprop(ax, 'XAxis') && isprop(ax.XAxis, 'MinorTickValues')
        ax.XAxis.MinorTickValues = minor;
        ax.XAxis.MinorTick = 'on';
    else
        set(ax, 'XMinorTick', 'on');
    end
end

function td_s_cap_error_ylim(ax, cfg)
    if nargin < 2 || ~isfield(cfg, 'figure_error_ylim_max') ...
            || isempty(cfg.figure_error_ylim_max) ...
            || ~isfinite(cfg.figure_error_ylim_max) || cfg.figure_error_ylim_max <= 0
        return;
    end
    yl = ylim(ax);
    yl(2) = min(yl(2), cfg.figure_error_ylim_max);
    if yl(2) <= yl(1)
        yl(1) = yl(2) / 10;
    end
    ylim(ax, yl);
end
