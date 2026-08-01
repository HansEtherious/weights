%NUMERICAL_INTEGRATION  Quadrature accuracy and convergence.
%
% Sweeps cardinality N on Halton and MAGSAT point sets; builds Voronoi, L2-plus,
% CF, TD, and bandlimited cubature weights; evaluates relative integration error
% on the test-function battery; and exports log-log convergence figures and
% accuracy tables.
%
% Requirements
%   - Point sets halton{N}, magsat{N} in point_set/
%   - n_plus/n_plus_table.csv (or cfg.compute_n_plus_on_miss = true)
%   - CVX + MOSEK
%   - integration/exact_integrals.json
%
% Usage
%   init
%   run('numerical_experiments/numerical_integration.m')
%
% Run control (cfg.run_mode): 'recompute' | 'resume' | 'recompute_specific'
% Replot only: integration_override.run_quadrature = false;
% Weight stats only: integration_override.run_quadrature = false;
%   integration_override.run_accuracy = false; integration_override.run_plots = false;
%
% Figure export names: {experiment_slug}__{panel}__... .png via experiment_figure_path.

integration_override_saved = [];
if exist('integration_override', 'var')
    integration_override_saved = integration_override;
end
clearvars -except integration_override_saved;
close all; clc;
if ~isempty(integration_override_saved)
    integration_override = integration_override_saved;
end
clear integration_override_saved;

%% Configuration — run control
cfg.experiment_slug = 'numerical_integration';
cfg.run_mode = '';
cfg.recompute_method = '';      % used when run_mode is 'recompute_specific'
cfg.run_quadrature = true;
cfg.run_accuracy = true;
cfg.run_plots = true;
cfg.print_weight_statistics = true;
cfg.weight_statistics_N = 8192;
cfg.save_results = true;
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.figure_resolution = 300;

%% Configuration — problem data
cfg.methods = {'Vor', 'l2', 'L2p', 'CF', 'TD', 'BL'};

cfg.point_sets.halton = [64, 90, 128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 11585];
cfg.point_sets.magsat = [128, 180, 256, 360, 512, 724, 1024, 1448, 2048, 2896, 4096, 5792, 8192, 10443];

% test_functions  : 'all', explicit name list, or cfg.test_categories
% cfg.test_functions = 'all';
cfg.test_categories = {'renka'};   % subset for faster convergence plots

cfg.verbosity = 1;              % 0 silent, 1 summary, 2 detailed
cfg.solver_nonnegative = false;
cfg.cvx_solver = 'mosek';
cfg.mosek_presolve = false;     % MSK_IPAR_PRESOLVE_USE = MSK_PRESOLVE_MODE_OFF

cfg.bandlimited.p = 1;
cfg.bandlimited.s = 2.5;
cfg.bandlimited.lambda = 1e-2;
cfg.bandlimited.regularizer = 'l2';
cfg.bandlimited.base_scale = 0.4;   % gamma_1 (gamma mode only)
cfg.bandlimited.high_scale = 0.75;  % gamma_2 (BL recovery band; L2p mode)

cfg.kernel.cf_name = 'cf';
cfg.kernel.td_name = 'legendre';
cfg.kernel.td_scale = 55;
cfg.kernel.base_scale = 0.75;         % gamma (gamma mode only)

% 'gamma' | 'L2p' — L2p reads n_+ from n_plus/n_plus_table.csv.
cfg.exactness_mode = 'L2p';

cfg.compute_n_plus_on_miss = true;
cfg.update_n_plus_cache = false;

% Legacy gamma-mode L2+ search only (ignored when exactness_mode is 'L2p').
cfg.n_plus_search = 'binary';

% Publication layout and colors (aligned with probing_level_accuracy.m).
cfg.fig_pos = [2, 2, 6.2, 4.0];
cfg.axis_pad = 0.12;
cfg.line_width = 0.75;
cfg.marker_size = 3.5;
cfg.colors.blue = [0, 0.447, 0.741];
cfg.colors.orange = [0.850, 0.325, 0.098];
cfg.colors.green = [0.466, 0.674, 0.188];
cfg.colors.purple = [0.494, 0.184, 0.556];
cfg.colors.gray = [0.15, 0.15, 0.15];
cfg.colors.teal = [0.00, 0.62, 0.45];

if exist('integration_override', 'var')
    override_fields = fieldnames(integration_override);
    for k = 1:numel(override_fields)
        cfg.(override_fields{k}) = integration_override.(override_fields{k});
    end
end
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
cfg.input.exact_integrals_json = fullfile(root, 'integration', 'exact_integrals.json');
out_dir = fullfile(root, 'numerical_experiments', 'results', 'numerical_integration');
cfg.output.result_mat = fullfile(out_dir, 'numerical_integration.mat');
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');

experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('Numerical integration experiment\n');
fprintf('  CVX solver : %s\n', cfg.cvx_solver);
fprintf('  Exactness  : %s\n', cfg.exactness_mode);
if uses_l2p_exactness(cfg)
    fprintf('  n_+ source : n_plus/n_plus_table.csv (resolve_n_plus)\n');
end
fprintf('  MOSEK presolve : %s\n', mat2str(cfg.mosek_presolve));
fprintf('  Result MAT : %s\n\n', cfg.output.result_mat);

%% Quadrature sweep
quadrature = struct('metadata', init_metadata_table(), ...
    'quadratures', {{}}, 'diagnostics', {{}}, ...
    'n_cache', init_n_cache_table(), ...
    'w_cache', init_w_cache_table(), ...
    'q_cache', init_q_cache_table());

if cfg.run_quadrature
    [run_mode, recompute_method] = resolve_run_mode(cfg);
    quadrature = run_quadrature_sweep(cfg, quadrature, run_mode, recompute_method);
else
    quadrature = load_quadrature_from_mat(cfg.output.result_mat, quadrature);
end

%% Accuracy evaluation
accuracy = struct();
if cfg.run_accuracy
    accuracy = evaluate_integration_accuracy(cfg, quadrature);
    if cfg.save_results
        save(cfg.output.result_mat, 'cfg', 'quadrature', 'accuracy', '-v7.3');
        writetable(accuracy.long_table, fullfile(cfg.output.tables, 'accuracy_long.csv'));
        writetable(accuracy.wide_table, fullfile(cfg.output.tables, 'accuracy_wide.csv'));
    end
elseif isfile(cfg.output.result_mat)
    data = load(cfg.output.result_mat, 'accuracy');
    if isfield(data, 'accuracy')
        accuracy = data.accuracy;
    end
end

%% Convergence plots
convergence = struct();
fig_handles = struct();
if cfg.run_plots
    if isempty(accuracy) || ~isfield(accuracy, 'long_table')
        error('numerical_integration:MissingAccuracy', ...
            'Accuracy table missing. Run with cfg.run_accuracy = true first.');
    end
    [convergence, fig_handles] = plot_convergence_figures(cfg, accuracy);
    if cfg.save_results
        save(cfg.output.result_mat, 'cfg', 'quadrature', 'accuracy', 'convergence', '-v7.3');
        writetable(convergence.best_table, fullfile(cfg.output.tables, 'best_at_largest_N.csv'));
    end
end

if cfg.export_figures && cfg.run_plots
    export_convergence_figures(fig_handles, cfg);
end

if cfg.print_weight_statistics
    print_integration_weight_statistics(cfg, quadrature);
end

fprintf('\nDone.\n');

%% Local functions — run control
function [run_mode, recompute_method] = resolve_run_mode(cfg)
    recompute_method = '';
    if isfield(cfg, 'recompute_method') && strlength(string(cfg.recompute_method)) > 0
        recompute_method = char(cfg.recompute_method);
    end

    if isfield(cfg, 'run_mode') && strlength(string(cfg.run_mode)) > 0
        run_mode = char(cfg.run_mode);
        if strcmp(run_mode, 'recompute_specific') && strlength(recompute_method) == 0
            error('numerical_integration:MissingMethod', ...
                'Set cfg.recompute_method when cfg.run_mode is ''recompute_specific''.');
        end
        return;
    end

    if ~isfile(cfg.output.result_mat)
        run_mode = 'recompute';
        return;
    end

    fprintf('Existing results detected at:\n  %s\n', cfg.output.result_mat);
    fprintf('  [1] Recompute all (overwrite)\n');
    fprintf('  [2] Resume (skip successful cases)\n');
    fprintf('  [3] Recompute specific method\n');

    run_mode = '';
    while isempty(run_mode)
        answer = input('Choose run mode [1/2/3]: ', 's');
        answer = strtrim(answer);
        if strcmp(answer, '1')
            run_mode = 'recompute';
        elseif strcmp(answer, '2')
            run_mode = 'resume';
        elseif strcmp(answer, '3')
            run_mode = 'recompute_specific';
            fprintf('Available methods: %s\n', strjoin(cfg.methods, ', '));
            while strlength(recompute_method) == 0
                recompute_method = strtrim(input('Enter method to recompute: ', 's'));
                if ~ismember(recompute_method, cfg.methods)
                    fprintf('Invalid method. Choose from: %s\n', strjoin(cfg.methods, ', '));
                    recompute_method = '';
                end
            end
        else
            fprintf('Invalid choice. Please enter 1, 2, or 3.\n');
        end
    end

    if strcmp(run_mode, 'recompute')
        delete(cfg.output.result_mat);
    elseif strcmp(run_mode, 'recompute_specific')
        data = load(cfg.output.result_mat, 'quadrature');
        if isfield(data, 'quadrature')
            if isfield(data.quadrature, 'metadata') && ~isempty(data.quadrature.metadata)
                mask = string(data.quadrature.metadata.method) ~= string(recompute_method);
                data.quadrature.metadata = data.quadrature.metadata(mask, :);
                data.quadrature.quadratures = data.quadrature.quadratures(mask);
                data.quadrature.diagnostics = data.quadrature.diagnostics(mask);
            end
            if isfield(data.quadrature, 'w_cache') && ~isempty(data.quadrature.w_cache)
                wmask = string(data.quadrature.w_cache.method) ~= string(recompute_method);
                data.quadrature.w_cache = data.quadrature.w_cache(wmask, :);
            end
            if strcmp(recompute_method, 'L2p') && isfield(data.quadrature, 'n_cache')
                data.quadrature.n_cache = init_n_cache_table();
            end
            save(cfg.output.result_mat, 'quadrature', '-struct', 'data');
        end
    end
end

function quadrature = load_quadrature_from_mat(mat_path, quadrature)
    if ~isfile(mat_path)
        error('numerical_integration:NoResults', 'Results not found: %s', mat_path);
    end
    data = load(mat_path, 'quadrature');
    if isfield(data, 'quadrature')
        quadrature = data.quadrature;
    end
    if ~isfield(quadrature, 'metadata') || isempty(quadrature.metadata)
        quadrature.metadata = init_metadata_table();
    else
        quadrature.metadata = normalize_metadata_table(quadrature.metadata);
    end
    if ~isfield(quadrature, 'n_cache') || isempty(quadrature.n_cache)
        quadrature.n_cache = init_n_cache_table();
    end
    if ~isfield(quadrature, 'w_cache') || isempty(quadrature.w_cache)
        quadrature.w_cache = init_w_cache_table();
    else
        quadrature.w_cache = normalize_w_cache_table(quadrature.w_cache);
    end
    if ~isfield(quadrature, 'q_cache') || isempty(quadrature.q_cache)
        quadrature.q_cache = init_q_cache_table();
    end
end

%% Local functions — quadrature sweep
function quadrature = run_quadrature_sweep(cfg, quadrature, run_mode, recompute_method)
    if strcmp(run_mode, 'resume') || strcmp(run_mode, 'recompute_specific')
        quadrature = load_quadrature_from_mat(cfg.output.result_mat, quadrature);
        warn_if_saved_cfg_differs(cfg, cfg.output.result_mat);
    end

    setup_cvx_solver(cfg.cvx_solver, 'MosekPresolve', cfg.mosek_presolve);
    families = fieldnames(cfg.point_sets);
    total_cases = count_total_cases(cfg, families, run_mode, recompute_method);
    pending_cvx = count_pending_cvx_cases(cfg, quadrature, families, run_mode, recompute_method);
    if pending_cvx == 0 && cfg.verbosity >= 1
        fprintf('All quadrature weights cached; CVX setup unused for pending cases.\n');
    end

    if cfg.verbosity >= 1
        fprintf('=== Quadrature sweep (%d cases, %d CVX, mode=%s) ===\n', ...
            total_cases, pending_cvx, run_mode);
    end

    case_counter = 0;
    for fidx = 1:numel(families)
        family = families{fidx};
        counts = cfg.point_sets.(family);

        for nidx = 1:numel(counts)
            N = counts(nidx);
            point_set_name = sprintf('%s%d', family, N);

            [ok_pts, x, y, z, point_err] = safe_load_points_xyz(point_set_name); %#ok<ASGLU>
            if ~ok_pts
                if cfg.verbosity >= 1
                    fprintf('  [!] Missing point set: %s\n', point_set_name);
                end
                quadrature = record_missing_point_set_cases(quadrature, cfg, run_mode, ...
                    family, N, point_set_name, point_err);
                continue;
            end

            [quadrature, q] = get_or_cache_q(quadrature, family, N, x, y, z);
            l2_state = preload_l2_state(quadrature, point_set_name, cfg);

            n_state = struct('success', true, 'n', NaN, 'qobj', [], 'diag', struct(), ...
                'weights', [], 'error_msg', "", 'from_cache', false);
            if uses_l2p_exactness(cfg)
                [quadrature, n_state] = ensure_n_plus_for_point_set(cfg, quadrature, ...
                    family, N, point_set_name, run_mode, recompute_method);
                if cfg.verbosity >= 1
                    if n_state.success
                        fprintf('  n_+=%d for %s\n', n_state.n, point_set_name);
                    else
                        fprintf('  [!] n_+ unavailable for %s: %s\n', ...
                            point_set_name, n_state.error_msg);
                    end
                end
                if cfg.save_results && ~n_state.from_cache
                    save(cfg.output.result_mat, 'cfg', 'quadrature', '-v7.3');
                end
            end

            for midx = 1:numel(cfg.methods)
                method = cfg.methods{midx};

                if strcmp(run_mode, 'recompute_specific') ...
                        && ~strcmp(method, recompute_method)
                    continue;
                end

                if uses_l2p_exactness(cfg) && method_requires_n_plus(method) ...
                        && ~n_state.success
                    case_counter = case_counter + 1;
                    now = datetime('now');
                    quadrature = upsert_quadrature_row(quadrature, cfg, method, family, ...
                        point_set_name, N, NaN, NaN, q, "failed", n_state.error_msg, ...
                        now, now, 0, [], struct('status', 'missing_n_plus'), NaN);
                    if cfg.save_results
                        save(cfg.output.result_mat, 'cfg', 'quadrature', '-v7.3');
                    end
                    continue;
                end

                case_counter = case_counter + 1;
                n_fp = n_exact_for_fingerprint(cfg, method, n_state.n);
                if should_skip_case(quadrature.metadata, run_mode, method, point_set_name, ...
                        cfg, n_fp)
                    if cfg.verbosity >= 2
                        fprintf('  [%d/%d] %s-%s (skip)\n', ...
                            case_counter, total_cases, method, point_set_name);
                    end
                    continue;
                end

                t0 = tic;
                started_at = datetime('now');
                status = "success";
                error_msg = "";
                qobj = [];
                diag_out = struct();
                L_degree = NaN;
                L_l2 = NaN;

                if cfg.verbosity >= 1
                    log_case_start(case_counter, total_cases, method, point_set_name, cfg, n_state);
                end

                w_hit = lookup_w_cache(quadrature.w_cache, cfg, method, family, N, n_fp);
                from_cache = false;

                try
                    if needs_cvx_computation(w_hit, run_mode, recompute_method, method)
                        [~, qobj, diag_out, L_degree, L_l2, l2_state] = ...
                            compute_method_case(cfg, method, family, N, point_set_name, ...
                            q, l2_state, n_state);
                        if status == "success"
                            quadrature.w_cache = store_w_cache(quadrature.w_cache, cfg, ...
                                method, family, N, point_set_name, qobj, L_l2, L_degree, ...
                                diag_out, n_fp);
                        end
                    else
                        from_cache = true;
                        [~, qobj, diag_out, L_degree, L_l2, l2_state] = ...
                            restore_from_w_cache(cfg, w_hit, method, l2_state);
                    end
                catch ME
                    status = "failed";
                    error_msg = string(ME.message);
                end

                cpu_time = toc(t0);
                quadrature = upsert_quadrature_row(quadrature, cfg, method, family, ...
                    point_set_name, N, L_l2, L_degree, q, status, error_msg, ...
                    started_at, datetime('now'), cpu_time, qobj, diag_out, n_fp);

                if cfg.save_results
                    save(cfg.output.result_mat, 'cfg', 'quadrature', '-v7.3');
                end

                if cfg.verbosity >= 1
                    if from_cache
                        fprintf(' [w_cache]');
                    end
                    log_case_finish(method, status, error_msg, L_degree, L_l2, diag_out, cpu_time);
                end
            end
        end
    end

    if cfg.verbosity >= 1
        fprintf('Quadrature sweep finished.\n\n');
    end
end

function n = count_pending_cvx_cases(cfg, quadrature, families, run_mode, recompute_method)
    n = 0;
    for fidx = 1:numel(families)
        family = families{fidx};
        counts = cfg.point_sets.(family);
        for nidx = 1:numel(counts)
            N = counts(nidx);
            point_set_name = sprintf('%s%d', family, N);
            [ok_pts, ~, ~, ~, ~] = safe_load_points_xyz(point_set_name);
            if ~ok_pts
                continue;
            end
            if uses_l2p_exactness(cfg)
                n_hit = lookup_n_cache(quadrature.n_cache, family, N);
                if needs_n_plus_recompute(n_hit, run_mode, recompute_method)
                    n = n + 1;
                end
            end
            for midx = 1:numel(cfg.methods)
                method = cfg.methods{midx};
                if strcmp(run_mode, 'recompute_specific') ...
                        && ~strcmp(method, recompute_method)
                    continue;
                end
                n_from_cache = NaN;
                if uses_l2p_exactness(cfg)
                    n_hit = lookup_n_cache(quadrature.n_cache, family, N);
                    if ~isempty(n_hit) && n_hit.status == "success"
                        n_from_cache = n_hit.n_plus;
                    end
                end
                n_fp = n_exact_for_fingerprint(cfg, method, n_from_cache);
                if should_skip_case(quadrature.metadata, run_mode, method, point_set_name, ...
                        cfg, n_fp)
                    continue;
                end
                w_hit = lookup_w_cache(quadrature.w_cache, cfg, method, family, N, n_fp);
                if needs_cvx_computation(w_hit, run_mode, recompute_method, method)
                    n = n + 1;
                end
            end
        end
    end
end

function tf = needs_cvx_computation(w_hit, run_mode, recompute_method, method)
    if strcmp(run_mode, 'recompute')
        tf = true;
        return;
    end
    if strcmp(run_mode, 'recompute_specific') && strcmp(method, recompute_method)
        tf = true;
        return;
    end
    tf = isempty(w_hit);
end

function hit = lookup_w_cache(w_cache, cfg, method, family, N, n_exact)
    if nargin < 6
        n_exact = NaN;
    end
    hit = [];
    w_cache = normalize_w_cache_table(w_cache);
    if isempty(w_cache) || height(w_cache) == 0
        return;
    end
    mask = string(w_cache.method) == string(method) ...
        & string(w_cache.family) == string(family) ...
        & w_cache.N == N ...
        & string(w_cache.exactness_mode) == string(cfg.exactness_mode);
    if uses_l2p_exactness(cfg)
        if method_is_geometry_baseline(method)
            mask = mask & ~isfinite(w_cache.n_exact);
        else
            if ~isfinite(n_exact)
                return;
            end
            mask = mask & w_cache.n_exact == n_exact ...
                & abs(w_cache.bl_gamma2 - cfg.bandlimited.high_scale) < 1e-12;
        end
    else
        mask = mask & abs(w_cache.kernel_gamma - cfg.kernel.base_scale) < 1e-12 ...
            & abs(w_cache.bl_gamma1 - cfg.bandlimited.base_scale) < 1e-12 ...
            & abs(w_cache.bl_gamma2 - cfg.bandlimited.high_scale) < 1e-12;
    end
    if ~any(mask)
        return;
    end
    hit = w_cache(find(mask, 1, 'first'), :);
end

function w_cache = store_w_cache(w_cache, cfg, method, family, N, point_set_name, ...
        qobj, L_l2, L_degree, diag_out, n_exact)
    if nargin < 11
        n_exact = NaN;
    end
    w_cache = normalize_w_cache_table(w_cache);
    [lo_degree, hi_degree, L_kernel] = degrees_from_diag(method, L_degree, diag_out);
    if uses_l2p_exactness(cfg)
        kernel_gamma = NaN;
        bl_gamma1 = NaN;
        bl_gamma2 = cfg.bandlimited.high_scale;
        n_store = n_exact_for_fingerprint(cfg, method, n_exact);
        if method_is_geometry_baseline(method)
            bl_gamma2 = NaN;
        end
    else
        kernel_gamma = cfg.kernel.base_scale;
        bl_gamma1 = cfg.bandlimited.base_scale;
        bl_gamma2 = cfg.bandlimited.high_scale;
        n_store = NaN;
    end
    row = table(string(method), string(family), N, string(point_set_name), ...
        string(cfg.exactness_mode), n_store, kernel_gamma, bl_gamma1, bl_gamma2, ...
        L_l2, L_degree, lo_degree, hi_degree, L_kernel, {qobj.weights(:)}, ...
        'VariableNames', w_cache.Properties.VariableNames);
    mask = string(w_cache.method) == string(method) ...
        & string(w_cache.family) == string(family) ...
        & w_cache.N == N ...
        & string(w_cache.exactness_mode) == string(cfg.exactness_mode);
    if uses_l2p_exactness(cfg)
        if method_is_geometry_baseline(method)
            mask = mask & ~isfinite(w_cache.n_exact);
        else
            mask = mask & w_cache.n_exact == n_store ...
                & abs(w_cache.bl_gamma2 - bl_gamma2) < 1e-12;
        end
    else
        mask = mask & abs(w_cache.kernel_gamma - kernel_gamma) < 1e-12 ...
            & abs(w_cache.bl_gamma1 - bl_gamma1) < 1e-12 ...
            & abs(w_cache.bl_gamma2 - bl_gamma2) < 1e-12;
    end
    if isempty(w_cache) || ~any(mask)
        w_cache = [w_cache; row]; %#ok<AGROW>
    else
        w_cache(find(mask, 1, 'first'), :) = row;
    end
end

function w_cache = normalize_w_cache_table(w_cache)
    if isempty(w_cache) || ~istable(w_cache) || height(w_cache) == 0
        w_cache = init_w_cache_table();
        return;
    end
    target = init_w_cache_table();
    if ~all(ismember(target.Properties.VariableNames, w_cache.Properties.VariableNames))
        w_cache = init_w_cache_table();
    end
end

function tf = uses_l2p_exactness(cfg)
    tf = isfield(cfg, 'exactness_mode') && strcmpi(cfg.exactness_mode, 'L2p');
end

function tf = method_requires_n_plus(method)
    tf = ismember(string(method), ["l2", "L2p", "CF", "TD", "BL"]);
end

function tf = method_is_geometry_baseline(method)
    % Voronoi weights depend only on the point set, not on exactness mode or n_+.
    tf = strcmp(string(method), "Vor");
end

function n_store = n_exact_for_fingerprint(cfg, method, n_from_state)
    if method_is_geometry_baseline(method)
        n_store = NaN;
        return;
    end
    if uses_l2p_exactness(cfg) && isfinite(n_from_state)
        n_store = n_from_state;
    else
        n_store = NaN;
    end
end

function tf = needs_n_plus_recompute(n_hit, run_mode, recompute_method)
    if strcmp(run_mode, 'recompute')
        tf = true;
        return;
    end
    if strcmp(run_mode, 'recompute_specific') && strcmp(recompute_method, 'L2p')
        tf = true;
        return;
    end
    tf = isempty(n_hit) || ~any(n_hit.status == "success");
end

function [quadrature, n_state] = ensure_n_plus_for_point_set(cfg, quadrature, family, ...
        N, point_set_name, run_mode, recompute_method)
    n_state = struct('success', false, 'n', NaN, 'qobj', [], 'diag', struct(), ...
        'weights', [], 'error_msg', "", 'from_cache', false);
    n_hit = lookup_n_cache(quadrature.n_cache, family, N);

    if ~needs_n_plus_recompute(n_hit, run_mode, recompute_method)
        if isempty(n_hit.weights{1})
            % Legacy/partial checkpoint: recompute if weights were not stored.
        else
            table_n_plus = peek_n_plus_table(point_set_name);
            if isfinite(table_n_plus) && n_hit.n_plus ~= table_n_plus
                if cfg.verbosity >= 1
                    fprintf('    refreshing n_+ for %s (%d -> %d)\n', ...
                        point_set_name, n_hit.n_plus, table_n_plus);
                end
            else
                n_state = n_state_from_n_cache(n_hit);
                return;
            end
        end
    end

    quiet = cfg.verbosity == 0;
    t0 = tic;
    try
        [n_plus, w, out] = obtain_l2p_n_plus_weights(cfg, point_set_name, quiet);
        n_state.success = true;
        n_state.n = n_plus;
        n_state.weights = w;
        n_state.diag = out;
        n_state.qobj = Quadrature(w, 'Name', sprintf('L2p-%s-%d-L%d', family, N, n_plus), ...
            'PointSetName', point_set_name, 'Degree', n_plus, ...
            'Remark', 'l2 recovery at cached n_+ (strictly positive)');
        quadrature.n_cache = store_n_cache(quadrature.n_cache, family, N, ...
            point_set_name, n_plus, "success", "", w);
        quadrature.w_cache = store_w_cache(quadrature.w_cache, cfg, 'L2p', family, N, ...
            point_set_name, n_state.qobj, NaN, n_plus, out, n_plus);
        if cfg.verbosity >= 2
            fprintf('    resolved n_+=%d (%.2fs)\n', n_plus, toc(t0));
        end
    catch ME
        n_state.error_msg = string(ME.message);
        quadrature.n_cache = store_n_cache(quadrature.n_cache, family, N, ...
            point_set_name, NaN, "failed", n_state.error_msg, []);
        if cfg.verbosity >= 2
            fprintf('    n_+ failed (%.2fs): %s\n', toc(t0), n_state.error_msg);
        end
    end
end

function n_state = n_state_from_n_cache(n_hit)
    n_state = struct('success', true, 'n', n_hit.n_plus, 'qobj', [], ...
        'diag', struct(), 'weights', n_hit.weights{1}, 'error_msg', "", ...
        'from_cache', true);
    n_state.qobj = Quadrature(n_state.weights, ...
        'Name', sprintf('L2p-%s-%d-L%d', char(n_hit.family), n_hit.N, n_hit.n_plus), ...
        'PointSetName', char(n_hit.point_set_name), 'Degree', n_hit.n_plus, ...
        'Remark', 'l2 recovery, max degree with strictly positive weights');
end

function hit = lookup_n_cache(n_cache, family, N)
    hit = [];
    if isempty(n_cache) || height(n_cache) == 0
        return;
    end
    mask = string(n_cache.family) == string(family) & n_cache.N == N;
    if ~any(mask)
        return;
    end
    hit = n_cache(find(mask, 1, 'last'), :);
end

function n_cache = store_n_cache(n_cache, family, N, point_set_name, n_plus, ...
        status, error_msg, weights)
    if isempty(weights)
        weights_cell = {[]};
    else
        weights_cell = {weights(:)};
    end
    row = table(string(family), N, string(point_set_name), n_plus, ...
        string(status), string(error_msg), weights_cell, datetime('now'), ...
        'VariableNames', n_cache.Properties.VariableNames);
    mask = string(n_cache.family) == string(family) & n_cache.N == N;
    if isempty(n_cache) || ~any(mask)
        n_cache = [n_cache; row]; %#ok<AGROW>
    else
        n_cache(find(mask, 1, 'last'), :) = row;
    end
end

function hi = bl_recovery_degree(cfg, N, lo_degree)
    hi = ceil(cfg.bandlimited.high_scale * sqrt(N));
    if hi <= lo_degree
        hi = lo_degree + 1;
    end
end

function [lo_degree, hi_degree, L_kernel] = degrees_from_diag(method, L_degree, diag_out)
    lo_degree = L_degree;
    hi_degree = L_degree;
    L_kernel = NaN;
    if strcmp(method, 'TD') && isfield(diag_out, 'L_kernel')
        hi_degree = diag_out.L_kernel;
        L_kernel = diag_out.L_kernel;
    elseif strcmp(method, 'BL') && isfield(diag_out, 'lo_degree')
        lo_degree = diag_out.lo_degree;
        hi_degree = diag_out.hi_degree;
    end
end

function [w, qobj, diag_out, L_degree, L_l2, l2_state] = restore_from_w_cache(~, hit, method, l2_state)
    w = hit.weights{1};
    family = char(hit.family);
    N = hit.N;
    point_set_name = char(hit.point_set_name);
    L_degree = hit.L_degree;
    L_l2 = hit.L_l2;
    lo_degree = hit.lo_degree;
    hi_degree = hit.hi_degree;
    if strcmp(method, 'TD') && isfinite(hit.L_kernel)
        hi_degree = hit.L_kernel;
    end
    diag_out = struct();
    switch method
        case 'Vor'
            qobj = Quadrature(w, 'Name', sprintf('Vor-%s-%d', family, N), ...
                'PointSetName', point_set_name, 'Degree', 0, 'Remark', 'Vor weights');
            diag_out.status = 'cached';
        case 'l2'
            qobj = Quadrature(w, 'Name', sprintf('l2-%s-%d-L%d', family, N, L_degree), ...
                'PointSetName', point_set_name, 'Degree', L_degree, ...
                'Remark', 'recovery with l2 regularizer');
            diag_out.status = 'cached';
            l2_state.computed = true;
            l2_state.success = true;
            l2_state.L_l2 = L_l2;
        case 'L2p'
            qobj = Quadrature(w, 'Name', sprintf('L2p-%s-%d-L%d', family, N, L_degree), ...
                'PointSetName', point_set_name, 'Degree', L_degree, ...
                'Remark', 'l2 recovery, max degree with strictly positive weights');
            diag_out.status = 'cached';
        case 'CF'
            qobj = Quadrature(w, 'Name', sprintf('CF-%s-%d-L%d', family, N, lo_degree), ...
                'PointSetName', point_set_name, 'Degree', lo_degree, 'Remark', 'Kernel=cf');
            diag_out.status = 'cached';
        case 'TD'
            qobj = Quadrature(w, 'Name', sprintf('TD-%s-%d-L%d-K%d', family, N, lo_degree, hi_degree), ...
                'PointSetName', point_set_name, 'Degree', lo_degree, ...
                'Remark', sprintf('Kernel=legendre, L_kernel=%d', hi_degree));
            diag_out.L_kernel = hi_degree;
            diag_out.status = 'cached';
        case 'BL'
            qobj = Quadrature(w, 'Name', sprintf('BL-%s-%d-L%d-L%d', family, N, lo_degree, hi_degree), ...
                'PointSetName', point_set_name, 'Degree', hi_degree, ...
                'Remark', sprintf('BL lo=%d hi=%d', lo_degree, hi_degree));
            diag_out.lo_degree = lo_degree;
            diag_out.hi_degree = hi_degree;
            diag_out.status = 'cached';
        otherwise
            error('Unsupported cached method: %s', method);
    end
    validate_weight_vector(w, method, point_set_name);
end

function n = count_total_cases(cfg, families, run_mode, recompute_method)
    n = 0;
    for fidx = 1:numel(families)
        counts = cfg.point_sets.(families{fidx});
        n = n + numel(counts) * numel(cfg.methods);
    end
    if strcmp(run_mode, 'recompute_specific')
        n = n / numel(cfg.methods);
    end
    n = round(n);
end

function tf = should_skip_case(metadata, mode, method, point_set_name, cfg, n_exact)
    if nargin < 6
        n_exact = NaN;
    end
    if ~strcmp(mode, 'resume') || isempty(metadata)
        tf = false;
        return;
    end
    mask = metadata_case_mask(metadata, method, point_set_name, cfg, n_exact);
    tf = any(mask & string(metadata.status) == "success");
end

function mask = metadata_case_mask(metadata, method, point_set_name, cfg, n_exact)
    if nargin < 5
        n_exact = NaN;
    end
    mask = string(metadata.method) == string(method) ...
        & string(metadata.point_set_name) == string(point_set_name);
    if ~any(mask)
        return;
    end
    idx = find(mask);
    for k = 1:numel(idx)
        if ~metadata_row_matches_config(metadata(idx(k), :), cfg, n_exact)
            mask(idx(k)) = false;
        end
    end
end

function tf = metadata_row_matches_config(row, cfg, n_exact)
    tf = false;
    if ~ismember('exactness_mode', row.Properties.VariableNames)
        return;
    end
    if string(row.exactness_mode) ~= string(cfg.exactness_mode)
        return;
    end
    if method_is_geometry_baseline(char(row.method))
        tf = true;
        return;
    end
    if uses_l2p_exactness(cfg)
        if ~isfinite(n_exact) || ~isfinite(row.n_exact) || row.n_exact ~= n_exact
            return;
        end
        if abs(row.bl_gamma2 - cfg.bandlimited.high_scale) >= 1e-12
            return;
        end
    else
        if isfinite(row.n_exact)
            return;
        end
        if abs(row.kernel_gamma - cfg.kernel.base_scale) >= 1e-12 ...
                || abs(row.bl_gamma1 - cfg.bandlimited.base_scale) >= 1e-12 ...
                || abs(row.bl_gamma2 - cfg.bandlimited.high_scale) >= 1e-12
            return;
        end
    end
    tf = true;
end

function fp = exactness_fingerprint_for_store(cfg, n_exact, method)
    if nargin < 3
        method = "";
    end
    fp = struct();
    fp.exactness_mode = string(cfg.exactness_mode);
    if uses_l2p_exactness(cfg)
        fp.kernel_gamma = NaN;
        fp.bl_gamma1 = NaN;
        fp.n_exact = n_exact_for_fingerprint(cfg, method, n_exact);
        if method_is_geometry_baseline(method)
            fp.bl_gamma2 = NaN;
        else
            fp.bl_gamma2 = cfg.bandlimited.high_scale;
        end
    else
        fp.kernel_gamma = cfg.kernel.base_scale;
        fp.bl_gamma1 = cfg.bandlimited.base_scale;
        fp.bl_gamma2 = cfg.bandlimited.high_scale;
        fp.n_exact = NaN;
    end
end

function warn_if_saved_cfg_differs(cfg, mat_path)
    if ~isfile(mat_path)
        return;
    end
    data = load(mat_path, 'cfg');
    if ~isfield(data, 'cfg') || ~isfield(data.cfg, 'exactness_mode')
        return;
    end
    if ~strcmpi(string(data.cfg.exactness_mode), string(cfg.exactness_mode))
        fprintf(['  [!] Saved cfg.exactness_mode=%s differs from current %s; ', ...
            'resume will not reuse mismatched quadrature rows.\n'], ...
            string(data.cfg.exactness_mode), string(cfg.exactness_mode));
    end
end

function [ok, x, y, z, err] = safe_load_points_xyz(point_set_name)
    try
        [x, y, z] = load_point_set(point_set_name);
        ok = true;
        err = "";
    catch ME
        ok = false;
        x = []; y = []; z = [];
        err = string(ME.message);
    end
end

function quadrature = record_missing_point_set_cases(quadrature, cfg, mode, family, N, point_set_name, point_err)
    for midx = 1:numel(cfg.methods)
        method = cfg.methods{midx};
        if should_skip_case(quadrature.metadata, mode, method, point_set_name, cfg, NaN)
            continue;
        end
        now = datetime('now');
        quadrature = upsert_quadrature_row(quadrature, cfg, method, family, point_set_name, ...
            N, NaN, NaN, NaN, "failed", point_err, now, now, 0, [], ...
            struct('status', 'missing_point_set'), NaN);
    end
end

function [quadrature, q] = get_or_cache_q(quadrature, family, N, x, y, z)
    mask = string(quadrature.q_cache.family) == string(family) & quadrature.q_cache.N == N;
    if any(mask)
        q = quadrature.q_cache.q(find(mask, 1, 'first'));
        return;
    end
    q = compute_separation_q(x, y, z);
    quadrature.q_cache = [quadrature.q_cache; ...
        table(string(family), N, q, 'VariableNames', {'family', 'N', 'q'})];
end

function q = compute_separation_q(x, y, z)
    X = [x, y, z];
    D = X * X';
    D(D > 1) = 1;
    D(D < -1) = -1;
    D = sqrt(2 - 2 * D);
    D(1:size(D, 1)+1:end) = Inf;
    q = min(D, [], 'all') / 2;
end

function l2_state = preload_l2_state(quadrature, point_set_name, cfg)
    l2_state = struct('computed', false, 'success', false, 'L_l2', NaN);
    if nargin >= 3 && uses_l2p_exactness(cfg)
        N = sscanf(point_set_name, '%*[^0-9]%d');
        family = regexprep(point_set_name, '\d+$', '');
        n_hit = lookup_n_cache(quadrature.n_cache, family, N);
        if ~isempty(n_hit) && n_hit.status == "success"
            l2_state.computed = true;
            l2_state.success = true;
            l2_state.L_l2 = n_hit.n_plus;
        end
        return;
    end
    if isfield(quadrature, 'w_cache') && ~isempty(quadrature.w_cache)
        wc = quadrature.w_cache;
        mask = string(wc.method) == "l2" ...
            & string(wc.point_set_name) == string(point_set_name);
        if any(mask)
            l2_state.computed = true;
            l2_state.success = true;
            l2_state.L_l2 = wc.L_l2(find(mask, 1, 'last'));
            return;
        end
    end
    md = quadrature.metadata;
    if isempty(md)
        return;
    end
    mask = string(md.method) == "l2" & string(md.point_set_name) == string(point_set_name) ...
        & string(md.status) == "success";
    if any(mask)
        l2_state.computed = true;
        l2_state.success = true;
        l2_state.L_l2 = md.L_l2(find(mask, 1, 'last'));
    end
end

function [w, qobj, diag_out, L_degree, L_l2, l2_state] = compute_method_case( ...
        cfg, method, family, N, point_set_name, q, l2_state, n_state)
    if nargin < 8
        n_state = struct('success', false, 'n', NaN);
    end
    quiet = cfg.verbosity == 0;
    base_degree = max(0, ceil(cfg.kernel.base_scale * sqrt(N)));
    w = [];
    qobj = [];
    diag_out = struct();
    L_degree = NaN;
    L_l2 = NaN;

    switch method
        case 'Vor'
            [x, y, z] = load_point_set(point_set_name);
            w = sphere_voronoi(x, y, z);
            L_degree = 0;
            qobj = Quadrature(w, 'Name', sprintf('Vor-%s-%d', family, N), ...
                'PointSetName', point_set_name, 'Degree', 0, 'Remark', 'Vor weights');
            diag_out = struct('status', 'computed');

        case 'l2'
            if uses_l2p_exactness(cfg)
                if ~n_state.success
                    error('n_+ unavailable for %s.', point_set_name);
                end
                [w, out_l2, L_l2] = compute_l2_at_degree(cfg, point_set_name, n_state.n, quiet);
                L_degree = n_state.n;
                diag_out = out_l2;
                diag_out.exactness_mode = 'L2p';
                diag_out.n_plus = n_state.n;
            else
                [w, out_l2, L_l2] = compute_l2_weights(cfg, point_set_name, N, quiet);
                L_degree = L_l2;
                diag_out = out_l2;
            end
            qobj = Quadrature(w, 'Name', sprintf('l2-%s-%d-L%d', family, N, L_degree), ...
                'PointSetName', point_set_name, 'Degree', L_degree, ...
                'Remark', 'recovery with l2 regularizer');
            l2_state.computed = true;
            l2_state.success = true;
            l2_state.L_l2 = L_degree;

        case 'L2p'
            if uses_l2p_exactness(cfg)
                if ~n_state.success
                    error('n_+ unavailable for %s.', point_set_name);
                end
                w = n_state.weights;
                L_degree = n_state.n;
                L_l2 = NaN;
                diag_out = n_state.diag;
                diag_out.status = 'n_plus_anchor';
                diag_out.n_plus = n_state.n;
                qobj = n_state.qobj;
                if isempty(qobj) || ~isa(qobj, 'Quadrature')
                    qobj = Quadrature(w, 'Name', sprintf('L2p-%s-%d-L%d', family, N, L_degree), ...
                        'PointSetName', point_set_name, 'Degree', L_degree, ...
                        'Remark', 'l2 recovery, max degree with strictly positive weights');
                end
            else
                [w, out_l2p, L_degree] = compute_l2plus_weights(cfg, point_set_name, N, quiet);
                L_l2 = NaN;
                qobj = Quadrature(w, 'Name', sprintf('L2p-%s-%d-L%d', family, N, L_degree), ...
                    'PointSetName', point_set_name, 'Degree', L_degree, ...
                    'Remark', 'l2 recovery, max degree with strictly positive weights');
                diag_out = out_l2p;
            end

        case {'CF', 'TD', 'BL'}
            if uses_l2p_exactness(cfg)
                if ~n_state.success
                    error('n_+ unavailable for %s at %s.', method, point_set_name);
                end
                n_exact = n_state.n;
                L_l2 = n_exact;
            else
                if ~l2_state.computed
                    [~, out_l2, L_l2] = compute_l2_weights(cfg, point_set_name, N, quiet);
                    l2_state.computed = true;
                    l2_state.success = true;
                    l2_state.L_l2 = L_l2;
                    l2_state.diag = out_l2;
                elseif l2_state.success
                    L_l2 = l2_state.L_l2;
                end
                if ~l2_state.success
                    error('Dependent l2 degree unavailable for %s at %s.', method, point_set_name);
                end
                n_exact = base_degree;
            end

            if strcmp(method, 'CF')
                L_degree = n_exact;
                [w, out] = kernel(point_set_name, 'Kernel', cfg.kernel.cf_name, ...
                    'Degree', L_degree, 'Nonnegative', cfg.solver_nonnegative, ...
                    'Solver', cfg.cvx_solver, 'Quiet', quiet);
                qobj = Quadrature(w, 'Name', sprintf('CF-%s-%d-L%d', family, N, L_degree), ...
                    'PointSetName', point_set_name, 'Degree', L_degree, 'Remark', 'Kernel=cf');
                diag_out = out;
                if uses_l2p_exactness(cfg)
                    diag_out.n_plus = n_exact;
                end

            elseif strcmp(method, 'TD')
                L_degree = n_exact;
                L_kernel = ceil(cfg.kernel.td_scale / q);
                [w, out] = kernel(point_set_name, 'Kernel', cfg.kernel.td_name, ...
                    'Degree', L_degree, 'L', L_kernel, 's', cfg.bandlimited.s, ...
                    'Nonnegative', cfg.solver_nonnegative, 'Solver', cfg.cvx_solver, ...
                    'Quiet', quiet);
                qobj = Quadrature(w, 'Name', sprintf('TD-%s-%d-L%d-K%d', family, N, L_degree, L_kernel), ...
                    'PointSetName', point_set_name, 'Degree', L_degree, ...
                    'Remark', sprintf('Kernel=legendre, L_kernel=%d', L_kernel));
                diag_out = out;
                diag_out.q = q;
                diag_out.L_kernel = L_kernel;
                if uses_l2p_exactness(cfg)
                    diag_out.n_plus = n_exact;
                end

            else % BL
                lo_degree = n_exact;
                hi_degree = bl_recovery_degree(cfg, N, lo_degree);
                [w, out] = bandlimited(point_set_name, [lo_degree, hi_degree], ...
                    'p', cfg.bandlimited.p, 's', cfg.bandlimited.s, ...
                    'Lambda', cfg.bandlimited.lambda, ...
                    'Regularizer', cfg.bandlimited.regularizer, ...
                    'Nonnegative', cfg.solver_nonnegative, ...
                    'Solver', cfg.cvx_solver, 'Quiet', quiet);
                L_degree = hi_degree;
                qobj = Quadrature(w, 'Name', sprintf('BL-%s-%d-L%d-L%d', family, N, lo_degree, hi_degree), ...
                    'PointSetName', point_set_name, 'Degree', hi_degree, ...
                    'Remark', sprintf('BL lo=%d hi=%d', lo_degree, hi_degree));
                diag_out = out;
                diag_out.lo_degree = lo_degree;
                diag_out.hi_degree = hi_degree;
                if uses_l2p_exactness(cfg)
                    diag_out.n_plus = n_exact;
                    diag_out.bl_gamma2 = cfg.bandlimited.high_scale;
                end
            end

        otherwise
            error('Unknown method: %s', method);
    end

    validate_weight_vector(w, method, point_set_name);
    if isfield(diag_out, 'eta'), qobj.eta = diag_out.eta; end
    if isfield(diag_out, 'A'), qobj.A = diag_out.A; end
    if isfield(diag_out, 'B'), qobj.B = diag_out.B; end
end

function [w, out, L] = compute_l2_at_degree(cfg, point_set_name, L, quiet)
    [w, out] = recovery(point_set_name, L, 'Regularizer', 'l2', ...
        'Nonnegative', cfg.solver_nonnegative, 'Solver', cfg.cvx_solver, ...
        'Quiet', quiet);
    if ~contains(string(out.status), "Solved") || max(abs(w)) > 1
        error('l2 recovery failed at fixed degree L=%d for %s.', L, point_set_name);
    end
end

function [w_best, out_best, L_best] = compute_l2_weights(cfg, point_set_name, N, quiet)
    [w_best, out_best, L_best] = search_l2_recovery(cfg, point_set_name, N, quiet, false, [], "");
end

function [w_best, out_best, L_best] = compute_l2plus_weights(cfg, point_set_name, N, quiet, n_cache, family)
    if nargin < 5
        n_cache = [];
    end
    if nargin < 6
        family = "";
    end
    [w_best, out_best, L_best] = search_l2_recovery(cfg, point_set_name, N, quiet, true, ...
        n_cache, family);
end

function L_lo = n_plus_lower_bound_from_cache(n_cache, family, N)
    L_lo = 0;
    if isempty(n_cache) || ~istable(n_cache) || height(n_cache) == 0 ...
            || strlength(string(family)) == 0
        return;
    end
    mask = string(n_cache.family) == string(family) ...
        & n_cache.N < N ...
        & string(n_cache.status) == "success" ...
        & isfinite(n_cache.n_plus);
    if ~any(mask)
        return;
    end
    hits = n_cache(mask, :);
    [~, idx] = max(hits.N);
    L_lo = hits.n_plus(idx);
end

function [w_best, out_best, L_best] = search_l2_recovery(cfg, point_set_name, N, quiet, ...
        require_strictly_positive, n_cache, family)
    if nargin < 6
        n_cache = [];
    end
    if nargin < 7
        family = "";
    end
    L_hi = max(0, ceil(sqrt(N)) - 1);
    L_lo = 0;
    if require_strictly_positive
        L_lo = n_plus_lower_bound_from_cache(n_cache, family, N);
    end
    L_lo = max(0, min(L_lo, L_hi));

    if isfield(cfg, 'n_plus_search') && strcmpi(cfg.n_plus_search, 'linear')
        [w_best, out_best, L_best] = search_l2_recovery_linear(cfg, point_set_name, ...
            L_lo, L_hi, quiet, require_strictly_positive);
    else
        [w_best, out_best, L_best] = search_l2_recovery_binary(cfg, point_set_name, ...
            L_lo, L_hi, quiet, require_strictly_positive);
    end
end

function [w_best, out_best, L_best] = search_l2_recovery_linear(cfg, point_set_name, ...
        L_lo, L_hi, quiet, require_strictly_positive)
    w_best = [];
    out_best = struct();
    L_best = NaN;

    for L = L_hi:-1:L_lo
        [ok, w, out] = try_l2_recovery(cfg, point_set_name, L, quiet, require_strictly_positive);
        if ok
            w_best = w;
            out_best = out;
            L_best = L;
            return;
        end
    end

    if L_lo > 0
        for L = L_lo - 1:-1:0
            [ok, w, out] = try_l2_recovery(cfg, point_set_name, L, quiet, require_strictly_positive);
            if ok
                w_best = w;
                out_best = out;
                L_best = L;
                return;
            end
        end
    end

    report_l2_search_failure(point_set_name, require_strictly_positive);
end

function [w_best, out_best, L_best] = search_l2_recovery_binary(cfg, point_set_name, ...
        L_lo, L_hi, quiet, require_strictly_positive)
    [ok_hi, w_hi, out_hi] = try_l2_recovery(cfg, point_set_name, L_hi, quiet, ...
        require_strictly_positive);
    if ok_hi
        w_best = w_hi;
        out_best = out_hi;
        L_best = L_hi;
        return;
    end

    w_best = [];
    out_best = struct();
    L_best = NaN;
    lo = L_lo;
    hi = L_hi - 1;
    while lo <= hi
        mid = floor((lo + hi) / 2);
        [ok, w, out] = try_l2_recovery(cfg, point_set_name, mid, quiet, ...
            require_strictly_positive);
        if ok
            w_best = w;
            out_best = out;
            L_best = mid;
            lo = mid + 1;
        else
            hi = mid - 1;
        end
    end

    if ~isfinite(L_best)
        report_l2_search_failure(point_set_name, require_strictly_positive);
    end
end

function [ok, w, out] = try_l2_recovery(cfg, point_set_name, L, quiet, require_strictly_positive)
    ok = false;
    w = [];
    out = struct();
    try
        [w, out] = recovery(point_set_name, L, 'Regularizer', 'l2', ...
            'Nonnegative', cfg.solver_nonnegative, 'Solver', cfg.cvx_solver, ...
            'Quiet', quiet);
        ok = accept_l2_candidate(w, out, require_strictly_positive);
        if ~ok
            w = [];
            out = struct();
        end
    catch %#ok<CTCH>
    end
end

function report_l2_search_failure(point_set_name, require_strictly_positive)
    if require_strictly_positive
        error('No valid L2+ solution for %s (strictly positive, max|w| <= 1).', point_set_name);
    else
        error('No valid l2 solution for %s with max|w| <= 1.', point_set_name);
    end
end

function tf = accept_l2_candidate(w, out, require_strictly_positive)
    if ~contains(string(out.status), "Solved") || max(abs(w)) > 1
        tf = false;
        return;
    end
    if require_strictly_positive
        tf = all(w > 0);
    else
        tf = true;
    end
end

function validate_weight_vector(w, method, point_set_name)
    if isempty(w) || any(~isfinite(w))
        error('%s produced invalid weights for %s.', method, point_set_name);
    end
end

function quadrature = upsert_quadrature_row(quadrature, cfg, method, family, point_set_name, ...
        N, L_l2, L_degree, q, status, error_msg, started_at, finished_at, cpu_time, qobj, diag_out, n_exact)
    if nargin < 17
        n_exact = NaN;
    end
    fp = exactness_fingerprint_for_store(cfg, n_exact, method);
    mask = string(quadrature.metadata.method) == string(method) ...
        & string(quadrature.metadata.point_set_name) == string(point_set_name);
    if any(mask)
        keep = ~mask;
        quadrature.metadata = quadrature.metadata(keep, :);
        quadrature.quadratures = quadrature.quadratures(keep);
        quadrature.diagnostics = quadrature.diagnostics(keep);
    end
    case_id = height(quadrature.metadata) + 1;
    row = table(case_id, string(method), string(family), string(point_set_name), N, ...
        L_l2, L_degree, q, string(status), string(error_msg), started_at, finished_at, cpu_time, ...
        fp.exactness_mode, fp.n_exact, fp.kernel_gamma, fp.bl_gamma1, fp.bl_gamma2, ...
        'VariableNames', {'case_id', 'method', 'family', 'point_set_name', 'N', ...
        'L_l2', 'L_degree', 'q', 'status', 'error_msg', 'started_at', 'finished_at', 'cpu_time', ...
        'exactness_mode', 'n_exact', 'kernel_gamma', 'bl_gamma1', 'bl_gamma2'});
    quadrature.metadata = [quadrature.metadata; row];
    quadrature.quadratures{end+1, 1} = qobj;
    quadrature.diagnostics{end+1, 1} = diag_out;
end

%% Local functions — accuracy
function accuracy = evaluate_integration_accuracy(cfg, quadrature)
    if cfg.verbosity >= 1
        fprintf('=== Integration accuracy evaluation ===\n');
    end

    [exact_subset, func_names] = resolve_test_functions(cfg);

    success_mask = string(quadrature.metadata.status) == "success";
    config_mask = metadata_rows_for_current_cfg(quadrature.metadata, cfg, quadrature.n_cache);
    quad_mask = cellfun(@(q) isa(q, 'Quadrature'), quadrature.quadratures);
    valid_mask = success_mask & config_mask & quad_mask;
    n_stale = sum(success_mask & ~config_mask);
    if n_stale > 0 && cfg.verbosity >= 1
        fprintf('  Ignoring %d successful case(s) from a different exactness fingerprint.\n', n_stale);
    end
    metadata_ok = quadrature.metadata(valid_mask, :);
    quadratures_ok = quadrature.quadratures(valid_mask);

    if isempty(quadratures_ok)
        error('numerical_integration:NoQuadratures', 'No successful quadratures to evaluate.');
    end

    n_cases = height(metadata_ok);
    n_funcs = numel(func_names);
    wide_values = NaN(n_cases, n_funcs);
    long_records = table('Size', [0 10], ...
        'VariableTypes', {'double', 'string', 'string', 'string', 'double', 'double', 'double', 'string', 'double', 'string'}, ...
        'VariableNames', {'case_id', 'method', 'family', 'point_set_name', 'N', 'L_l2', 'L_degree', ...
        'func_name', 'relative_error', 'status'});

    for cidx = 1:n_cases
        qobj = quadratures_ok{cidx};
        row_meta = metadata_ok(cidx, :);
        for fidx = 1:n_funcs
            fname = func_names{fidx};
            exact_val = exact_subset(fidx).exact_integral;
            rec_status = "ok";
            rel_err = NaN;
            try
                numerical_val = qobj.integrate(load_test_function(fname));
                rel_err = relative_error(numerical_val, exact_val);
                if ~isfinite(rel_err)
                    rec_status = "non_finite";
                    rel_err = NaN;
                end
            catch
                rec_status = "failed";
            end
            wide_values(cidx, fidx) = rel_err;
            long_records = [long_records; table(row_meta.case_id, row_meta.method, ...
                row_meta.family, row_meta.point_set_name, row_meta.N, row_meta.L_l2, ...
                row_meta.L_degree, string(fname), rel_err, rec_status, ...
                'VariableNames', long_records.Properties.VariableNames)]; %#ok<AGROW>
        end
    end

    wide_metric = array2table(wide_values, 'VariableNames', func_names);
    wide_table = [metadata_ok(:, {'case_id', 'method', 'family', 'point_set_name', 'N', 'L_l2', 'L_degree'}), wide_metric];

    accuracy.exact_subset = exact_subset;
    accuracy.func_names = func_names;
    accuracy.long_table = long_records;
    accuracy.wide_table = wide_table;
    accuracy.updated_at = datetime('now');

    if cfg.verbosity >= 1
        fprintf('  cases=%d, functions=%d\n\n', n_cases, n_funcs);
    end
end

function err = relative_error(numerical_value, exact_value)
    if abs(exact_value) > eps
        err = abs((numerical_value - exact_value) / exact_value);
    else
        err = abs(numerical_value - exact_value);
    end
end

%% Local functions — plotting
function [convergence, fig_handles] = plot_convergence_figures(cfg, accuracy)
    if cfg.verbosity >= 1
        fprintf('=== Convergence plots ===\n');
    end

    long_table = accuracy.long_table;
    families = fieldnames(cfg.point_sets);
    best_table = init_best_table();
    fig_handles = struct();

    if isfield(accuracy, 'func_names') && ~isempty(accuracy.func_names)
        func_names = accuracy.func_names;
    else
        [~, func_names] = resolve_test_functions(cfg);
    end

    for fidx = 1:numel(func_names)
        fname = string(func_names{fidx});
        rows_all = long_table(string(long_table.func_name) == fname, :);
        rows_all = rows_all(string(rows_all.status) == "ok" & isfinite(rows_all.relative_error), :);
        if isempty(rows_all)
            if cfg.verbosity >= 1
                fprintf('  No valid data for %s — skipped.\n', fname);
            end
            continue;
        end

        for fam_idx = 1:numel(families)
            family = families{fam_idx};
            rows = rows_all(string(rows_all.family) == string(family), :);
            if isempty(rows)
                continue;
            end

            [fig, best_row] = make_convergence_figure(cfg, fname, family, rows);
            slug = experiment_figure_slug(cfg.experiment_slug, 'convergence', fname, family);
            fig.UserData.export_slug = slug;
            fig_handles.(matlab.lang.makeValidName(slug)) = fig;
            if ~isempty(best_row)
                best_table = [best_table; best_row]; %#ok<AGROW>
            end

            if cfg.verbosity >= 1
                fprintf('  plotted %s (%s)\n', fname, family);
            end
        end
    end

    convergence.best_table = best_table;
    convergence.updated_at = datetime('now');
end

function [fig, best_row] = make_convergence_figure(cfg, func_name, family, rows)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos, 'Visible', 'off');
    ax = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    plot_methods = integration_plot_methods(cfg);
    all_x = [];
    all_y = [];
    for m = 1:numel(plot_methods)
        method = string(plot_methods{m});
        grp = rows(rows.method == method, :);
        if isempty(grp)
            if cfg.verbosity >= 1 && strcmp(method, "Vor")
                fprintf('    [!] No Vor accuracy rows for %s (%s); rerun quadrature (Vor) + accuracy.\n', ...
                    func_name, family);
            end
            continue;
        end
        grp = sortrows(grp, 'N');
        x = grp.N;
        y = grp.relative_error;
        y(y <= 0) = eps;
        all_x = [all_x; x(:)]; %#ok<AGROW>
        all_y = [all_y; y(:)]; %#ok<AGROW>

        color = integration_method_color(cfg, method);
        marker = integration_method_marker(method);
        semilogy(ax, x, y, ['-' marker], ...
            'Color', color, ...
            'LineWidth', cfg.line_width, ...
            'MarkerSize', cfg.marker_size, ...
            'MarkerFaceColor', color, ...
            'MarkerEdgeColor', 'w', ...
            'DisplayName', integration_method_legend(method));
    end

    pad_loglog_limits(ax, all_x, cfg.axis_pad, all_y);
    style_integration_axes(ax, cfg);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, '$N$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel(ax, 'Relative error $e(Q,f)$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);

    legend(ax, 'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);
    hold(ax, 'off');

    rows_best = filter_plot_rows(cfg, rows);
    best_row = compute_best_at_largest_n(func_name, family, rows_best);
end

function methods = integration_plot_methods(cfg)
    % L2p: Voronoi baseline + matched methods (hide redundant fixed-l2).
    if uses_l2p_exactness(cfg)
        methods = {'Vor', 'L2p', 'CF', 'TD', 'BL'};
        return;
    end
    methods = cfg.methods;
end

function rows = filter_plot_rows(cfg, rows)
    if uses_l2p_exactness(cfg)
        rows = rows(string(rows.method) ~= "l2", :);
    end
end

function color = integration_method_color(cfg, method)
    switch char(method)
        case 'Vor'
            color = cfg.colors.gray;
        case 'l2'
            color = cfg.colors.blue;
        case 'L2p'
            color = cfg.colors.teal;
        case 'CF'
            color = cfg.colors.orange;
        case 'TD'
            color = cfg.colors.green;
        case 'BL'
            color = cfg.colors.purple;
        otherwise
            color = cfg.colors.blue;
    end
end

function marker = integration_method_marker(method)
    switch char(method)
        case 'Vor'
            marker = 'o';
        case 'l2'
            marker = 'p';
        case 'L2p'
            marker = 's';
        case 'CF'
            marker = '^';
        case 'TD'
            marker = 'd';
        case 'BL'
            marker = 'v';
        otherwise
            marker = 'o';
    end
end

function label = integration_method_legend(method)
    switch char(method)
        case 'Vor'
            label = 'Vor';
        case 'l2'
            label = '$\ell_2$';
        case 'L2p'
            label = '$\ell_2^{+}$';
        case 'CF'
            label = 'CF';
        case 'TD'
            label = 'TD';
        case 'BL'
            label = 'BL';
        otherwise
            label = char(method);
    end
end

function style_integration_axes(ax, cfg)
    style_experiment_axes(ax, cfg);
    grid(ax, 'off');
end

function pad_loglog_limits(ax, x_vals, pad_frac, varargin)
    x_vals = x_vals(:);
    y_all = [];
    for k = 1:numel(varargin)
        y_all = [y_all; varargin{k}(:)]; %#ok<AGROW>
    end

    x_fin = x_vals(isfinite(x_vals) & x_vals > 0);
    y_fin = y_all(isfinite(y_all) & y_all > 0);
    if isempty(x_fin) || isempty(y_fin)
        return;
    end

    log_x = log10([min(x_fin), max(x_fin)]);
    log_y = log10([min(y_fin), max(y_fin)]);
    dx = max(diff(log_x), eps) * pad_frac;
    dy = max(diff(log_y), eps) * pad_frac;

    xlim(ax, 10.^[log_x(1) - dx, log_x(2) + dx]);
    ylim(ax, 10.^[log_y(1) - dy, log_y(2) + dy]);
end

function [n_plus, w, out] = obtain_l2p_n_plus_weights(cfg, point_set_name, quiet)
    n_plus = resolve_n_plus(point_set_name, cfg.compute_n_plus_on_miss, ...
        cfg.update_n_plus_cache);
    [ok, w, out] = try_l2_recovery(cfg, point_set_name, n_plus, quiet, true);
    if ~ok
        error('numerical_integration:L2PlusAtNPlusFailed', ...
            ['CVX l2 recovery at n_+=%d failed for %s. ', ...
            'n_+ comes from n_plus/n_plus_table.csv (compute_n_plus / lsqr).'], ...
            n_plus, point_set_name);
    end
end

function n_plus = peek_n_plus_table(point_set_name)
    n_plus = NaN;
    try
        n_plus = resolve_n_plus(point_set_name, false, false);
    catch %#ok<CTCH>
    end
end

function export_convergence_figures(fig_handles, cfg)
    names = fieldnames(fig_handles);
    for k = 1:numel(names)
        fig = fig_handles.(names{k});
        slug = fig.UserData.export_slug;
        out_path = experiment_figure_file(cfg, slug);
        exportgraphics(fig, out_path, 'Resolution', cfg.figure_resolution);
        close(fig);
        fprintf('Exported figure: %s\n', out_path);
    end
end

function best_row = compute_best_at_largest_n(func_name, family, rows)
    n_max = max(rows.N);
    cand = rows(rows.N == n_max, :);
    [best_err, idx] = min(cand.relative_error);
    best = cand(idx, :);
    best_row = table(func_name, string(family), n_max, string(best.method(1)), best_err, ...
        'VariableNames', {'func_name', 'family', 'N_max', 'best_method', 'best_error'});
end

function print_integration_weight_statistics(cfg, quadrature)
    if nargin < 2 || ~isfield(quadrature, 'w_cache')
        error('numerical_integration:MissingWeightCache', ...
            'Quadrature struct has no w_cache; run the weight sweep first.');
    end
    N = cfg.weight_statistics_N;
    w_cache = normalize_w_cache_table(quadrature.w_cache);
    if isempty(w_cache)
        fprintf('\nNo cached quadrature weights found.\n');
        return;
    end

    fprintf('\n=== Quadrature weight statistics (N = %d) ===\n', N);
    families = integration_weight_statistics_families(cfg, N);
    if isempty(families)
        fprintf('  No point-set families configured at N = %d.\n', N);
        return;
    end

    n_cache = [];
    if isfield(quadrature, 'n_cache')
        n_cache = quadrature.n_cache;
    end

    for f = 1:numel(families)
        family = families{f};
        label = integration_family_label(family);
        fprintf('\n%s (N = %d)\n', label, N);
        fprintf('  %-8s %12s %12s %12s %12s %12s %5s\n', ...
            'Method', 'L', 'min', 'max', '||w||_1', 'var', 'pos');
        for m = 1:numel(cfg.methods)
            method = cfg.methods{m};
            row = lookup_integration_weight_row(w_cache, cfg, method, family, N, n_cache);
            if isempty(row)
                continue;
            end
            w = row.weights{1};
            if isempty(w)
                continue;
            end
            qobj = Quadrature(w(:));
            q_sep = lookup_integration_separation_q(quadrature, family, N);
            L = integration_weight_truncation_L(cfg, method, row, q_sep);
            fprintf('  %-8s %12s %12s %12s %12s %12s %5d\n', ...
                char(method), fmt_integration_truncation_L(L), ...
                fmt_integration_sci_4(qobj.min_weight), ...
                fmt_integration_sci_4(qobj.max_weight), ...
                fmt_integration_stat_4(qobj.sum_abs_weights), ...
                fmt_integration_var_4(qobj.variance), qobj.num_positive_weights);
        end
    end
    fprintf('\n');
end

function families = integration_weight_statistics_families(cfg, N)
    families = {};
    if ~isfield(cfg, 'point_sets')
        return;
    end
    fn = fieldnames(cfg.point_sets);
    for k = 1:numel(fn)
        family = fn{k};
        if any(cfg.point_sets.(family) == N)
            families{end + 1} = family; %#ok<AGROW>
        end
    end
end

function row = lookup_integration_weight_row(w_cache, cfg, method, family, N, n_cache)
    row = [];
    n_exact = NaN;
    if uses_l2p_exactness(cfg) && method_requires_n_plus(method) ...
            && ~isempty(n_cache) && height(n_cache) > 0
        mask = string(n_cache.family) == string(family) & n_cache.N == N;
        if any(mask)
            n_exact = n_cache.n_plus(find(mask, 1, 'first'));
        end
    end
    hit = lookup_w_cache(w_cache, cfg, method, family, N, n_exact);
    if isempty(hit)
        return;
    end
    row = hit;
end

function q_sep = lookup_integration_separation_q(quadrature, family, N)
    q_sep = NaN;
    if ~isfield(quadrature, 'q_cache') || isempty(quadrature.q_cache)
        return;
    end
    mask = string(quadrature.q_cache.family) == string(family) ...
        & quadrature.q_cache.N == N;
    if any(mask)
        q_sep = quadrature.q_cache.q(find(mask, 1, 'first'));
    end
end

function L = integration_weight_truncation_L(cfg, method, row, q_sep)
    L = NaN;
    if strcmp(method, 'BL')
        if isfinite(row.hi_degree)
            L = row.hi_degree;
        else
            L = row.L_degree;
        end
    elseif strcmp(method, 'TD')
        if isfield(cfg, 'kernel') && isfield(cfg.kernel, 'td_scale') ...
                && isfinite(q_sep) && q_sep > 0
            L = ceil(cfg.kernel.td_scale / q_sep);
        end
    end
end

function s = fmt_integration_truncation_L(L)
    if ~isfinite(L)
        s = '           -';
    else
        s = sprintf('%12d', round(L));
    end
end

function s = fmt_integration_sci_4(x)
    if ~isfinite(x)
        s = '         NaN';
    else
        s = sprintf('%12.4e', x);
    end
end

function s = fmt_integration_stat_4(x)
    if ~isfinite(x)
        s = '         NaN';
    else
        s = sprintf('%12.4f', x);
    end
end

function s = fmt_integration_var_4(x)
    if ~isfinite(x)
        s = '         NaN';
    else
        s = sprintf('%12.4e', x);
    end
end

function label = integration_family_label(family)
    switch lower(string(family))
        case "halton"
            label = 'Halton';
        case "magsat"
            label = 'MAGSAT';
        otherwise
            label = char(family);
    end
end

%% Local functions — tables / logging / utilities
function T = init_metadata_table()
    T = table('Size', [0 18], ...
        'VariableTypes', {'double', 'string', 'string', 'string', 'double', ...
        'double', 'double', 'double', 'string', 'string', 'datetime', 'datetime', 'double', ...
        'string', 'double', 'double', 'double', 'double'}, ...
        'VariableNames', {'case_id', 'method', 'family', 'point_set_name', 'N', ...
        'L_l2', 'L_degree', 'q', 'status', 'error_msg', 'started_at', 'finished_at', 'cpu_time', ...
        'exactness_mode', 'n_exact', 'kernel_gamma', 'bl_gamma1', 'bl_gamma2'});
end

function T = normalize_metadata_table(T)
    target = init_metadata_table();
    if isempty(T)
        T = target;
        return;
    end
    missing = setdiff(target.Properties.VariableNames, T.Properties.VariableNames);
    for k = 1:numel(missing)
        switch missing{k}
            case 'exactness_mode'
                T.(missing{k}) = strings(height(T), 1);
            otherwise
                T.(missing{k}) = NaN(height(T), 1);
        end
    end
    T = T(:, target.Properties.VariableNames);
end

function mask = metadata_rows_for_current_cfg(metadata, cfg, n_cache)
    mask = false(height(metadata), 1);
    if isempty(metadata)
        return;
    end
    for ridx = 1:height(metadata)
        row = metadata(ridx, :);
        n_from_state = NaN;
        if uses_l2p_exactness(cfg) && method_requires_n_plus(char(row.method))
            n_hit = lookup_n_cache(n_cache, char(row.family), row.N);
            if ~isempty(n_hit) && n_hit.status == "success"
                n_from_state = n_hit.n_plus;
            end
        end
        n_exact = n_exact_for_fingerprint(cfg, char(row.method), n_from_state);
        mask(ridx) = metadata_row_matches_config(row, cfg, n_exact);
    end
end

function T = init_w_cache_table()
    T = table('Size', [0 15], ...
        'VariableTypes', {'string', 'string', 'double', 'string', 'string', 'double', ...
        'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'cell'}, ...
        'VariableNames', {'method', 'family', 'N', 'point_set_name', 'exactness_mode', ...
        'n_exact', 'kernel_gamma', 'bl_gamma1', 'bl_gamma2', 'L_l2', 'L_degree', ...
        'lo_degree', 'hi_degree', 'L_kernel', 'weights'});
end

function T = init_n_cache_table()
    T = table('Size', [0 8], ...
        'VariableTypes', {'string', 'double', 'string', 'double', 'string', 'string', 'cell', 'datetime'}, ...
        'VariableNames', {'family', 'N', 'point_set_name', 'n_plus', 'status', 'error_msg', ...
        'weights', 'updated_at'});
end

function T = init_q_cache_table()
    T = table('Size', [0 3], ...
        'VariableTypes', {'string', 'double', 'double'}, ...
        'VariableNames', {'family', 'N', 'q'});
end

function T = init_best_table()
    T = table('Size', [0 5], ...
        'VariableTypes', {'string', 'string', 'double', 'string', 'double'}, ...
        'VariableNames', {'func_name', 'family', 'N_max', 'best_method', 'best_error'});
end

function log_case_start(case_counter, total_cases, method, point_set_name, cfg, n_state)
    if nargin < 6
        n_state = struct('success', false, 'n', NaN);
    end
    if nargin < 5
        cfg = struct('exactness_mode', 'gamma');
    end
    if uses_l2p_exactness(cfg) && method_requires_n_plus(method) && n_state.success
        suffix = sprintf(' [n_+=%d]', n_state.n);
    elseif strcmp(method, 'l2') || strcmp(method, 'L2p')
        N = sscanf(point_set_name, '%*[^0-9]%d');
        suffix = sprintf(' [L from %d...', ceil(sqrt(N)) - 1);
    else
        suffix = '';
    end
    fprintf('  [%d/%d] %s-%s%s', case_counter, total_cases, method, point_set_name, suffix);
end

function log_case_finish(method, status, error_msg, L_degree, L_l2, diag_out, cpu_time)
    if status == "success"
        if strcmp(method, 'l2')
            if isfield(diag_out, 'n_plus')
                fprintf(' -> n_+=%d, %.2fs\n', L_degree, cpu_time);
            else
                fprintf(' -> L=%d, %.2fs]\n', L_l2, cpu_time);
            end
        elseif strcmp(method, 'L2p')
            fprintf(' -> n_+=%d, %.2fs\n', L_degree, cpu_time);
        elseif strcmp(method, 'TD') && isfield(diag_out, 'L_kernel')
            fprintf(' -> L=%d (L_{kern}=%d), %.2fs\n', L_degree, diag_out.L_kernel, cpu_time);
        elseif strcmp(method, 'BL') && isfield(diag_out, 'lo_degree')
            fprintf(' -> L=[%d,%d], %.2fs\n', diag_out.lo_degree, diag_out.hi_degree, cpu_time);
        else
            fprintf(' -> L=%d, %.2fs\n', L_degree, cpu_time);
        end
    else
        fprintf(' FAILED] %s\n', char(error_msg));
    end
end
