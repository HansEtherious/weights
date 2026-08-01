%NUMERICAL_HYPERINTERPOLATION  Hyperinterpolation accuracy experiment.
%
% Builds Voronoi, L2-plus, spectral, and D-optimal cubature weights; records MZ
% constants; evaluates hyperinterpolation L^2 and L^inf errors on a dense
% validation mesh; and exports accuracy tables and convergence figures for Halton
% and MAGSAT families.
%
% Requirements
%   - Point sets halton{N}, magsat{N}
%   - n_plus/n_plus_table.csv (resolve_n_plus)
%   - CVX + MOSEK (L2p recovery at n_+)
%   - hyperinterpolation/validation.mat
%
% Usage
%   init
%   run('numerical_experiments/numerical_hyperinterpolation.m')
%
% Run control (cfg.run_mode): 'recompute' | 'resume' | 'recompute_specific'
% Replot only: hyper_override.run_quadrature = false; hyper_override.run_accuracy = false;
%
% Figure export names: {experiment_slug}__{panel}__... .png via experiment_figure_path.
% Table export names: {experiment_slug}_{stem}.csv in output/tables/.

hyper_override_saved = [];
if exist('hyper_override', 'var')
    hyper_override_saved = hyper_override;
end
clearvars -except hyper_override_saved;
close all; clc;
if ~isempty(hyper_override_saved)
    hyper_override = hyper_override_saved;
end
clear hyper_override_saved;

%% Configuration
cfg.experiment_slug = 'numerical_hyperinterpolation';
cfg.methods = {'Vor', 'L2p', 'Spec', 'Dopt'};

cfg.point_sets.halton = 2048;
cfg.point_sets.magsat = 2048;

cfg.degrees.halton.mz_n = 22;
cfg.degrees.halton.hyper_L = 22;

cfg.degrees.magsat.mz_n = 21;
cfg.degrees.magsat.hyper_L = 21;

cfg.test_functions = {'renka4', 'wave_L13', 'reduced_regularity'};
cfg.include_legacy_path = true;

cfg.compute_n_plus_on_miss = true;
cfg.update_n_plus_cache = false;
cfg.solver_nonnegative = false;
cfg.l2p_quiet = true;
cfg.d_optimal.regularizer = 'vorIII';
cfg.d_optimal.lambda = 1e-2;
cfg.d_optimal.verbose = 2;
cfg.spectral.regularizer = 'vorIII';
cfg.spectral.lambda = 1e-3;
cfg.spectral.verbose = 2;
cfg.spectral.warm_start_voronoi = true;

cfg.verbosity = 1;
cfg.cvx_solver = 'mosek';
cfg.mosek_presolve = false;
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

cfg.run_mode = '';
cfg.recompute_method = '';
cfg.run_quadrature = true;
cfg.run_accuracy = true;
cfg.run_comparison_plots = true;
cfg.save_results = true;
cfg.export_figures = true;
cfg.export_fig_format = 'png';
cfg.figure_resolution = 300;
% Error-panel colour limits (log scale).
cfg.error_clim_floor_mode = 'max_method_min';  % 'max_method_min' | 'global_min'
cfg.error_clim_floor_decade_shift = 2;         % plot floor as 10^{-x+1} when raw floor is 10^{-x}
cfg.error_clim_ceiling_mode = 'p95';           % 'max' | 'p95'
cfg.error_clim_min_decades = 2;                % minimum log-span for contrast
cfg.error_clim_headroom = 1.08;                % multiply ceiling by this factor
cfg.error_clim_max = 1;
cfg.colorbar_gap = 0.01;                       % nudge eastoutside bars rightward
cfg.comparison_label_font_size = 24;           % sphere panel captions
cfg.comparison_colorbar_font_size = 16;        % colorbar tick labels
cfg.comparison_colorbar_label_font_size = 18;  % colorbar labels

cfg.colors.gray = [0.15, 0.15, 0.15];
cfg.colors.blue = [0, 0.447, 0.741];
cfg.colors.teal = [0.00, 0.62, 0.45];
cfg.colors.orange = [0.850, 0.325, 0.098];
cfg.colors.purple = [0.494, 0.184, 0.556];

if exist('hyper_override', 'var')
    override_fields = fieldnames(hyper_override);
    for k = 1:numel(override_fields)
        cfg.(override_fields{k}) = hyper_override.(override_fields{k});
    end
end
cfg = experiment_figure_fonts(cfg);

root = fileparts(fileparts(mfilename('fullpath')));
if cfg.include_legacy_path
    legacy_path = fullfile(root, 'test_function', 'legacy');
    if isfolder(legacy_path)
        addpath(legacy_path);
    end
end

out_dir = fullfile(root, 'numerical_experiments', 'results', 'numerical_hyperinterpolation');
cfg.output.result_mat = fullfile(out_dir, 'numerical_hyperinterpolation.mat');
cfg.output.tables = fullfile(out_dir, 'tables');
cfg.output.figures = fullfile(out_dir, 'figures');
cfg.input.validation_mat = fullfile(root, 'hyperinterpolation', 'validation.mat');

experiment_ensure_dirs({out_dir, cfg.output.tables, cfg.output.figures});

fprintf('Numerical hyperinterpolation experiment\n');
fprintf('  CVX solver : %s\n', cfg.cvx_solver);
fprintf('  n_+ source : n_plus/n_plus_table.csv (resolve_n_plus)\n');
fprintf('  Result MAT : %s\n\n', cfg.output.result_mat);

%% Quadrature sweep
experiment = struct('metadata', init_hyper_metadata_table(), ...
    'quadratures', {{}}, 'diagnostics', {{}}, ...
    'w_cache', init_hyper_w_cache_table());

if cfg.run_quadrature
    [run_mode, recompute_method] = resolve_hyper_run_mode(cfg);
    experiment = run_hyper_quadrature_sweep(cfg, experiment, run_mode, recompute_method);
else
    experiment = load_hyper_from_mat(cfg.output.result_mat, experiment);
end

%% Accuracy
accuracy = struct();
if cfg.run_accuracy
    accuracy = evaluate_hyper_accuracy(cfg, experiment);
    if cfg.save_results
        save(cfg.output.result_mat, 'cfg', 'experiment', 'accuracy', '-v7.3');
        writetable(accuracy.long_table, hyper_table_file(cfg, 'accuracy_long'));
        writetable(accuracy.wide_table, hyper_table_file(cfg, 'accuracy_wide'));
        writetable(accuracy.wide_table_l2, hyper_table_file(cfg, 'accuracy_wide_l2'));
        writetable(accuracy.weight_table, hyper_table_file(cfg, 'weight_statistics'));
    end
elseif isfile(cfg.output.result_mat)
    data = load(cfg.output.result_mat, 'accuracy');
    if isfield(data, 'accuracy')
        accuracy = data.accuracy;
    end
end

%% Comparison figures (approximant + error panels)
if cfg.run_comparison_plots && cfg.export_figures
    if isempty(accuracy) || ~isfield(accuracy, 'long_table')
        warning('numerical_hyperinterpolation:NoAccuracy', ...
            'Skipping comparison plots; run accuracy first.');
    else
        export_hyper_comparison_figures(cfg, experiment, accuracy);
    end
end

if cfg.save_results
    export_hyper_weight_statistics_files(cfg, experiment);
end

if cfg.verbosity >= 1
    if isfield(experiment, 'metadata') && ~isempty(experiment.metadata)
        print_hyper_weight_statistics_table(experiment, cfg);
    end
    print_hyper_accuracy_tables(accuracy, cfg);
end

fprintf('\nDone.\n');

%% Local functions — run control
function [run_mode, recompute_method] = resolve_hyper_run_mode(cfg)
    recompute_method = '';
    if isfield(cfg, 'recompute_method') && strlength(string(cfg.recompute_method)) > 0
        recompute_method = char(cfg.recompute_method);
    end
    if isfield(cfg, 'run_mode') && strlength(string(cfg.run_mode)) > 0
        run_mode = char(cfg.run_mode);
        if strcmp(run_mode, 'recompute') && isfile(cfg.output.result_mat)
            delete(cfg.output.result_mat);
        end
        if strcmp(run_mode, 'recompute_specific') && strlength(recompute_method) == 0
            error('numerical_hyperinterpolation:MissingMethod', ...
                'Set cfg.recompute_method for recompute_specific.');
        end
        return;
    end
    if ~isfile(cfg.output.result_mat)
        run_mode = 'recompute';
        return;
    end
    fprintf('Existing results: %s\n', cfg.output.result_mat);
    fprintf('  [1] Recompute all\n  [2] Resume\n  [3] Recompute one method\n');
    run_mode = '';
    while isempty(run_mode)
        answer = strtrim(input('Choose [1/2/3]: ', 's'));
        switch answer
            case '1'
                run_mode = 'recompute';
            case '2'
                run_mode = 'resume';
            case '3'
                run_mode = 'recompute_specific';
                while strlength(recompute_method) == 0
                    recompute_method = strtrim(input(sprintf('Method (%s): ', ...
                        strjoin(cfg.methods, ', ')), 's'));
                    if ~ismember(recompute_method, cfg.methods)
                        recompute_method = '';
                    end
                end
            otherwise
                fprintf('Enter 1, 2, or 3.\n');
        end
    end
    if strcmp(run_mode, 'recompute')
        delete(cfg.output.result_mat);
    elseif strcmp(run_mode, 'recompute_specific')
        data = load(cfg.output.result_mat, 'experiment');
        if isfield(data, 'experiment')
            m = string(data.experiment.metadata.method) ~= string(recompute_method);
            data.experiment.metadata = data.experiment.metadata(m, :);
            data.experiment.quadratures = data.experiment.quadratures(m);
            data.experiment.diagnostics = data.experiment.diagnostics(m);
            if isfield(data.experiment, 'w_cache')
                wm = string(data.experiment.w_cache.method) ~= string(recompute_method);
                data.experiment.w_cache = data.experiment.w_cache(wm, :);
            end
            save(cfg.output.result_mat, 'experiment', '-struct', 'data');
        end
    end
end

function experiment = load_hyper_from_mat(mat_path, experiment)
    if ~isfile(mat_path)
        error('numerical_hyperinterpolation:NoResults', 'Missing %s', mat_path);
    end
    data = load(mat_path, 'experiment');
    if isfield(data, 'experiment')
        experiment = data.experiment;
    end
    if ~isfield(experiment, 'metadata')
        experiment.metadata = init_hyper_metadata_table();
    end
    if ~isfield(experiment, 'w_cache')
        experiment.w_cache = init_hyper_w_cache_table();
    end
end

%% Local functions — quadrature sweep
function experiment = run_hyper_quadrature_sweep(cfg, experiment, run_mode, recompute_method)
    if strcmp(run_mode, 'resume') || strcmp(run_mode, 'recompute_specific')
        experiment = load_hyper_from_mat(cfg.output.result_mat, experiment);
    end

    setup_cvx_solver(cfg.cvx_solver, 'MosekPresolve', cfg.mosek_presolve);
    families = fieldnames(cfg.point_sets);
    total = count_hyper_cases(cfg, families, run_mode, recompute_method);
    case_id = 0;

    if cfg.verbosity >= 1
        fprintf('=== Quadrature sweep (%d cases, mode=%s) ===\n', total, run_mode);
    end

    for fidx = 1:numel(families)
        family = families{fidx};
        counts = cfg.point_sets.(family);
        if ~isnumeric(counts)
            counts = counts(:)';
        end
        base_deg = cfg.degrees.(family);

        for nidx = 1:numel(counts)
            N = counts(nidx);
            point_set_name = sprintf('%s%d', family, N);
            [ok_pts, ~, ~, ~, point_err] = safe_load_points_xyz(point_set_name);
            if ~ok_pts
                if cfg.verbosity >= 1
                    fprintf('  [!] Missing point set: %s (%s)\n', point_set_name, point_err);
                end
                continue;
            end

            n_plus = resolve_n_plus(point_set_name, cfg.compute_n_plus_on_miss, ...
                cfg.update_n_plus_cache);
            deg = base_deg;
            deg.recovery_L = n_plus;

            if cfg.verbosity >= 1
                fprintf('  %s: n_+=%d (mz_n=%d, hyper_L=%d)\n', ...
                    point_set_name, n_plus, deg.mz_n, deg.hyper_L);
            end

            vor_w = load_point_set(point_set_name);

            for midx = 1:numel(cfg.methods)
                method = cfg.methods{midx};
                if strcmp(run_mode, 'recompute_specific') ...
                        && ~strcmp(method, recompute_method)
                    continue;
                end

                case_id = case_id + 1;
                if should_skip_hyper_case(experiment.metadata, run_mode, method, point_set_name, deg, cfg)
                    if cfg.verbosity >= 2
                        fprintf('  [%d/%d] %s-%s (skip)\n', case_id, total, method, point_set_name);
                    end
                    continue;
                end

                t0 = tic;
                started_at = datetime('now');
                status = "success";
                error_msg = "";
                qobj = [];
                diag_out = struct();

                if cfg.verbosity >= 1
                    fprintf('  [%d/%d] %s-%s ...', case_id, total, method, point_set_name);
                end

                w_hit = lookup_hyper_w_cache(experiment.w_cache, method, point_set_name, deg, cfg);
                from_cache = false;

                try
                    if isempty(w_hit) || strcmp(run_mode, 'recompute') ...
                            || (strcmp(run_mode, 'recompute_specific') && strcmp(method, recompute_method))
                        [w, qobj, diag_out] = compute_hyper_method(cfg, method, point_set_name, ...
                            family, N, deg, vor_w);
                        experiment.w_cache = store_hyper_w_cache(experiment.w_cache, method, ...
                            point_set_name, family, N, deg, cfg, w, diag_out);
                    else
                        from_cache = true;
                        [w, qobj, diag_out] = restore_hyper_from_cache(w_hit, method, point_set_name, deg);
                    end
                catch ME
                    status = "failed";
                    error_msg = string(sprintf('%s (%s)', ME.message, ME.stack(1).name));
                    w = [];
                end

                cpu_time = toc(t0);
                experiment = upsert_hyper_row(experiment, method, family, point_set_name, N, ...
                    deg, status, error_msg, started_at, datetime('now'), cpu_time, qobj, diag_out, cfg);

                if cfg.save_results
                    save(cfg.output.result_mat, 'cfg', 'experiment', '-v7.3');
                end

                if cfg.verbosity >= 1
                    if from_cache
                        fprintf(' [cache]');
                    end
                    if status == "success"
                        log_hyper_quadrature_summary(method, diag_out, qobj, cpu_time);
                    else
                        fprintf(' FAILED: %s\n', error_msg);
                    end
                end
            end
        end
    end

    if cfg.verbosity >= 1
        fprintf('Quadrature sweep finished.\n\n');
    end
end

function n = count_hyper_cases(cfg, families, run_mode, recompute_method)
    n = 0;
    for fidx = 1:numel(families)
        family = families{fidx};
        counts = cfg.point_sets.(family);
        if ~isnumeric(counts)
            counts = counts(:)';
        end
        for nidx = 1:numel(counts)
            N = counts(nidx);
            point_set_name = sprintf('%s%d', family, N);
            [ok_pts, ~, ~, ~, ~] = safe_load_points_xyz(point_set_name);
            if ~ok_pts
                continue;
            end
            for midx = 1:numel(cfg.methods)
                method = cfg.methods{midx};
                if strcmp(run_mode, 'recompute_specific') ...
                        && ~strcmp(method, recompute_method)
                    continue;
                end
                n = n + 1;
            end
        end
    end
end

function [w, qobj, diag] = compute_hyper_method(cfg, method, point_set_name, family, N, deg, vor_w)
    recovery_L = deg.recovery_L;
    mz_n = deg.mz_n;
    diag = struct('recovery_L', recovery_L, 'mz_n', mz_n, 'hyper_L', deg.hyper_L);
    qname = sprintf('%s-%s', method, point_set_name);
    remark = '';

    switch method
        case 'Vor'
            w = vor_w;
            exactness = 0;
            qname = sprintf('Vor-%s', point_set_name);
            remark = 'Vor weights';

        case 'L2p'
            [w, n_plus, l2p_diag] = obtain_hyper_l2p_weights(cfg, point_set_name);
            exactness = n_plus;
            qname = sprintf('L2p-%s-%d-L%d', family, N, n_plus);
            remark = 'L2+ at n_+ from n_plus/n_plus_table.csv';
            diag.l2p = l2p_diag;
            diag.n_plus = n_plus;

        case 'Dopt'
            mz_degrees = [recovery_L, mz_n];
            [w, out_d] = d_optimal(point_set_name, mz_degrees, ...
                'Regularizer', cfg.d_optimal.regularizer, ...
                'Lambda', cfg.d_optimal.lambda, ...
                'd', vor_w, ...
                'verbose', cfg.d_optimal.verbose);
            exactness = mz_degrees;
            qname = sprintf('Dopt-%s', point_set_name);
            diag.d_optimal = out_d;

        case 'Spec'
            mz_degrees = [recovery_L, mz_n];
            if cfg.spectral.warm_start_voronoi
                w0 = vor_w;
            else
                w0 = [];
            end
            [w, out_s] = spectral(point_set_name, mz_degrees, w0, ...
                'Regularizer', cfg.spectral.regularizer, ...
                'Lambda', cfg.spectral.lambda, ...
                'd', vor_w, ...
                'verbose', cfg.spectral.verbose);
            exactness = [recovery_L, mz_n];
            qname = sprintf('Spec-%s', point_set_name);
            diag.spectral = out_s;

        otherwise
            error('numerical_hyperinterpolation:UnknownMethod', 'Unknown method: %s', method);
    end

    diag.exactness = exactness;
    [A, B, eta] = l2_mz_const(w, point_set_name, mz_n);
    c = l2_mz_condition(w, point_set_name, mz_n);
    diag.A = A;
    diag.B = B;
    diag.c = c;
    diag.eta = eta;
    if cfg.mz.include_l1 || cfg.mz.include_l1_l2
        mz_opt = mz_l2(w, point_set_name, mz_n, ...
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
            'Quiet', true, ...
            'CvxSolver', cfg.cvx_solver);
        diag = hyper_add_optional_mz_fields(diag, mz_opt);
    end

    qobj = Quadrature(w, 'Name', qname, 'PointSetName', point_set_name, ...
        'Degree', exactness, 'A', A, 'B', B, 'c', c, 'eta', eta, ...
        'Remark', remark);
    if isfield(diag, 'c1_lower')
        qobj.c1_lower = diag.c1_lower;
        qobj.c1_status = diag.c1_status;
        qobj.c12_lower = diag.c12_lower;
        qobj.c12_status = diag.c12_status;
    end
end

function [w, qobj, diag] = restore_hyper_from_cache(hit, method, point_set_name, deg)
    w = hit.weights{1};
    mz = hyper_mz_from_cache_row(hit);
    diag = struct('recovery_L', hit.recovery_L, 'mz_n', hit.mz_n, ...
        'hyper_L', deg.hyper_L, 'A', mz.A, 'B', mz.B, 'c', mz.c, ...
        'eta', mz.eta, 'status', 'cached');
    if ismember('l2p_n_plus', hit.Properties.VariableNames) && isfinite(hit.l2p_n_plus(1))
        diag.n_plus = hit.l2p_n_plus(1);
    end
    degree = hyper_exactness_degree(method, deg, diag);
    diag.exactness = degree;
    qobj = Quadrature(w, 'Name', sprintf('%s-%s', method, point_set_name), ...
        'PointSetName', point_set_name, 'Degree', degree, ...
        'A', mz.A, 'B', mz.B, 'c', mz.c, 'eta', mz.eta);
end

function degree = hyper_exactness_degree(method, deg, diag_out)
    if nargin < 3
        diag_out = struct();
    end
    switch method
        case 'Vor'
            degree = 0;
        case 'L2p'
            if isfield(diag_out, 'n_plus') && isfinite(diag_out.n_plus)
                degree = diag_out.n_plus;
            else
                degree = NaN;
            end
        case {'Dopt', 'Spec'}
            degree = [deg.recovery_L, deg.mz_n];
        otherwise
            degree = NaN;
    end
end

function [w, n_plus, diag] = obtain_hyper_l2p_weights(cfg, point_set_name)
    quiet = true;
    if isfield(cfg, 'l2p_quiet')
        quiet = cfg.l2p_quiet;
    end
    n_plus = resolve_n_plus(point_set_name, cfg.compute_n_plus_on_miss, ...
        cfg.update_n_plus_cache);
    [ok, w, out] = try_hyper_l2_recovery(cfg, point_set_name, n_plus, quiet, true);
    if ~ok
        error('numerical_hyperinterpolation:L2PlusAtNPlusFailed', ...
            ['CVX l2 recovery at n_+=%d failed for %s. ', ...
            'n_+ comes from n_plus/n_plus_table.csv.'], n_plus, point_set_name);
    end
    diag = struct('source', "n_plus_table", 'n_plus', n_plus, 'recovery', out);
end

function [ok, w, out] = try_hyper_l2_recovery(cfg, point_set_name, L, quiet, require_strictly_positive)
    ok = false;
    w = [];
    out = struct();
    try
        [w, out] = recovery(point_set_name, L, 'Regularizer', 'l2', ...
            'Nonnegative', cfg.solver_nonnegative, 'Solver', cfg.cvx_solver, ...
            'Quiet', quiet);
        ok = hyper_accept_l2_candidate(w, out, require_strictly_positive);
        if ~ok
            w = [];
            out = struct();
        end
    catch %#ok<CTCH>
    end
end

function tf = hyper_accept_l2_candidate(w, out, require_strictly_positive)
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

%% Local functions — accuracy
function accuracy = evaluate_hyper_accuracy(cfg, experiment)
    if cfg.verbosity >= 1
        fprintf('=== Hyperinterpolation accuracy ===\n');
    end

    func_names = cellstr(string(cfg.test_functions));
    for k = 1:numel(func_names)
        if exist(func_names{k}, 'file') ~= 2
            error('numerical_hyperinterpolation:MissingTestFunction', ...
                'Test function not on path: %s (enable cfg.include_legacy_path?)', func_names{k});
        end
    end

    ok = string(experiment.metadata.status) == "success";
    ok = ok & cellfun(@(q) isa(q, 'Quadrature'), experiment.quadratures);
    meta = experiment.metadata(ok, :);
    quads = experiment.quadratures(ok);

    if isempty(quads)
        error('numerical_hyperinterpolation:NoQuadratures', 'No successful quadratures.');
    end

    n_cases = height(meta);
    n_funcs = numel(func_names);
    wide_linf = NaN(n_cases, n_funcs);
    wide_l2 = NaN(n_cases, n_funcs);
    long_rows = table('Size', [0, 12], ...
        'VariableTypes', {'double', 'string', 'string', 'string', 'double', ...
        'double', 'double', 'double', 'string', 'double', 'double', 'string'}, ...
        'VariableNames', {'case_id', 'method', 'family', 'point_set_name', 'N', ...
        'recovery_L', 'mz_n', 'hyper_L', 'func_name', 'l2_error', 'linf_error', 'status'});

    for cidx = 1:n_cases
        qobj = quads{cidx};
        row = meta(cidx, :);
        family = char(row.family);
        hyper_L = cfg.degrees.(family).hyper_L;

        for fidx = 1:n_funcs
            fname = func_names{fidx};
            rec_status = "ok";
            l2_err = NaN;
            linf_err = NaN;
            try
                fh = load_test_function(fname);
                [~, err] = hyperinterpolation(fh, qobj, hyper_L, ...
                    'ValidationFile', cfg.input.validation_mat);
                norms = hyperinterpolation_error_norms(err);
                l2_err = norms.l2;
                linf_err = norms.linf;
                if ~isfinite(l2_err) || ~isfinite(linf_err)
                    rec_status = "non_finite";
                    l2_err = NaN;
                    linf_err = NaN;
                end
            catch
                rec_status = "failed";
            end
            wide_l2(cidx, fidx) = l2_err;
            wide_linf(cidx, fidx) = linf_err;
            long_rows = [long_rows; table(row.case_id, row.method, row.family, ...
                row.point_set_name, row.N, row.recovery_L, row.mz_n, hyper_L, ...
                string(fname), l2_err, linf_err, rec_status, ...
                'VariableNames', long_rows.Properties.VariableNames)]; %#ok<AGROW>
        end
    end

    meta_cols = meta(:, {'case_id', 'method', 'family', 'point_set_name', 'N', ...
        'recovery_L', 'mz_n'});
    wide_table = [meta_cols, array2table(wide_linf, 'VariableNames', func_names)];
    wide_table_l2 = [meta_cols, array2table(wide_l2, 'VariableNames', func_names)];
    accuracy.func_names = func_names;
    accuracy.long_table = long_rows;
    accuracy.wide_table = wide_table;
    accuracy.wide_table_l2 = wide_table_l2;
    accuracy.weight_table = build_paper_weight_statistics_table(meta, quads, cfg);
    accuracy.updated_at = datetime('now');

    if cfg.verbosity >= 1
        fprintf('  cases=%d, test functions=%d\n', n_cases, n_funcs);
    end
end

function print_hyper_accuracy_tables(accuracy, cfg)
%PRINT_HYPER_ACCURACY_TABLES  Wide L^2 / L^infty tables grouped by point set.

    if isempty(accuracy) || ~isfield(accuracy, 'wide_table') || isempty(accuracy.wide_table)
        return;
    end

    T_linf = accuracy.wide_table;
    has_l2 = isfield(accuracy, 'wide_table_l2') && istable(accuracy.wide_table_l2) ...
        && ~isempty(accuracy.wide_table_l2);
    if has_l2
        T_l2 = accuracy.wide_table_l2;
    end

    meta_cols = {'case_id', 'method', 'family', 'point_set_name', 'N', ...
        'recovery_L', 'mz_n'};
    func_cols = T_linf.Properties.VariableNames;
    func_cols = func_cols(~ismember(func_cols, meta_cols));

    method_order = string(cfg.methods);
    point_sets = unique(T_linf.point_set_name, 'stable');

    fprintf('\n=== Hyperinterpolation error summary (50,000 validation nodes) ===\n');
    for pidx = 1:numel(point_sets)
        ps = point_sets(pidx);
        sub_linf = sortrows_by_method(T_linf(T_linf.point_set_name == ps, :), method_order);
        if isempty(sub_linf)
            continue;
        end
        row0 = sub_linf(1, :);
        family = char(row0.family);
        hyper_L = cfg.degrees.(family).hyper_L;
        fprintf('\n%s | family=%s, N=%d, recovery_L=%d, mz_n=%d, hyper_L=%d\n', ...
            char(ps), family, row0.N, row0.recovery_L, row0.mz_n, hyper_L);

        if has_l2
            sub_l2 = sortrows_by_method(T_l2(T_l2.point_set_name == ps, :), method_order);
            fprintf('\n  ||L_n f - f||_{L^2}:\n');
            print_hyper_error_row_block(sub_l2, func_cols);
        end
        fprintf('\n  ||L_n f - f||_{L^infty}:\n');
        print_hyper_error_row_block(sub_linf, func_cols);
    end
    fprintf('\n');
end

function print_hyper_error_row_block(T, func_cols)
    fprintf('  %-6s', 'method');
    for k = 1:numel(func_cols)
        fprintf('  %12s', char(func_cols{k}));
    end
    fprintf('\n');

    for i = 1:height(T)
        fprintf('  %-6s', char(T.method(i)));
        for k = 1:numel(func_cols)
            fprintf('  %12s', fmt_hyper_error(T{i, func_cols{k}}));
        end
        fprintf('\n');
    end
end

function s = fmt_hyper_error(x)
    if isempty(x) || ~isfinite(x)
        s = '         NaN';
    else
        s = sprintf('%12.4e', x);
    end
end

function T = sortrows_by_method(T, method_order)
    [~, rank] = ismember(string(T.method), method_order);
    rank(rank == 0) = numel(method_order) + 1;
    [~, perm] = sort(rank);
    T = T(perm, :);
end

function T = build_paper_weight_statistics_table(meta, quads, cfg)
    n = numel(quads);
    point = strings(n, 1);
    n_exact = zeros(n, 1);
    m = zeros(n, 1);
    quadrature = strings(n, 1);
    exactness = strings(n, 1);
    w_min = zeros(n, 1);
    w_max = zeros(n, 1);
    w_l1 = zeros(n, 1);
    w_var = zeros(n, 1);
    w_pos = zeros(n, 1);
    A = zeros(n, 1);
    B = zeros(n, 1);
    c = zeros(n, 1);
    eta = zeros(n, 1);
    N = zeros(n, 1);
    point_set_name = strings(n, 1);

    for i = 1:n
        q = quads{i};
        row = meta(i, :);
        method = char(row.method);
        N(i) = row.N;
        point_set_name(i) = row.point_set_name;
        m(i) = row.mz_n;
        point(i) = hyper_point_label(row.family);
        quadrature(i) = hyper_weight_table_method_label(method);
        exactness(i) = format_exactness(q.degree);
        n_exact(i) = hyper_exactness_n(method, row, q.degree);
        w_min(i) = q.min_weight;
        w_max(i) = q.max_weight;
        w_l1(i) = q.sum_abs_weights;
        w_var(i) = q.variance;
        w_pos(i) = q.num_positive_weights;
        mz = hyper_mz_from_quadrature(q, row);
        A(i) = mz.A;
        B(i) = mz.B;
        c(i) = mz.c;
        eta(i) = mz.eta;
    end

    T = table(point, n_exact, m, quadrature, exactness, w_min, w_max, w_l1, ...
        w_var, w_pos, A, B, c, eta, N, point_set_name);

    if isfield(cfg, 'methods') && ~isempty(cfg.methods)
        T = sort_paper_weight_table(T, cfg.methods);
    end
end

function export_hyper_weight_statistics_files(cfg, experiment)
    ok = string(experiment.metadata.status) == "success";
    ok = ok & cellfun(@(q) isa(q, 'Quadrature'), experiment.quadratures);
    meta = experiment.metadata(ok, :);
    quads = experiment.quadratures(ok);
    if isempty(quads)
        return;
    end
    T = build_paper_weight_statistics_table(meta, quads, cfg);
    writetable(T, hyper_table_file(cfg, 'weight_statistics'));
end

function print_hyper_weight_statistics_table(experiment, cfg)
    ok = string(experiment.metadata.status) == "success";
    meta = experiment.metadata(ok, :);
    quads = experiment.quadratures(ok);
    if isempty(quads)
        return;
    end

    T = build_paper_weight_statistics_table(meta, quads, cfg);
    fprintf('\n=== Weight statistics (hyperinterpolation) ===\n');
    fprintf('  n = exactness degree (n_+); m = MZ degree; ');
    fprintf('A,B,eta from L2 MZ inequality; c from L2 MZ condition.\n');

    % Fixed column widths (header and data must use the same widths).
    hdr = ['  %-6s %4s %4s %-12s %11s %11s %8s %10s %5s', ...
        ' %8s %8s %8s %8s\n'];
    row = ['  %-6s %4d %4d %-12s %11s %11s %8.2f %10.2e %5d', ...
        ' %8.4f %8.4f %8.4f %8.4f\n'];

    groups = unique(T.point, 'stable');
    for g = 1:numel(groups)
        sub = T(T.point == groups(g), :);
        if isempty(sub)
            continue;
        end
        fprintf('\n%s (N = %d, m = %d)\n', char(groups(g)), sub.N(1), sub.m(1));
        fprintf(hdr, 'Quad', 'n', 'm', 'Exact', 'min', 'max', '||w||_1', ...
            'var', 'pos', 'A', 'B', 'c', 'eta');
        for i = 1:height(sub)
            fprintf(row, ...
                char(sub.quadrature(i)), double(sub.n_exact(i)), double(sub.m(i)), ...
                char(sub.exactness(i)), ...
                fmt_weight_stat(sub.w_min(i)), fmt_weight_stat(sub.w_max(i)), ...
                double(sub.w_l1(i)), double(sub.w_var(i)), double(sub.w_pos(i)), ...
                double(sub.A(i)), double(sub.B(i)), double(sub.c(i)), double(sub.eta(i)));
        end
    end
    fprintf('\n');
end

function s = fmt_weight_stat(x)
    if ~isfinite(x)
        s = sprintf('%11s', 'NaN');
    else
        s = sprintf('%11.2e', x);
    end
end

function s = hyper_point_label(family)
    switch lower(string(family))
        case "halton"
            s = "Halton";
        case "magsat"
            s = "MAGSAT";
        otherwise
            s = string(family);
    end
end

function s = hyper_weight_table_method_label(method)
    switch string(method)
        case "Vor"
            s = "Vor";
        case "L2p"
            s = "l2+";
        case "Dopt"
            s = "D-opt";
        case "Spec"
            s = "Spec";
        otherwise
            s = string(method);
    end
end

function n = hyper_exactness_n(method, meta_row, degree)
    switch string(method)
        case "Vor"
            n = 0;
        case "L2p"
            if ismember('l2p_n_plus', meta_row.Properties.VariableNames) ...
                    && isfinite(meta_row.l2p_n_plus(1))
                n = meta_row.l2p_n_plus(1);
            elseif isnumeric(degree) && isscalar(degree)
                n = degree;
            else
                n = NaN;
            end
        case {"Dopt", "Spec"}
            if isnumeric(degree) && numel(degree) == 2
                n = degree(1);
            elseif ismember('recovery_L', meta_row.Properties.VariableNames)
                n = meta_row.recovery_L(1);
            else
                n = NaN;
            end
        otherwise
            n = NaN;
    end
end

function mz = hyper_mz_from_quadrature(q, meta_row)
    mz = struct('A', NaN, 'B', NaN, 'c', NaN, 'eta', NaN);
    if isprop(q, 'c') && ~isempty(q.c) && isfinite(q.c) ...
            && isprop(q, 'A') && ~isempty(q.A) && isfinite(q.A)
        mz.A = q.A;
        mz.B = q.B;
        mz.c = q.c;
        mz.eta = q.eta;
        return;
    end
    % Legacy Quadrature / metadata: A_prime,B_prime = inequality; B = condition.
    if isprop(q, 'A') && ~isempty(q.A) && isfinite(q.A)
        mz.A = q.A;
        mz.B = q.B;
        mz.eta = q.eta;
    end
    if ~isempty(meta_row)
        vn = meta_row.Properties.VariableNames;
        if ismember('c', vn) && isfinite(meta_row.c(1))
            mz.A = meta_row.A(1);
            mz.B = meta_row.B(1);
            mz.c = meta_row.c(1);
            mz.eta = meta_row.eta(1);
        elseif ismember('A_prime', vn) && isfinite(meta_row.A_prime(1))
            mz.A = meta_row.A_prime(1);
            mz.B = meta_row.B_prime(1);
            mz.c = meta_row.B(1);
            mz.eta = meta_row.eta(1);
        end
    end
end

function diag = hyper_add_optional_mz_fields(diag, mz)
    fields = {'c1_lower', 'c1_status', 'c12_lower', 'c12_status'};
    for k = 1:numel(fields)
        f = fields{k};
        if isfield(mz, f)
            diag.(f) = mz.(f);
        end
    end
end

function mz = hyper_mz_from_cache_row(hit)
    vn = hit.Properties.VariableNames;
    if ismember('c', vn) && isfinite(hit.c(1))
        mz.A = hit.A(1);
        mz.B = hit.B(1);
        mz.c = hit.c(1);
        mz.eta = hit.eta(1);
        return;
    end
    if ismember('A_prime', vn) && isfinite(hit.A_prime(1))
        mz.A = hit.A_prime(1);
        mz.B = hit.B_prime(1);
        mz.c = hit.B(1);
        mz.eta = hit.eta(1);
        return;
    end
    mz.A = hit.A(1);
    mz.B = hit.B(1);
    mz.c = NaN;
    mz.eta = hit.eta(1);
end

function T = sort_paper_weight_table(T, method_order)
    rank = zeros(height(T), 1);
    for i = 1:height(T)
        switch string(T.quadrature(i))
            case "Vor"
                key = "Vor";
            case "l2+"
                key = "L2p";
            case "D-opt"
                key = "Dopt";
            case "Spec"
                key = "Spec";
            otherwise
                key = T.quadrature(i);
        end
        idx = find(string(method_order) == key, 1);
        if isempty(idx)
            idx = numel(method_order) + 1;
        end
        rank(i) = idx;
    end
    point_rank = zeros(height(T), 1);
    points = unique(T.point, 'stable');
    for i = 1:height(T)
        point_rank(i) = find(points == T.point(i), 1);
    end
    [~, perm] = sortrows([point_rank, rank]);
    T = T(perm, :);
end

function s = format_exactness(deg)
    if isnumeric(deg) && numel(deg) == 2
        s = sprintf('(%d, %d)', deg(1), deg(2));
    elseif isnumeric(deg) && isscalar(deg)
        s = sprintf('%d', deg);
    else
        s = string(deg);
    end
end

%% Local functions — comparison figures
function export_hyper_comparison_figures(cfg, experiment, accuracy)
    if ~isfile(cfg.input.validation_mat)
        warning('numerical_hyperinterpolation:NoValidationPlotMesh', ...
            'validation.mat missing; skip comparison figures.');
        return;
    end
    v = load(cfg.input.validation_mat, 'x', 'y', 'z', 'tri');
    if ~isfield(v, 'tri')
        warning('numerical_hyperinterpolation:NoTri', ...
            'validation.mat has no tri; skip comparison figures.');
        return;
    end

    ok = string(experiment.metadata.status) == "success";
    meta = experiment.metadata(ok, :);
    quads = experiment.quadratures(ok);
    func_names = accuracy.func_names;
    plot_names = hyper_plot_legend_labels(cfg.methods);

    for fidx = 1:numel(func_names)
        fname = func_names{fidx};
        fh = load_test_function(fname);

        fam_list = unique(meta.family);
        for fam_idx = 1:numel(fam_list)
            family = fam_list(fam_idx);
            sub = meta(meta.family == family, :);
            if isempty(sub)
                continue;
            end
            point_set_name = char(sub.point_set_name(1));
            hyper_L = cfg.degrees.(char(family)).hyper_L;

            method_order = cfg.methods;
            q_list = cell(numel(method_order), 1);
            res = cell(numel(method_order), 1);
            err = cell(numel(method_order), 1);
            names = cell(numel(method_order), 1);
            n_found = 0;

            for i = 1:numel(method_order)
                mth = method_order{i};
                idx = find(string(experiment.metadata.method) == string(mth) ...
                    & string(experiment.metadata.point_set_name) == string(point_set_name) ...
                    & string(experiment.metadata.status) == "success", 1);
                if isempty(idx)
                    continue;
                end
                n_found = n_found + 1;
                q_list{n_found} = experiment.quadratures{idx};
                names{n_found} = plot_names{i};
                [res{n_found}, err{n_found}] = hyperinterpolation(fh, q_list{n_found}, hyper_L);
            end
            q_list = q_list(1:n_found);
            res = res(1:n_found);
            err = err(1:n_found);
            names = names(1:n_found);
            if n_found == 0
                continue;
            end

            export_one_comparison_panel(cfg, fname, char(family), point_set_name, ...
                fh, v.x, v.y, v.z, v.tri, names, res, err);
        end
    end
end

function export_one_comparison_panel(cfg, func_name, family, point_set_name, ...
        func_handle, x, y, z, tri, names, res, err)
    n = numel(names);
    f_exact = func_handle(x, y, z);
    all_res = cell2mat(cellfun(@(r) r(:), res, 'UniformOutput', false));
    f_clim = [min([f_exact(:); all_res(:)]), max([f_exact(:); all_res(:)])];

    e_clim = resolve_hyper_error_clim(err, cfg);

    fig = figure('Position', [200, 200, 400 * (n + 1) + 40, 800], 'Color', 'w', 'Visible', 'off');
    t = tiledlayout(2, n + 1, 'TileSpacing', 'loose', 'Padding', 'loose');
    t.OuterPosition(3) = 0.93;

    ax1 = nexttile(t);
    plot_function_on_sphere(func_handle, x, y, z, 'tri', tri, 'text', 'Ground Truth', ...
        'Clim', f_clim, 'Slim', f_clim, 'FontSize', cfg.comparison_label_font_size);
    colormap(ax1, turbo);

    for i = 1:n
        ax = nexttile(t);
        plot_function_on_sphere(res{i}, x, y, z, 'tri', tri, 'text', names{i}, ...
            'Clim', f_clim, 'Slim', f_clim, 'FontSize', cfg.comparison_label_font_size);
        colormap(ax, turbo);
        if i == n
            place_hyper_colorbar(ax, 'Function Value', cfg);
        end
    end

    nexttile(t);
    axis off;

    for i = 1:n
        ax = nexttile(t);
        plot_function_on_sphere(err{i}, x, y, z, 'tri', tri, 'Clim', e_clim);
        colormap(ax, turbo);
        ax.ColorScale = 'log';
        if i == n
            place_hyper_colorbar(ax, 'Absolute Error', cfg, e_clim);
        end
    end

    out_path = experiment_figure_path(cfg, 'comparison', func_name, point_set_name);
    exportgraphics(fig, out_path, 'Resolution', cfg.figure_resolution);
    close(fig);
    fprintf('Exported comparison figure: %s\n', out_path);
end

function place_hyper_colorbar(ax, label, cfg, e_clim)
%PLACE_HYPER_COLORBAR  Colorbar just outside the rightmost panel.
%
%   Optional e_clim applies shared log-error tick styling (>= 4 ticks).
    gap = 0.01;
    if nargin >= 3 && isfield(cfg, 'colorbar_gap') && isfinite(cfg.colorbar_gap)
        gap = cfg.colorbar_gap;
    end
    cb = colorbar(ax, 'Location', 'eastoutside');
    cb.Label.String = label;
    cb.Label.Interpreter = 'latex';
    tick_font = [];
    if nargin >= 3 && isfield(cfg, 'comparison_colorbar_font_size')
        tick_font = cfg.comparison_colorbar_font_size;
        cb.FontSize = tick_font;
    elseif nargin >= 3 && isfield(cfg, 'font_size')
        tick_font = cfg.font_size;
        cb.FontSize = tick_font;
    end
    if nargin >= 3 && isfield(cfg, 'comparison_colorbar_label_font_size')
        cb.Label.FontSize = cfg.comparison_colorbar_label_font_size;
    elseif nargin >= 3 && isfield(cfg, 'label_font_size')
        cb.Label.FontSize = cfg.label_font_size;
    end
    if nargin >= 4 && ~isempty(e_clim)
        style_sphere_log_error_colorbar(cb, e_clim, tick_font);
    end
    drawnow;
    pos = cb.Position;
    pos(1) = min(pos(1) + gap, 0.96);
    cb.Position = pos;
end

function e_clim = resolve_hyper_error_clim(err, cfg)
%RESOLVE_HYPER_ERROR_CLIM  Shared log colour limits for error comparison panels.
%
%   Floor (default max_method_min): raise above the global minimum so strong
%   baselines do not compress the scale for D-opt / Spec.
%
%   Plot floor: after rounding down to 10^{-x}, shift up by
%   cfg.error_clim_floor_decade_shift decades (default +1 -> use 10^{-x+1}).
%
%   Ceiling: use the true error maximum (optionally p95) with modest headroom
%   instead of rounding up to the next power of ten.

    all_e = cell2mat(cellfun(@(e) e(:), err, 'UniformOutput', false));
    pos_e = all_e(isfinite(all_e) & all_e > 0);

    method_mins = NaN(numel(err), 1);
    method_p95 = NaN(numel(err), 1);
    for i = 1:numel(err)
        ei = err{i}(:);
        pos = ei(isfinite(ei) & ei > 0);
        if ~isempty(pos)
            method_mins(i) = min(pos);
            method_p95(i) = quantile(pos, 0.95);
        end
    end

    floor_mode = 'max_method_min';
    if isfield(cfg, 'error_clim_floor_mode') && strlength(string(cfg.error_clim_floor_mode)) > 0
        floor_mode = char(cfg.error_clim_floor_mode);
    end

    switch floor_mode
        case 'global_min'
            if isempty(pos_e)
                min_e = 1e-16;
            else
                min_e = min(pos_e);
            end
        case 'max_method_min'
            valid_mins = method_mins(isfinite(method_mins));
            if isempty(valid_mins)
                min_e = 1e-16;
            else
                min_e = max(valid_mins);
            end
        otherwise
            error('numerical_hyperinterpolation:InvalidErrorClim', ...
                'Unknown cfg.error_clim_floor_mode: %s', floor_mode);
    end

    ceiling_mode = 'max';
    if isfield(cfg, 'error_clim_ceiling_mode') && strlength(string(cfg.error_clim_ceiling_mode)) > 0
        ceiling_mode = char(cfg.error_clim_ceiling_mode);
    end

    max_cap = 1;
    if isfield(cfg, 'error_clim_max') && isfinite(cfg.error_clim_max) && cfg.error_clim_max > 0
        max_cap = cfg.error_clim_max;
    end

    headroom = 1.08;
    if isfield(cfg, 'error_clim_headroom') && isfinite(cfg.error_clim_headroom) && cfg.error_clim_headroom > 1
        headroom = cfg.error_clim_headroom;
    end

    if isempty(pos_e)
        max_e = max_cap;
    else
        switch ceiling_mode
            case 'max'
                max_e = max(pos_e);
            case 'p95'
                valid_p95 = method_p95(isfinite(method_p95));
                if isempty(valid_p95)
                    max_e = quantile(pos_e, 0.95);
                else
                    max_e = max(valid_p95);
                end
            otherwise
                error('numerical_hyperinterpolation:InvalidErrorClim', ...
                    'Unknown cfg.error_clim_ceiling_mode: %s', ceiling_mode);
        end
        max_e = min(max_e * headroom, max_cap);
    end

    min_decades = 2;
    if isfield(cfg, 'error_clim_min_decades') && isfinite(cfg.error_clim_min_decades) ...
            && cfg.error_clim_min_decades > 0
        min_decades = cfg.error_clim_min_decades;
    end

    if ~isfinite(min_e) || min_e <= 0
        min_e = 1e-16;
    end
    if max_e <= min_e
        max_e = min(min_e * 10^min_decades, max_cap);
    end

    ref_min = min_e;
    if max_e > ref_min
        ref_min = min(ref_min, max_e / 10^min_decades);
    end

    floor_shift = 1;
    if isfield(cfg, 'error_clim_floor_decade_shift') ...
            && isfinite(cfg.error_clim_floor_decade_shift)
        floor_shift = cfg.error_clim_floor_decade_shift;
    end

    switch floor_mode
        case 'global_min'
            e_lo = 10^floor(log10(ref_min));
            if floor_shift < 0
                e_lo = e_lo * 10^floor_shift;
            end
        case 'max_method_min'
            e_lo = 10^floor(log10(ref_min));
            if floor_shift ~= 0
                e_lo = e_lo * 10^floor_shift;
            end
        otherwise
            error('numerical_hyperinterpolation:InvalidErrorClim', ...
                'Unknown cfg.error_clim_floor_mode: %s', floor_mode);
    end

    e_hi = max_e;
    if e_hi <= e_lo
        e_hi = e_lo * 10^min_decades;
    end
    e_clim = [e_lo, e_hi];
end

function labels = hyper_plot_legend_labels(methods)
    labels = cell(size(methods));
    for i = 1:numel(methods)
        switch methods{i}
            case 'Vor'
                labels{i} = 'Vor';
            case 'L2p'
                labels{i} = '$\ell_2^{+}$';
            case 'Dopt'
                labels{i} = '$D$-opt';
            case 'Spec'
                labels{i} = 'Spec';
            otherwise
                labels{i} = methods{i};
        end
    end
end

%% Local functions — metadata / cache
function T = init_hyper_metadata_table()
    T = struct2table(struct( ...
        'case_id', {}, 'method', {}, 'family', {}, 'point_set_name', {}, 'N', {}, ...
        'recovery_L', {}, 'mz_n', {}, 'hyper_L', {}, 'l2p_n_plus', {}, ...
        'A', {}, 'B', {}, 'c', {}, 'eta', {}, ...
        'd_opt_lambda', {}, 'spec_regularizer', {}, 'spec_lambda', {}, ...
        'status', {}, 'error_msg', {}, 'cpu_time', {}, 'started_at', {}, 'finished_at', {}));
end

function T = init_hyper_w_cache_table()
    T = struct2table(struct( ...
        'method', {}, 'family', {}, 'N', {}, 'point_set_name', {}, ...
        'recovery_L', {}, 'mz_n', {}, 'l2p_n_plus', {}, ...
        'd_opt_lambda', {}, 'spec_regularizer', {}, 'spec_lambda', {}, ...
        'A', {}, 'B', {}, 'c', {}, 'eta', {}, ...
        'exactness', {}, 'weights', {}, 'updated_at', {}));
end

function tf = should_skip_hyper_case(metadata, run_mode, method, point_set_name, deg, cfg)
    if strcmp(run_mode, 'recompute') || strcmp(run_mode, 'recompute_specific')
        tf = false;
        return;
    end
    if isempty(metadata)
        tf = false;
        return;
    end
    mask = string(metadata.method) == string(method) ...
        & string(metadata.point_set_name) == string(point_set_name) ...
        & metadata.mz_n == deg.mz_n ...
        & string(metadata.status) == "success";
    if strcmp(method, 'L2p')
        tf = any(mask);
        return;
    end
    mask = mask & metadata.recovery_L == deg.recovery_L ...
        & abs(metadata.d_opt_lambda - cfg.d_optimal.lambda) < 1e-12 ...
        & strcmp(string(metadata.spec_regularizer), string(cfg.spectral.regularizer)) ...
        & abs(metadata.spec_lambda - cfg.spectral.lambda) < 1e-12;
    tf = any(mask);
end

function experiment = upsert_hyper_row(experiment, method, family, point_set_name, N, ...
        deg, status, error_msg, started_at, finished_at, cpu_time, qobj, diag_out, cfg)
    if nargin < 12
        cfg = struct('d_optimal', struct('lambda', NaN), ...
            'spectral', struct('regularizer', '', 'lambda', NaN));
    end
    mask = string(experiment.metadata.method) == string(method) ...
        & string(experiment.metadata.point_set_name) == string(point_set_name);
    if any(mask)
        keep = ~mask;
        experiment.metadata = experiment.metadata(keep, :);
        experiment.quadratures = experiment.quadratures(keep);
        experiment.diagnostics = experiment.diagnostics(keep);
    end

    A = NaN; B = NaN; c = NaN; eta = NaN;
    if isfield(diag_out, 'A')
        A = diag_out.A;
        B = diag_out.B;
        if isfield(diag_out, 'c')
            c = diag_out.c;
        end
        eta = diag_out.eta;
    end

    l2p_n_plus = NaN;
    if isfield(diag_out, 'n_plus')
        l2p_n_plus = diag_out.n_plus;
    end

    case_id = height(experiment.metadata) + 1;
    if isempty(experiment.metadata)
        vn = {'case_id', 'method', 'family', 'point_set_name', 'N', ...
            'recovery_L', 'mz_n', 'hyper_L', 'l2p_n_plus', ...
            'A', 'B', 'c', 'eta', ...
            'd_opt_lambda', 'spec_regularizer', 'spec_lambda', 'status', 'error_msg', ...
            'cpu_time', 'started_at', 'finished_at'};
    else
        vn = experiment.metadata.Properties.VariableNames;
    end
    row = table( ...
        case_id, string(method), string(family), string(point_set_name), N, ...
        deg.recovery_L, deg.mz_n, deg.hyper_L, l2p_n_plus, ...
        A, B, c, eta, cfg.d_optimal.lambda, string(cfg.spectral.regularizer), ...
        cfg.spectral.lambda, string(status), string(error_msg), cpu_time, ...
        started_at, finished_at, 'VariableNames', vn);
    experiment.metadata = [experiment.metadata; row];
    experiment.quadratures{end+1, 1} = qobj;
    experiment.diagnostics{end+1, 1} = diag_out;
end

function hit = lookup_hyper_w_cache(w_cache, method, point_set_name, deg, cfg)
    hit = [];
    if isempty(w_cache)
        return;
    end
    mask = string(w_cache.method) == string(method) ...
        & string(w_cache.point_set_name) == string(point_set_name) ...
        & w_cache.mz_n == deg.mz_n;
    if ~strcmp(method, 'L2p')
        mask = mask & w_cache.recovery_L == deg.recovery_L ...
            & abs(w_cache.d_opt_lambda - cfg.d_optimal.lambda) < 1e-12 ...
            & strcmp(string(w_cache.spec_regularizer), string(cfg.spectral.regularizer)) ...
            & abs(w_cache.spec_lambda - cfg.spectral.lambda) < 1e-12;
    end
    if any(mask)
        hit = w_cache(find(mask, 1, 'first'), :);
    end
end

function w_cache = store_hyper_w_cache(w_cache, method, point_set_name, family, N, deg, cfg, w, diag)
    l2p_n_plus = NaN;
    if isfield(diag, 'n_plus')
        l2p_n_plus = diag.n_plus;
    end
    if isempty(w_cache)
        wvn = init_hyper_w_cache_table().Properties.VariableNames;
    else
        wvn = w_cache.Properties.VariableNames;
    end
    row = table( ...
        string(method), string(family), N, string(point_set_name), ...
        deg.recovery_L, deg.mz_n, l2p_n_plus, ...
        cfg.d_optimal.lambda, string(cfg.spectral.regularizer), cfg.spectral.lambda, ...
        diag.A, diag.B, diag.c, diag.eta, ...
        string(format_exactness(diag.exactness)), {w(:)}, datetime('now'), ...
        'VariableNames', wvn);

    mask = string(w_cache.method) == string(method) ...
        & string(w_cache.point_set_name) == string(point_set_name) ...
        & w_cache.mz_n == deg.mz_n;
    if strcmp(method, 'L2p')
        mask = mask & isfinite(w_cache.l2p_n_plus) & w_cache.l2p_n_plus == l2p_n_plus;
    else
        mask = mask & w_cache.recovery_L == deg.recovery_L;
    end
    if isempty(w_cache) || ~any(mask)
        w_cache = [w_cache; row]; %#ok<AGROW>
    else
        w_cache(find(mask, 1, 'first'), :) = row;
    end
end

function [ok, x, y, z, err_msg] = safe_load_points_xyz(point_set_name)
    ok = false;
    x = []; y = []; z = [];
    err_msg = '';
    try
        [x, y, z] = load_point_set(point_set_name);
        ok = true;
    catch ME
        err_msg = ME.message;
    end
end

function log_hyper_quadrature_summary(method, diag_out, qobj, cpu_time)
%LOG_HYPER_QUADRATURE_SUMMARY  High-precision MZ / weight diagnostics.

fprintf(' eta=%.6e', diag_out.eta);
if isfield(diag_out, 'A') && isfield(diag_out, 'B')
    fprintf(' (A=%.12g, B=%.12g)', diag_out.A, diag_out.B);
end
if isfield(diag_out, 'c') && isfinite(diag_out.c)
    fprintf(' (c=%.12g)', diag_out.c);
end
if ~isempty(qobj)
    fprintf(', w=[%.6e,%.6e]', qobj.min_weight, qobj.max_weight);
    fprintf(', pos=%d/%d', qobj.num_positive_weights, qobj.num_points);
end

switch method
    case 'Dopt'
        if isfield(diag_out, 'd_optimal') && isfield(diag_out.d_optimal, 'status')
            fprintf(', newton=%s', char(diag_out.d_optimal.status));
        end
    case 'Spec'
        if isfield(diag_out, 'spectral')
            s = diag_out.spectral;
            if isfield(s, 'eta')
                fprintf(', spec_eta=%.6e', s.eta);
            end
            if isfield(s, 'min_eig') && isfield(s, 'max_eig')
                fprintf(' (spec_eig=[%.12g,%.12g])', s.min_eig, s.max_eig);
            end
            if isfield(s, 'status')
                fprintf(', spec=%s', char(s.status));
            end
            if isfield(s, 'iterations_outer')
                fprintf(', outer=%d', s.iterations_outer);
            end
        end
end

fprintf(', %.2fs\n', cpu_time);
end

function path = hyper_table_file(cfg, stem)
    path = fullfile(cfg.output.tables, ...
        [char(cfg.experiment_slug), '_', char(stem), '.csv']);
end
