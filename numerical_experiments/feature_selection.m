%FEATURE_SELECTION  Bandlimited collocation harmonic-residual heatmaps.
%
% Collocates bandlimited cubature weights and plots |integration residuals|
% r_{l,k} on a degree-order pyramid for MAGSAT and spiral point sets, highlighting
% which spherical-harmonic modes are poorly integrated by each rule.
%
% Requirements
%   - point_set/magsat10443.mat, point_set/spiral10000.mat
%   - n_plus/n_plus_table.csv (build_n_plus_table)
%   - CVX + MOSEK (bandlimited solve only)
%
% Usage
%   init
%   build_n_plus_table()
%   run('numerical_experiments/feature_selection.m')
%
% Run control (cfg.run_mode): 'recompute' | 'resume'
%   - 'recompute' : solve bandlimited weights and refresh cached results
%   - 'resume'    : load feature_selection.mat and skip the CVX solves

clearvars; close all; clc;

%% Configuration
cfg.experiment_slug = 'feature_selection';
cfg.point_sets = {'magsat10443', 'spiral10000'};
cfg.fig_tags = {'magsat_l1', 'spiral_l1'};
cfg.gamma = 0.9;                    % L = ceil(gamma * sqrt(N))
cfg.bandlimited.p = 1;              % l1 on Gamma_s (Y_L w - b_L)
cfg.bandlimited.s = 2.5;            % Sobolev index in Gamma_s
cfg.bandlimited.lambda = 0.01;
cfg.bandlimited.regularizer = 'l2'; % R(w) = ||w||_2^2/2 (Euclidean l2 penalty)
cfg.cvx_solver = 'mosek';
cfg.log_limits = [-15, 1];
cfg.font_size = 16;                 % pyramid tick labels (override shared default)
cfg.run_mode = '';
cfg.export_figures = true;
cfg.figure_resolution = 300;
cfg.save_results = true;
cfg.verbosity = 1;

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', cfg.experiment_slug);
cfg.output.result_mat = fullfile(out_dir, 'feature_selection.mat');
cfg.output.figures = fullfile(out_dir, 'figures');
experiment_ensure_dirs({out_dir, cfg.output.figures});
cfg = experiment_figure_fonts(cfg);

fprintf('Feature selection of bandlimited collocation\n');
fprintf('  R(w)         : ||w||_2^2/2, lambda = %.2f\n', cfg.bandlimited.lambda);
fprintf('  gamma        : %.2f  (L = ceil(gamma*sqrt(N)))\n', cfg.gamma);
fprintf('  result MAT   : %s\n\n', cfg.output.result_mat);

run_mode = resolve_feature_selection_run_mode(cfg);

if strcmp(run_mode, 'recompute')
    setup_cvx_solver(cfg.cvx_solver);
    results = run_feature_selection_cases(cfg);
    if cfg.save_results
        save_feature_selection_results(cfg, results);
    end
else
    results = load_feature_selection_results(cfg);
    if cfg.verbosity >= 1
        fprintf('Loaded cached results from %s\n\n', cfg.output.result_mat);
    end
end

if cfg.export_figures
    results.figures = export_feature_selection_figures(cfg, results);
    if cfg.save_results
        save_feature_selection_results(cfg, results);
    end
end

fprintf('\nDone.\n');

%% Local functions
function run_mode = resolve_feature_selection_run_mode(cfg)
    if isfield(cfg, 'run_mode') && strlength(string(cfg.run_mode)) > 0
        run_mode = char(cfg.run_mode);
        if ~ismember(run_mode, {'recompute', 'resume'})
            error('feature_selection:InvalidRunMode', ...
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

function results = run_feature_selection_cases(cfg)
    results = struct('config', cfg, 'generated_at', datetime('now'), 'cases', struct());

    for ci = 1:numel(cfg.point_sets)
        point_set_name = cfg.point_sets{ci};
        tag = cfg.fig_tags{ci};
        case_name = matlab.lang.makeValidName(tag);

        [x, ~, ~] = load_point_set(point_set_name);
        N = numel(x);
        try
            n_plus = resolve_n_plus(point_set_name);
        catch
            n_plus = resolve_n_plus(point_set_name, true, true);
        end
        L = bl_recovery_degree(N, cfg.gamma, n_plus);

        fprintf('=== %s (N=%d, n_+=%d, L=%d) ===\n', point_set_name, N, n_plus, L);
        [w, out] = bandlimited(point_set_name, [n_plus, L], ...
            'p', cfg.bandlimited.p, ...
            's', cfg.bandlimited.s, ...
            'Lambda', cfg.bandlimited.lambda, ...
            'Regularizer', cfg.bandlimited.regularizer, ...
            'Solver', cfg.cvx_solver, ...
            'Quiet', true);
        fprintf('  CVX status : %s, ||w||_inf = %.4g\n', out.status, out.linf);

        res = compute_sh_residuals(point_set_name, w, L);
        results.cases.(case_name) = struct( ...
            'fig_tag', tag, ...
            'point_set_name', point_set_name, ...
            'N', N, 'n_plus', n_plus, 'L', L, ...
            'weights', w, 'residuals', res, 'diag', out);
    end
end

function results = load_feature_selection_results(cfg)
    if ~isfile(cfg.output.result_mat)
        error('feature_selection:MissingResults', ...
            'No saved results at %s', cfg.output.result_mat);
    end

    loaded = load(cfg.output.result_mat, 'results');
    if ~isfield(loaded, 'results') || ~isfield(loaded.results, 'cases')
        error('feature_selection:InvalidResults', ...
            'Saved results at %s are missing the cases field.', cfg.output.result_mat);
    end
    results = loaded.results;
end

function figs = export_feature_selection_figures(cfg, results)
    figs = struct();
    case_names = fieldnames(results.cases);

    for ci = 1:numel(case_names)
        case_data = results.cases.(case_names{ci});
        if isfield(case_data, 'fig_tag')
            tag = char(case_data.fig_tag);
        else
            tag = case_names{ci};
        end

        fig = plot_sh_residuals(case_data.residuals, cfg.log_limits, cfg.font_size);
        fig_path = fullfile(cfg.output.figures, [tag, '.png']);
        exportgraphics(fig, fig_path, 'Resolution', cfg.figure_resolution);
        close(fig);
        figs.(matlab.lang.makeValidName(tag)) = fig_path;
        fprintf('  Exported   : %s\n', fig_path);
    end
end

function save_feature_selection_results(cfg, results)
    save(cfg.output.result_mat, 'results', '-v7.3');
    fprintf('Saved results: %s\n', cfg.output.result_mat);
end

function L = bl_recovery_degree(N, gamma, n_plus)
    L = ceil(gamma * sqrt(N));
    if L <= n_plus
        L = n_plus + 1;
    end
end
