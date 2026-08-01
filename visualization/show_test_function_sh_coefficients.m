%SHOW_TEST_FUNCTION_SH_COEFFICIENTS  SH coefficient pyramids for Renka benchmarks.
%
%   run('visualization/show_test_function_sh_coefficients.m')
%
%   Computes spherical harmonic coefficients of franke and renka2 via
%   compute_sh_coefficients, then renders |coeff| pyramids with plot_sh_residuals.
%
% Notes
%   Run init once per session before executing.
%
% Outputs
%   numerical_experiments/results/test_function_sh_coefficients/
%     test_function_sh_coefficients.mat, franke_sh_coeffs.png, renka2_sh_coeffs.png

clearvars; close all; clc;

%% Configuration
cfg.test_functions = {'franke', 'renka2'};
cfg.max_degree = 128;              % maximum SH degree L in Y_L
cfg.quadrature_L = 400;            % longitude / latitude quadrature resolution
cfg.log_limits = [-14, 1];         % color scale 10^min .. 10^max (|coeff|)
cfg.font_size = 16;
cfg.export_figures = true;
cfg.figure_resolution = 300;
cfg.save_results = true;

root = fileparts(fileparts(mfilename('fullpath')));
out_dir = fullfile(root, 'numerical_experiments', 'results', 'test_function_sh_coefficients');
if cfg.export_figures || cfg.save_results
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end
end

fprintf('Test-function spherical harmonic coefficients\n');
fprintf('  functions   : %s\n', strjoin(cfg.test_functions, ', '));
fprintf('  max degree  : %d  (%d coefficients)\n', ...
    cfg.max_degree, (cfg.max_degree + 1)^2);
fprintf('  quadrature  : L = %d\n\n', cfg.quadrature_L);

results = struct('config', cfg, 'generated_at', datetime('now'), 'cases', struct());
figs = struct();

for k = 1:numel(cfg.test_functions)
    name = cfg.test_functions{k};
    fh = str2func(name);
    fprintf('Computing %s ...\n', name);
    tic;
    coeff = compute_sh_coefficients(fh, cfg.max_degree, cfg.quadrature_L);
    elapsed = toc;
    fprintf('  done in %.1f s, ||coeff||_2 = %.4e, |c_{0,0}| = %.4e\n', ...
        elapsed, norm(coeff), abs(coeff(1)));

    fig = plot_sh_residuals(coeff, cfg.log_limits, cfg.font_size);
    fig.Name = sprintf('%s SH coefficients', name);

    tag = matlab.lang.makeValidName(name);
    results.cases.(tag) = struct( ...
        'name', name, ...
        'coeff', coeff, ...
        'max_degree', cfg.max_degree, ...
        'l2_norm', norm(coeff), ...
        'c00_abs', abs(coeff(1)));

    if cfg.export_figures
        fig_path = fullfile(out_dir, [name, '_sh_coeffs.png']);
        exportgraphics(fig, fig_path, 'Resolution', cfg.figure_resolution);
        figs.(tag) = fig_path;
        fprintf('  exported   : %s\n', fig_path);
    end
    close(fig);
end

results.figures = figs;
if cfg.save_results
    mat_path = fullfile(out_dir, 'test_function_sh_coefficients.mat');
    save(mat_path, 'results', '-v7.3');
    fprintf('\nSaved coefficients: %s\n', mat_path);
end

fprintf('\nDone.\n');
