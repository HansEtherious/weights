function setup_cvx_solver(solver, varargin)
%SETUP_CVX_SOLVER  Select CVX solver and optional MOSEK parameters.
%
%   setup_cvx_solver(solver)
%   setup_cvx_solver(solver, 'Name', value, ...)
%
%   Idempotent within a MATLAB session — safe to call once at experiment start
%   or before each CVX solve. Prefer this over the deprecated
%   set_cvx_solver_once.
%
% Inputs
%   solver : CVX solver name, e.g. 'mosek'. Empty string is a no-op.
%
% Name-Value options
%   'MosekPresolve' : enable MOSEK presolve (default true).
%
% Notes
%   When MosekPresolve is false, sets MSK_IPAR_PRESOLVE_USE to
%   MSK_PRESOLVE_MODE_OFF (see MOSEK documentation).
%   Avoids CVX repeating "custom settings have been set for this solver"
%   by calling cvx_solver only when the active solver name changes.

if exist('cvx_solver', 'file') ~= 2
    return;
end
if strlength(string(solver)) == 0
    return;
end

persistent configured_key active_solver;

p = inputParser;
p.addParameter('MosekPresolve', true, @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});

solver_char = char(solver);
key = sprintf('%s:%d', lower(solver_char), p.Results.MosekPresolve);
if isequal(configured_key, key)
    return;
end

if ~isequal(active_solver, solver_char)
    cvx_solver(solver_char);
    active_solver = solver_char;
end

if ~strcmpi(solver_char, 'mosek')
    configured_key = key;
    return;
end

if exist('cvx_solver_settings', 'file') ~= 2
    if ~p.Results.MosekPresolve
        warning('setup_cvx_solver:NoCvxSettings', ...
            'cvx_solver_settings unavailable; cannot configure MOSEK presolve.');
    end
    configured_key = key;
    return;
end

if p.Results.MosekPresolve
    cvx_solver_settings('MSK_IPAR_PRESOLVE_USE', 'MSK_PRESOLVE_MODE_ON');
else
    cvx_solver_settings('MSK_IPAR_PRESOLVE_USE', 'MSK_PRESOLVE_MODE_OFF');
end

configured_key = key;

end
