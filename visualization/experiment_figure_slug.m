function slug = experiment_figure_slug(varargin)
%EXPERIMENT_FIGURE_SLUG  Build a collision-free figure filename stem.
%
%   slug = experiment_figure_slug('numerical_integration', 'convergence', 'franke', 'halton')
%   -> 'numerical_integration__convergence__franke__halton'
%
% Inputs
%   varargin : tokens sanitized to lowercase snake_case and joined with '__'
%
% Outputs
%   slug : filename stem without extension
%
% See also
%   experiment_figure_path, experiment_figure_file

tokens = cell(1, numel(varargin));
for k = 1:numel(varargin)
    tokens{k} = sanitize_experiment_figure_token(varargin{k});
end
slug = strjoin(tokens, '__');
end

function token = sanitize_experiment_figure_token(value)
token = lower(strtrim(string(value)));
token = regexprep(token, '[^a-z0-9]+', '_');
token = regexprep(token, '_+', '_');
token = regexprep(token, '(^_|_$)', '');
if strlength(token) == 0
    token = "unnamed";
end
token = char(token);
end
