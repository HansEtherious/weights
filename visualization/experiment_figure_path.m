function out_path = experiment_figure_path(cfg, varargin)
%EXPERIMENT_FIGURE_PATH  Unique export path for experiment figures.
%
%   out_path = experiment_figure_path(cfg, part1, part2, ...)
%
%   Naming convention (flat figures/ folder):
%   {experiment_slug}__{part1}__{part2}__... .{ext}
%
%   Example:
%   experiment_figure_path(cfg, 'convergence', 'franke', 'halton')
%   -> .../figures/numerical_integration__convergence__franke__halton.png
%
% Inputs
%   cfg : struct with output.figures and experiment_slug; optional
%         export_fig_format (default 'png')
%   part1, part2, ... : slug tokens appended after experiment_slug
%
% Outputs
%   out_path : full path to the figure file
%
% See also
%   experiment_figure_slug, experiment_figure_file

if ~isfield(cfg, 'output') || ~isfield(cfg.output, 'figures')
    error('experiment_figure_path:MissingOutput', ...
        'cfg.output.figures is required.');
end
if ~isfield(cfg, 'experiment_slug') || strlength(string(cfg.experiment_slug)) == 0
    error('experiment_figure_path:MissingSlug', ...
        'cfg.experiment_slug is required (e.g. ''numerical_integration'').');
end

slug = experiment_figure_slug(cfg.experiment_slug, varargin{:});
out_path = experiment_figure_file(cfg, slug);
end
