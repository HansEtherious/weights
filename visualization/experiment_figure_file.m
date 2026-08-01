function out_path = experiment_figure_file(cfg, slug)
%EXPERIMENT_FIGURE_FILE  Export path when the slug is already fully formed.
%
%   out_path = experiment_figure_file(cfg, slug)
%
% Inputs
%   cfg  : experiment config with cfg.output.figures and optional export_fig_format
%   slug : fully formed filename stem (no extension)
%
% Outputs
%   out_path : full path to the figure file
%
% See also
%   experiment_figure_path, experiment_figure_slug

if ~isfield(cfg, 'output') || ~isfield(cfg.output, 'figures')
    error('experiment_figure_file:MissingOutput', 'cfg.output.figures is required.');
end
ext = 'png';
if isfield(cfg, 'export_fig_format') && ~isempty(cfg.export_fig_format)
    ext = char(cfg.export_fig_format);
end
out_path = fullfile(cfg.output.figures, [char(slug), '.', ext]);
end
