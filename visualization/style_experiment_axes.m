function style_experiment_axes(ax, cfg)
%STYLE_EXPERIMENT_AXES  Shared axis styling for experiment line/scatter plots.
%
%   style_experiment_axes(ax)
%   style_experiment_axes(ax, cfg)
%
% Inputs
%   ax  : axes handle
%   cfg : typography struct from experiment_figure_fonts (optional)
%
% See also
%   experiment_figure_fonts
if nargin < 2 || isempty(cfg)
    cfg = experiment_figure_fonts();
end
set(ax, ...
    'Box', 'on', ...
    'LineWidth', 0.8, ...
    'FontSize', cfg.font_size, ...
    'TickLabelInterpreter', 'latex', ...
    'Layer', 'top');
grid(ax, 'on');
end
