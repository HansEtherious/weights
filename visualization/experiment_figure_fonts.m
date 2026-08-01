function cfg = experiment_figure_fonts(cfg)
%EXPERIMENT_FIGURE_FONTS  Default figure typography for numerical experiments.
%
%   cfg = experiment_figure_fonts()
%   cfg = experiment_figure_fonts(cfg)
%
% Inputs
%   cfg : optional struct; absent fields are filled with defaults
%
% Outputs
%   cfg : struct with font_size (12), label_font_size (14),
%         legend_font_size (11), annotation_font_size (10),
%         point_label_font_size (8)

if nargin < 1 || isempty(cfg)
    cfg = struct();
end

defaults = struct( ...
    'font_size', 12, ...
    'label_font_size', 14, ...
    'legend_font_size', 11, ...
    'annotation_font_size', 10, ...
    'point_label_font_size', 8);

names = fieldnames(defaults);
for k = 1:numel(names)
    name = names{k};
    if ~isfield(cfg, name) || isempty(cfg.(name))
        cfg.(name) = defaults.(name);
    end
end
end
