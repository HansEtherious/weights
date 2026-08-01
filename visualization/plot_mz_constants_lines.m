function fig = plot_mz_constants_lines(T, cfg, varargin)
%PLOT_MZ_CONSTANTS_LINES  Plot MZ constants from a long sweep table.
%
%   fig = plot_mz_constants_lines(T, cfg)
%   fig = plot_mz_constants_lines(T, cfg, 'Family', 'halton', 'Method', 'Vor')
%
% Inputs
%   T   : long table from mz_constants_sweep (columns family, method, N, ...)
%   cfg : figure styling struct
%
% Name-Value options
%   'Family' : filter to one point-set family (default: all)
%   'Method' : filter to one quadrature method (default: all)
%   'Panel'  : 'l2' | 'eta' | 'l1' | 'l12' (default 'l2')
%
% Outputs
%   fig : figure handle
p = inputParser;
p.FunctionName = 'plot_mz_constants_lines';
addParameter(p, 'Family', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Method', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Panel', 'l2', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
opts = p.Results;

S = T;
if strlength(string(opts.Family)) > 0 && ismember('family', S.Properties.VariableNames)
    S = S(string(S.family) == string(opts.Family), :);
end
if strlength(string(opts.Method)) > 0 && ismember('method', S.Properties.VariableNames)
    S = S(string(S.method) == string(opts.Method), :);
end
S = sortrows(S, 'N');

fig = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos);
ax = axes(fig); %#ok<LAXES>
hold(ax, 'on');

panel = lower(string(opts.Panel));
switch panel
    case "l2"
        [handles, legend_entries] = plot_series(ax, S, ...
            {'A', 'B', 'A_prime', 'B_prime'}, ...
            {'-', '-', '--', '--'}, ...
            {cfg.colors.blue, cfg.colors.orange, cfg.colors.blue, cfg.colors.orange}, ...
            {'$A$', '$B$', '$A''$', '$B''$'}, cfg);
        ylabel_text = 'L2 MZ constants';
    case "eta"
        [handles, legend_entries] = plot_series(ax, S, {'eta'}, {'-'}, ...
            {cfg.colors.purple}, {'$\eta$'}, cfg);
        set(ax, 'YScale', 'log');
        ylabel_text = '$\eta$';
    case "l1"
        [handles, legend_entries] = plot_series(ax, S, ...
            {'c1_lower'}, ...
            {'-'}, ...
            {cfg.colors.blue}, ...
            {'$c_1$'}, cfg);
        ylabel_text = 'L1 MZ constant';
    case {"l1_l2", "l12"}
        [handles, legend_entries] = plot_series(ax, S, ...
            {'c12_lower'}, ...
            {'-'}, ...
            {cfg.colors.blue}, ...
            {'$c_{12}$'}, cfg);
        ylabel_text = 'L1--L2 MZ constant';
    otherwise
        error('plot_mz_constants_lines:UnknownPanel', 'Unknown panel: %s', panel);
end

set(ax, 'XScale', 'log');
style_experiment_axes(ax, cfg);
xlabel(ax, '$N$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
ylabel(ax, ylabel_text, 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
if ~isempty(handles)
    legend(ax, handles, legend_entries, 'Location', 'best', ...
        'Interpreter', 'latex', 'FontSize', cfg.legend_font_size);
end
hold(ax, 'off');

end

function [handles, labels] = plot_series(ax, T, names, styles, colors, labels_in, cfg)
handles = gobjects(0);
labels = {};
for k = 1:numel(names)
    h = plot_if_present(ax, T, names{k}, styles{k}, colors{k}, cfg);
    if ~isempty(h)
        handles(end + 1) = h; %#ok<AGROW>
        labels{end + 1} = labels_in{k}; %#ok<AGROW>
    end
end
end

function h = plot_if_present(ax, T, name, style, color, cfg)
h = gobjects(0);
if ~ismember(name, T.Properties.VariableNames) || isempty(T)
    return;
end
y = T.(name);
mask = isfinite(y);
if ~any(mask)
    return;
end
h = plot(ax, T.N(mask), y(mask), style, ...
    'Color', color, ...
    'LineWidth', cfg.line_width, ...
    'Marker', 'o', ...
    'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', color, ...
    'MarkerEdgeColor', 'w');
end
