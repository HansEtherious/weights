function figs = plot_mz_hierarchy_lines(T, cfg)
%PLOT_MZ_HIERARCHY_LINES  One line plot per rule of MZ constants vs degree n.
%
%   figs = plot_mz_hierarchy_lines(T, cfg)
%
%   T is the long table produced by mz_tdesign_hierarchy with columns
%   rule, n, polya, c1, C, c2. For each rule a single figure is drawn with
%   four colored/marked series (Polya, L^1, L^1--L^2, L^2), with padded
%   limits and sparse value labels at marker locations.
%
% Inputs
%   T   : long table or path to CSV from mz_tdesign_hierarchy
%   cfg : export and styling configuration
%
% Outputs
%   figs : struct array with rule, figure, and path fields

if ischar(T) || isstring(T)
    T = readtable(T);
end
T = normalize_hierarchy_rule_names(T);
cfg = hierarchy_plot_defaults(cfg);

if isfield(cfg, 'rules')
    rules = string(cfg.rules);
else
    rules = unique(string(T.rule), 'stable');
end

series_names = {'polya', 'c1', 'c2', 'C'};
series_colors = {cfg.colors.polya, cfg.colors.c1, cfg.colors.c2, cfg.colors.C};
series_markers = hierarchy_series_markers(cfg, series_names);
series_labels = {'$M$ (Polya)', '$c_1$ ($L^1$ MZ)', '$c_2$ ($L^2$ MZ)', '$C$ ($L^1$--$L^2$ MZ)'};

figs = struct('rule', {}, 'figure', {}, 'path', {});

for ir = 1:numel(rules)
    rule = rules(ir);
    S = T(string(T.rule) == rule, :);
    if isempty(S)
        continue;
    end
    S = sortrows(S, 'n');

    fig = figure('Color', 'w', 'Units', 'inches', 'Position', cfg.fig_pos);
    ax = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    % More markers than before; value labels are sparser (see label_step below).
    marker_step = max(1, ceil(height(S) / cfg.markers_per_line));

    handles = gobjects(0);
    labels = {};
    all_y = [];
    use_log = ismember(char(rule), cellstr(string(cfg.log_y_rules)));
    for k = 1:numel(series_names)
        [h, yk] = plot_if_present(ax, S, series_names{k}, series_colors{k}, ...
            series_markers{k}, marker_step, cfg, use_log);
        if ~isempty(h)
            handles(end + 1) = h; %#ok<AGROW>
            labels{end + 1} = series_labels{k}; %#ok<AGROW>
            all_y = [all_y; yk(:)]; %#ok<AGROW>
        end
    end

    % Thin dashed power-law trend fits y ~ 1 + b*sqrt(n) for growing series.
    if ismember(char(rule), cellstr(string(cfg.trend_rules)))
        for k = 1:numel(cfg.trend_series)
            sname = cfg.trend_series{k};
            ci = find(strcmp(series_names, sname), 1);
            scolor = series_colors{ci};
            [ht, lt] = plot_sqrt_trend(ax, S, sname, scolor, cfg, use_log);
            if ~isempty(ht)
                handles(end + 1) = ht; %#ok<AGROW>
                labels{end + 1} = lt;  %#ok<AGROW>
            end
        end
    end

    style_hierarchy_axes(ax, cfg);
    if use_log
        set(ax, 'YScale', 'log');
    end
    pad_axis_limits(ax, S.n, all_y, cfg.pad_frac, use_log);
    xlabel(ax, 'Sequence index $n$', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    ylabel(ax, 'MZ constants', 'Interpreter', 'latex', 'FontSize', cfg.label_font_size);
    % Titles are intentionally omitted; captions are added in the paper.
    if ismember(char(rule), cellstr(string(cfg.annotate_rules)))
        for k = 1:numel(cfg.annotate_series)
            sname = char(cfg.annotate_series{k});
            ci = find(strcmp(series_names, sname), 1);
            if isempty(ci)
                continue;
            end
            annotate_series_values(ax, S, sname, marker_step, cfg.labels_per_line, ...
                hierarchy_label_color(cfg, sname), ci, cfg, char(rule));
        end
    end
    if ~isempty(handles)
        legend_location = 'best';
        legend_columns = 1;
        switch char(rule)
            case 'q1'
                legend_location = 'northeast';
            case 'q2'
                legend_location = 'northwest';
            case 'q3'
                legend_location = 'none';
                legend_columns = 2;
        end
        leg = legend(ax, handles, labels, 'Location', legend_location, ...
            'Interpreter', 'latex', 'FontSize', cfg.legend_font_size, ...
            'NumColumns', legend_columns, 'Box', 'off');
        nudge_hierarchy_legend(leg, char(rule), cfg);
    end
    hold(ax, 'off');

    try
        ax.Toolbar.Visible = 'off';   % avoid "axes toolbar" export warning
    catch
    end

    out_path = "";
    if isfield(cfg, 'export_figures') && cfg.export_figures
        out_path = string(experiment_figure_path(cfg, char(rule)));
        exportgraphics(fig, out_path, 'Resolution', cfg.figure_resolution);
    end
    figs(end + 1) = struct('rule', rule, 'figure', fig, 'path', out_path); %#ok<AGROW>
end
end

function [h, y] = plot_if_present(ax, T, name, color, marker, marker_step, cfg, use_log)
h = gobjects(0);
y = [];
if nargin < 8
    use_log = false;
end
if ~ismember(name, T.Properties.VariableNames) || isempty(T)
    return;
end
yv = T.(name);
mask = isfinite(yv);
if use_log
    mask = mask & yv > 0;
end
if ~any(mask)
    return;
end
xm = T.n(mask);
y = yv(mask);
marker_idx = hierarchy_marker_indices(numel(xm), marker_step);
plot_args = {'-', ...
    'Color', color, ...
    'LineWidth', cfg.line_width, ...
    'Marker', marker, ...
    'MarkerIndices', marker_idx, ...
    'MarkerSize', cfg.marker_size, ...
    'MarkerFaceColor', color, ...
    'MarkerEdgeColor', 'w'};
if use_log
    h = semilogy(ax, xm, y, plot_args{:});
else
    h = plot(ax, xm, y, plot_args{:});
end
end

function [h, label] = plot_sqrt_trend(ax, T, name, color, cfg, use_log)
%PLOT_SQRT_TREND  Overlay a thin dashed fit y = 1 + b*sqrt(n) for series NAME.
h = gobjects(0);
label = '';
if nargin < 6
    use_log = strcmpi(get(ax, 'YScale'), 'log');
end
if ~ismember(name, T.Properties.VariableNames) || isempty(T)
    return;
end
yv = T.(name);
mask = isfinite(yv);
if use_log
    mask = mask & yv > 0;
end
if nnz(mask) < 2
    return;
end
xm = double(T.n(mask));
ym = double(yv(mask));
% One-parameter model anchored at 1: y - 1 = b*sqrt(n)  =>  b = LS slope.
b = (sqrt(xm)) \ (ym - 1);
nn = linspace(min(xm), max(xm), 200);
yy = 1 + b * sqrt(nn);
if use_log
    h = semilogy(ax, nn, yy, '--', 'Color', color, 'LineWidth', cfg.trend_line_width);
else
    h = plot(ax, nn, yy, '--', 'Color', color, 'LineWidth', cfg.trend_line_width);
end
sym = name;
switch name
    case 'c1', sym = 'c_1';
    case 'c2', sym = 'c_2';
end
label = sprintf('$1 + %.2f\\sqrt{n}$', b);
end

function annotate_series_values(ax, T, name, marker_step, labels_per_line, color, series_index, cfg, rule)
if nargin < 9
    rule = '';
end
if ~ismember(name, T.Properties.VariableNames) || isempty(T)
    return;
end
yv = T.(name);
mask = isfinite(yv);
if strcmpi(get(ax, 'YScale'), 'log')
    mask = mask & yv > 0;
end
if ~any(mask)
    return;
end
xm = T.n(mask);
ym = yv(mask);
marker_idx = hierarchy_marker_indices(numel(xm), marker_step);
label_stride = max(1, ceil(numel(marker_idx) / labels_per_line));
idx = marker_idx(1:label_stride:end);
if hierarchy_skip_first_label(rule, cfg) && ~strcmp(name, 'C')
    idx = idx(idx > marker_idx(1));
end
if isempty(idx)
    return;
end
is_log = strcmpi(get(ax, 'YScale'), 'log');
yl = ylim(ax);
for k = 1:numel(idx)
    j = idx(k);
    slot = hierarchy_label_slot(name, series_index, rule, k);
    dy = 0.028 * (yl(2) - yl(1)) * abs(slot);
    factor = 10^(0.04 * abs(slot));
    if slot >= 0
        if is_log
            ypos = ym(j) * factor;
        else
            ypos = ym(j) + dy;
        end
        valign = 'bottom';
    else
        if is_log
            ypos = ym(j) / factor;
        else
            ypos = ym(j) - dy;
        end
        valign = 'top';
    end
    text(ax, xm(j), ypos, format_hierarchy_value(ym(j)), ...
        'Color', color, ...
        'FontSize', cfg.point_label_font_size, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', valign, ...
        'Clipping', 'off', ...
        'Interpreter', 'latex');
end
end

function idx = hierarchy_marker_indices(n_points, marker_step)
% Do not force the final point: when the sweep length is not divisible by the
% marker spacing, forcing the endpoint can place the last two markers too close.
idx = 1:marker_step:n_points;
if isempty(idx)
    idx = n_points;
end
end

function slot = hierarchy_label_slot(name, series_index, rule, label_index)
if nargin < 3
    rule = '';
end
if nargin < 4
    label_index = 1;
end
name = char(name);
rule = char(rule);
if strcmp(rule, 'q2') && strcmp(name, 'C')
    if label_index == 1
        slot = 1.0;
    else
        slot = -1.0;
    end
    return;
end
if strcmp(rule, 'q2') && strcmp(name, 'c1')
    slot = 1.0;
    return;
end
if strcmp(rule, 'q3') && strcmp(name, 'c2')
    slot = 1.4;
    return;
end
switch name
    case 'C'
        slot = -1.0;
    otherwise
        offset_slots = [-1.0, -0.6, 0.6, 1.0];
        slot = offset_slots(1 + mod(series_index - 1, numel(offset_slots)));
end
end

function label = format_hierarchy_value(y)
label = sprintf('%.2f', y);
end

function pad_axis_limits(ax, x_vals, y_vals, pad_frac, is_log)
x_fin = x_vals(isfinite(x_vals));
if is_log
    y_fin = y_vals(isfinite(y_vals) & y_vals > 0);
else
    y_fin = y_vals(isfinite(y_vals));
end
if isempty(x_fin) || isempty(y_fin)
    return;
end
x_min = min(x_fin); x_max = max(x_fin);
y_min = min(y_fin); y_max = max(y_fin);
dx = max(x_max - x_min, eps) * pad_frac;
xlim(ax, [x_min - dx, x_max + dx]);
if is_log
    log_y = log10([y_min, y_max]);
    dly = max(diff(log_y), eps) * pad_frac;
    ylim(ax, 10 .^ [log_y(1) - dly, log_y(2) + dly]);
else
    dy = max(y_max - y_min, eps) * pad_frac;
    y_lo = y_min - dy;
    if y_min >= 0 && y_lo < 0
        y_lo = 0;                % keep a clean zero baseline for positive data
    end
    ylim(ax, [y_lo, y_max + dy]);
end
end

function cfg = hierarchy_plot_defaults(cfg)
if ~isfield(cfg, 'fig_pos')
    cfg.fig_pos = [2, 2, 12, 4];
end
if ~isfield(cfg, 'figure_resolution')
    cfg.figure_resolution = 300;
end
if ~isfield(cfg, 'export_figures')
    cfg.export_figures = true;
end
if ~isfield(cfg, 'export_fig_format')
    cfg.export_fig_format = 'png';
end
if ~isfield(cfg, 'line_width')
    cfg.line_width = 1.4;
end
if ~isfield(cfg, 'marker_size')
    cfg.marker_size = 6;
end
if ~isfield(cfg, 'axes_line_width')
    cfg.axes_line_width = 1.2;
end
if ~isfield(cfg, 'markers_per_line')
    cfg.markers_per_line = inf; % mark every available data point
end
if ~isfield(cfg, 'labels_per_line')
    cfg.labels_per_line = 12;
end
if ~isfield(cfg, 'q1_legend_y_shift')
    cfg.q1_legend_y_shift = 0.08;
end
if ~isfield(cfg, 'q3_legend_y_shift')
    cfg.q3_legend_y_shift = 0.18;
end
if ~isfield(cfg, 'label_skip_first_rules')
    cfg.label_skip_first_rules = {'q2'};
end
if ~isfield(cfg, 'pad_frac')
    cfg.pad_frac = 0.05;
end
if ~isfield(cfg, 'annotate_rules')
    cfg.annotate_rules = {'q1', 'q2', 'q3'};
end
if ~isfield(cfg, 'annotate_series')
    cfg.annotate_series = {'polya', 'c1', 'c2', 'C'};
end
if ~isfield(cfg, 'log_y_rules')
    cfg.log_y_rules = {'q2', 'q3'};
end
if ~isfield(cfg, 'trend_rules')
    cfg.trend_rules = {'q3'};
end
if ~isfield(cfg, 'trend_series')
    cfg.trend_series = {'c1', 'c2'};
end
if ~isfield(cfg, 'trend_line_width')
    cfg.trend_line_width = 1.2;
end
if ~isfield(cfg, 'font_size')
    cfg.font_size = 15;
end
if ~isfield(cfg, 'label_font_size')
    cfg.label_font_size = 17;
end
if ~isfield(cfg, 'legend_font_size')
    cfg.legend_font_size = 14;
end
if ~isfield(cfg, 'point_label_font_size')
    cfg.point_label_font_size = 10;
end
if ~isfield(cfg, 'colors')
    cfg.colors = struct();
end
if ~isfield(cfg.colors, 'polya')
    cfg.colors.polya = [0.5, 0.5, 0.5];
end
if ~isfield(cfg.colors, 'c1')
    cfg.colors.c1 = [0, 0.447, 0.741];
end
if ~isfield(cfg.colors, 'C')
    cfg.colors.C = [0.850, 0.325, 0.098];
end
if ~isfield(cfg.colors, 'c2')
    cfg.colors.c2 = [0.466, 0.674, 0.188];
end
if ~isfield(cfg.colors, 'c2_label')
    cfg.colors.c2_label = [0.25, 0.45, 0.10];   % darker green for legible labels
end
if ~isfield(cfg.colors, 'c1_label')
    cfg.colors.c1_label = [0.0, 0.30, 0.55];    % darker blue for legible labels
end
cfg = experiment_figure_fonts(cfg);
end

function markers = hierarchy_series_markers(cfg, series_names)
defaults = struct('polya', 'o', 'c1', 's', 'c2', '^', 'C', 'd');
if isfield(cfg, 'markers')
    marker_cfg = cfg.markers;
else
    marker_cfg = struct();
end
markers = cell(size(series_names));
for k = 1:numel(series_names)
    name = series_names{k};
    if isfield(marker_cfg, name)
        markers{k} = marker_cfg.(name);
    else
        markers{k} = defaults.(name);
    end
end
end

function color = hierarchy_label_color(cfg, name)
field = [name, '_label'];
if isfield(cfg.colors, field)
    color = cfg.colors.(field);
elseif isfield(cfg.colors, name)
    color = cfg.colors.(name);
else
    color = [0, 0, 0];
end
end

function T = normalize_hierarchy_rule_names(T)
% Map legacy export names (bench, q1, q3) to paper names (q1, q2, q3).
orig = string(T.rule);
if ~any(orig == "bench")
    return;
end
new_rules = orig;
new_rules(orig == "bench") = "q1";
new_rules(orig == "q1") = "q2";
T.rule = new_rules;
end

function style_hierarchy_axes(ax, cfg)
style_experiment_axes(ax, cfg);
set(ax, 'LineWidth', cfg.axes_line_width);
grid(ax, 'off');
end

function tf = hierarchy_skip_first_label(rule, cfg)
tf = false;
if ~isfield(cfg, 'label_skip_first_rules') || isempty(cfg.label_skip_first_rules)
    return;
end
tf = ismember(char(rule), cellstr(string(cfg.label_skip_first_rules)));
end

function nudge_hierarchy_legend(leg, rule, cfg)
drawnow;
leg.Units = 'normalized';
pos = leg.Position;
switch rule
    case 'q1'
        pos(2) = max(0.05, pos(2) - cfg.q1_legend_y_shift);
    case 'q3'
        pos(1) = 0.5 - pos(3) / 2;
        pos(2) = 0.5 - pos(4) / 2 + cfg.q3_legend_y_shift;
end
leg.Position = pos;
end
