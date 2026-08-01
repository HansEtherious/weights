function figs = plot_mz_constants_sweep(T, cfg)
%PLOT_MZ_CONSTANTS_SWEEP  Export standard MZ-constant sweep figures.
%
%   figs = plot_mz_constants_sweep(T, cfg)
%
% Inputs
%   T   : long table or path to CSV from mz_constants_sweep
%   cfg : export and styling configuration
%
% Outputs
%   figs : struct array with family, method, panel, figure, and path fields

if ischar(T) || isstring(T)
    T = readtable(T);
end

cfg = mz_plot_defaults(cfg);
families = unique(string(T.family), 'stable');
methods = unique(string(T.method), 'stable');
panels = ["l2", "eta", "l1", "l12"];
figs = struct('family', {}, 'method', {}, 'panel', {}, 'figure', {}, 'path', {});

for ifam = 1:numel(families)
    for imethod = 1:numel(methods)
        for ipanel = 1:numel(panels)
            panel = panels(ipanel);
            S = T(string(T.family) == families(ifam) & string(T.method) == methods(imethod), :);
            if isempty(S) || ~mz_panel_has_data(S, panel)
                continue;
            end
            fig = plot_mz_constants_lines(S, cfg, ...
                'Family', families(ifam), ...
                'Method', methods(imethod), ...
                'Panel', panel);
            out_path = "";
            if isfield(cfg, 'export_figures') && cfg.export_figures
                out_path = string(experiment_figure_path(cfg, char(panel), ...
                    char(families(ifam)), char(methods(imethod))));
                exportgraphics(fig, out_path, 'Resolution', cfg.figure_resolution);
            end
            figs(end + 1) = struct('family', families(ifam), ...
                'method', methods(imethod), ...
                'panel', panel, ...
                'figure', fig, ...
                'path', out_path); %#ok<AGROW>
        end
    end
end

end

function cfg = mz_plot_defaults(cfg)
if ~isfield(cfg, 'fig_pos')
    cfg.fig_pos = [2, 2, 6.2, 4.0];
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
    cfg.marker_size = 5;
end
if ~isfield(cfg, 'colors')
    cfg.colors = struct();
end
if ~isfield(cfg.colors, 'blue')
    cfg.colors.blue = [0, 0.447, 0.741];
end
if ~isfield(cfg.colors, 'orange')
    cfg.colors.orange = [0.850, 0.325, 0.098];
end
if ~isfield(cfg.colors, 'purple')
    cfg.colors.purple = [0.494, 0.184, 0.556];
end
if ~isfield(cfg.colors, 'gray')
    cfg.colors.gray = [0.5, 0.5, 0.5];
end
cfg = experiment_figure_fonts(cfg);
end

function tf = mz_panel_has_data(T, panel)
switch lower(string(panel))
    case "l2"
        cols = {'A', 'B', 'A_prime', 'B_prime'};
    case "eta"
        cols = {'eta'};
    case "l1"
        cols = {'c1_lower'};
    otherwise
        cols = {'c12_lower'};
end
tf = false;
for k = 1:numel(cols)
    if ismember(cols{k}, T.Properties.VariableNames) && any(isfinite(T.(cols{k})))
        tf = true;
        return;
    end
end
end
