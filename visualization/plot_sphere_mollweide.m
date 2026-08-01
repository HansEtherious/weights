function out = plot_sphere_mollweide(varargin)
%PLOT_SPHERE_MOLLWEIDE  Scalar field on S^2 in Mollweide projection.
%
%   plot_sphere_mollweide(f)
%   plot_sphere_mollweide(x, y, z, values)
%   plot_sphere_mollweide(..., 'Name', Value)
%   ax = plot_sphere_mollweide(...)
%   out = plot_sphere_mollweide(...)   % struct with ax, cb, hm fields
%
%   Function-handle fields are sampled on hyperinterpolation/validation.mat
%   (~50,000 equal-partition nodes), then interpolated to the Mollweide grid.
%
% Name-Value options
%   'Parent'          : axes handle (default: new axes in current figure)
%   'Caption'         : panel caption, e.g. 'Exact solution' (default '')
%   'FigureLabel'     : prefix, e.g. 'Fig.~1' -> 'Fig.~1 Exact solution'
%   'Clim'            : color limits [cmin cmax] (default: data range)
%   'Colormap'        : colormap name or matrix (default 'jet')
%   'GridResolution'  : [n_lon, n_lat] display grid (default [360, 180])
%   'ValidationFile'  : path to validation.mat (default hyperinterpolation/validation.mat)
%   'ShowColorbar'    : logical (default true)
%   'ColorbarTicks'   : tick vector (default automatic)
%   'FontSize'        : caption / colorbar font size (default 11)
%   'BackgroundColor' : axes / NaN color (default 'w')
%   'ColorScale'      : 'linear' (default) | 'log'
%   'AspectRatio'     : plot-box [width height] (default [3 2])
%   'CaptionYOffset'  : normalized caption y (default -0.06)
%   'ViewTiltDeg'     : rotate field about x before sampling (default 0)
%   'ViewAzimuthDeg'  : rotate field about z before sampling (default 0)
%
% Outputs
%   out.ax : axes handle (when nargout >= 1)
%   out    : struct with ax, cb, hm fields (when struct output requested)

if nargin == 0
    error('plot_sphere_mollweide:NotEnoughInputs', ...
        'Provide a function handle f(x,y,z) or arrays (x, y, z, values).');
end

if isa(varargin{1}, 'function_handle')
    f = varargin{1};
    x = [];
    y = [];
    z = [];
    values = [];
    opt_args = varargin(2:end);
elseif nargin >= 4 && isnumeric(varargin{1})
    x = varargin{1}(:);
    y = varargin{2}(:);
    z = varargin{3}(:);
    values = varargin{4}(:);
    f = [];
    opt_args = varargin(5:end);
else
    error('plot_sphere_mollweide:BadInput', ...
        'Use f(x,y,z) or (x, y, z, values).');
end

p = inputParser;
p.addParameter('Parent', [], @(h) isempty(h) || isgraphics(h, 'axes'));
p.addParameter('Caption', '', @(s) ischar(s) || isstring(s));
p.addParameter('FigureLabel', '', @(s) ischar(s) || isstring(s));
p.addParameter('Clim', [], @(v) isempty(v) || (isnumeric(v) && numel(v) == 2));
p.addParameter('Colormap', 'turbo', @(c) ischar(c) || isstring(c) || isnumeric(c));
p.addParameter('GridResolution', [360, 180], @(v) isnumeric(v) && numel(v) == 2);
p.addParameter('ValidationFile', '', @(s) ischar(s) || isstring(s));
p.addParameter('ShowColorbar', true, @islogical);
p.addParameter('ColorbarTicks', [], @isnumeric);
p.addParameter('FontSize', 11, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('BackgroundColor', 'w', @(c) ischar(c) || isstring(c) || isnumeric(c));
p.addParameter('ColorScale', 'linear', @(s) any(strcmpi(string(s), ["linear", "log"])));
p.addParameter('AspectRatio', [3, 2], @(v) isnumeric(v) && numel(v) == 2 && all(v > 0));
p.addParameter('CaptionYOffset', -0.06, @(x) isnumeric(x) && isscalar(x));
p.addParameter('ViewTiltDeg', 0, @(x) isnumeric(x) && isscalar(x));
p.addParameter('ViewAzimuthDeg', 0, @(x) isnumeric(x) && isscalar(x));
p.parse(opt_args{:});
opt = p.Results;

n_lon = max(2, round(opt.GridResolution(1)));
n_lat = max(2, round(opt.GridResolution(2)));
[lam, phi, Xm, Ym] = sphere_mollweide_grid(n_lon, n_lat);

if ~isempty(f)
    val_args = {'ViewTiltDeg', opt.ViewTiltDeg, 'ViewAzimuthDeg', opt.ViewAzimuthDeg};
    if strlength(string(opt.ValidationFile)) > 0
        val_args = [val_args, {'ValidationFile', char(opt.ValidationFile)}]; %#ok<AGROW>
    end
    [xv, yv, zv, ~, ok_val] = load_sphere_validation_nodes(val_args{:});
    if ~ok_val
        if strlength(string(opt.ValidationFile)) > 0
            val_path = char(opt.ValidationFile);
        else
            val_path = 'hyperinterpolation/validation.mat';
        end
        error('plot_sphere_mollweide:MissingValidation', ...
            'Validation nodes not found: %s', val_path);
    end
    vf = f(xv, yv, zv);
    [lam_s, phi_s, ~] = cart2sph(xv, yv, zv);
    if strcmpi(char(opt.ColorScale), 'log')
        vf = max(vf(:), eps);
        vf = log10(vf);
        F = scatteredInterpolant(lam_s, phi_s, vf, 'natural', 'linear');
        zq = 10.^F(lam, phi);
    else
        F = scatteredInterpolant(lam_s, phi_s, vf(:), 'natural', 'linear');
        zq = F(lam, phi);
    end
else
    if numel(x) ~= numel(y) || numel(x) ~= numel(z) || numel(x) ~= numel(values)
        error('plot_sphere_mollweide:SizeMismatch', ...
            'x, y, z, and values must have the same length.');
    end
    [lam_s, phi_s] = cart2sph(x, y, z);
    F = scatteredInterpolant(lam_s, phi_s, values, 'natural', 'none');
    zq = F(lam, phi);
end
zq = reshape(zq, size(Xm));

if isempty(opt.Clim)
    finite = zq(isfinite(zq));
    if isempty(finite)
        c_lim = [0, 1];
    else
        c_lim = [min(finite), max(finite)];
    end
else
    c_lim = opt.Clim(:)';
end
if c_lim(2) <= c_lim(1)
    c_lim(2) = c_lim(1) + eps;
end
if strcmpi(char(opt.ColorScale), 'log')
    c_lim(1) = max(c_lim(1), eps);
    zq = max(zq, c_lim(1));
end

if isempty(opt.Parent) || ~isgraphics(opt.Parent, 'axes')
    ax = gca;
    if isempty(ax) || ~isgraphics(ax)
        ax = axes('Parent', gcf);
    end
else
    ax = opt.Parent;
    axes(ax); %#ok<LAXES>
end

hold(ax, 'off');
hm = pcolor(ax, Xm, Ym, zq);
set(hm, 'EdgeColor', 'none', 'FaceColor', 'flat');
shading(ax, 'flat');
colormap(ax, resolve_mollweide_colormap(opt.Colormap));
clim(ax, c_lim);
if strcmpi(char(opt.ColorScale), 'log')
    ax.ColorScale = 'log';
end
set(ax, 'Color', opt.BackgroundColor, 'XColor', 'none', 'YColor', 'none', ...
    'Box', 'off', 'TickLength', [0, 0]);
mollweide_axis_limits(ax);
apply_mollweide_panel_aspect(ax, opt.AspectRatio);
axis(ax, 'off');

caption = compose_mollweide_caption(opt.FigureLabel, opt.Caption);
if strlength(caption) > 0
    text(ax, 0.5, opt.CaptionYOffset, caption, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', opt.FontSize, 'FontName', 'Times New Roman', ...
        'Interpreter', 'latex');
end

cb = [];
if opt.ShowColorbar
    cb = colorbar(ax, 'Location', 'southoutside');
    cb.FontSize = opt.FontSize;
    cb.FontName = 'Times New Roman';
    if ~isempty(opt.ColorbarTicks)
        cb.Ticks = opt.ColorbarTicks;
    end
    drawnow;
    pos = cb.Position;
    pos(2) = max(pos(2), 0.02);
    pos(3) = min(pos(3), 0.75);
    cb.Position = pos;
end

if nargout >= 1
    out = struct('ax', ax, 'cb', cb, 'hm', hm, 'clim', c_lim);
end

end

function mollweide_axis_limits(ax)
x_lim = 2 * sqrt(2) * 1.02;
y_lim = sqrt(2) * 1.02;
xlim(ax, [-x_lim, x_lim]);
ylim(ax, [-y_lim, y_lim]);
daspect(ax, [1, 1, 1]);
end

function apply_mollweide_panel_aspect(ax, aspect_wh)
pbaspect(ax, [aspect_wh(1), aspect_wh(2), 1]);
set(ax, 'LooseInset', max(get(ax, 'LooseInset'), 0.01));
end

function cmap = resolve_mollweide_colormap(spec)
if isnumeric(spec)
    cmap = spec;
elseif strlength(string(spec)) == 0
    cmap = turbo(256);
else
    name = char(spec);
    if strcmpi(name, 'turbo')
        cmap = turbo(256);
    else
        cmap = feval(name, 256);
    end
end
end

function caption = compose_mollweide_caption(fig_label, caption_text)
fig_label = strtrim(string(fig_label));
caption_text = strtrim(string(caption_text));
if strlength(fig_label) > 0 && strlength(caption_text) > 0
    caption = fig_label + " " + caption_text;
elseif strlength(fig_label) > 0
    caption = fig_label;
else
    caption = caption_text;
end
caption = char(caption);
end
