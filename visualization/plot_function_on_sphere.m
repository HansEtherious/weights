function ax = plot_function_on_sphere(func, x, y, z, varargin)
%PLOT_FUNCTION_ON_SPHERE  Deformed trisurf of a scalar field on the unit sphere.
%
%   ax = plot_function_on_sphere(func, x, y, z)
%   ax = plot_function_on_sphere(func, x, y, z, 'Name', Value, ...)
%
% Inputs
%   func : function handle f(x,y,z) or vector of values at (x, y, z)
%   x, y, z : unit-sphere node coordinates
%
% Name-Value options
%   'tri'         : triangle connectivity (default: convhull)
%   'text'        : LaTeX caption below the sphere (default '')
%   'Clim'        : color limits (default: data range)
%   'Slim'        : value range for radial deformation (default: data range)
%   'DeformScale' : radial deformation scale (default 0.3)
%   'FontSize'    : caption font size (default 14)
%
% Outputs
%   ax : axes handle
p = inputParser;
addParameter(p, 'tri', [], @(v) isnumeric(v) && size(v, 2) == 3);
addParameter(p, 'text', '', @(v) ischar(v) || isstring(v));
addParameter(p, 'Clim', [], @isnumeric); 
addParameter(p, 'Slim', [], @isnumeric); 
addParameter(p, 'DeformScale', 0.3, @isnumeric);
addParameter(p, 'FontSize', 14, @isnumeric);
parse(p, varargin{:});

tri = p.Results.tri;
plotText = p.Results.text;
caption_font_size = p.Results.FontSize;
c_lim = p.Results.Clim;
s_lim = p.Results.Slim;
scale = p.Results.DeformScale;

if isempty(tri)
    tri = convhull(x, y, z);
end

if isa(func, 'function_handle')
    f = func(x, y, z);
else
    f = func(:);
end

if isempty(s_lim)
    s_lim = [min(f), max(f)];
end

if s_lim(2) > s_lim(1) && scale > 0
    FS = 1 + (scale / (s_lim(2) - s_lim(1))) * (f - s_lim(1));
else
    FS = ones(size(f)); 
end

x = x .* FS;
y = y .* FS;
z = z .* FS;

trisurf(tri, x, y, z, f, ...
       'FaceColor', 'interp', ...
       'EdgeColor', 'none', ...
       'AmbientStrength', 0.5); 

ax = gca;
lighting gouraud;
camlight('right');
material dull;

view(39, 46);
axis equal off; 

% Lock limits for uniform sizing
bound = 1.35; 
xlim(ax, [-bound, bound]);
ylim(ax, [-bound, bound]);
zlim(ax, [-bound, bound]);

% Set zoom (Fixed Angle)
% 4.5 is a tight zoom. Increase to 5.0 if spheres feel too crowded.
ax.CameraViewAngleMode = 'manual';
ax.CameraViewAngle = 5; 
% ax.CameraViewAngle = 4.5; 

if ~isempty(c_lim)
    clim(ax, c_lim); 
end

if ~isempty(plotText)
    % Use text() instead of title() to place it BELOW the sphere
    % [0.5, -0.05] is centered horizontally (0.5) and just below the plot (-0.05)
    text(0.5, 0.18, plotText, ...
        'Units', 'normalized', ...
        'Interpreter', 'latex', ...
        'FontSize', caption_font_size, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top');
end

set(ax, 'FontSize', 10);
end