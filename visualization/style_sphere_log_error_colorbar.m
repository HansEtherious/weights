function style_sphere_log_error_colorbar(cb, e_clim, font_size)
%STYLE_SPHERE_LOG_ERROR_COLORBAR  Log-scale ticks with LaTeX $10^n$ labels.
%
%   style_sphere_log_error_colorbar(cb, e_clim)
%   style_sphere_log_error_colorbar(cb, e_clim, font_size)
%
% Inputs
%   cb        : colorbar handle
%   e_clim    : [e_lo, e_hi] positive error limits
%   font_size : tick-label font size (default 11)
%
% Notes
%   Always places at least 4 ticks spanning [e_lo, e_hi] (log-spaced if
%   decade-aligned ticks would be too sparse).

if nargin < 3 || isempty(font_size)
    font_size = 11;
end

e_lo = e_clim(1);
e_hi = e_clim(2);
if ~isfinite(e_lo) || ~isfinite(e_hi) || e_lo <= 0 || e_hi <= e_lo
    return;
end

cb.Limits = e_clim;

log_lo = log10(e_lo);
log_hi = log10(e_hi);
log_span = log_hi - log_lo;
min_ticks = 4;
max_ticks = 6;

if log_span >= 3
    exp_step = 1;
elseif log_span >= 1.5
    exp_step = 0.5;
elseif log_span >= 0.75
    exp_step = 0.25;
else
    exp_step = max(log_span / (min_ticks - 1), 0.05);
end

p_lo = floor(log_lo / exp_step) * exp_step;
p_hi = ceil(log_hi / exp_step) * exp_step;
exponents = p_lo:exp_step:p_hi;
while numel(exponents) > max_ticks
    if exp_step >= 1
        exp_step = exp_step + 1;
    else
        exp_step = exp_step * 2;
    end
    p_lo = floor(log_lo / exp_step) * exp_step;
    p_hi = ceil(log_hi / exp_step) * exp_step;
    exponents = p_lo:exp_step:p_hi;
end

if numel(exponents) < min_ticks
    exponents = linspace(log_lo, log_hi, min_ticks);
end

ticks = 10.^exponents;
ticks = unique(ticks(ticks >= e_lo * (1 - 1e-12) & ticks <= e_hi * (1 + 1e-12)));
if numel(ticks) < min_ticks
    ticks = logspace(log_lo, log_hi, min_ticks);
end

labels = cell(1, numel(ticks));
for k = 1:numel(ticks)
    p = log10(ticks(k));
    if abs(p - round(p)) < 1e-9
        labels{k} = sprintf('$10^{%d}$', round(p));
    else
        labels{k} = sprintf('$10^{%.1f}$', p);
    end
end

cb.Ticks = ticks;
cb.TickLabels = labels;
cb.TickLabelInterpreter = 'latex';
cb.FontSize = font_size;
cb.FontName = 'Times New Roman';

end
