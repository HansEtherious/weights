function pad_semilogy_limits(ax, x_vals, pad_frac, varargin)
%PAD_SEMILOGY_LIMITS  Pad linear-x / log-y axes from data extent.
%
%   pad_semilogy_limits(ax, x, pad_frac, y1, y2, ...)
%
%   pad_frac is a fraction of the x-span and log-y span (same convention as
%   discrepancy_verification and numerical_integration axis padding).
%
% Inputs
%   ax       : axes handle
%   x_vals   : x data used to set x-limits
%   pad_frac : fractional padding on x and log-y spans
%   y1, y2, ... : y series whose finite values set the log-y limits

x_vals = x_vals(:);
y_all = [];
for k = 1:numel(varargin)
    y_all = [y_all; varargin{k}(:)]; %#ok<AGROW>
end

x_fin = x_vals(isfinite(x_vals));
y_fin = y_all(isfinite(y_all) & y_all > 0);
if isempty(x_fin) || isempty(y_fin)
    return;
end

x_min = min(x_fin);
x_max = max(x_fin);
y_min = min(y_fin);
y_max = max(y_fin);

dx = max(x_max - x_min, eps) * pad_frac;
log_y = log10([y_min, y_max]);
dy = max(diff(log_y), eps) * pad_frac;

xlim(ax, [x_min - dx, x_max + dx]);
ylim(ax, 10.^[log_y(1) - dy, log_y(2) + dy]);
end
