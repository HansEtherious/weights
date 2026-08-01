function norms = hyperinterpolation_error_norms(err)
%HYPERINTERPOLATION_ERROR_NORMS  Discrete L^2 and L^infty error norms on S^2.
%
%   norms = hyperinterpolation_error_norms(err)
%
%   The L^2 norm uses quadrature weights w_j = 4*pi/M on M equal-partition
%   validation nodes.
%
% Inputs
%   err : column vector of pointwise absolute errors on an equal-area
%         validation partition (e.g. hyperinterpolation/validation.mat)
%
% Outputs
%   norms.l2   : sqrt((4*pi/M) * sum(err.^2))
%   norms.linf : max(err)

err = err(:);
if isempty(err)
    norms.l2 = NaN;
    norms.linf = NaN;
    return;
end

m = numel(err);
norms.l2 = sqrt((4*pi / m) * sum(err.^2));
norms.linf = max(err);

end
