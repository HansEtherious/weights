function [g_reg, H_reg] = regularizer_grad_hess(x, reg, lambda, d)
%REGULARIZER_GRAD_HESS Gradient/Hessian of lambda * R(w) for collocation.
%
%   reg    : 'none' | 'l2' | 'vorIII'
%   lambda : regularization coefficient (>= 0)
%   d      : positive reference weights for vorIII (length numel(x))

switch string(reg)
    case "none"
        g_reg = zeros(numel(x), 1);
        H_reg = zeros(numel(x));
    case "l2"
        g_reg = 2 * lambda * x;
        H_reg = 2 * lambda * eye(numel(x));
    case "vorIII"
        r = (x - d) ./ d;
        g_reg = 2 * lambda * r;
        H_reg = 2 * lambda * diag(1 ./ d);
    otherwise
        error('regularizer_grad_hess:UnknownRegularizer', ...
            'Unknown regularizer "%s". Use none|l2|vorIII.', reg);
end
end
