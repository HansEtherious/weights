function [w0, args] = pop_leading_weight_vector(varargin)
%POP_LEADING_WEIGHT_VECTOR  Peel optional initial weights from varargin.
%
%   If the first varargin entry is numeric (weight vector or []), it is
%   returned as w0 and removed from args. Otherwise w0 = [].

w0 = [];
args = varargin;
if isempty(args)
    return;
end
first = args{1};
if isnumeric(first)
    w0 = first(:);
    args = args(2:end);
end

end
