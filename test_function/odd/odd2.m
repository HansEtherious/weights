function res = odd2(x, y, z)
%ODD2  Odd test function with arctan structure (integral zero on S^2).

res = x .* atan(y) ./ (1 + z.^2);

end
