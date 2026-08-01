function res = odd3(x, y, z)
%ODD3  Odd test function with mixed transcendentals (integral zero on S^2).

res = (x .* sin(y) .* cosh(z) - y .* cos(x) .* sinh(z)) ./ sqrt(1 + x.^4 + y.^4);

end
