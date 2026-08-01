function res = rational_a3(x, y, z)
%RATIONAL_A3  Rational 1/(a - n·x) with a=3, pole [1,1,2]/sqrt(6).
res = rational_pole(3, [1; 1; 2] / sqrt(6), x, y, z);
end
