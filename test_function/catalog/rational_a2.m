function res = rational_a2(x, y, z)
%RATIONAL_A2  Rational 1/(a - n·x) with a=2, pole [1,1,2]/sqrt(6).
res = rational_pole(2, [1; 1; 2] / sqrt(6), x, y, z);
end
