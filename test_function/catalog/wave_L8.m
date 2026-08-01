function res = wave_L8(x, y, z)
%WAVE_L8  Plane wave cos(8 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(8, [1; 2; 3] / sqrt(14), x, y, z);
end
