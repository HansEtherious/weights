function res = wave_L13(x, y, z)
%WAVE_L13  Plane wave cos(13 * n·x), n = [1,2,3]/sqrt(14).
res = plane_wave(13, [1; 2; 3] / sqrt(14), x, y, z);
end
