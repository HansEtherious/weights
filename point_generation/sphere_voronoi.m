function area = sphere_voronoi(x, y, z)
%SPHERE_VORONOI  Compute Voronoi weights on the unit sphere.
%
%   area = sphere_voronoi(x, y, z)
%
%   Interface routine that computes Voronoi weights for nodes on the unit
%   sphere, building upon the sphere_voronoi package written by John Burkardt
%   (https://people.sc.fsu.edu/~jburkardt/m_src/sphere_voronoi/sphere_voronoi.html).
%
% Inputs
%   x, y, z : Cartesian coordinates of spherical nodes (equal-length vectors
%             on or very close to the unit sphere).
%
% Outputs
%   area : Voronoi cell areas for each node (column vector); usable as
%          integration weights for sphere quadrature.

X = [x, y, z]; X = X';
n = size(X, 2);
[f_num, f] = sphere_delaunay(n, X);
v = voronoi_vertices(n, X, f_num, f);
[first, list] = voronoi_polygons(n, f_num, f);
area = voronoi_areas(n, first, length(list), list, X, n, v);

%% Unused Visualization Code for Voronoi Cells
% clf();
% hold on;
% 
% [sphere_x, sphere_y, sphere_z] = sphere(200);
% 
% colormap(bone(1024));
% surf(sphere_x, sphere_y, sphere_z, ...
%     'FaceAlpha', 0.2, ...
%     'FaceColor', 'interp', ...
%     'EdgeColor', 'none' ...
% )
% clim([-1 1]);
% 
% % Voronoi patches
% for i = 1 : n
%   n1 = first(i);
%   n2 = first(i+1) - 1;
%   j = list(n1:n2);
%   j = [ j; list(n1) ];
%   patch( ...
%     'XData', v(1,j), ...
%     'YData', v(2,j), ...
%     'ZData', v(3,j), ...
%     'FaceColor', 'none', ...
%     'EdgeColor', 'black' ...
%   );
% end
% scatter3(X(1,:), X(2,:), X(3,:), 20, '*', 'black');
% 
% offset = 0.03;
% for i = 1:size(X, 2)
%     pos = X(:,i) + offset * X(:,i) / norm(X(:,i));
%     text(pos(1), pos(2), pos(3), [num2str(i), ' [', num2str(area(i)), ']'], ...
%         'FontSize', 5, 'Color', 'black');
% end
% 
% axis equal tight;
% xlabel('X'); ylabel('Y'); zlabel('Z');
% grid on;
% view(40, 15);
% hold off;
end
