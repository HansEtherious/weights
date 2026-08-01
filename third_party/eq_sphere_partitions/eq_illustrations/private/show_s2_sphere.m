function show_s2_sphere
%SHOW_S2_SPHERE Illustrate the unit sphere S^2
%
%Syntax
% show_s2_sphere

% Copyright 2004-2005 Paul Leopardi for the University of New South Wales.
% $Revision 1.10 $ $Date 2005-06-01 $
% Documentation files renamed
% $Revision 1.00 $ $Date 2005-02-12 $
%
% For licensing, see COPYING.
% For references, see AUTHORS.
% For revision history, see CHANGELOG.

[X,Y,Z] = sphere(90);
surf(X,Y,Z,zeros(size(Z)),...
     'FaceColor',[220,255,220]/255,'FaceLighting','gouraud',...
     'EdgeColor','none','SpecularStrength',0 )
%
%  l = light;
% l.Color = [1 1 1];
% l.Position = [1 0 1];
% material  dull

axis equal
grid off
axis off
%
%end function
