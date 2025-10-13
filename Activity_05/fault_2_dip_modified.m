% CERI 7104/8104 Data Analysis in Geophysics
%
%
% - analyze stratigraphic layer, displaced by normal fault
% - determine dip of normal fault from cross-section
%
% @author thgoebel, CERI U of Memphis
% Some comments added by Susana Delgado
% example from Trauth, Earth Sciences Recipes for Matlab, 3rd edtion
clear all
clf
%=======================1==================================================
%                  files and params
%==========================================================================
data_dir = "c:/Users/Suzzy/OneDrive/Documentos/CERI/Courses/Data_Analysis/Activity_05/";
file_in  = "normalfault.txt";

rotAng   = 23;  % Rotation angle (degrees) around Z axis
step = 1;       % desired grid step for interpolation
cd              % display current working directory
%=======================2==================================================
%                  load data, inspect data
%==========================================================================
XYZ = load(strcat(data_dir,file_in));
sprintf( '%s %.1f %.1f','range of topography:',min(XYZ(:,3)), max(XYZ(:,3)))

% move z to center
XYZ(:,1) = XYZ(:,1)-mean(XYZ(:,1));
XYZ(:,2) = XYZ(:,2)-mean(XYZ(:,2));

% Compute plot bounds from centered data
xmin = round(min(XYZ(:,1)))-5; xmax = round(max(XYZ(:,1)))+5;
ymin = round(min(XYZ(:,2)))-5; ymax = round(max(XYZ(:,2)))+5;

%=======================3==================================================
%                   rotation .   and interpolation
%==========================================================================
% Build regular grid
a_x = xmin:step:xmax;a_y = ymin:step:ymax;
[XX, YY] = meshgrid( a_x, a_y); 

% % interpolation: nearest, linear, natural, cubic, v4 (biharmonic spline)
ZZ = griddata( XYZ(:,1), XYZ(:,2), XYZ(:,3), XX, YY, 'v4');

%plot 3D surface
figure(1)
mesh( XX, YY, ZZ), view( 0, 70)      % Wireframe surface,view(0,90)

%--------------rotate 3D matrix------------

% Rotate the original points about the Z-axis
[XYZ_rot] = rot_Mz(rotAng, XYZ); 

% Re-interpolate rotated points onto the same (unrotated) grid
ZZ_rot = griddata( XYZ_rot(:,1), XYZ_rot(:,2), XYZ_rot(:,3), XX, YY, 'v4');

figure(2)
mesh( XX, YY, ZZ_rot), view( 0, 70) % view(0,70)
%=======================5==================================================
%                 stack profiles
%==========================================================================
[row,col] = size(ZZ_rot);                         % row = # of Y samples; col = # of X samples
a_stack = zeros( 1, col);                         % accumulator for the mean profile along X

figure(3)
for i=1:1:row
    a_stack = a_stack + ZZ_rot(i,:);              % accumulate each row/profile
    plot(a_x, ZZ_rot(i,:)), hold on               % plot each profile vs X
    pause( .1)                                    % short pause to visualize stacking
end

% Overplot the row-mean profile in red
plot(a_x, a_stack./row, 'r','LineWidth',3);
plot( a_x, mean(ZZ_rot), 'k--')                   % Mean across rows

xlabel( 'Easting (m)')
ylabel( 'Topography (m)')



[x,y] = ginput(2);
sprintf( '%s%.1f%s', "fault dip: ", points2angle(x,y))







