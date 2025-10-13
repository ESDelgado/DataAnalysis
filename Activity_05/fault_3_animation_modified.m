% CERI 7104/8104 Data Analysis in Geophysics
%
%
%           - rotate surface about z-axis, save figures
%               create animation
%
%       animation with ImageMagick:
% 1) convert   -delay 30   -loop 0   NormalFault_*.png   fault_rotate.gif
% 2) convert fault_rotate.gif -resize 300x300 fault_rotate_small.gif 
%   see: http://www.imagemagick.org/Usage/anim_basics/
%
% @author thgoebel, CERI U of Memphis
% 
clear all

%=======================1==================================================
%                  files and params
%==========================================================================
data_dir = "c:/Users/Suzzy/OneDrive/Documentos/CERI/Courses/Data_Analysis/Activity_05/";
file_in  = "normalfault.txt";

a_rotAng   = 0:20:360;     % rotation angles in degrees (0 to 360 in steps of 20)
step          = 1;         % meshgrid and griddata data interpolation
%=======================2==================================================
%                  load data, inspect data
%==========================================================================
XYZ = load(strcat(data_dir,file_in));
sprintf( '%s %.1f %.1f','range of topography:',min(XYZ(:,3)), max(XYZ(:,3)))

% move z to center
XYZ(:,1) = XYZ(:,1)-mean(XYZ(:,1));
XYZ(:,2) = XYZ(:,2)-mean(XYZ(:,2));
.
xmin  = round(min(XYZ(:,1)))-5; 
xmax = round(max(XYZ(:,1)))+5;
ymin  = round(min(XYZ(:,2)))-5; 
ymax = round(max(XYZ(:,2)))+5;

%=======================3==================================================
%                    rotation .   and interpolation
%==========================================================================
a_x = xmin:step:xmax;
a_y = ymin:step:ymax;
[XX, YY] = meshgrid( a_x, a_y); 

%--------------rotate 3D matrix------------
for i=1:length(a_rotAng)
    rotAng     = a_rotAng(i);
    file_out    = sprintf('animation/NormalFault_%03d.png', rotAng);
    [XYZ_rot]  = rot_Mz(rotAng, XYZ);

    ZZ_rot = griddata( XYZ_rot(:,1), XYZ_rot(:,2), XYZ_rot(:,3), XX, YY, 'v4');

    fig = figure(1);
    clf
    surfc( XX, YY, ZZ_rot)%, view( 0, 70) %view(0,90)
    saveas( fig, file_out)
end









