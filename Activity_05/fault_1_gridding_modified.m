% CERI 8104 / CIVL 8126 Data Analysis in Geophysics
%
% - analyze stratigraphic layer, displaced by normal fault
% - determine dip of normal fault from cross-section
%
% @author thgoebel, CERI U of Memphis
% Some comments added by Susana Delgado
% example from Trauth, Earth Sciences Recipes for Matlab, 3rd edtion

%=======================1==================================================
%                  files and params
%==========================================================================
data_dir = "c:/Users/Suzzy/OneDrive/Documentos/CERI/Courses/Data_Analysis/Activity_05/";
file_in  = "normalfault.txt";
xmin = 420; xmax = 470;
ymin = 70; ymax = 120;
cmin = -30;cmax = 22;
step = 1;               % desired grid step for interpolation
cd                      % display current working directory
%=======================2==================================================
%                  load data, inspect data
%==========================================================================
%XYZ = load(strcat(data_dir,file_in));
XYZ = load(file_in);
sprintf( '%s %.1f %.1f','range of topography:',min(XYZ(:,3)), max(XYZ(:,3)))


labels = num2str( XYZ(:,3), 2);       %vector with Z coordinate as string

% ---- visualize raw data ( subplot 1) ----
fig1 = figure(1);
set( fig1, 'Position', [1 1 1400 300], 'Name', 'Normal Fault');
clf
subplot(131)
plot( XYZ(:,1), XYZ(:,2), 'o'), hold on
text( XYZ(:,1)+.5, XYZ(:,2), labels), hold on
xlim( [xmin, xmax])
ylim( [ymin, ymax])
xlabel( 'Easting (m)')
ylabel( 'Northing (m)')
title('Raw Topographic Data')


%=======================3==================================================
%                  interpolation, gridding, surface plots
%==========================================================================

% Define the X and Y ranges for the interpolation grid
a_x = xmin:step:xmax;a_y = ymin:step:ymax;

% Generate a regular grid ( XX , YY ) covering the defined ranges
[XX, YY] = meshgrid( a_x, a_y);

% interpolation: nearest, linear, natural, cubic, v4 (biharmonic spline)
ZZ = griddata( XYZ(:,1), XYZ(:,2), XYZ(:,3), XX, YY, 'v4');

% Plot 10 contour lines directly on the current subplot
contour( XX, YY, ZZ, 10)

% ---- 2 D color map with contours ( subplot 2) ----
subplot(132)
a_con = cmin:10:cmax;                           % Define contour levels every 10 units
pcolor(XX, YY, ZZ), shading flat, hold on;      % Pseudocolor plot of the interpolated surface
colormap('hot')
cbar = colorbar;
cbar.Label.String = 'Z (m)';                    % Label for the colorbar
[c,h] = contour(XX,YY,ZZ, a_con, 'k');          % Overlay contour lines
clabel( c, h)                                   % Add numeric labels to the contour lines
title('Interpolated 2D Color Map')


% ---- 3 D surface mesh ( subplot 3) ----
subplot(133)
mesh( XX, YY, ZZ), view(-37.5, 30)              % Plot a wireframe mesh with an oblique 3D view (0,90)
%surf( XX, YY, ZZ)                              % Solid surface plot
title('3D Surface Mesh of Interpolated Topography')


% --------- 3D surface with projected contours ---------
figure(2)
clf
surfc( XX,YY,ZZ), colormap( 'hot'); 
cbar = colorbar;
cbar.Label.String = 'Z (m)';







