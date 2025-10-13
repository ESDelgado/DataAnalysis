%
%
% CERI 8104 / CIVL 8126 Data Analysis in Geophysics
%               fault roughness analysis
%          @author thgoebel, CERI U of Memphis
% Some comments and modifications added by Susana Delgado
%
clear all
clf
close 

%=======================1==================================================
%                  parameters
%==========================================================================
data_dir = "c:/Users/Suzzy/OneDrive/Documentos/CERI/Courses/Data_Analysis/Hw2/";
file_in    = "fault_roughness.txt";

% if = 1 show pcolor of detrend surface
plot_surf = 1;
zMin = -40; % only for surface plots
zMax =  40;

%=======================2==================================================
%                   load data, gridding, detrending etc.
%==========================================================================
XYZ = load(strcat(data_dir, file_in));             % Loads a plain text file into matrix XYZ

%A% remove nans
XYZ =  XYZ(~isnan(XYZ(:, 3)),:);                   % Removes any row where the 3rd column (Z) is NaN
X     =  XYZ(:, 1);
Y     =  XYZ(:, 2);
Z     =  XYZ(:, 3);

fprintf( '%s %.1f %.1f','range of topography:\n',min(Z), max(Z))
% spatial increments
fprintf( '%s%.2f', 'grid spacing: \n', X(2) - X(1), ' m') % The X spacing between the first two samples

%B% interpolation to fill gaps from removed outliers
[XX, YY] = meshgrid( unique( X), unique( Y));          % Forms a regular grid from the unique X and Y coordinates
ZZ = griddata( X, Y, Z, XX, YY, 'linear');             % Interpolates the scattered Z values onto the regular grid (XX,YY)

%D% detrend
ZZ_detr = detrend_2d( ZZ);  % Removes the best-fit plane (or low-order trend) from ZZ to isolate roughness.

%C%visualize raw data
if plot_surf == 1
    figure(1)
    subplot(221)
    pcolor( XX, YY, ZZ); 
    title( 'Raw data')
    shading interp;
    cbar = colorbar('eastoutside');
    cbar.Label.String = 'Roughness';

    % For detrend surface
    subplot(222)
    title( 'detrended')
    pcolor( XX, YY, ZZ_detr); 
    colormap hot
    shading flat;
    title('Detrended data')
    cbar = colorbar('eastoutside');
    caxis([zMin, zMax]);               % fixes the color scale
    cbar.Label.String = 'Roughness';
    pause( 5)
end

try
    exportgraphics(gcf, 'surface_raw_detrended.png', 'Resolution', 400); % saves current figure window
catch
end

%=======================3==================================================
%                                 stack PSDs of roughness profiles
%==========================================================================

[Ny,Nx] = size( ZZ_detr);             % Number of grid points along Y and X from ZZ_detrend
dx = XX(1,2)-XX(1,1);                 % spacing in the X direction
dy = YY(2,1)-YY(1,1);                 % spacing in the Y direction


% initialize matrizes for PSD profiles
m_px=zeros( Ny, Nx);                 % It is like "transposed"
m_py=zeros( Nx, Ny);                 % It is like "transposed"

%-------stack all x -profiles
for i=1:Ny-1
    if i > Nx, continue; end
    z = ZZ_detr(:,i);                 % detrended profile along Y
    z = detrend(z - mean(z));
    a_fftz = fft(z);                  % Fourier transform
    m_py(i,:) = abs(a_fftz).^2 * dy;  % PSD
    n_profile = numel(z);
    P = (dy / n_profile) * abs(a_fftz).^2;   % periodogram normalized by n
    i2 = 2:floor(n_profile/2);               % skip DC at index 1
    P(i2) = 2*P(i2);
    m_py(i,:) = P.';                         % keep original storage shape
end

for i=1:Nx-1
    if i > Ny, continue; end
    z = ZZ_detr(i,:);                 % detrended profile along X
    z = detrend(z - mean(z));
    a_fftz = fft(z);                  % Fourier transform
    m_px(i,:) = abs(a_fftz).^2 * dx;  % PSD
    n_profile = numel(z);
    P = (dx / n_profile) * abs(a_fftz).^2;   % periodogram normalized by n
    i2 = 2:floor(n_profile/2);               % skip DC at index 1
    P(i2) = 2*P(i2);
    m_px(i,:) = P;                            % keep original storage shape
end

% get the mean of all profiles
a_Px=mean(m_px);
a_Py=mean(m_py);

% Print print small summary of PSD vectors
fprintf('PSD stacks ready:\n a_Px length = %d,\n a_Py length = %d\n', numel(a_Px), numel(a_Py));

% %=======================4==================================================
% %                              plot PSD and fit with ginput
% %==========================================================================
a_freqY = 1 ./ ((0:Ny-1) / (Ny*dy));     % λ_Y
a_freqX = 1 ./ ((0:Nx-1) / (Nx*dx));     % λ_X

iy = 2:floor(Ny/2);                      % avoid DC and negative side
ix = 2:floor(Nx/2);                      % avoid DC and negative side

figure(1)
clf()
%plot ave. power spectrum over wavelength
loglog( a_freqX(ix), a_Px(ix), 'r', 'LineWidth', 3);
hold on
loglog( a_freqY(iy), a_Py(iy), 'b', 'LineWidth', 3);
xlim( gca, [10, 5*1e3]);
legend('Slip Perp.', 'Slip Parall.')
ylabel('PSD (m^3)')
xlabel('Wavelength (m)')

disp( 'Select Roughness Exp. Fitting Range\n')


% Click two x-positions on the plot to define the wavelength range
[x,y] = ginput(2);
xlo = min(x); xhi = max(x);  % Saves the two selected values ​​when clicked

try
    xline(xlo,'--k','HandleVisibility','off');
    xline(xhi,'--k','HandleVisibility','off');
catch
end

%=======================4==================================================
%                  fit roughness exponent
%==========================================================================

% Builds a mask selecting the chosen wavelength window
maskX = (a_freqX(ix) >= xlo) & (a_freqX(ix) <= xhi);
LX = log10(a_freqX(ix(maskX)));                      % Takes base-10 logs of λ and PSD in that window
PX = log10(a_Px(ix(maskX)));                         % Takes base-10 logs of λ and PSD in that window

%-log-transform and lsq fit
[par, R] = polyfit(LX, PX, 1);
gamma = par(1);
Hurst    = (gamma(1)-1)*.5;
fprintf(  "roughness exponent: %.1f, Hurst=%.2f\n", gamma, Hurst)

% Generates a fitted straight line in log–log space and overlays it on the plot
LXfit = linspace(min(LX), max(LX), 100);
PXfit = polyval(par, LXfit);
loglog(10.^LXfit, 10.^PXfit, '--k', 'LineWidth', 1.5);


%compute RMS roughness from detrended surface and print
rms_rough = std(ZZ_detr(:), 1);  % population std as RMS of detrended Z
fprintf('RMS roughness (detrended surface) = %.4f \n', rms_rough);




