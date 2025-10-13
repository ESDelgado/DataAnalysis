% CERI 7104/8104 Data Analysis in Geophysics
%
%
% solve 1D, unidirectional wave equation
%
% @author thgoebel, CERI U of Memphis
% -script modified from Eric Daub, http://www.ceri.memphis.edu/people/egdaub/teaching.html
%
% Last modified by Susana Delgado 

clear
clf

%=======================1==================================================
%              Initial parameters
%==========================================================================
% physical parameters: wave speed
c   = 0.5;             % km/s

xmax = 1.0;            % km
tmax = 1.0;            % s

% boundary conditions
BC_l = 0.0;            % 𝑢(0,𝑡) = 0
BC_r = 0.0;            % 𝑢(𝑁,𝑡) = 0, with i=1,…,N

%%%   initial Gaussian pulse
% The initial profile is a positive bell centered at loc with max near A0
A0     = 1.5;                 % A0=1.5
loc    = 0.3;                 % mean 	𝜇=0.3
scale  = 0.005;               % stdDev

% spatial increment
dx  = 0.01;                  % ∆x=0.01

%----------------------additional params---------------------
% set up spatial grid
nx  = xmax/(dx)+1;
a_x = 0:dx:xmax;             %spatial vector 

% time discretization
dt_dx = 0.5/c;               % ratio between time step and spatial grid size
dt    = dt_dx*dx;            % fixed value for dt/dx to ensure numerical stability
a_t   = 0:dt:tmax;           % time vector
nt    = tmax/dt + 1;
tmax  = (nt-1)*dt;

%=======================2==================================================
%                  solve PDE
%==========================================================================
% Initial conditions
a_u    = A0*exp(-((a_x-loc).^2)/(scale.^2));    % Gaussian evaluate at every a_x

tic; %tic toc keep track of computational time

% initialize amplitude matrix
m_u      = zeros(nx, nt);
a_unew = zeros(nx, 1);                          %amplitude profile at new time step
m_u(:, 1) = a_u;                                % Initialize the amplitude matrix for the first time step
fig = figure;                                   %create figure and axis out here for updateing plots
clf;
ax = axes;
for i_t=1:nt
    % boundary conditions
    a_u(1)   = BC_l;
    a_u(nx) = BC_r;
    for i_x = 2:nx-1   % BD for spatial derivative (start at 2 because i_x=1 but I need i_x-1)
        a_unew(i_x) = a_u(i_x) - c*(dt_dx)*(a_u(i_x)-a_u(i_x-1));
    end
    a_unew(nx) = BC_r; % the loop calcules until nx-1 (Interior points)
    a_u = a_unew;      %update amplitude profile
    m_u(:,i_t) = a_u;  % save amplitudes at each time step
    %=======================3==============================================
    %                     plots
    %======================================================================
    %  plot amplitudes at each time step
    lines = plot(a_x, a_u, 'r');
    xlabel(ax,'Distance' );
    ylabel(ax,'Amplitude' );
    
    % create title string with five elements
    plottitle = sprintf('%s%s%s%s%s','1D Wave Equation After ',num2str(i_t), 'time steps (t = ',num2str(dt*i_t), ')');
    title( plottitle );
    
    set(ax,'xlim',[0 1],'ylim',[0 A0]);
    set(ax,'xtick',[0 0.2 0.4 0.6 0.8 1],'ytick',[0:.3:A0]); 
    %saveas( fig,'hw3_wave_equation_%i.jpg');
    pause(0.1);
%     
end
%toc;
% F2 - plot amplitude profile at all time steps
fig2 = figure('Position', [1 1 900 600]);
clf;
%---plot last profile
ax2 = subplot(2,1,1);
plot(a_x, a_u.');
xlabel(ax2, 'Distance' );
ylabel(ax2, 'Amplitude' );
hold on

% Plot pcolor of amplitude profiles
ax3 = subplot(2,1,2);
[m_x, m_t] = meshgrid(a_x, a_t);
plot3 = pcolor(ax3, m_x, m_t, flipud(m_u'));
shading interp;

axis on
xlabel(ax3,'Distance (km)' );
ylabel(ax3,'Time (s)' );
cbar = colorbar('eastoutside');
colormap(ax3, jet(256));
cbar.Label.String = 'Amplitude';
plottitle = sprintf('%s%s%s','Wave Speed: ',num2str(c), 'km/s');
title(ax3, plottitle );
%saveas(fig2,'hw3_imshow_slowness.jpg');

%=========================================================================
% Plot for profiles i=1, i=50 and 1=100
%=========================================================================

% Indices requested
i1    = 1;                  % first time step (t = 0)
i50   = min(50+1, nt);        % 50th (or the highest available if nt < 50)
ilast = nt;               % last

% Keep consistent Y-limits across the three subplots
y_all = [m_u(:, i1); m_u(:, i50); m_u(:, ilast)];
ymin  = min(y_all);
ymax  = max(y_all);
pad   = 0.05 * (ymax - ymin + eps);
ylims = [ymin - pad, ymax + pad];

% Figure with three horizontal subplots
figP = figure('Position', [100 100 1200 380]); set(figP, 'Color', 'w');

% 1) First time step
subplot(3,1,1);
plot(a_x, m_u(:, i1), 'LineWidth', 1.6);
xlim([a_x(1) a_x(end)]); ylim(ylims);
xlabel('Distance (km)'); ylabel('Amplitude');
title(sprintf('First (t = %.3f s)', a_t(i1)));
grid on; box on;

% 2) 50th time step
subplot(3,1,2);
plot(a_x, m_u(:, i50), 'LineWidth', 1.6);
xlim([a_x(1) a_x(end)]); ylim(ylims);
xlabel('Distance (km)'); ylabel('Amplitude');
title(sprintf('50th (t = %.3f s)', a_t(i50)));
grid on; box on;

% 3) Last time step
subplot(3,1,3);
plot(a_x, m_u(:, ilast), 'LineWidth', 1.6);
xlim([a_x(1) a_x(end)]); ylim(ylims);
xlabel('Distance (km)'); ylabel('Amplitude');
title(sprintf('Last (t = %.3f s)', a_t(ilast)));
grid on; box on;
sgtitle('Amplitude profiles at first, 50th, and 100th steps');

% Save image
saveas(figP, 'fig_profiles_subplots_horizontal.png');




% 1) For each x (row), find the time index where amplitude is maximal
t_peak = zeros(nx,1);
for i = 1:nx
    [amax, nidx] = max(m_u(i,:)); % save the maximun and the index where that maximum occurs
    if amax > 0                   % keep only positions where the wave actually passed
        t_peak(i) = a_t(nidx);    % the physical time when the peak happens
    else
        t_peak(i) = NaN;
    end
end

% 2) Build mask to ignore boundaries / NaNs (BCs distort near 0 and 1 km)
xv   = a_x(:);
mask = ~isnan(t_peak) & xv > 0.1 & xv < 0.9;   % keep only positions where a peak time is found (avoid BC effects)

% 3) Fit t(x) = s*x + b (least squares)
p      = polyfit(xv(mask), t_peak(mask), 1);   % Fits a degree-1 polynomial with filtered data
s_est  = p(1);                                 % estimated slowness (s/km)
b_est  = p(2);                                 % intercept
v_est  = 1/s_est;                              % velocity (km/s)

% 4) Estimated (fit) and theoretical line
fprintf('Estimated slowness: %.3f s/km (true 1/c = %.3f s/km)\n', s_est, 1/c);

axes(ax3); hold on;

% --- Estimated line ---
x_fit  = linspace(min(xv(mask)), max(xv(mask)), 200);
t_fit  = polyval(p, x_fit);                                      % predicted t(x) from the fit

% Pcolor was plotted using flipud(m_u'), the time axis is inverted.
tmax_plot  = max(a_t);                                           % total simulation time
t_fit_disp = tmax_plot - t_fit;                                  % compensate for flipud()

h_est = plot(x_fit, t_fit_disp, 'r--', 'LineWidth', 2);          % estimated (fit) line

% --- Theoretical line: t(x) = (x - loc)/c ---
x_th   = linspace(max(loc, min(xv(mask))), max(xv(mask)), 200);  % start at/after the source center
t_th   = (x_th - loc)/c;                                         % theoretical arrival time
t_th_disp = tmax_plot - t_th;                                    % compensate for flipud()
h_th  = plot(x_th, t_th_disp, 'y-', 'LineWidth', 2);             % theoretical line
legend(ax3, [h_est, h_th], {'Estimated (fit)', 'Theoretical (1/c)'}, 'Location', 'southwest');
hold off;


