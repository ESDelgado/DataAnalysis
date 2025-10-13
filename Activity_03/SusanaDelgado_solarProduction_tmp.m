clear
clf
%           1) compute power production (in kW) for solar panel
%           2) compare to measured values

%% ===============================================
%        set variables and file names
%===============================================
file_in = "SolarArrayProduction.xlsx"; % power production:6/1/2018 to 6/30/2018, 
% header: Timestamp, AH3(power), LSParking, 
% rows: 2880 (30*24*4) rows (15 min. intervals)
% time range for day time hours

tmin = 5.5; %hr
tmax = 20; %hr
dt   = 0.25; %hr
day  = 26; %between 1-30, day in June to compare model and obs., use 26

%Earth tilte angle
% see e.g.: https://www.pveducation.org/pvcdrom/properties-of-sunlight/declination-angle
dec = 23.45;       % Summer solstice
lat = 42 + 17/60;  % 42 degree, 17 minutes

%% ===============================================
%        compute theoretical power production
%===============================================
dec = deg2rad(dec);
lat = deg2rad(lat);

% create time vector for day time hours
t = tmin:dt:tmax;
t_full  = 0:dt:23.75;            % full-day hours (96 points)
nPerDay = numel(t_full);
nDays   = 30;

% Calculate local solar time (LST)
LST = t - 1 + 14.6/60;

% amount of solar irradiance on the solar panels
sunangle = sin(dec)*sin(lat) + cos(dec)*cos(lat)*cosd(15*(LST - 12));

% sun incidence (peak enery for 90 degree incidence)
sunangle(sunangle < 0) = 0;      % clamp night/very low sun to zero

% Clear-sky direct irradiance 
S_inc = zeros(size(sunangle));
mask  = sunangle > 0;
S_inc(mask) = 14.4883 .* 0.7 .^ (sunangle(mask).^(-0.678));  % ~ AM^0.678 with AM ≈ 1/sin(alpha)

% compute power production during daytime
production_theory = 270*S_inc.*sunangle;
%Calculate final  production with inverter limit (207 kW).
% note! min returns min of array, but here second argument caps vector to
% 207
production_theory = min(production_theory, 207);

%% ===============================================
%         load spreadsheet with measurements
%===============================================
% load data from spreadsheet with 'readtable'
production     = readtable(file_in); 
% Reorganize data into a matrix of times by days (4*24 = 96 times, by 30 days)
%dailyPower     = reshape(production.AH3, 96, 30);
dailyPower = reshape(production.AH3, nPerDay, nDays);

% select specfic day
singleDayPower = dailyPower(:, day);

%% ===============================================
%  Plot 1
%===============================================
fig = figure(1);
hold on;
plot(t_full,singleDayPower,'r.-')
plot(t,production_theory, 'k-')
legend( strcat('Obs.: 6/', int2str(day)), 'Model')
xlabel('Time of day (hours)')
ylabel('Power Production (kW)')
title('Theoretical max power production for AH3 solar array')
%saveas(fig, strcat('SolarPower_6_', int2str(day),'.png'))

%% ===============================================
%  Plot 2
%===============================================
% align the modeled curve to the 96 slots of the day
idx_in_day = round((t - t_full(1))/dt) + 1;
dayModel = zeros(nPerDay,1);
dayModel(idx_in_day) = production_theory;

% common color scale
common_max = max([singleDayPower; dayModel]);

% residuals
resid = singleDayPower - dayModel;
rmax  = max(abs(resid));

fig2 = figure(2); clf;
tiledlayout(1,3);

% ------------------ Observd ------------------
ax1 = nexttile;
imagesc(ax1, t_full, 1, singleDayPower'); axis(ax1,'xy');
xlabel(ax1,'Time of day (hours)'); yticks(ax1,1); yticklabels(ax1,{'Obs'});
title(ax1, sprintf('Observed – 6/%d', day));
clim(ax1, [0 common_max]);
cb1 = colorbar(ax1);
cb1.Label.String = 'Power (kW)';
cb1.Ticks = linspace(0, common_max, 5);                 % 5 ticks
cb1.TickLabels = compose('%.0f', cb1.Ticks);            % integer labels

% ------------------- Model --------------------
ax2 = nexttile;
imagesc(ax2, t_full, 1, dayModel'); axis(ax2,'xy');
xlabel(ax2,'Time of day (hours)'); yticks(ax2,1); yticklabels(ax2,{'Model'});
title(ax2,'Model');
clim(ax2, [0 common_max]);
cb2 = colorbar(ax2);
cb2.Label.String = 'Power (kW)';
cb2.Ticks = linspace(0, common_max, 5);
cb2.TickLabels = compose('%.0f', cb2.Ticks);

% --------------- Residual (Obs - Modl) ---------------
ax3 = nexttile;
imagesc(ax3, t_full, 1, resid'); axis(ax3,'xy');
xlabel(ax3,'Time of day (hours)'); yticks(ax3,1); yticklabels(ax3,{'Residual'});
title(ax3,'Residual (Obs - Model)');
clim(ax3, [-rmax rmax]);                                  % symmetric
cb3 = colorbar(ax3);
cb3.Label.String = 'Obs - Model (kW)';
cb3.Ticks = linspace(-rmax, rmax, 7);
cb3.TickLabels = compose('%.0f', cb3.Ticks);

sgtitle(sprintf('Heatmaps – June %d', day));