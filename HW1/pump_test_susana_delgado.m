%
%
%       CERI 8104/CIVL 8126 Data Analysis in Geophysics
%
%       fit well draw down - invert for S and T
%       Solution: S = 2*1e-4; [] unitless
%                     T = 14000*ft2/day;
%       from Lohman 1975, USGS open file report
% 
%       @author thgoebel, CERI U of Memphis
%       @ modified by Susana Delgado
%
clear all
clf

ft2m      = 0.3048;
fontsize = 16;
dy2sc    = 3600*24;
%=======================1===============================
%             set params and files
%=======================================================
file_in = 'draw_down_data-1.csv';

% known params: switch here between 200, 400 and 800 feet
r_ft  = 800;                              % Radius in FEET (200, 400, 800)
r     = r_ft * ft2m;                      % [m]

% Pump rate Q = 96,000 ft^3/day 
Q_ft3_day = 96000;                        % [ft^3/day]
Q = (Q_ft3_day * (ft2m^3)) / dy2sc;       % [m^3/s]

sprintf( "pump rate : %.3f (m3/sc)", Q)


%----------------------- initial guess ----------------------------------------
S0 = 0.1; T0 = 1;                            %m2/s
p0 = [log(S0), log(T0)];
% par_lb  = [1e-5,0.001];
% par_ub = [5*1e-3, 0.1];

par_lb  = [3e-4,1e-3];
par_ub = [5e-3, 1e-1];


%=======================2===============================
%                      load data  and convert to SI units
%=======================================================

% Columns are: Time (min), drawdown200 (ft), drawdown400 (ft), drawdown800 (ft)
data = readtable( file_in, 'HeaderLines', 2);
data.Time = data.Time*60;                     % minutes to seconds


if r == 200*ft2m
    data.drawdown= data.drawdown200*ft2m;
elseif r == 400*ft2m
    data.drawdown= data.drawdown400*ft2m;
elseif r == 800*ft2m
    data.drawdown= data.drawdown800*ft2m;
end

t = data.Time;
y = data.drawdown;

%=======================3===============================
%                      invert for S and T
%=======================================================

% Model wrapper in log-parameterization:
%   plog = [logS, logT]  ->  physical params are exp(plog)
%   Using log-space keeps S>0 and T>0 and avoids complex expint(u)

modlog = @(plog,tt) well_fct(tt, r, Q, [exp(plog(1)), exp(plog(2))]);

% Unconstrained fit in log-space + real CIs
[plog_hat, R, J, CovB, MSE] = nlinfit(t, y, modlog, p0);
ci_log = nlparci(plog_hat, R, 'jacobian', J);

% Back-transform to physical parameters
S_hat = exp(plog_hat(1));                    % storativity (unitless)
T_hat = exp(plog_hat(2));                    % transmissivity [m^2/s]
D_hat = T_hat / S_hat;                       % hydraulic diffusivity [m^2/s]
ci_S  = exp(ci_log(1,:));                    % 95% CI for S
ci_T  = exp(ci_log(2,:));                    % 95% CI for T


fprintf("Unconstrained LSQ (log): S=%.3g [%g, %g],  T=%.6f [%g, %g] m^2/s\n", ...
        S_hat, ci_S(1), ci_S(2), T_hat, ci_T(1), ci_T(2));
fprintf("Hydraulic Diffusivity D=T/S = %.3f m^2/s\n", D_hat);


modelFct = @(par,tt) well_fct(tt, r, Q, par);

par_hat = lsqcurvefit(modelFct, [S0, T0], t, y, par_lb, par_ub);
fprintf("Constrained LSQ: S=%.3g, T=%.6f m^2/s\n", par_hat(1), par_hat(2));



% % prediction with best-fit model
h_fit = well_fct(t, r, Q, [S_hat, T_hat]);     % nlinfit-log
h_fit2 = well_fct(t, r, Q, par_hat);          % lsqcurvefit


% R^2
SSres = sum((y - h_fit).^2);                   % residual sum of squares
SStot = sum((y - mean(y)).^2);                 % total sum of squares
R2    = 1 - SSres/SStot;
fprintf("R^2 (fit mostrado) = %.4f\n", R2);

%=======================4===============================
%                      plot data and best LSQ solution
%=======================================================

figure(1); clf
loglog(t, y, 'ko', 'DisplayName', sprintf('Data at %d ft', r_ft)); hold on
loglog(t, h_fit, 'b-', 'LineWidth', 1.6, 'DisplayName','Theis fit');
loglog(t, h_fit2, 'r-', 'LineWidth', 1.6, 'DisplayName','LSQ');
xlabel('Time (s)'); ylabel('Drawdown (m)'); grid on
legend('Location','SouthEast')
title(sprintf('r = %d ft | S=%.2g, T=%.4f m^2/s, D=%.2f m^2/s, R^2=%.3f', ...
              r_ft, S_hat, T_hat, D_hat, R2))


figure(2); clf
subplot(1,3,1); plot(t, y, 'k.'); grid on; title('Linear');
xlabel('t (s)'); ylabel('Drawdown (m)')

subplot(1,3,2); loglog(t, y, 'k.'); grid on; title('Log–Log');
xlabel('t (s)'); ylabel('Drawdown (m)')

subplot(1,3,3); semilogy(t, y, 'k.'); grid on; title('Semi–logY');
xlabel('t (s)'); ylabel('Drawdown (m)')


%=======================5===============================
%                      Outlier detection and refit
%=======================================================

% Residuals of the currently displayed fit
res = y - h_fit;

% Outlier flags on residuals.
try
    isOut = isoutlier(res, 'gesd');
catch
    isOut = isoutlier(res, 'movmedian', 21);  % fallback (window=21)
end

fprintf('Outliers flagged: %d of %d points\n', sum(isOut), numel(isOut));

% Remove outliers and refit (log-parameterization)
t_clean = t(~isOut); 
y_clean = y(~isOut);

% Use the previous estimate
p0_refit = [log(S_hat), log(T_hat)];
modlog   = @(plog,tt) well_fct(tt, r, Q, [exp(plog(1)), exp(plog(2))]);

[plog_refit, R2_, J2] = nlinfit(t_clean, y_clean, modlog, p0_refit);
S_ref = exp(plog_refit(1));
T_ref = exp(plog_refit(2));
D_ref = T_ref / S_ref;

% Prediction and R^2 after outlier removal
h_ref  = well_fct(t_clean, r, Q, [S_ref, T_ref]);
SSres2 = sum((y_clean - h_ref).^2);
SStot2 = sum((y_clean - mean(y_clean)).^2);
R2_ref = 1 - SSres2/SStot2;

fprintf('After outlier removal: S=%.3g, T=%.6f m^2/s, D=%.2f, R^2=%.4f\n', ...
        S_ref, T_ref, D_ref, R2_ref);


figure(3); clf
loglog(t, y, 'k.', t(isOut), y(isOut), 'ro'); grid on
title('Outlier check (red = flagged)'); xlabel('t (s)'); ylabel('Drawdown (m)');

%=======================6===============================
%             Robustness vs. initial guesses
%=======================================================

% Test with three different initial guesses for S and T
starts = [ ...
    5e-5,  0.005;   % lower both
    2e-4,  0.015;   % nominal (Theis ballpark)
    1e-3,  0.05  ]; % higher both

results = zeros(size(starts,1), 6);  % [S_nlin, T_nlin, R2_nlin, S_lsq, T_lsq, R2_lsq]


% Loop over the three starting points
for k = 1:size(starts,1)
    S0k = starts(k,1);  T0k = starts(k,2);

    % nlinfit in log-space
    p0_k   = log([S0k, T0k]);
    [pl_k, Rk, Jk] = nlinfit(t, y, modlog, p0_k);                   % pl_k are the estimated log-parameters
    S_nlin = exp(pl_k(1));    T_nlin = exp(pl_k(2));                % Convert back to physical
    yhat_n = well_fct(t, r, Q, [S_nlin, T_nlin]);                   % Compute the fitted
    R2_n   = 1 - sum((y - yhat_n).^2)/sum((y - mean(y)).^2);        % Compute R^2

    % lsqcurvefit with bounds
    %par_lb  = [1e-5,0.001]; par_ub = [5*1e-3, 0.1];
    par_lb = [3e-4,1e-3]; par_ub = [5e-3, 1e-1];
    %par_lb = [1e-6, 1e-4];  par_ub = [5e-3, 0.1];                   % Works in original parameter space
    par_k  = lsqcurvefit(@(p,tt) well_fct(tt, r, Q, p), [S0k, T0k], t, y, par_lb, par_ub); % Compute the LSQ
    S_lsq  = par_k(1);       T_lsq  = par_k(2);                     % Extract S and T
    yhat_l = well_fct(t, r, Q, par_k);
    R2_l   = 1 - sum((y - yhat_l).^2)/sum((y - mean(y)).^2);        % Compute R^2

    results(k,:) = [S_nlin, T_nlin, R2_n, S_lsq, T_lsq, R2_l];      % Store both solutions and both R^2
end

fprintf('\nRobustness table (rows = different starts):\n');
fprintf('k |  S_nlin      T_nlin     R2_n   ||   S_lsq       T_lsq      R2_l\n');
for k = 1:size(results,1)
    fprintf('%d | %10.3g  %10.6f  %.4f   || %10.3g  %10.6f  %.4f\n', ...
        k, results(k,1), results(k,2), results(k,3), results(k,4), results(k,5), results(k,6));
end

%=======================7===============================
%     Robustness vs. initial guesses (CLEAN DATA ONLY)
%=======================================================

starts = [ ...
    5e-5,  0.005;   % lower both
    2e-4,  0.015;   % nominal (Theis ballpark)
    1e-3,  0.05  ]; % higher both

results_clean = zeros(size(starts,1), 6);  % [S_nlin, T_nlin, R2_nlin, S_lsq, T_lsq, R2_lsq]

for k = 1:size(starts,1)
    S0k = starts(k,1);  T0k = starts(k,2);

    % --- nlinfit en log-space
    p0_k   = log([S0k, T0k]);
    [pl_k, Rk, Jk] = nlinfit(t_clean, y_clean, modlog, p0_k);
    S_nlin = exp(pl_k(1));    T_nlin = exp(pl_k(2));
    yhat_n = well_fct(t_clean, r, Q, [S_nlin, T_nlin]);
    R2_n   = 1 - sum((y_clean - yhat_n).^2)/sum((y_clean - mean(y_clean)).^2);

    % --- lsqcurvefit
    par_lb = [3e-4, 1e-3];   par_ub = [5e-3, 1e-1];    % bounds
    par_k  = lsqcurvefit(@(p,tt) well_fct(tt, r, Q, p), [S0k, T0k], t_clean, y_clean, par_lb, par_ub);
    S_lsq  = par_k(1);       T_lsq  = par_k(2);
    yhat_l = well_fct(t_clean, r, Q, par_k);
    R2_l   = 1 - sum((y_clean - yhat_l).^2)/sum((y_clean - mean(y_clean)).^2);

    results_clean(k,:) = [S_nlin, T_nlin, R2_n, S_lsq, T_lsq, R2_l];
end

fprintf('\nRobustness (CLEAN data only):\n');
fprintf('k |  S_nlin      T_nlin     R2_n   ||   S_lsq       T_lsq      R2_l\n');
for k = 1:size(results_clean,1)
    fprintf('%d | %10.3g  %10.6f  %.4f   || %10.3g  %10.6f  %.4f\n', ...
        k, results_clean(k,1), results_clean(k,2), results_clean(k,3), ...
           results_clean(k,4), results_clean(k,5), results_clean(k,6));
end



%=======================8===============================
%             Plot without outlier
%=======================================================
h_ref_full2 = well_fct(t, r, Q, par_k);
h_ref_full = well_fct(t, r, Q, [S_ref, T_ref]);

figure(4); clf
loglog(t_clean, y_clean, 'k.', 'DisplayName', sprintf('Clean data (%d pts)', numel(y_clean))); hold on
loglog(t, h_ref_full, 'b-', 'LineWidth', 1.6, 'DisplayName', 'Theis fit (clean refit)');
loglog(t, h_ref_full2, 'r-', 'LineWidth', 1.6, 'DisplayName', 'LSQ (clean refit)');
grid on
xlabel('Time (s)'); ylabel('Drawdown (m)');
legend('Location','SouthEast')
title(sprintf('CLEAN | r=%d ft | S=%.2g, T=%.4f m^2/s, D=%.2f m^2/s, R^2(clean)=%.3f', ...
              r_ft, S_ref, T_ref, D_ref, R2_ref));

%=======================================================
%                       new fct definitions
%=======================================================
function h = well_fct(  t, r, Q, par)
    % takes global variables g_r and g_Q
    S = par(1);                               % storativity (unitless)
    T = par(2);                               % transmissivity (m^2/s)
    t = max(t, eps);                          % avoid t=0
    u = (r.^2 .* S) ./ (4 .* T .* t);
    h = (Q ./ (4*pi*T)) .* expint(u);
end
