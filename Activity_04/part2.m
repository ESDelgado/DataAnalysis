% Activity 4
% Fitting Non-Linear Functions to Observations
% Evelyn Susana Delgado Andino

%============================================================================
% --------------------------------- PART 2 ----------------------------------
%============================================================================
clear; clc; close all;


% --------------------------- Load the data --------------------------------

data = load ('exp_growth.mat');
t = data.time(:);          % Time vector 100x1
y = data.Npop(:);          % Observed values 100x1


%---------------- Nonlinear fit of f(t) = N0 * exp(r*t) ---------------------

% N_0 initial value
% r decay rate

% initial guess via linearization: log(y) = log(N0) + r*t
p = polyfit(t, log(y), 1);    % Linear regression on log-data
r0  = p(1);                   % initial slope ~ r
N00 = exp(p(2));              % initial intercept ~ N0, exponentiating gives the estimate of the original parameter no log(y)
beta0 = [N00, r0];            % Initial parameter vector [N0, r]

% Model function for nlinfit
modfun = @(b,t) b(1).*exp(b(2).*t);   % b(1)=N0, b(2)=r

% Nonlinear least squares
[beta, R, J, CovB, mse] = nlinfit(t, y, modfun, beta0); % Final parameter, residuals, Jacobian, covariance matrix, Mean squared error

% 95% confidence intervals for parameters
ci = nlparci(beta, R, 'jacobian', J);    % rows: [N0; r], cols: [lower bound, upper bound]

% Report numbers
N0_hat = beta(1);
r_hat  = beta(2);
fprintf('N0 = %.6g  (95%% CI: [%.6g, %.6g])\n', N0_hat, ci(1,1), ci(1,2));
fprintf('r  = %.6g  (95%% CI: [%.6g, %.6g])\n', r_hat,  ci(2,1), ci(2,2));

% --- Smooth prediction and confidence bands for the fitted curve
tt = linspace(min(t), max(t), 400).';                               % smooth time axis
[yhat, dy] = nlpredci(modfun, tt, beta, R, 'jacobian', J, ...
                      'covar', CovB, 'mse', mse);                   % fitted exponential curve and the uncertainty

lo = yhat - 1.5*dy;       % lower bound 
hi = yhat + 1.5*dy;       % uper bound

%---------------------------- Residual ---------------------------------------- 

res = y - modfun(beta, t);     % residual = observed - model

% R^2
SSres = sum(res.^2);           % Residual Sum of Squares
SStot = sum((y - mean(y)).^2); % Total Sum of Squares
R2    = 1 - SSres/SStot;       % coefficient of determination
fprintf('R^2 = %.4f\n', R2);   % Print coefficient of determination

% Plots
figure('Color','w');
subplot(2,2,[1 3]);
plot(t, y, 'o', 'DisplayName','Data'); hold on;
plot(tt, yhat, 'LineWidth',1.8, 'DisplayName','Fit N_0 e^{rt}');
plot(tt, lo, '--', tt, hi, '--', 'HandleVisibility','off'); grid on;
xlabel('t'); ylabel('N(t)'); title('Exponential fit with 95% CI'); legend('Location','best');

subplot(2,2,2);
plot(t, res, 'o-'); yline(0,'k-'); grid on;
xlabel('t'); ylabel('Residual'); title('Residuals vs. time');

subplot(2,2,4);
qqplot(res); grid on; title('QQ-plot of residuals');




