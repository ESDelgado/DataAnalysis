% Activity 4
% Linear and Non-linear Least Squares Applied to Bivariate Data
% Evelyn Susana Delgado Andino

%============================================================================
% --------------------------------- PART 1 ----------------------------------
%============================================================================
clear; clc; close all;

% --------------------------- Load the data ---------------------------------
file_1 = "sediment_eastUS.txt";
file_2 = "sediment_westUS.txt";

sediment_e = readtable(file_1);
sediment_w = readtable(file_2);

% For the sediments in the eastern part
age_e = sediment_e{:,1};
depth_e =sediment_e{:,2};
age_w = sediment_w{:,1};
depth_w = sediment_w{:,2};


%-------- Correlation coefficient and significance of correlation ------------

% Pearson correlation coefficient (r) and its p-value for east
[R_e, P_e] = corrcoef(age_e, depth_e, 'Rows','complete');           % Returns matrix of correlation coefficients and the matrix of p-values
r_e  = R_e(1,2);                                                    % Extracts the correlation coefficient between age and depth
p_e  = P_e(1,2);                                                    % Extracts the p-value from the off-diagonal

% Pearson correlation coefficient (r) and its p-value for west
[R_w, P_w] = corrcoef(age_w, depth_w, 'Rows','complete');           % Returns matrix of correlation coefficients and the matrix of p-values
r_w  = R_w(1,2);                                                    % Extracts the correlation coefficient between age and depth
p_w  = P_w(1,2);                                                    % Extracts the p-value from the off-diagonal

% Polynomial regression
deg = 1;                                                            % Degree of the polynomial (1 = linear, 2 = quadratic, ...)
[p_e, S_e, mu_e] = polyfit(age_e, depth_e, deg);                    % n=1 straight line, mu(1) is mean(age), and mu(2) is std(age)
[p_w, S_w, mu_w] = polyfit(age_w, depth_w, deg);                    % n=1 straight line, mu(1) is mean(age), and mu(2) is std(age)

% Recover slope/intercept in unscaled form
a_e = p_e(1)/mu_e(2);
b_e = p_e(2) - p_e(1)*mu_e(1)/mu_e(2);
a_w = p_w(1)/mu_w(2);
b_w = p_w(2) - p_w(1)*mu_w(1)/mu_w(2);

% Create x-grid to draw the fitted line and confidence bands
xg_e = linspace(min(age_e), max(age_e), 300).';                     % Column vector
xg_w = linspace(min(age_w), max(age_w), 300).';                     % Column vector

% Calculate the fitted values for the eastern and western sediments
[yfit_e, dy_e] = polyval(p_e, xg_e, S_e, mu_e);                     % yfit_e - the predicted y-values (depths) for each xg_e
[yfit_w, dy_w] = polyval(p_w, xg_w, S_w, mu_w);                     % dy_e - the standard error

% Make the confidence bands for the regression line
lcb_e = yfit_e - 2*dy_e;                                            % Lower confidence band for east
ucb_e = yfit_e + 2*dy_e;                                            % Upper confidence band for east

lcb_w = yfit_w - 2*dy_w;                                            % Lower confidence band for west
ucb_w = yfit_w + 2*dy_w;                                            % Upper confidence band for west


% Residuals (observed minus fitted) and R^2
yhat_e_data = polyval(p_e, age_e, S_e, mu_e);                       % Predicted depths from the regression line
res_e = depth_e - yhat_e_data;                                      % Residuals
RSS_e = sum(res_e.^2);                                              % Residual sum of squares
TSS_e = sum( (depth_e - mean(depth_e)).^2 );                        % Total sum of squares
R2_e  = 1 - (RSS_e/TSS_e);                                          % Coefficient of Determination

yhat_w_data = polyval(p_w, age_w, S_w, mu_w);                       % Predicted depths from the regression line
res_w = depth_w - yhat_w_data;                                      % Residuals
RSS_w = sum(res_w.^2);                                              % Residual sum of squares
TSS_w = sum( (depth_w - mean(depth_w)).^2 );                        % Total sum of squares
R2_w  = 1 - (RSS_w/TSS_w);                                          % Coefficient of Determination


%------------------------------------ Bootstrap resampling ------------------------------------------
rng(42,'twister');                                                  % Seed of random number generator
Nboot = 1000;                                                       % number of bootstrap resamples

% Each resample draws (age,depth) pairs with replacement and recomputes r
boot_r_e = bootstrp(Nboot, @(x,y) corr(x,y,'Rows','complete'), age_e, depth_e); %vector of bootstrap correlation coefficients
boot_r_w = bootstrp(Nboot, @(x,y) corr(x,y,'Rows','complete'), age_w, depth_w); %vector of bootstrap correlation coefficients

% 95% CI from bootstrap percentiles
ci_r_e = prctile(boot_r_e, [2.5 97.5]);                              % Turn the bootstrap results into confidence intervals
ci_r_w = prctile(boot_r_w, [2.5 97.5]);                              % Turn the bootstrap results into confidence intervals


% ----------------- Bootstrap PDFs of slope/intercept + 95% CIs ------------------

% Returns [slope intercept] from degree-1 polyfit
boot_coef_e = bootstrp(Nboot, @(x,y) polyfit(x,y,deg), age_e, depth_e); % Bootstrap resampling for regression coefficients
boot_coef_w = bootstrp(Nboot, @(x,y) polyfit(x,y,deg), age_w, depth_w); % Bootstrap resampling for regression coefficients

% Split into slope and intercept vectors
b_slope_e = boot_coef_e(:,1);  b_int_e = boot_coef_e(:,2);
b_slope_w = boot_coef_w(:,1);  b_int_w = boot_coef_w(:,2);

% Turn the bootstrap distributions of slope and intercept into confidence intervals
% 95% CI via percentiles
ci_slope_e = prctile(b_slope_e, [2.5 97.5]);
ci_slope_w = prctile(b_slope_w, [2.5 97.5]);
ci_int_e   = prctile(b_int_e,   [2.5 97.5]);
ci_int_w   = prctile(b_int_w,   [2.5 97.5]);


% --------------------- Remove outliers and re-fit the lines ---------------------

% Identify outliers from residuals (median rule) and remove the corresponding pairs
[~, TF_e] = rmoutliers(res_e,'median');                               % TF_e: true where residual is an outlier
[~, TF_w] = rmoutliers(res_w,'median');                               % TF_w: true where residual is an outlier


% ~TF_e Marks non-outliers as true  keeps only the rows where TF_e = false (not an outlier)
age_e2   = age_e(~TF_e); depth_e2 = depth_e(~TF_e);                                           
age_w2   = age_w(~TF_w); depth_w2 = depth_w(~TF_w);

% Refit after outlier removal (degree 1)
[p_e2, S_e2, mu_e2] = polyfit(age_e2, depth_e2, deg);                   % Repeating the regression
[p_w2, S_w2, mu_w2] = polyfit(age_w2, depth_w2, deg);                   % Repeating the regression

% Smooth lines for plotting
xg_e2 = linspace(min(age_e2), max(age_e2), 300).';                    % Smooth x-axis grid for the East cleaned dataset.
xg_w2 = linspace(min(age_w2), max(age_w2), 300).';                    % Smooth x-axis grid for the West cleaned dataset.
yfit_e2 = polyval(p_e2, xg_e2, S_e2, mu_e2);                          % refitted regression line
yfit_w2 = polyval(p_w2, xg_w2, S_w2, mu_w2);                          % refitted regression line


%------------------------------ scatter+fit+CI & residual histograms --------------------------------

figure(1); 
clf;
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% (1,1) East: scatter + fitted line + ~95% CI
nexttile; 
hold on; box on; grid on;
plot(age_e, depth_e, 'k*', 'DisplayName','East data');
plot(xg_e, yfit_e, 'r-', 'LineWidth',1.6, 'DisplayName','Polynomial fit');
plot(xg_e, lcb_e,  'r--', 'HandleVisibility','off');
plot(xg_e, ucb_e,  'r--', 'HandleVisibility','off');
xlabel('Age (kyr)'); 
ylabel('Depth (m)');
title(sprintf('East: r=%.3f, R^2=%.3f', r_e, R2_e));
legend('Location','best');

% (1,2) West: scatter + fitted line + ~95% CI
nexttile; hold on; box on; grid on;
plot(age_w, depth_w, 'b*', 'DisplayName','West data');
plot(xg_w, yfit_w, 'm-', 'LineWidth',1.6, 'DisplayName','Linear fit');
plot(xg_w, lcb_w,  'm--', 'HandleVisibility','off');
plot(xg_w, ucb_w,  'm--', 'HandleVisibility','off');
xlabel('Age (kyr)'); 
ylabel('Depth (m)');
title(sprintf('West: r=%.3f, R^2=%.3f', r_w, R2_w));
legend('Location','best');

% (2,1) East: residual histogram
nexttile; hold on; box on; grid on;
histogram(res_e, 12, 'FaceColor', 'k');
xlabel('Residual (m)'); 
ylabel('Count');
title('East residuals');

% (2,2) West: residual histogram
nexttile; hold on; box on; grid on;
histogram(res_w, 12, 'FaceColor', 'k');
xlabel('Residual (m)'); 
ylabel('Count');
title('West residuals');

% ===================== QQ-plots + KS normality test ======================
figure(2); clf;
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Standardize residuals for KS test against N(0,1)
res_e_std = (res_e - mean(res_e)) / std(res_e);
res_w_std = (res_w - mean(res_w)) / std(res_w);

% Kolmogorov–Smirnov test: h=1 means reject normality at 5% level
[h_e, pks_e] = kstest(res_e_std);
[h_w, pks_w] = kstest(res_w_std);

% (1) East QQ-plot with KS result
nexttile; qqplot(res_e); grid on;
title({sprintf('East residuals — QQ plot'), ...
       sprintf('KS: h=%d, p=%.3g (vs N(0,1))', h_e, pks_e)});

% (2) West QQ-plot with KS result
nexttile; qqplot(res_w); grid on;
title({sprintf('West residuals — QQ plot'), ...
       sprintf('KS: h=%d, p=%.3g (vs N(0,1))', h_w, pks_w)});


% =================== bootstrap r and mark observed r and 95% CI ======================
figure(3); clf; 
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile; hold on; box on; grid on;
histogram(boot_r_e, 25);
xline(r_e,'r-','LineWidth',1.6,'DisplayName','Observed r');
xline(ci_r_e(1),'k--','HandleVisibility','off'); 
xline(ci_r_e(2),'k--','HandleVisibility','off');
title(sprintf('East: bootstrap r (95%% CI [%.3f, %.3f])', ci_r_e(1), ci_r_e(2)));
xlabel('r'); ylabel('Count'); legend('Location','best');

nexttile; hold on; box on; grid on;
histogram(boot_r_w, 25);
xline(r_w,'r-','LineWidth',1.6,'DisplayName','Observed r');
xline(ci_r_w(1),'k--','HandleVisibility','off'); 
xline(ci_r_w(2),'k--','HandleVisibility','off');
title(sprintf('West: bootstrap r (95%% CI [%.3f, %.3f])', ci_r_w(1), ci_r_w(2)));
xlabel('r'); ylabel('Count'); legend('Location','best');


% =================== Plot PDFs (histograms) for slope and intercept======================
figure(4); clf; tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% East slope
nexttile; hold on; box on; grid on;
histogram(b_slope_e, 25);
xline(ci_slope_e(1),'k--','HandleVisibility','off');
xline(ci_slope_e(2),'k--','HandleVisibility','off');
xline(a_e,'r-','LineWidth',1.6,'DisplayName','Observed slope');  % p_e is [a b]
title(sprintf('East slope (95%% CI [%.3g, %.3g])', ci_slope_e(1), ci_slope_e(2)));
xlabel('slope'); ylabel('Count'); legend('Location','best');

% West slope
nexttile; hold on; box on; grid on;
histogram(b_slope_w, 25);
xline(ci_slope_w(1),'k--','HandleVisibility','off');
xline(ci_slope_w(2),'k--','HandleVisibility','off');
xline(a_w,'r-','LineWidth',1.6,'DisplayName','Observed slope');  % p_w is [a b]
title(sprintf('West slope (95%% CI [%.3g, %.3g])', ci_slope_w(1), ci_slope_w(2)));
xlabel('slope'); ylabel('Count'); legend('Location','best');

% East intercept
nexttile; hold on; box on; grid on;
histogram(b_int_e, 25);
xline(ci_int_e(1),'k--','HandleVisibility','off');
xline(ci_int_e(2),'k--','HandleVisibility','off');
xline(b_e,'r-','LineWidth',1.6,'DisplayName','Observed intercept');
title(sprintf('East intercept (95%% CI [%.3g, %.3g])', ci_int_e(1), ci_int_e(2)));
xlabel('intercept'); ylabel('Count'); legend('Location','best');

% West intercept
nexttile; hold on; box on; grid on;
histogram(b_int_w, 25);
xline(ci_int_w(1),'k--','HandleVisibility','off');
xline(ci_int_w(2),'k--','HandleVisibility','off');
xline(b_w,'r-','LineWidth',1.6,'DisplayName','Observed intercept');
title(sprintf('West intercept (95%% CI [%.3g, %.3g])', ci_int_w(1), ci_int_w(2)));
xlabel('intercept'); ylabel('Count'); legend('Location','best');


%-------------------------- Compare before/after ------------------------------
figure(5); clf; tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% East comparison
nexttile; hold on; box on; grid on;
plot(age_e, depth_e, 'k*', 'DisplayName','All points');
plot(age_e2, depth_e2, 'go', 'DisplayName','Used (no outliers)');
plot(xg_e,  yfit_e,  'r-', 'LineWidth',1.4, 'DisplayName','Fit (all)');
plot(xg_e2, yfit_e2, 'g-', 'LineWidth',1.8, 'DisplayName','Fit (cleaned)');
xlabel('Age (kyr)'); ylabel('Depth (m)');
title(sprintf('East: removed %d of %d', sum(TF_e), numel(TF_e)));
legend('Location','best');

% West comparison
nexttile; hold on; box on; grid on;
plot(age_w, depth_w, 'b*', 'DisplayName','All points');
plot(age_w2, depth_w2, 'co', 'DisplayName','Used (no outliers)');
plot(xg_w,  yfit_w,  'm-', 'LineWidth',1.4, 'DisplayName','Fit (all)');
plot(xg_w2, yfit_w2, 'c-', 'LineWidth',1.8, 'DisplayName','Fit (cleaned)');
xlabel('Age (kyr)'); ylabel('Depth (m)');
title(sprintf('West: removed %d of %d', sum(TF_w), numel(TF_w)));
legend('Location','best');

% ----------------- Console summary ---------------------------------------



fprintf('\n--- PART I ---\n');
fprintf('East  — r = %.4f (p = %.3g), R^2 = %.4f, slope = %.6g, intercept = %.6g\n', ...
        r_e, p_e, R2_e, a_e, b_e);
fprintf('West  — r = %.4f (p = %.3g), R^2 = %.4f, slope = %.6g, intercept = %.6g\n', ...
        r_w, p_w, R2_w, a_w, b_w);

% Print numeric CI summary
fprintf('\n--- PART I: Bootstrap 95%% CIs ---\n');
fprintf('East  r:   [%.4f, %.4f]\n', ci_r_e(1), ci_r_e(2));
fprintf('West  r:   [%.4f, %.4f]\n', ci_r_w(1), ci_r_w(2));
fprintf('East  a,b: [%.6g, %.6g]  [%.6g, %.6g]\n', ci_slope_e(1), ci_slope_e(2), ci_int_e(1), ci_int_e(2));
fprintf('West  a,b: [%.6g, %.6g]  [%.6g, %.6g]\n', ci_slope_w(1), ci_slope_w(2), ci_int_w(1), ci_int_w(2));


% Recompute R^2 after cleaning
yhat_e2 = polyval(p_e2, age_e2, S_e2, mu_e2);
res_e2  = depth_e2 - yhat_e2;
R2_e2   = 1 - sum(res_e2.^2) / sum((depth_e2 - mean(depth_e2)).^2);

yhat_w2 = polyval(p_w2, age_w2, S_w2, mu_w2);
res_w2  = depth_w2 - yhat_w2;
R2_w2   = 1 - sum(res_w2.^2) / sum((depth_w2 - mean(depth_w2)).^2);

fprintf('\nAfter outlier removal:\n');
fprintf('East  — kept %d/%d,  R^2 = %.4f\n', numel(age_e2), numel(age_e), R2_e2);
fprintf('West  — kept %d/%d,  R^2 = %.4f\n', numel(age_w2), numel(age_w), R2_w2);

