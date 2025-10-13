% Activity 4
% Evelyn Susana Delgado Andino
% Nonlinear and Weighted Regression

%============================================================================
% --------------------------------- PART 3 ----------------------------------
%============================================================================

% Model: f(x) = b1 * (1 - exp(-b2*x))

clear; clc; close all;

% --------------------- Data ------------------------
x = [1 2 3 5 7 10]';
y = [109 149 149 191 213 224]';
sig = [10 10 2 2 2 2]';          % measurement error (σ)
w   = 1./(sig.^2);               % weights = 1/σ^2

% ---------------- Initial guess --------------------
% Start with rough values: max(y) ~ b1, slope ~ b2
b1_0 = max(y);
b2_0 = 0.2;
beta0 = [b1_0, b2_0];

% ---------------- Model function ------------------
modfun = @(b,x) b(1).*(1 - exp(-b(2)*x));
b10 = max(y); b20 = 0.2; beta0 = [b10 b20];

% ---------- Standard nonlinear LS (no weights) ----------
mdl_std = fitnlm(x, y, modfun, beta0);   % NonlinearModel object
b_std   = mdl_std.Coefficients.Estimate; % [b1; b2]
ci_std  = coefCI(mdl_std, 0.05);         % 95% CI

fprintf('\n--- Standard fit (fitnlm) ---\n');
fprintf('b1 = %.6g  (95%% CI: [%.6g, %.6g])\n', b_std(1), ci_std(1,1), ci_std(1,2));
fprintf('b2 = %.6g  (95%% CI: [%.6g, %.6g])\n', b_std(2), ci_std(2,1), ci_std(2,2));
fprintf('RMSE = %.4f | AIC = %.2f | BIC = %.2f\n', mdl_std.RMSE, ...
        mdl_std.ModelCriterion.AIC, mdl_std.ModelCriterion.BIC);

% ---------- Weighted nonlinear LS (using given errors) ----------
mdl_w = fitnlm(x, y, modfun, beta0, 'Weights', w);
b_w   = mdl_w.Coefficients.Estimate;
ci_w  = coefCI(mdl_w, 0.05);
fprintf('\n--- Weighted fit (fitnlm, Weights = 1/sigma^2) ---\n');
fprintf('b1 = %.6g  (95%% CI: [%.6g, %.6g])\n', b_w(1), ci_w(1,1), ci_w(1,2));
fprintf('b2 = %.6g  (95%% CI: [%.6g, %.6g])\n', b_w(2), ci_w(2,1), ci_w(2,2));
fprintf('RMSE = %.4f | AIC = %.2f | BIC = %.2f\n', mdl_w.RMSE, ...
        mdl_w.ModelCriterion.AIC, mdl_w.ModelCriterion.BIC);

% ---------- Visual comparison ----------
xx = linspace(min(x), max(x), 200)';
[y_std, CI_std] = predict(mdl_std, xx, 'Prediction','curve');   % curve CI
[y_w,   CI_w]   = predict(mdl_w,   xx, 'Prediction','curve');

figure('Color','w');
errorbar(x, y, sig, 'ko','MarkerFaceColor','k','DisplayName','Data ± σ'); hold on;
plot(xx, y_std, 'b-',  'LineWidth',1.8, 'DisplayName','Standard fit');
plot(xx, y_w,   'r--', 'LineWidth',1.8, 'DisplayName','Weighted fit');
xlabel('x'); ylabel('y'); grid on; legend('Location','southeast');
title('fitnlm: Standard vs Weighted Nonlinear Fit');