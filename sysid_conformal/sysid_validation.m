% Sytem Validation Experiment:

%% Stationary SysID + Plain Split Conformal Prediction (With Sanity Checks)
clear; clc; rng(42, "twister");

%% 1. Generate Single Stationary Trajectory & Verify Plant Physics
Ts = 0.05;
N  = 3000;
t  = (0:N-1)' * Ts;

% Ground-truth discrete-time 2nd-order underdamped plant
% G(z) = (0.045*z + 0.042) / (z^2 - 1.75*z + 0.83)
% or in negative powers of z:
% G(z) = (0.045*z^-1 + 0.042*z^-2) / (1 - 1.75*z^-1 + 0.83*z^-2)
sys_true = tf([0 0.045 0.042], [1 -1.75 0.83], Ts);

% --- SANITY CHECK 1: Stability, Poles, Damping & DC Gain ---
poles_true = pole(sys_true);
fprintf("=== Plant Sanity Check ===\n");
fprintf("Discrete Poles: %.4f %+.4fj (Magnitude: %.4f < 1 -> Stable: %d)\n", ...
    real(poles_true(1)), imag(poles_true(1)), abs(poles_true(1)), all(abs(poles_true) < 1));
fprintf("DC Gain: %.4f\n", dcgain(sys_true)); %% s = 0 ile buluyor. %% s= jw
damp(sys_true) % Prints natural frequency, damping ratio, and time constant

% Stationary excitation: PRBS (band = [0 0.25]*Nyquist, range = [-1, 1])
u = idinput(N, "prbs", [0 0.25], [-1 1]);

% Autocorrelated AR(1) noise: H(z) = 1 / (1 - 0.88 z^-1) -> 1st-order filter
e_white = 0.05 * randn(N, 1); % Slightly cleaner SNR so dynamics are clearly visible
v_corr  = filter(1, [1 -0.88], e_white);

y_clean = lsim(sys_true, u, t);
y       = y_clean + v_corr;

snr_db = 10 * log10(sum(y_clean.^2) / sum(v_corr.^2));
fprintf("Signal-to-Noise Ratio (SNR): %.2f dB\n\n", snr_db);

%% 2. Contiguous Temporal Split
% Train: 1..1200 (40%) | Calibration: 1201..2100 (30%) | Test: 2101..3000 (30%)
idx_tr  = 1:1200;
idx_cal = 1201:2100;
idx_te  = 2101:3000;

data_tr  = iddata(y(idx_tr),  u(idx_tr),  Ts);
data_cal = iddata(y(idx_cal), u(idx_cal), Ts);
data_te  = iddata(y(idx_te),  u(idx_te),  Ts);

%% 3. System Identification (TF vs. ARX)
sys_tf  = tfest(data_tr, 2);
sys_arx = arx(data_tr, [2 2 1]);

% Convert ARX polynomial model to its input-output transfer function G(z) = B(z)/A(z)
sys_arx_tf = tf(sys_arx.B, sys_arx.A, Ts);

%% SANITY CHECK 2: Step Response & Full System Output Plot
figure("Name", "1. Plant & SysID Verification")
tiledlayout(2, 1)

% Top: Step Response Comparison (True vs. TF vs. ARX)
nexttile
step(sys_true, "k", sys_tf, "r--", sys_arx_tf, "b:", 3.0)
legend(["True Plant", "Estimated TF (tfest)", "Estimated ARX (B/A)"], Location="southeast")
title("Step Response Verification (Stability, Overshoot & Settling Time)")
grid on

% Bottom: Full Time-Series Input/Output with Split Boundaries
nexttile
plot(t, y, Color=[0.6 0.6 0.6], LineWidth=0.8); hold on
plot(t, y_clean, "k", LineWidth=1.2)
xline(t(idx_cal(1)), "r--", "Cal Start", LineWidth=1.5, LabelVerticalAlignment="bottom")
xline(t(idx_te(1)),  "b--", "Test Start", LineWidth=1.5, LabelVerticalAlignment="bottom")
hold off
title("Full System Output y(t) Across Train / Calibration / Test Splits")
xlabel("Time (s)"); ylabel("Output y"); grid on
legend(["Noisy Output y", "Noise-Free Output y_{clean}"], Location="northeast")

%% 4. 1-Step-Ahead Predictions & Residual Distribution Check
ypred_tr_tf  = predict(sys_tf, data_tr, 1);
ypred_cal_tf = predict(sys_tf, data_cal, 1);
ypred_te_tf  = predict(sys_tf, data_te, 1);

ypred_tr_arx  = predict(sys_arx, data_tr, 1);
ypred_cal_arx = predict(sys_arx, data_cal, 1);
ypred_te_arx  = predict(sys_arx, data_te, 1);

% Signed residuals r_t = y_t - y_hat_t across all 3 splits
res_tr_tf  = data_tr.y  - ypred_tr_tf.y;
res_cal_tf = data_cal.y - ypred_cal_tf.y;
res_te_tf  = data_te.y  - ypred_te_tf.y;

res_tr_arx  = data_tr.y  - ypred_tr_arx.y;
res_cal_arx = data_cal.y - ypred_cal_arx.y;
res_te_arx  = data_te.y  - ypred_te_arx.y;

%% SANITY CHECK 3: Residual Histograms Across Splits ("Rezidu ne kadar benzer?")
figure("Name", "2. Residual Similarity Across Splits")
tiledlayout(1, 2)

nexttile
histogram(res_tr_tf,  Normalization="pdf", FaceAlpha=0.4); hold on
histogram(res_cal_tf, Normalization="pdf", FaceAlpha=0.4)
histogram(res_te_tf,  Normalization="pdf", FaceAlpha=0.4); hold off
title("TF Residuals (Train vs. Cal vs. Test)")
xlabel("Residual (y - y_{hat})"); ylabel("Density"); grid on
legend(["Train", "Calibration", "Test"])

nexttile
histogram(res_tr_arx,  Normalization="pdf", FaceAlpha=0.4); hold on
histogram(res_cal_arx, Normalization="pdf", FaceAlpha=0.4)
histogram(res_te_arx,  Normalization="pdf", FaceAlpha=0.4); hold off
title("ARX Residuals (Train vs. Cal vs. Test)")
xlabel("Residual (y - y_{hat})"); ylabel("Density"); grid on
legend(["Train", "Calibration", "Test"])

%% 5. Plain Split Conformal Calibration (Target Coverage: 90%)
alpha = 0.10;
n_cal = numel(idx_cal);
p_cal = min(1, (1 + 1/n_cal) * (1 - alpha));

s_cal_tf = abs(res_cal_tf);
q_tf     = quantile(s_cal_tf, p_cal);
yint_tf  = [ypred_te_tf.y - q_tf, ypred_te_tf.y + q_tf];

s_cal_arx = abs(res_cal_arx);
q_arx     = quantile(s_cal_arx, p_cal);
yint_arx  = [ypred_te_arx.y - q_arx, ypred_te_arx.y + q_arx];

cov_tf  = (data_te.y >= yint_tf(:,1))  & (data_te.y <= yint_tf(:,2));
cov_arx = (data_te.y >= yint_arx(:,1)) & (data_te.y <= yint_arx(:,2));

fprintf("=== Conformal Prediction Results ===\n");
fprintf("Target Coverage: %.1f%%\n", (1 - alpha)*100);
fprintf("TF  Global Test Coverage: %.2f%% | Interval Half-Width q: %.4f\n", mean(cov_tf)*100, q_tf);
fprintf("ARX Global Test Coverage: %.2f%% | Interval Half-Width q: %.4f\n", mean(cov_arx)*100, q_arx);

%% 6. Visualize Exchangeability Failure
t_te = t(idx_te);

figure("Name", "3. Conformal Coverage & Non-Exchangeability")
tiledlayout(2, 2)

nexttile
plot(t_te, data_te.y, "k", LineWidth=1); hold on
plot(t_te, yint_tf, "r--", LineWidth=1.2); hold off
title(sprintf("Method 1: TF (Global Cov: %.1f%%)", mean(cov_tf)*100))
xlabel("Time (s)"); ylabel("y"); grid on
legend(["True Output", "Conformal Bounds"], Location="best")

nexttile
plot(t_te, data_te.y, "k", LineWidth=1); hold on
plot(t_te, yint_arx, "b--", LineWidth=1.2); hold off
title(sprintf("Method 2: ARX (Global Cov: %.1f%%)", mean(cov_arx)*100))
xlabel("Time (s)"); ylabel("y"); grid on
legend(["True Output", "Conformal Bounds"], Location="best")

nexttile
plot(t_te, movmean(cov_tf, 40), "r", LineWidth=1.5); hold on
plot(t_te, movmean(cov_arx, 40), "b", LineWidth=1.5)
yline(1 - alpha, "k--", LineWidth=1.2); hold off
ylim([0.3 1.05])
title("Rolling 40-Step Coverage (Clustered Violations)")
xlabel("Time (s)"); ylabel("Local Coverage"); grid on
legend(["TF Rolling Cov", "ARX Rolling Cov", "Target 90%"], Location="southwest")

nexttile
autocorr(s_cal_tf, NumLags=30)
title("ACF of Conformity Scores s_t")
grid on

%% SANITY CHECK 4: Quantitative Split Equivalence Metrics
fprintf("=== Split Distribution Equivalence (Train vs. Cal vs. Test) ===\n");

% 1. Mean and Standard Deviation of Input u, Output y, and ARX Residuals
splits_idx = {idx_tr, idx_cal, idx_te};
split_names = ["Train", "Cal  ", "Test "];
res_splits = {res_tr_arx, res_cal_arx, res_te_arx};

for k = 1:3
    idx = splits_idx{k};
    fprintf("%s | u_std: %.4f | y_std: %.4f | res_mean: %+.4f | res_std: %.4f\n", ...
        split_names(k), std(u(idx)), std(y(idx)), mean(res_splits{k}), std(res_splits{k}));
end

% 2. Two-Sample Kolmogorov-Smirnov (KS) Test on Calibration vs. Test Residuals
% H0: Calibration and Test residuals come from the exact same continuous distribution
[~, p_ks_tf,  ks_stat_tf]  = kstest2(res_cal_tf,  res_te_tf);
[~, p_ks_arx, ks_stat_arx] = kstest2(res_cal_arx, res_te_arx);

% 3. 1D Wasserstein Distance (Exact average shift between sorted empirical distributions)
n_min = min(numel(res_cal_arx), numel(res_te_arx));
w1_tf  = mean(abs(sort(res_cal_tf(1:n_min))  - sort(res_te_tf(1:n_min))));
w1_arx = mean(abs(sort(res_cal_arx(1:n_min)) - sort(res_te_arx(1:n_min))));

fprintf("\nCal vs. Test Distribution Match:\n");
fprintf("TF  Residuals -> KS stat: %.4f (p = %.3f) | Wasserstein-1 Dist: %.4f\n", ks_stat_tf,  p_ks_tf,  w1_tf);
fprintf("ARX Residuals -> KS stat: %.4f (p = %.3f) | Wasserstein-1 Dist: %.4f\n\n", ks_stat_arx, p_ks_arx, w1_arx);

% 4. Model Fit Quality (NRMSE Fit %)
fprintf("Model Fit on Training Data -> TF: %.2f%% | ARX: %.2f%%\n\n", ...
    sys_tf.Report.Fit.FitPercent, sys_arx.Report.Fit.FitPercent);
% 1. Check Variance & 90th-Percentile Residual Stability
fprintf("Res Std  -> Tr: %.4f | Cal: %.4f | Te: %.4f\n", std(res_tr), std(res_cal), std(res_te));
fprintf("Res Q90  -> Tr: %.4f | Cal: %.4f | Te: %.4f\n", ...
    quantile(abs(res_tr), 0.9), quantile(abs(res_cal), 0.9), quantile(abs(res_te), 0.9));

% 2. Check Effective Calibration Sample Size
acf_vals = autocorr(abs(res_cal), NumLags=1);
rho1 = acf_vals(2);
N_eff = numel(res_cal) * (1 - rho1^2) / (1 + rho1^2);
fprintf("Nominal N_cal: %d | Effective N_eff: %.1f (Target >= 100)\n", numel(res_cal), N_eff);

% 3. Check Input Spectral Equivalence (PSD)
figure
pwelch(u(idx_tr),  [], [], [], 1/Ts); hold on
pwelch(u(idx_cal), [], [], [], 1/Ts)
pwelch(u(idx_te),  [], [], [], 1/Ts); hold off
legend(["Train PSD", "Cal PSD", "Test PSD"])
title("Input Excitation Spectral Equivalence Across Splits")

