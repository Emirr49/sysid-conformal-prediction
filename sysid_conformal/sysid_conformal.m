% SysId + Conformal Prediction
% Lets see what happens when exchangibility breaks.

%% Stationary SysID + Plain Split Conformal Prediction
clear; clc; rng(42, "twister");

%% 1. Generate Single Stationary Trajectory (Same Distribution Throughout)
Ts = 0.05;
N  = 3000;
t  = (0:N-1)' * Ts;

% Ground-truth discrete-time 2nd-order underdamped plant
sys_true = tf([0 0.045 0.042], [1 -1.75 0.83], Ts);

% Stationary excitation: Pseudo-Random Binary Sequence (PRBS) or multisine
% Constant frequency content and amplitude across the entire 1..N run
u = idinput(N, "prbs", [0 0.25], [-1 1]); 
%% sysid input generation. 3rd input is band. sample clock freq. 4th is range. 
%% min and max value, either min or max. both input are 2nd input dependent, type.  

% Autocorrelated (AR(1)) process noise + measurement noise
% This keeps the marginal distribution stationary while breaking exchangeability!
e_white = 0.08 * randn(N, 1);
v_corr  = filter(1, [1 -0.88], e_white);
%% tf of a filter. numerator, denumarator, input. denujmarator is order of 2
%% result is slow drifting wave. red noise.

y = lsim(sys_true, u, t) + v_corr;

%% 2. Contiguous Temporal Split (Zero Data Leakage, Identical Marginal Distribution)
% Train: 1..1200 (40%) | Calibration: 1201..2100 (30%) | Test: 2101..3000 (30%)
idx_tr  = 1:1200;
idx_cal = 1201:2100;
idx_te  = 2101:3000;

data_tr  = iddata(y(idx_tr),  u(idx_tr),  Ts);
data_cal = iddata(y(idx_cal), u(idx_cal), Ts);
data_te  = iddata(y(idx_te),  u(idx_te),  Ts);

%% 3. Method 1: Transfer Function Estimation (tfest)
sys_tf = tfest(data_tr, 2); % 2-pole discrete transfer function

ypred_cal_tf = predict(sys_tf, data_cal, 1);
ypred_te_tf  = predict(sys_tf, data_te, 1);

%% 4. Method 2: ARX / Nonlinear ARX Estimation (arx or nlarx)
% Using ARX([na nb nk]) as a clean second parametric baseline (swap to nlarx if desired)
sys_arx = arx(data_tr, [2 2 1]);

ypred_cal_arx = predict(sys_arx, data_cal, 1);
ypred_te_arx  = predict(sys_arx, data_te, 1);

%% 5. Plain Split Conformal Calibration (Target Coverage: 90%)
alpha = 0.10;
n_cal = numel(idx_cal);
p_cal = min(1, (1 + 1/n_cal) * (1 - alpha));

% --- Calibrate TF ---
s_cal_tf = abs(data_cal.y - ypred_cal_tf.y);
q_tf     = quantile(s_cal_tf, p_cal);
yint_tf  = [ypred_te_tf.y - q_tf, ypred_te_tf.y + q_tf];

% --- Calibrate ARX ---
s_cal_arx = abs(data_cal.y - ypred_cal_arx.y);
q_arx     = quantile(s_cal_arx, p_cal);
yint_arx  = [ypred_te_arx.y - q_arx, ypred_te_arx.y + q_arx];

%% 6. Evaluate Global Coverage vs. Local Rolling Coverage
cov_tf  = (data_te.y >= yint_tf(:,1))  & (data_te.y <= yint_tf(:,2));
cov_arx = (data_te.y >= yint_arx(:,1)) & (data_te.y <= yint_arx(:,2));

fprintf("Target Coverage: %.1f%%\n", (1 - alpha)*100);
fprintf("TF  Global Test Coverage: %.2f%% | Interval Half-Width q: %.4f\n", mean(cov_tf)*100, q_tf);
%% interval half width is q, the value we +- to mean. width of band is 2q so...
fprintf("ARX Global Test Coverage: %.2f%% | Interval Half-Width q: %.4f\n", mean(cov_arx)*100, q_arx);

%% 7. Visualize Why Exchangeability Failure Breaks Local Guarantees
t_te = t(idx_te);

figure
tiledlayout(2, 2)

% Top-Left: TF Predictions & Conformal Interval
nexttile
plot(t_te, data_te.y, "k", LineWidth=1); hold on
plot(t_te, yint_tf, "r--", LineWidth=1.2); hold off
title(sprintf("Method 1: TF (Global Cov: %.1f%%)", mean(cov_tf)*100))
xlabel("Time (s)"); ylabel("y"); grid on
legend(["True Output", "Conformal Bounds"], Location="best")

% Top-Right: ARX Predictions & Conformal Interval
nexttile
plot(t_te, data_te.y, "k", LineWidth=1); hold on
plot(t_te, yint_arx, "b--", LineWidth=1.2); hold off
title(sprintf("Method 2: ARX (Global Cov: %.1f%%)", mean(cov_arx)*100))
xlabel("Time (s)"); ylabel("y"); grid on
legend(["True Output", "Conformal Bounds"], Location="best")

% Bottom-Left: Rolling Coverage (Window = 40 steps)
nexttile
plot(t_te, movmean(cov_tf, 40), "r", LineWidth=1.5); hold on
plot(t_te, movmean(cov_arx, 40), "b", LineWidth=1.5)
yline(1 - alpha, "k--", LineWidth=1.2); hold off
ylim([0.3 1.05])
title("Rolling 40-Step Coverage (Clustered Violations!)")
xlabel("Time (s)"); ylabel("Local Coverage"); grid on
legend(["TF Rolling Cov", "ARX Rolling Cov", "Target 90%"], Location="southwest")

% Bottom-Right: Residual Autocorrelation (Proof of Non-Exchangeability)
nexttile
autocorr(s_cal_tf, NumLags=30)
title("Autocorrelation of Conformity Scores s_t (Non-Zero = Not Exchangeable)")
grid on