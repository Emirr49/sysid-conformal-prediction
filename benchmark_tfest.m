function results = benchmark_tfest(num_true, den_true, noise_std, custom_param, do_plot)
% BENCHMARK_TFEST Compares custom my_tfest_2_1 against MATLAB's built-in tfest.
%
% Usage:
%   results = benchmark_tfest() % Runs with default parameters
%   results = benchmark_tfest([3, 10], [1, 4, 25], 0.08, 5, true)

%%\ 0. Handle Default Arguments
if nargin < 1 || isempty(num_true),     num_true = [3, 10]; end
if nargin < 2 || isempty(den_true),     den_true = [1, 4, 25]; end
if nargin < 3 || isempty(noise_std),    noise_std = 0.08; end
if nargin < 4 || isempty(custom_param), custom_param = 5; end
if nargin < 5 || isempty(do_plot),      do_plot = true; end

rng(42); % Fix random seed for reproducibility

%%\ 1. Generate Synthetic Data from Known Plant
Ts = 0.01;
t = (0:Ts:15)';
u = sign(sin(0.5*t)) + 0.5*randn(size(t)); % Rich excitation signal

sys_true = tf(num_true, den_true);
y_clean = lsim(sys_true, u, t);
y_noisy = y_clean + noise_std * randn(size(t)); % Add measurement noise

% Package into iddata object for MATLAB's tfest
data = iddata(y_noisy, u, Ts);

%%\ 2. Run Custom Implementation (my_tfest_2_1)
tic;
[num_custom, den_custom] = my_tfest_2_1(u, y_noisy, Ts, custom_param);
time_custom = toc;
sys_custom = tf(num_custom, den_custom);

%%\ 3. Run MATLAB Built-in tfest
% Force zero initial conditions to match my_tfest_2_1's assumptions
opt = tfestOptions('InitialCondition', 'zero', 'Display', 'off');

tic;
sys_matlab = tfest(data, 2, 1, opt);
time_matlab = toc;

%%\ 4. Compute Fit Metrics (NRMSE Fit %)
y_sim_custom = lsim(sys_custom, u, t);
y_sim_matlab = lsim(sys_matlab, u, t);

fit_custom = 100 * (1 - norm(y_noisy - y_sim_custom) / norm(y_noisy - mean(y_noisy)));
fit_matlab = 100 * (1 - norm(y_noisy - y_sim_matlab) / norm(y_noisy - mean(y_noisy)));

%%\ 5. Print Comparison Table
num_str = sprintf('Num [%g, %g]', num_true(1), num_true(2));
den_str = sprintf('Den [1, %g, %g]', den_true(2), den_true(3));

fprintf('=================================================================\n');
fprintf('%-18s | %-18s | %-18s\n', 'Metric', 'Custom (my_tfest)', 'MATLAB (tfest)');
fprintf('=================================================================\n');
fprintf('%-18s | [%6.3f, %6.3f]   | [%6.3f, %6.3f]\n', ...
    num_str, num_custom(1), num_custom(2), sys_matlab.Numerator(1), sys_matlab.Numerator(2));
fprintf('%-18s | [1, %5.3f, %5.3f] | [1, %5.3f, %5.3f]\n', ...
    den_str, den_custom(2), den_custom(3), sys_matlab.Denominator(2), sys_matlab.Denominator(3));
fprintf('%-18s | %16.2f %% | %16.2f %%\n', 'Fit (NRMSE)', fit_custom, fit_matlab);
fprintf('%-18s | %15.4f s | %15.4f s\n', 'Execution Time', time_custom, time_matlab);
fprintf('=================================================================\n');

%%\ 6. Visual Comparison (Step & Bode)
if do_plot
    figure('Name', 'Custom vs MATLAB tfest Comparison');
    subplot(2,1,1);
    step(sys_true, 'k--', sys_custom, 'b-', sys_matlab, 'r:');
    legend('True System', 'Custom my\_tfest', 'MATLAB tfest', 'Location', 'best');
    title('Step Response Comparison');
    grid on;

    subplot(2,1,2);
    bode(sys_true, 'k--', sys_custom, 'b-', sys_matlab, 'r:');
    title('Frequency Response (Bode) Comparison');
    grid on;
end

%%\ 7. Package Outputs
results.sys_true = sys_true;
results.sys_custom = sys_custom;
results.sys_matlab = sys_matlab;
results.fit_custom = fit_custom;
results.fit_matlab = fit_matlab;
results.time_custom = time_custom;
results.time_matlab = time_matlab;
end

%[appendix]{"version":"1.0"}
%---
