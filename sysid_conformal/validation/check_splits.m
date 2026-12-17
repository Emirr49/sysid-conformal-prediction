function R = check_splits(S, sysR)
%CHECK_SPLITS  Are the splits big enough, and do they look alike?
%   N_eff     : calibration size corrected for autocorrelation.
%   KS        : max gap between CDFs (assumes iid -> only a rough guide here).
%   PSD dist  : RMS gap between log spectra in dB (main "same spec" metric).

alpha  = 0.10;
names  = ["Train", "Cal", "Test"];
splits = {S.idx_tr, S.idx_cal, S.idx_te};
fs     = 1 / S.Ts;

% --- size ---
n_cal   = numel(S.idx_cal);
rho     = acf(S.v(S.idx_cal), 1);  rho = rho(2);
R.n_eff = n_cal * (1 - rho) / (1 + rho);
cov_sd  = @(n) 100 * sqrt(alpha*(1-alpha) / (n+2));   % coverage spread, %

fprintf("\n=== D. SPLITS ===\n");
fprintf("Sizes: train %d / cal %d / test %d\n", cellfun(@numel, splits));
fprintf("Train samples per ARX parameter = %.0f\n", numel(S.idx_tr) / 4);
fprintf("Cal N_eff = %.0f -> coverage spread ±%.1f%% (nominal ±%.1f%%)\n", ...
    R.n_eff, cov_sd(R.n_eff), cov_sd(n_cal));

% --- similarity, every pair ---
pairs = [1 2; 1 3; 2 3];
R.table = table('Size', [3 4], 'VariableTypes', repmat("double", 1, 4), ...
    'VariableNames', ["KS_p_u", "KS_p_y", "PSD_dB_u", "PSD_dB_y"]);
for i = 1:3
    a = splits{pairs(i,1)};  b = splits{pairs(i,2)};
    [~, R.table.KS_p_u(i)] = ks2(S.u(a), S.u(b));
    [~, R.table.KS_p_y(i)] = ks2(S.y(a), S.y(b));
    R.table.PSD_dB_u(i) = psd_dist(S.u(a), S.u(b), fs);
    R.table.PSD_dB_y(i) = psd_dist(S.y(a), S.y(b), fs);
end
R.table.Properties.RowNames = names(pairs(:,1)) + "-" + names(pairs(:,2));
disp(R.table)

verdict("Train > 50 samples/parameter", numel(S.idx_tr)/4 > 50);
verdict("Cal N_eff >= 100",              R.n_eff >= 100);
verdict("Splits spectrally alike (PSD dist < 3 dB)", all(R.table{:, 3:4} < 3, "all"));
end
