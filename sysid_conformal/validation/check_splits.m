function R = check_splits(S, sysR) %#ok<INUSD>
%CHECK_SPLITS  Are the splits big enough, and do they look alike?
%   N_eff    : calibration size corrected for autocorrelation.
%   KS       : max gap between CDFs (assumes iid -> only a rough guide here).
%   PSD perm : chunk-permutation test for log-PSD distance (replaces magic 3 dB).

alpha  = 0.10;
names  = ["Train", "Cal", "Test"];
splits = {S.idx_tr, S.idx_cal, S.idx_te};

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
cols  = ["KS_p_u","KS_p_y","PSD_u_dB","PSD_u_95","PSD_u_p","PSD_y_dB","PSD_y_95","PSD_y_p"];
R.table = table('Size', [3 numel(cols)], 'VariableTypes', repmat("double", 1, numel(cols)), ...
    'VariableNames', cols);
perm_u = cell(1, 3);  perm_y = cell(1, 3);

for i = 1:3
    a = splits{pairs(i,1)};  b = splits{pairs(i,2)};
    pair_name = names(pairs(i,1)) + "-" + names(pairs(i,2));
    [~, R.table.KS_p_u(i)] = ks2(S.u(a), S.u(b));
    [~, R.table.KS_p_y(i)] = ks2(S.y(a), S.y(b));

    [du, pu, tu, nu] = psd_perm_test(S.u(a), S.u(b), 128, 1000);
    [dy, py, ty, ny] = psd_perm_test(S.y(a), S.y(b), 128, 1000);
    R.table{i, 3:8}  = [du, tu, pu, dy, ty, py];

    perm_u{i} = struct(label="u: " + pair_name, d_obs=du, thresh95=tu, p_val=pu, d_null=nu);
    perm_y{i} = struct(label="y: " + pair_name, d_obs=dy, thresh95=ty, p_val=py, d_null=ny);
end
R.perm = [perm_u{:}, perm_y{:}];
R.table.Properties.RowNames = names(pairs(:,1)) + "-" + names(pairs(:,2));
disp(R.table)

verdict("Train > 50 samples/parameter", numel(S.idx_tr)/4 > 50);
verdict("Cal N_eff >= 100",              R.n_eff >= 100);
verdict("Splits spectrally alike (PSD perm p > 0.05)", ...
    all(R.table.PSD_u_p > 0.05) && all(R.table.PSD_y_p > 0.05));
end
