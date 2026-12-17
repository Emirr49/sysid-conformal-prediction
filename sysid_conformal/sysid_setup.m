function S = sysid_setup()
%SYSID_SETUP Single source of truth for the plant, input, noise and splits.
%   Both sysid_conformal.m and sysid_validation.m call this, so they are
%   guaranteed to use the SAME system, input, noise and split indices.
%
%   S fields: Ts, N, t, sys_true, noise_filt, u, e_white, v, y_clean, y,
%             idx_tr, idx_cal, idx_te, prbs_band, noise_std

rng(42, "twister");

S.Ts = 0.05;
S.N  = 4092;   % exact full PRBS period for band [0 0.25]: 4 * (2^10 - 1)
S.t  = (0:S.N-1)' * S.Ts;

% Ground-truth discrete-time 2nd-order underdamped plant
% G(z) = (0.045 z^-1 + 0.042 z^-2) / (1 - 1.75 z^-1 + 0.83 z^-2)
S.sys_true = tf([0 0.045 0.042], [1 -1.75 0.83], S.Ts);

% Input: PRBS, band [0 0.25] (fraction of Nyquist) -> clock period 4 samples
S.prbs_band = [0 0.25];
S.u = idinput(S.N, "prbs", S.prbs_band, [-1 1]);

% Noise: AR(1) coloured noise  H(z) = 1 / (1 - 0.88 z^-1)
S.noise_std  = 0.08;
S.noise_filt = tf(1, [1 -0.88], S.Ts, Variable="z^-1");
S.e_white = S.noise_std * randn(S.N, 1);
S.v       = filter(1, [1 -0.88], S.e_white);

S.y_clean = lsim(S.sys_true, S.u, S.t);
S.y       = S.y_clean + S.v;

% Contiguous temporal split: Train 1200 / Cal 1800 / Test 1092
% Larger Cal pushes effective calibration size N_eff >= 100 under AR(1) noise.
S.idx_tr  = 1:1200;
S.idx_cal = 1201:3000;
S.idx_te  = 3001:4092;
end
