function R = check_noise(S)
%CHECK_NOISE  SNR = var(noise-free output) / var(noise), in dB.

snr = @(idx) 10*log10(var(S.y_clean(idx)) / var(S.v(idx)));
splits = {S.idx_tr, S.idx_cal, S.idx_te};

R.snr       = snr(1:S.N);
R.snr_split = cellfun(snr, splits);
R.acf       = acf(S.v, 50);                 % noise autocorrelation

fprintf("\n=== C. NOISE ===\n");
fprintf("SNR = %.1f dB  (train %.1f / cal %.1f / test %.1f)\n", R.snr, R.snr_split);
fprintf("Noise lag-1 autocorr = %.2f (0 = white)\n", R.acf(2));

verdict("SNR > 10 dB", R.snr > 10);
end
