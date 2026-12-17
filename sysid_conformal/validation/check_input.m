function R = check_input(S, sysR)
%CHECK_INPUT  Is the input rich enough to identify the plant?
%   PE order : rank of the input autocorrelation matrix. Need >= 2*order = 4. 

%%% PE: Persistance of exication. girdi başına elde edilen bilginin derecesi. 
%%% least square çözmek için gerekli min sayı param sayısı.

%   Band     : PRBS band edge should be above the plant bandwidth.
%   Power    : most input power should sit where the plant responds.

u  = S.u - mean(S.u); %%% S bir struct.
fs = 1 / S.Ts;

r      = xcorr_biased(u, 19);
R.sv   = svd(toeplitz(r));
R.pe   = sum(R.sv > 1e-6 * R.sv(1));

[R.Pu, R.f] = welch(u, 256, fs);
in_band     = R.f <= 2 * sysR.f_bw;
R.pow_in_bw = trapz(R.f(in_band), R.Pu(in_band)) / trapz(R.f, R.Pu);
R.band_edge = S.prbs_band(2) * fs/2;        % Hz

fprintf("\n=== B. INPUT ===\n");
fprintf("PE order = %d, crest factor = %.2f\n", R.pe, max(abs(u)) / rms(u));
fprintf("PRBS band edge = %.2f Hz (plant bw %.2f Hz)\n", R.band_edge, sysR.f_bw);
fprintf("Input power below 2*bw = %.0f%%\n", 100 * R.pow_in_bw);

verdict("PE order >= 4",                   R.pe >= 4);
verdict("Band covers plant bandwidth",     R.band_edge >= sysR.f_bw);
verdict(">= 50%% power where plant responds", R.pow_in_bw >= 0.5);
end
