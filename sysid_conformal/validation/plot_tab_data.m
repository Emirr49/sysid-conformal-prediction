function plot_tab_data(parent, S, noiseR)
%PLOT_TAB_DATA  Input and output on one page, splits shaded.

tl = tiledlayout(parent, 2, 1, TileSpacing="compact");
title(tl, sprintf("SNR = %.1f dB  |  Train %d / Cal %d / Test %d", ...
    noiseR.snr, numel(S.idx_tr), numel(S.idx_cal), numel(S.idx_te)));

ax1 = nexttile(tl);
shade_splits(S, [-1.3 1.3]);
stairs(S.t, S.u, "k");
ylim([-1.3 1.3]); ylabel("u"); title("Input (PRBS)"); grid on

ax2 = nexttile(tl);
yl = [min(S.y) max(S.y)] * 1.15;
shade_splits(S, yl);
plot(S.t, S.y, Color=[0.6 0.6 0.6], DisplayName="measured y");
plot(S.t, S.y_clean, "k", DisplayName="noise-free y");
ylim(yl); ylabel("y"); xlabel("Time (s)"); title("Output"); grid on
legend(Location="northeast")

linkaxes([ax1 ax2], "x");
xlim([S.t(1) S.t(end)]);
end
