function plot_tab_perm(parent, splitR)
%PLOT_TAB_PERM  Empirical null histograms for the chunk-permutation PSD test.

tl = tiledlayout(parent, 2, 3, TileSpacing="compact");
title(tl, "PSD permutation test (L = 128, B = 1000)  |  pass if d_{obs} < 95th pct (p > 0.05)");

for k = 1:numel(splitR.perm)
    res = splitR.perm(k);
    nexttile(tl);
    histogram(res.d_null, 25, FaceColor=[0.75 0.82 0.92], EdgeColor="none", ...
        DisplayName="d_{null}"); hold on
    xline(res.thresh95, "r--", LineWidth=1.4, DisplayName=sprintf("95th pct (%.2f dB)", res.thresh95));
    xline(res.d_obs,    "k-",  LineWidth=1.8, DisplayName=sprintf("d_{obs} (%.2f dB)", res.d_obs));
    hold off; grid on
    xlabel("RMS log-PSD dist (dB)"); ylabel("count");
    title(sprintf("%s  |  p = %.3f", res.label, res.p_val));
    legend(Location="northeast");
end
end
