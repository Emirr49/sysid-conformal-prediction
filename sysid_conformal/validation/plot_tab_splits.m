function plot_tab_splits(parent, S, noiseR, splitR)
%PLOT_TAB_SPLITS  Do the splits share the same spectrum / distribution?

names  = ["Train", "Cal", "Test"];
splits = {S.idx_tr, S.idx_cal, S.idx_te};
cols   = split_colors();
fs     = 1 / S.Ts;
tl     = tiledlayout(parent, 2, 2, TileSpacing="compact");

signals = {S.u, S.y};  labels = ["Input", "Output"];
for s = 1:2
    nexttile(tl); hold on
    for k = 1:3
        x = signals{s}(splits{k});
        [P, f] = welch(x - mean(x), 256, fs);
        plot(f, 10*log10(P), Color=cols(k,:), DisplayName=names(k));
    end
    hold off; grid on; xlabel("Hz"); ylabel("dB/Hz"); legend
    title(labels(s) + " spectrum per split")
end

nexttile(tl); hold on
for k = 1:3
    ys = sort(S.y(splits{k}));
    stairs(ys, (1:numel(ys))/numel(ys), Color=cols(k,:), DisplayName=names(k));
end
hold off; grid on; xlabel("y"); ylabel("CDF"); legend(Location="southeast")
title("Output CDF per split (lines on top of each other = good)")

nexttile(tl);
stem(0:50, noiseR.acf, "filled", MarkerSize=3); grid on
yline(2/sqrt(S.N) * [-1 1], "r--");
xlabel("lag");
title(sprintf("Noise autocorrelation -> cal N_{eff} = %.0f", splitR.n_eff))
end
