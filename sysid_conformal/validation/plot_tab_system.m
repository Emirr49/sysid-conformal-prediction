function plot_tab_system(parent, S, sysR, inR)
%PLOT_TAB_SYSTEM  Pole-zero map, step, plant gain vs input spectrum, PE.

G  = S.sys_true;
tl = tiledlayout(parent, 2, 2, TileSpacing="compact");

nexttile(tl); pzmap(G); grid on
title("Pole-zero map (inside unit circle = stable)")

nexttile(tl); step(G, 0:S.Ts:3*sysR.info.SettlingTime); grid on
title(sprintf("Step: overshoot %.0f%%, settling %.1f s", ...
    sysR.info.Overshoot, sysR.info.SettlingTime))

nexttile(tl);
[mag, ~, w] = bode(G, logspace(-1, log10(pi/S.Ts), 300));
yyaxis left;  semilogx(w/2/pi, 20*log10(squeeze(mag))); ylabel("|G| (dB)")
yyaxis right; semilogx(inR.f(2:end), 10*log10(inR.Pu(2:end))); ylabel("input PSD (dB/Hz)")
xline(sysR.f_bw, "k--", "plant bw");
xline(inR.band_edge, "r--", "PRBS edge");
xlabel("Hz"); title("Plant gain vs input spectrum"); grid on

nexttile(tl); bar(inR.sv / inR.sv(1)); set(gca, YScale="log"); grid on
xlabel("index"); title(sprintf("Input singular values: PE order = %d", inR.pe))
end
