% SYSID_VALIDATION  Sanity checks for the SysID + conformal experiment.
% Uses the exact same data as sysid_conformal.m (both call sysid_setup.m).
%
% Checks:
%   A. System  - does the plant make sense? (stability, damping, DC gain, phase)
%   B. Input   - is it exciting enough? (PE order, band vs plant bandwidth, crest)
%   C. Noise   - SNR (total and per split), noise colour
%   D. Splits  - sizes, effective sample size, same "spec" across splits
%
% Each check prints PASS/WARN so you can show it to your supervisor.

clear; clc; close all;
S = sysid_setup();
Ts = S.Ts; t = S.t; u = S.u; y = S.y; yc = S.y_clean; v = S.v;
G = S.sys_true;
splits = {S.idx_tr, S.idx_cal, S.idx_te};
names  = ["Train", "Cal", "Test"];
cols   = [0.20 0.45 0.85; 0.95 0.55 0.10; 0.20 0.65 0.30];
fs = 1/Ts;  fN = fs/2;

%% ===================== A. SYSTEM =====================
fprintf("\n================ A. SYSTEM ================\n");
p = pole(G);  z = zero(G);
[wn, zeta] = damp(G);
info = stepinfo(G);
dcg  = dcgain(G);
bw   = bandwidth(G);                    % rad/s, -3 dB
fprintf("Poles          : %s   |p| = %s\n", mat2str(p.',4), mat2str(abs(p).',4));
fprintf("Zeros          : %s   |z| = %s\n", mat2str(z.',4), mat2str(abs(z).',4));
fprintf("wn = %.3f rad/s (%.3f Hz), zeta = %.3f\n", wn(1), wn(1)/2/pi, zeta(1));
fprintf("DC gain = %.3f | Overshoot = %.1f%% | Settling = %.2f s (%d samples)\n", ...
    dcg, info.Overshoot, info.SettlingTime, round(info.SettlingTime/Ts));
fprintf("-3dB bandwidth = %.3f rad/s = %.3f Hz  (Nyquist = %.1f Hz)\n", bw, bw/2/pi, fN);
verdict("Stable (all |p|<1)",              all(abs(p) < 1));
verdict("Minimum phase (all |z|<1)",       all(abs(z) < 1));
verdict("Reasonably damped (0.1<zeta<1)",  zeta(1) > 0.1 && zeta(1) < 1);
verdict("Sampling OK (5..50 samples per oscillation period)", ...
    (2*pi/wn(1))/Ts > 5 && (2*pi/wn(1))/Ts < 50);
verdict("Settles well within train split (< 10%% of train length)", ...
    info.SettlingTime/Ts < 0.1*numel(S.idx_tr));

%% ===================== B. INPUT =====================
fprintf("\n================ B. INPUT ================\n");
% Persistence of excitation: Toeplitz covariance must be full rank for
% order n. Need PE order >= 2*(model order) = 4 for a 2nd-order model.
nPE = 20;
R = toeplitz(xcorr_biased(u - mean(u), nPE-1));
sv = svd(R);
pe_order = sum(sv > 1e-6*sv(1));
crest = max(abs(u)) / rms(u);
% Fraction of input power inside the plant bandwidth (+ a bit above it)
[Pu, f] = welch(u - mean(u), 256, fs);
f_bw = bw/2/pi;
pow_in_bw = trapz(f(f <= 2*f_bw), Pu(f <= 2*f_bw)) / trapz(f, Pu);
fprintf("PE order (rank of %dx%d Ru)  = %d   (cond = %.1f)\n", nPE, nPE, pe_order, sv(1)/sv(min(4,end)));
fprintf("Crest factor                = %.2f (PRBS ideal = 1)\n", crest);
fprintf("Input power below 2*f_bw    = %.1f%%\n", 100*pow_in_bw);
fprintf("PRBS clock = %d samples, upper band edge = %.2f Hz vs plant f_bw = %.2f Hz\n", ...
    round(1/S.prbs_band(2)), S.prbs_band(2)*fN, f_bw);
verdict("PE order >= 4 (enough for 2nd-order model)", pe_order >= 4);
verdict("Input band covers plant bandwidth",           S.prbs_band(2)*fN >= f_bw);
verdict(">= 50%% of input power where plant responds", pow_in_bw >= 0.5);

%% ===================== C. NOISE =====================
fprintf("\n================ C. NOISE ================\n");
snr_db = @(s, n) 10*log10(var(s) / var(n));
fprintf("SNR overall (var(y_clean)/var(v)) = %.2f dB\n", snr_db(yc, v));
for k = 1:3
    idx = splits{k};
    fprintf("  SNR %-5s = %.2f dB\n", names(k), snr_db(yc(idx), v(idx)));
end
rv = acf(v, 1);
fprintf("Noise lag-1 autocorrelation = %.3f (white = 0) -> coloured noise\n", rv(2));
verdict("SNR > 10 dB", snr_db(yc, v) > 10);
fprintf("  NOTE: noise is AR(1) (coloured). ARX [2 2 1] assumes noise filter 1/A(q),\n");
fprintf("        which is NOT the true 1/(1-0.88q^-1) -> expect some ARX bias.\n");

%% ===================== D. SPLITS =====================
fprintf("\n================ D. SPLITS ================\n");
alpha = 0.10;
fprintf("%-6s %6s %6s | %8s %8s | %8s %8s | %7s\n", "Split","N","%","mean u","std u","mean y","std y","SNR dB");
for k = 1:3
    idx = splits{k};
    fprintf("%-6s %6d %5.0f%% | %+8.3f %8.3f | %+8.3f %8.3f | %7.2f\n", names(k), numel(idx), ...
        100*numel(idx)/S.N, mean(u(idx)), std(u(idx)), mean(y(idx)), std(y(idx)), snr_db(yc(idx), v(idx)));
end

% Split size: training — samples per parameter (ARX [2 2 1] has 4 params)
npar = 4;
fprintf("\nTrain samples / parameter = %.0f (rule of thumb > 10..50)\n", numel(S.idx_tr)/npar);
fprintf("Train length / settling time = %.0f settling times\n", numel(S.idx_tr)*Ts/info.SettlingTime);

% Split size: calibration — effective sample size under autocorrelation.
% Use the noise (≈ 1-step residual proxy) autocorrelation: N_eff = N (1-rho)/(1+rho)
n_cal = numel(S.idx_cal);
rho = acf(v(S.idx_cal), 1); rho = rho(2);
n_eff = n_cal * (1 - rho) / (1 + rho);
% Coverage of split conformal ~ Beta(l, n+1-l); std ≈ sqrt(a(1-a)/(n+2))
cov_sd = @(n) sqrt(alpha*(1-alpha)/(n+2));
fprintf("Calibration: N = %d, N_eff ≈ %.0f (rho1 = %.2f)\n", n_cal, n_eff, rho);
fprintf("  Expected coverage spread (1 sd): nominal ±%.2f%%, using N_eff ±%.2f%%\n", ...
    100*cov_sd(n_cal), 100*cov_sd(n_eff));
verdict("Train has > 50 samples/parameter", numel(S.idx_tr)/npar > 50);
verdict("Calibration N_eff >= 100",          n_eff >= 100);

% Same "spec": distribution + spectrum tests between every pair of splits
fprintf("\nPairwise split similarity (want KS p > 0.05, small spectral distance):\n");
fprintf("%-12s | %-18s | %-18s | %s\n", "Pair", "KS u (stat, p)", "KS y (stat, p)", "PSD dist u / y [dB]");
pairs = [1 2; 1 3; 2 3];
ok_all = true;
for i = 1:3
    a = splits{pairs(i,1)}; b = splits{pairs(i,2)};
    [~, pu, ku] = ks2(u(a), u(b));
    [~, py, ky] = ks2(y(a), y(b));
    du = psd_dist(u(a), u(b), fs);
    dy = psd_dist(y(a), y(b), fs);
    fprintf("%-12s | %.3f  (p=%.3f)   | %.3f  (p=%.3f)   | %.2f / %.2f\n", ...
        names(pairs(i,1)) + "-" + names(pairs(i,2)), ku, pu, ky, py, du, dy);
    ok_all = ok_all && py > 0.05 && dy < 3;
end
fprintf("  NOTE: y is autocorrelated, so KS p-values are optimistic-to-noisy\n");
fprintf("        (KS assumes iid). Treat PSD distance as the main spec metric.\n");
verdict("Splits look alike (KS y p>0.05 and PSD dist < 3 dB)", ok_all);

%% ===================== FIGURE 1: input + output with splits =====================
fig = figure(Name="SysID validation", Position=[50 50 1300 780]);
tg = uitabgroup(fig);
tab1 = uitab(tg, Title="1. Input / Output + splits");
tl = tiledlayout(tab1, 2,1, TileSpacing="compact");
title(tl, sprintf("Data overview  |  SNR = %.1f dB  |  Train %d / Cal %d / Test %d", ...
    snr_db(yc, v), numel(S.idx_tr), n_cal, numel(S.idx_te)));
ax1 = nexttile(tl); shade_splits(t, splits, names, cols, [-1.3 1.3]); hold on
stairs(t, u, "k", LineWidth=0.7); hold off
ylim([-1.3 1.3]); ylabel("u (PRBS)"); title("Input signal"); grid on
ax2 = nexttile(tl); yl = [min(y) max(y)] + [-0.1 0.1]*range(y);
shade_splits(t, splits, names, cols, yl); hold on
h1 = plot(t, y,  Color=[0.5 0.5 0.5], LineWidth=0.6);
h2 = plot(t, yc, "k", LineWidth=1.0); hold off
ylim(yl); ylabel("y"); xlabel("Time (s)"); title("Output signal"); grid on
legend([h1 h2], ["Measured y", "Noise-free y_{clean}"], Location="northeast")
linkaxes([ax1 ax2], "x"); xlim([t(1) t(end)])

%% ===================== FIGURE 2: system checks =====================
tab2 = uitab(tg, Title="2. System & input");
tl2 = tiledlayout(tab2, 2,2, TileSpacing="compact");
nexttile(tl2); pzmap(G); title("Pole-zero map (unit circle = stability)"); grid on
nexttile(tl2); step(G, 0:Ts:3*info.SettlingTime); grid on
title(sprintf("Step response: OS %.0f%%, Ts %.1f s, DC %.2f", info.Overshoot, info.SettlingTime, dcg))
nexttile(tl2);
[mag, ~, w] = bode(G, logspace(-1, log10(pi*fs), 400));
yyaxis left;  semilogx(w/2/pi, 20*log10(squeeze(mag)), LineWidth=1.3); ylabel("|G| (dB)")
yyaxis right; semilogx(f(2:end), 10*log10(Pu(2:end)), LineWidth=1.0); ylabel("Input PSD (dB/Hz)")
xline(f_bw, "k--", "plant f_{bw}"); xline(S.prbs_band(2)*fN, "r--", "PRBS band edge")
xlabel("Frequency (Hz)"); title("Plant gain vs input spectrum"); grid on
nexttile(tl2); bar(sv / sv(1)); set(gca, YScale="log"); grid on
xlabel("Singular value index"); ylabel("normalised")
title(sprintf("Persistence of excitation: PE order = %d", pe_order))

%% ===================== FIGURE 3: split spec comparison =====================
tab3 = uitab(tg, Title="3. Split spec");
tl3 = tiledlayout(tab3, 2,2, TileSpacing="compact");
nexttile(tl3); hold on
for k = 1:3, [P, ff] = welch(u(splits{k}) - mean(u(splits{k})), 256, fs);
    plot(ff, 10*log10(P), Color=cols(k,:), LineWidth=1.2); end
hold off; grid on; xlabel("Hz"); ylabel("dB/Hz"); title("Input PSD per split"); legend(names)
nexttile(tl3); hold on
for k = 1:3, [P, ff] = welch(y(splits{k}) - mean(y(splits{k})), 256, fs);
    plot(ff, 10*log10(P), Color=cols(k,:), LineWidth=1.2); end
hold off; grid on; xlabel("Hz"); ylabel("dB/Hz"); title("Output PSD per split"); legend(names)
nexttile(tl3); hold on
for k = 1:3, ys = sort(y(splits{k})); stairs(ys, (1:numel(ys))'/numel(ys), Color=cols(k,:), LineWidth=1.4); end
hold off; grid on; xlabel("y"); ylabel("P(Y \\le y)")
title("Output empirical CDF per split (KS stat = max vertical gap)"); legend(names, Location="southeast")
nexttile(tl3); r50 = acf(v, 50); stem(0:50, r50, "filled", MarkerSize=3); yline(2/sqrt(numel(v))*[-1 1], "r--"); grid on; xlabel("lag"); title(sprintf("Noise ACF (lag-1 = %.2f) -> coloured", rv(2)))

make_legends_clickable(fig);

% Optional PNG export (one image per tab). Off by default: slow in -batch.
SAVE_PNG = false;
if SAVE_PNG
    out = fullfile(fileparts(mfilename("fullpath")), "figures");
    if ~exist(out, "dir"), mkdir(out); end
    tabs = [tab1 tab2 tab3];
    for k = 1:3
        tg.SelectedTab = tabs(k); drawnow
        exportgraphics(tabs(k), fullfile(out, sprintf("tab%d.png", k)));
    end
    tg.SelectedTab = tab1;
end

%% ===================== local functions =====================
function verdict(msg, ok)
    if ok, tag = "PASS"; else, tag = "WARN"; end
    fprintf("  [%s] " + msg + "\n", tag);
end

function r = xcorr_biased(x, maxlag)
    n = numel(x); r = zeros(maxlag+1, 1);
    for k = 0:maxlag, r(k+1) = sum(x(1:n-k) .* x(1+k:n)) / n; end
end

function d = psd_dist(a, b, fs)
    % RMS difference of log-PSDs (dB), Welch estimate
    Pa = welch(a - mean(a), 128, fs);
    Pb = welch(b - mean(b), 128, fs);
    d = rms(10*log10(Pa(2:end)) - 10*log10(Pb(2:end)));
end

function shade_splits(t, splits, names, cols, yl)
    hold on
    for k = 1:numel(splits)
        x0 = t(splits{k}(1)); x1 = t(splits{k}(end));
        patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], cols(k,:), ...
            FaceAlpha=0.12, EdgeColor="none", HandleVisibility="off");
        text((x0+x1)/2, yl(2), names(k), HorizontalAlignment="center", ...
            VerticalAlignment="top", FontWeight="bold", Color=cols(k,:));
    end
    hold off
end

% --- toolbox-free helpers (no Signal Processing / Statistics / Econometrics needed) ---
function [P, f] = welch(x, L, fs)
    % Welch PSD, Hann window length L, 50% overlap, one-sided
    x = x(:); w = 0.5 - 0.5*cos(2*pi*(0:L-1)'/(L-1)); hop = L/2;
    nseg = floor((numel(x) - L)/hop) + 1; P = zeros(L,1);
    for k = 0:nseg-1
        seg = x(k*hop + (1:L)) .* w; P = P + abs(fft(seg)).^2;
    end
    P = P / (nseg * fs * sum(w.^2));
    P = P(1:L/2+1); P(2:end-1) = 2*P(2:end-1);
    f = (0:L/2)' * fs / L;
end

function r = acf(x, maxlag)
    x = x(:) - mean(x); r = xcorr_biased(x, maxlag) / (sum(x.^2)/numel(x));
end

function [h, p, D] = ks2(a, b)
    % Two-sample Kolmogorov-Smirnov test, asymptotic p-value
    a = sort(a(:)); b = sort(b(:)); n = numel(a); m = numel(b);
    g = unique([a; b]);
    Fa = arrayfun(@(v) sum(a <= v), g) / n; Fb = arrayfun(@(v) sum(b <= v), g) / m;
    D = max(abs(Fa - Fb));
    ne = n*m/(n+m); lam = (sqrt(ne) + 0.12 + 0.11/sqrt(ne)) * D;
    j = 1:100; p = min(1, max(0, 2*sum((-1).^(j-1) .* exp(-2*lam^2*j.^2))));
    h = p < 0.05;
end

function make_legends_clickable(figs)
    % Click a legend entry to hide/show that signal
    for L = findobj(figs, "Type", "legend")'
        L.ItemHitFcn = @toggle_line;
    end
end

function toggle_line(~, evt)
    if strcmp(evt.Peer.Visible, "on"), evt.Peer.Visible = "off"; else, evt.Peer.Visible = "on"; end
end
