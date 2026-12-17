function d = psd_dist(a, b, fs)
%PSD_DIST  RMS difference of two log spectra, in dB. 0 = identical.
Pa = welch(a - mean(a), 128, fs);
Pb = welch(b - mean(b), 128, fs);
d  = rms(10*log10(Pa(2:end)) - 10*log10(Pb(2:end)));
end
