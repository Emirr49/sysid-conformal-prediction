function r = acf(x, maxlag)
%ACF  Autocorrelation, lags 0..maxlag (r(1) = 1).
x = x(:) - mean(x);
r = xcorr_biased(x, maxlag) / mean(x.^2);
end
