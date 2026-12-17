function r = xcorr_biased(x, maxlag)
%XCORR_BIASED  Autocovariance r(k) = sum x(t)x(t+k) / N, k = 0..maxlag.
x = x(:);  n = numel(x);  r = zeros(maxlag+1, 1);
for k = 0:maxlag
    r(k+1) = sum(x(1:n-k) .* x(1+k:n)) / n;
end
end
