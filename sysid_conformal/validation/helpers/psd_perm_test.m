function [d_obs, p_val, thresh95, d_null] = psd_perm_test(sig_a, sig_b, L, B)
%PSD_PERM_TEST  Chunk-permutation test for log-PSD distance (no magic threshold).
%   Splits sig_a and sig_b into non-overlapping Hann-windowed chunks of length L,
%   computes d_obs on the original split, then permutes chunks B times to build
%   the empirical null distribution d_null.

if nargin < 3, L = 128;  end
if nargin < 4, B = 1000; end

Pa = chunk_periodograms(sig_a, L);          % (L/2) x na, non-DC bins
Pb = chunk_periodograms(sig_b, L);          % (L/2) x nb, non-DC bins
na = size(Pa, 2);
P  = [Pa, Pb];
n_tot = size(P, 2);

log_rms = @(A, Bmat) rms(10*log10(mean(A, 2)) - 10*log10(mean(Bmat, 2)));
d_obs   = log_rms(Pa, Pb);

d_null = zeros(B, 1);
for b = 1:B
    idx       = randperm(n_tot);
    d_null(b) = log_rms(P(:, idx(1:na)), P(:, idx(na+1:end)));
end

s        = sort(d_null);
thresh95 = s(ceil(0.95 * B));
p_val    = (1 + sum(d_null >= d_obs)) / (B + 1);
end

function P = chunk_periodograms(x, L)
x = x(:) - mean(x);
n = floor(numel(x) / L);
w = 0.5 - 0.5*cos(2*pi*(0:L-1)' / (L-1));
X = reshape(x(1:n*L), L, n) .* w;
F = abs(fft(X)).^2;
P = F(2:L/2+1, :);                          % non-DC positive frequencies
end
