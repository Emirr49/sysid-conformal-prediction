function [P, f] = welch(x, L, fs)
%WELCH  One-sided PSD: Hann window of length L, 50% overlap.
x = x(:);
w = 0.5 - 0.5*cos(2*pi*(0:L-1)' / (L-1));
hop  = L/2;
nseg = floor((numel(x) - L) / hop) + 1;
P = zeros(L, 1);
for k = 0:nseg-1
    P = P + abs(fft(x(k*hop + (1:L)) .* w)).^2;
end
P = P / (nseg * fs * sum(w.^2));
P = P(1:L/2+1);  P(2:end-1) = 2*P(2:end-1);
f = (0:L/2)' * fs / L;
end
