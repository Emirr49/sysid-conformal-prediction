function [D, p] = ks2(a, b)
%KS2  Two-sample Kolmogorov-Smirnov: D = max CDF gap, p = asymptotic p-value.
a = sort(a(:));  b = sort(b(:));
g  = unique([a; b]);
Fa = arrayfun(@(v) mean(a <= v), g);
Fb = arrayfun(@(v) mean(b <= v), g);
D  = max(abs(Fa - Fb));
ne  = numel(a)*numel(b) / (numel(a) + numel(b));
lam = (sqrt(ne) + 0.12 + 0.11/sqrt(ne)) * D;
j = 1:100;
p = min(1, max(0, 2*sum((-1).^(j-1) .* exp(-2*lam^2*j.^2))));
end
