function R = check_system(S)
%CHECK_SYSTEM  Does the "true" plant make physical sense?

G = S.sys_true;
R.p = pole(G);
R.z = zero(G);
[wn, zeta] = damp(G);
R.wn = wn(1);  R.zeta = zeta(1);
R.info = stepinfo(G);
R.dc   = dcgain(G);
R.f_bw = bandwidth(G) / (2*pi);             % -3 dB bandwidth in Hz

fprintf("\n=== A. SYSTEM ===\n");
fprintf("Poles |p| = %.3f, zero |z| = %.3f\n", abs(R.p(1)), abs(R.z(1)));
fprintf("wn = %.2f Hz, zeta = %.2f, DC gain = %.2f\n", R.wn/2/pi, R.zeta, R.dc);
fprintf("Overshoot = %.0f%%, settling = %.2f s, bandwidth = %.2f Hz\n", ...
    R.info.Overshoot, R.info.SettlingTime, R.f_bw);

samples_per_period = (2*pi/R.wn) / S.Ts;
verdict("Stable (|p| < 1)",                all(abs(R.p) < 1));
verdict("Minimum phase (|z| < 1)",         all(abs(R.z) < 1));
verdict("Damping 0.1 < zeta < 1",          R.zeta > 0.1 && R.zeta < 1);
verdict("5..50 samples per oscillation",   samples_per_period > 5 && samples_per_period < 50);
end
