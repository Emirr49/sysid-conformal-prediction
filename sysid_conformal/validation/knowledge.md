# Validation Knowledge Base

A plain-English guide to the concepts and algorithms inside `validation/` and `validation/helpers/`.

**Why validate before running SysID + Conformal Prediction?**
Before trusting an identified model or conformal prediction intervals, you need to know the experiment itself is sane:
1. Does the simulated plant behave like a real, stable physical system?
2. Does the input signal excite the plant enough to learn its parameters?
3. Is the noise level (SNR) reasonable, and is the noise white or coloured?
4. Are the train / calibration / test splits large enough and statistically similar ("same spec")?

---

## A. System Checks (`check_system.m`)

Our plant is a discrete-time transfer function sampled every $T_s = 0.05\,\text{s}$ ($f_s = 20\,\text{Hz}$):
$$G(z) = \frac{0.045 z^{-1} + 0.042 z^{-2}}{1 - 1.75 z^{-1} + 0.83 z^{-2}}$$

- **Poles ($p$) & Stability:** Poles are the roots of the denominator. In discrete time, each time step multiplies the system's internal mode by $p$.
  - $|p| < 1$: oscillations decay → **stable** (ours: $|p| = 0.911$).
  - $|p| \ge 1$: output stays forever or blows up → unstable.
- **Zeros ($z$) & Minimum Phase:** Zeros are the roots of the numerator. If $|z| < 1$, the system is **minimum phase** (no weird inverse-response dip where the output initially moves the wrong way).
- **Natural frequency ($\omega_n$) & Damping ratio ($\zeta$):**
  - $\omega_n$ is how fast the system wants to oscillate (ours: $0.95\,\text{Hz}$).
  - $\zeta$ is how quickly oscillations die out: $\zeta = 0$ oscillates forever, $0 < \zeta < 1$ is underdamped (some overshoot, ours $\zeta = 0.31$), $\zeta \ge 1$ is sluggish with no overshoot.
- **DC gain, Overshoot, Settling time:**
  - **DC gain** = steady-state output for a constant input of $1$ (ours: $1.09$).
  - **Overshoot** = how much the step response peaks above its final value (ours: $35\%$).
  - **Settling time** = time until the step response stays within $2\%$ of its final value (ours: $1.9\,\text{s} = 38$ samples).
- **Bandwidth ($f_{\text{bw}}$):** Frequency where the plant's gain drops by $3\,\text{dB}$ (half power, $\approx 70.7\%$ amplitude). Above $f_{\text{bw}}$, the plant filters out the input. Ours: $1.36\,\text{Hz}$.
- **Sampling check:** A good rule of thumb is **5 to 50 samples per oscillation period** ($T_{\text{osc}} / T_s$). Too few misses the dynamics (aliasing); too many wastes samples and makes discrete poles crowd near $z = 1$.

---

## B. Input Checks (`check_input.m`)

We excite the plant with a **PRBS** (Pseudo-Random Binary Sequence) switching between $-1$ and $+1$.

### 1. Crest Factor
$$\text{Crest factor} = \frac{\max |u|}{\text{RMS}(u)}$$
Measures how "spiky" the input is. A binary $\pm 1$ signal has the lowest possible crest factor ($1.0$), meaning maximum energy without hitting actuator limits.

### 2. Persistence of Excitation (PE) — Toeplitz + SVD
**Intuition:** Fitting a 2nd-order ARX model (`[na=2, nb=2, nk=1]`) means solving least squares for **4 unknown parameters**. If the input is too simple (e.g., a constant or a single sine wave), the regression equations are linearly dependent and you cannot uniquely identify the parameters. You need PE order $\ge 2 \times \text{model order} = 4$.

**Algorithm (`xcorr_biased.m` + `toeplitz` + `svd`):**
1. Subtract the mean from $u$.
2. Compute the biased autocovariance for lags $k = 0, 1, \dots, 19$:
   $$r(k) = \frac{1}{N} \sum_{t=1}^{N-k} u(t)\,u(t+k)$$
3. Build the $20 \times 20$ symmetric **Toeplitz matrix** $R$ where $R_{ij} = r(|i - j|)$.
4. Take its **Singular Value Decomposition (SVD)**. The number of non-negligible singular values ($\sigma_i > 10^{-6}\sigma_1$) is the matrix rank = **PE order** (ours: $20$, well above $4$).

### 3. Input Spectrum vs Plant Bandwidth — Welch's Method (`welch.m`)
Even if an input is persistently exciting, if all its energy is at $8\,\text{Hz}$ while the plant only responds up to $1.36\,\text{Hz}$, the output will barely move.

**Welch's PSD algorithm (`welch.m`):**
A single FFT of a noisy signal is very jagged. Welch smooths it by averaging:
1. Slice the signal into overlapping segments of length $L = 256$ (50% overlap, hop $= 128$).
2. Multiply each segment by a **Hann window** $w[n] = 0.5 - 0.5\cos\!\left(\frac{2\pi n}{L-1}\right)$ to smoothly taper the edges to zero (reduces spectral leakage).
3. Compute `abs(fft(segment)).^2` for each segment.
4. Average across all segments and normalize by `fs * sum(w.^2)` to get Power Spectral Density (power per Hz).
5. Keep only positive frequencies $0 \dots f_s/2$ (one-sided PSD) and double the interior bins.

**Checks we run on the PSD:**
- PRBS upper band edge ($2.5\,\text{Hz}$) $\ge$ plant bandwidth ($1.36\,\text{Hz}$).
- At least $50\%$ of total input power sits below $2 f_{\text{bw}}$ (ours: $80\%$).

---

## C. Noise Checks (`check_noise.m`)

### 1. Signal-to-Noise Ratio (SNR)
$$\text{SNR}_{\text{dB}} = 10 \log_{10}\!\left(\frac{\mathrm{Var}(y_{\text{clean}})}{\mathrm{Var}(v)}\right)$$
Because we are in simulation, we know the exact noise-free output $y_{\text{clean}}$ and noise $v$.
- $0\,\text{dB}$: signal and noise have equal power.
- $10\,\text{dB}$: signal has $10\times$ the power of noise.
- Ours: **$15.3\,\text{dB}$** ($\approx 34\times$ more signal power than noise) — clean enough to identify the plant well, noisy enough that prediction intervals are non-trivial.

### 2. Noise Autocorrelation (`acf.m`)
$$\rho(k) = \frac{r(k)}{r(0)} \in [-1, 1]$$
Measures how much $v(t)$ correlates with $v(t+k)$.
- **White noise:** $\rho(0) = 1$, and $\rho(k) \approx 0$ for all $k \ge 1$ (stays inside the $\pm 2/\sqrt{N}$ dashed bounds).
- **Our AR(1) coloured noise** ($v_t = 0.88 v_{t-1} + e_t$): $\rho(k) \approx 0.88^k$ decays slowly ($\rho(1) = 0.88$).

**Why this matters:**
1. **Conformal prediction:** Split conformal assumes calibration and test errors are **exchangeable** (order doesn't matter). Slow-drifting noise ($\rho_1 = 0.88$) violates exchangeability, causing clustered coverage failures.
2. **SysID (ARX bias):** ARX assumes the noise passes through $1/A(q)$, the same denominator as the plant. Since our noise passes through $1/(1 - 0.88 q^{-1})$ instead, ARX estimates will have some bias.

---

## D. Split Checks (`check_splits.m`)

For time series, we must split **contiguously in time** (Train → Cal → Test) rather than shuffling randomly; otherwise future/past correlated points leak across splits.

### 1. Training Split Size
- Rule of thumb: at least **10–50 samples per model parameter**, and many settling times long.
- Ours: $1200$ samples / $4$ ARX parameters $= 300$ samples/param ($\approx 32$ settling times). Plenty.

### 2. Effective Calibration Sample Size ($N_{\text{eff}}$)
When observations are correlated with lag-1 correlation $\rho$, consecutive samples repeat information. The equivalent number of **independent** samples is approximated by:
$$N_{\text{eff}} = N \cdot \frac{1 - \rho}{1 + \rho}$$
With $N_{\text{cal}} = 1800$ and $\rho \approx 0.88$:
$$N_{\text{eff}} \approx 1800 \cdot \frac{0.12}{1.88} \approx 117$$

**Impact on conformal coverage:** For target coverage $1 - \alpha = 90\%$, the test coverage of split conformal has a standard deviation of roughly $\sqrt{\alpha(1-\alpha)/(N+2)}$.
- If $1800$ points were independent: $\pm 0.7\%$.
- With $N_{\text{eff}} \approx 117$: **$\pm 2.7\%$** — much wider random swings in test coverage.

### 3. Split Similarity ("Same Spec" Across Splits)
We want Train, Cal, and Test to come from the same stationary regime (no drift or regime change). We check this two ways:

#### a) Two-Sample Kolmogorov–Smirnov Test (`ks2.m`)
Compares the **amplitude distributions** of two splits $a$ and $b$:
1. Sort both arrays and form their empirical **CDFs** $F_a(x) = \text{fraction of } a \le x$ and $F_b(x)$.
   *(This is why Tab 3 plots CDF curves instead of histograms — overlapping histograms are hard to read, whereas identical distributions produce CDF curves that sit right on top of each other.)*
2. Compute the maximum vertical gap: $D = \max_x |F_a(x) - F_b(x)|$.
3. Convert $D$ into an asymptotic $p$-value using the Kolmogorov distribution formula. Small $p$ ($< 0.05$) suggests the distributions differ.

> **Important caveat:** The KS $p$-value assumes independent (iid) samples. Because $y$ is autocorrelated, the effective sample size is smaller than $N$, which makes KS $p$-values **too strict** (false alarms). Treat KS as a rough check and rely on PSD distance below.

#### b) Spectral (PSD) Distance & Chunk-Permutation Test (`psd_perm_test.m`)
Compares the **frequency content** of two splits $a$ and $b$ without relying on a hardcoded dB cutoff:
1. Split each signal (demeaned) into **non-overlapping** Hann-windowed chunks of length $L = 128$ ($6.4\,\text{s}$) and compute each chunk's non-DC periodogram $|{\text{FFT}}|^2$.
2. Average chunks within $a$ and within $b$, convert to dB, and take the RMS difference across non-DC bins → observed distance $d_{\text{obs}}$:
   $$d_{\text{PSD}} = \sqrt{\frac{1}{K}\sum_{k=1}^{K} \left(10\log_{10} P_a(f_k) - 10\log_{10} P_b(f_k)\right)^2} \quad [\text{dB}]$$
3. **Build the null distribution:** pool all chunks from $a$ and $b$ together. Repeat $B = 1000$ times: randomly permute the chunk order, split back into the original chunk counts $(n_a, n_b)$, and record $d_{\text{null}}(b)$.
4. Compute the empirical 95th percentile (`thresh95`) and $p$-value $p = (1 + \#\{d_{\text{null}} \ge d_{\text{obs}}\}) / (B + 1)$.

**Why this works where KS fails:** Each chunk is $128$ samples long — far longer than the plant settling time ($38$ samples) and noise memory ($0.88^{128} \approx 0$) — so non-overlapping chunks are nearly independent. Both $d_{\text{obs}}$ and $d_{\text{null}}$ use the exact same non-overlapping chunks so the comparison is apples-to-apples.
- Ours: all 6 split pairs (`u` and `y`) pass with $d_{\text{obs}} \in [1.56, 2.88]\,\text{dB}$, below the empirical 95th percentiles ($2.28\text{–}2.96\,\text{dB}$), with $p \in [0.071, 0.712]$.

---

## Quick File Map

| File | Algorithm / Role |
|---|---|
| `check_system.m` | Poles, zeros, damping, step response, $-3\,\text{dB}$ bandwidth |
| `check_input.m` | Crest factor, PE order (Toeplitz + SVD), in-band power fraction |
| `check_noise.m` | SNR (dB) overall & per split, noise ACF |
| `check_splits.m` | Samples/param, $N_{\text{eff}}$, coverage spread, pairwise KS + PSD permutation test |
| `helpers/xcorr_biased.m` | Biased autocovariance $r(k)$ |
| `helpers/acf.m` | Normalized autocorrelation $\rho(k) = r(k)/r(0)$ |
| `helpers/welch.m` | Welch's overlapped Hann-windowed FFT PSD |
| `helpers/psd_dist.m` | RMS difference between two overlapped log-PSDs (dB) |
| `helpers/psd_perm_test.m` | Chunk-permutation test for log-PSD distance ($d_{\text{obs}}$, $p$-value, 95th pct) |
| `helpers/ks2.m` | Two-sample Kolmogorov–Smirnov statistic $D$ and $p$-value |
| `helpers/verdict.m` | Prints `[PASS]` / `[WARN]` lines |
| `helpers/shade_splits.m`, `split_colors.m`, `make_legends_clickable.m` | Plotting helpers (shaded split regions + clickable legends) |
