# SysID + Conformal: what is what

## How to run (low RAM)

From a terminal inside `sysid_conformal/`:

```bash
cd sysid_conformal
matlab -nodesktop
```

Then at the `>>` prompt:

```matlab
sysid_validation    % check system, input, noise, splits + 3-tab figure
sysid_conformal     % run TF & ARX + split conformal prediction
```

> Tip: If using VS Code's MATLAB extension, run `MATLAB: Disconnect` from the Command Palette (`Ctrl+Shift+P`) when idle so it doesn't hold ~1.7 GB RAM in the background.

## Files (`sysid_conformal/`)

| File | Purpose |
|---|---|
| `sysid_setup.m` | **The only place** the plant, input, noise and splits are defined. Every other script calls it. |
| `sysid_conformal.m` | Fits TF and ARX models, then runs split conformal prediction. Shows what happens when exchangeability breaks. |
| `sysid_validation.m` | Main validation script (about 20 lines). Calls the four checks, then plots. |
| `validation/check_system.m` | A. Does the plant make sense? |
| `validation/check_input.m` | B. Is the input rich enough? |
| `validation/check_noise.m` | C. SNR |
| `validation/check_splits.m` | D. Split size and split similarity |
| `validation/plot_*.m` | One window with 4 tabs (auto-exports PNGs to `figures/`). Click a legend entry to hide that line. |
| `validation/helpers/` | Small utilities (PSD, ACF, KS test, PASS/WARN printing) |

## Setup
- **Plant:** G(z) = (0.045 z⁻¹ + 0.042 z⁻²) / (1 − 1.75 z⁻¹ + 0.83 z⁻²), Ts = 0.05 s, N = 3000
- **Input:** PRBS, ±1, band [0, 0.25]·Nyquist (one bit every 4 samples)
- **Noise:** AR(1) coloured noise, v = e / (1 − 0.88 z⁻¹), where e ~ N(0, 0.08²)
- **Splits:** contiguous blocks, train 1–1200 / cal 1201–2100 / test 2101–3000

## Results

| Check | Metric | Value | Verdict |
|---|---|---|---|
| System | pole magnitude | 0.911 | ✅ stable |
| | zero magnitude | 0.933 | ✅ minimum phase |
| | damping ζ, natural freq. wn | 0.31, 0.95 Hz | ✅ underdamped, sensible |
| | DC gain, overshoot, settling | 1.09, 35 %, 1.9 s | ✅ |
| Input | persistence-of-excitation order | 20 (need ≥ 4) | ✅ |
| | PRBS band edge vs plant bandwidth | 2.5 Hz vs 1.36 Hz | ✅ |
| | input power below 2× bandwidth | 80 % | ✅ |
| Noise | SNR overall | 15.3 dB | ✅ |
| | SNR train / cal / test | 14.7 / 16.4 / 15.0 dB | ✅ similar across splits |
| Splits | train samples per parameter | 300 | ✅ |
| | cal N vs effective N | 900 vs **≈ 64** | ⚠️ |
| | coverage spread (1 sd) | **±3.7 %** (would be ±1 % if samples were independent) | ⚠️ |
| | PSD permutation test ($L=128$, $B=1000$) | $d_{\text{obs}} = 2.04\text{–}2.76\,\text{dB}$ vs 95th pct $2.78\text{–}3.08\,\text{dB}$ ($p = 0.08\text{–}0.74$) | ✅ same spectrum |
| | KS p-value, train vs test | 0.01 – 0.04 | ⚠️ but KS assumes iid samples, so treat it only as a rough guide |

## What the results mean
1. The plant, input and SNR are all fine. They are not the problem.
2. **The noise is strongly autocorrelated** (lag-1 correlation 0.88). Because of this, the 900 calibration points carry only about as much information as 64 independent points. Conformal coverage on the test set therefore varies much more than the nominal ±1 %. This is exactly the "exchangeability breaks" effect.
3. **ARX [2 2 1] is misspecified:** it assumes a noise model of 1/A(q), but the true noise filter is 1/(1 − 0.88 q⁻¹). Expect some bias in the ARX parameters.

## Known small issues
- `idinput` warns that N = 3000 is not a full PRBS period (4092), so the input is only part of one period.
- In `sysid_conformal.m`, `tfest(data, 2)` returns a **continuous-time** model, although the code comment says it is discrete.
