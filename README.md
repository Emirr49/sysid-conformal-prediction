# System Identification & Split Conformal Prediction (MATLAB)

Lab research experiments exploring **System Identification (SysID)** and **Split Conformal Prediction** on time-series data — specifically validating the plant, input, noise, and splits, and observing what happens when autocorrelated noise breaks exchangeability.

## Repository Structure

| Folder | Description |
|---|---|
| [`sysid_conformal/`](sysid_conformal/) | **Main experiment:** discrete-time SysID (`tfest` & `arx`) + plain split conformal prediction, with a modular validation suite (`validation/`) and algorithm notes (`validation/knowledge.md`). |
| [`conformal_ablation/`](conformal_ablation/) | Earlier split conformal prediction ablations built on the MathWorks example. |
| [`sysid_basics/`](sysid_basics/) | Standalone SysID exercises (`fit_arx.m`, custom `my_tfest_2_1.m`, and `benchmark_tfest.m`). |

## Quick Start (Main Experiment)

Requires MATLAB with **Control System Toolbox** and **System Identification Toolbox** (the validation helpers are toolbox-free).

```bash
cd sysid_conformal
matlab -nodesktop
```

```matlab
sysid_validation    % checks system, input, noise, splits + exports 4 PNGs to figures/
sysid_conformal     % runs TF & ARX + split conformal prediction (90% target coverage)
```

For headless / low-RAM batch runs:
```bash
cd sysid_conformal
matlab -batch "sysid_validation; close all; sysid_conformal; close all"
```

## Main Findings (`sysid_conformal/`)
- **Validation (`N = 4092`, full PRBS period, Train 1200 / Cal 1800 / Test 1092):**
  - Plant is stable ($|p| = 0.911$), minimum phase, $\zeta = 0.31$, bandwidth $1.36\,\text{Hz}$.
  - PRBS input is persistently exciting (PE order 20, band up to $2.5\,\text{Hz}$), SNR $= 15.5\,\text{dB}$.
  - All 6 split pairs pass the chunk-permutation Log-Spectral Distance test ($p \in [0.07, 0.71]$).
  - Under AR(1) coloured noise ($\rho_1 = 0.88$), 1800 calibration points shrink to $N_{\text{eff}} \approx 117$ effective samples.
- **Conformal Prediction (90% target):**
  - Global test coverage stays near target (TF: **92.8%**, ARX: **90.4%**), but strongly autocorrelated conformity scores cause **clustered local coverage violations**.

See [`sysid_conformal/README.md`](sysid_conformal/README.md) for the full table and [`sysid_conformal/validation/knowledge.md`](sysid_conformal/validation/knowledge.md) for plain-English explanations of the validation algorithms.

## Conformal Ablations (`conformal_ablation/`)
Built on MathWorks' Split Conformal Prediction (CQR) example, testing four variations:
1. **Target miscoverage ($\alpha = 0.10$ vs $0.05$):** compares 90% vs 95% quantile NN intervals.
2. **Calibration split size (`5%`–`90%`):** trade-off between training size, calibration accuracy, and interval width.
3. **Standard NN vs Quantile NN (`fitrnet` vs `fitrqnet`):** constant-width (homoscedastic) vs adaptive-width (heteroscedastic) intervals.
4. **Heavy-tailed noise:** CQR under Student-$t$ ($\text{df}=2$) noise with an oscillating, growing variance envelope.
