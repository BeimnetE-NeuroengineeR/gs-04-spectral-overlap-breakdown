# gs-04-spectral-overlap-breakdown

## Executive Summary

This project maps where lag-aware, arousal-preserving Global Signal Regression (`Arousal_Preserving_Reg`) succeeds and where it breaks down across a 2D sweep of vascular frequency (`f_vasc` in `0.015..0.085 Hz` against a `0.018 Hz` arousal signal) and maximum parcel transit lag spread (`0.0..3.0 s`) in Julia (`src/spectral_overlap_sweep.jl`) and Python (`scripts/run_gs04_sweep.py`).

The sweep uncovers two distinct failure boundaries:
1. **Low-frequency spectral overlap (`f_vasc <= 0.025 Hz`)**: When vascular oscillations overlap the slow arousal band, the low-frequency arousal basis captures vascular signal too (`true_vasc_r2` rises to `~0.497` at `0.015 Hz`), dropping selectivity to `~0.43`—below `Mean_GSR` and `Lag_Adjusted_GSR`.
2. **Wide transit lag spread (`3.0 s` at `0.085 Hz`)**: Even when frequency separation is high (`0.085 Hz`), a `3.0 s` lag spread increases vascular leakage (`true_vasc_r2 = 0.1469`) and lowers selectivity to `1.83`.

In contrast, at `f_vasc = 0.085 Hz` and `2.0 s` max lag spread, `Arousal_Preserving_Reg` reaches `selectivity = 5.47` (`true_arousal_r2 = 0.3396`, `true_vasc_r2 = 0.0622`), and at `f_vasc = 0.060 Hz` with `2.0 s` lag spread it reaches `selectivity = 18.37` (`true_arousal_r2 = 0.1943`, `true_vasc_r2 = 0.0106`).

## Method & Sweep Design

- **Julia simulation & regression engine (`src/spectral_overlap_sweep.jl`)**: Simulates `T = 240` time points (`TR = 2.0 s`) across `N = 60` parcels with a `0.018 Hz` arousal trajectory, network waves, and lag-shifted vascular waves across 3 seeds (`11, 22, 33`), comparing `Mean_GSR`, `Lag_Adjusted_GSR`, and `Arousal_Preserving_Reg`.
- **Python visualization & analysis (`scripts/run_gs04_sweep.py`)**: Runs the Julia sweep, saves `results/spectral_overlap_grid.csv`, and generates `figures/gs04_breakdown_map.png`.
- **Verification gate (`tests/verify_gs04.py`)**: Checks both high selectivity in the separated regime (`0.085 Hz, 2.0 s`) and sharp breakdown under heavy spectral overlap (`0.015 Hz, 0.0 s`).

## Key Sweep Snapshots

- **Heavy spectral overlap (`f_vasc = 0.015 Hz`, `lag = 0.00 s`)**: `Arousal_Preserving_Reg` has `true_arousal_r2 = 0.2147`, `true_vasc_r2 = 0.4994`, and `selectivity = 0.43`, whereas `Mean_GSR` has `selectivity = 2.40` (`true_arousal_r2 = 0.0053`, `true_vasc_r2 = 0.0024`) and `Lag_Adjusted_GSR` has `selectivity = 2.26`.
- **Moderate overlap (`f_vasc = 0.025 Hz`, `lag = 1.00 s`)**: `Arousal_Preserving_Reg` has `true_arousal_r2 = 0.3412`, `true_vasc_r2 = 0.2451`, and `selectivity = 1.40` (vs. `1.53` for `Mean_GSR` and `1.57` for `Lag_Adjusted_GSR`).
- **Separated regime (`f_vasc = 0.085 Hz`, `lag = 2.00 s`)**: `Arousal_Preserving_Reg` reaches `true_arousal_r2 = 0.3396`, `true_vasc_r2 = 0.0622`, and `selectivity = 5.47` (vs. `0.02` for `Mean_GSR` and `0.20` for `Lag_Adjusted_GSR`).
- **Wide lag spread (`f_vasc = 0.085 Hz`, `lag = 3.00 s`)**: `Arousal_Preserving_Reg` drops to `selectivity = 1.83` (`true_arousal_r2 = 0.2680`, `true_vasc_r2 = 0.1469`).

## Reproducibility

```bash
python3 scripts/run_gs04_sweep.py
python3 tests/verify_gs04.py
```

![gs-04 Breakdown Map](figures/gs04_breakdown_map.png)
