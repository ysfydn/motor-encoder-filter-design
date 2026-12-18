# Motor Encoder Speed Filtering — IIR vs FIR Lowpass Design

Real encoder data from a DC servo motor, a narrow-band disturbance found in its spectrum, and two digital lowpass filters (Butterworth IIR and Hann-window FIR) designed from a specification and compared on the measured signal.

![Raw and filtered speed](figures/f7_compare.png)

## The problem

A 12 V brushed DC motor with a 1:17 worm gearbox is driven by a ±100 % PWM square wave (0.25 Hz, alternating direction). Its speed is not measured directly: an 1800-pulse incremental encoder is sampled at 100 Hz and the speed is obtained by a backward difference of the counts,

```
v[n] = K (c[n-1] - c[n]),   K = 60 / (1800 · 17 · 0.01 s) = 0.196 rpm per count
```

The difference is a highpass (|H| = 2K|sin(ω/2)|), so anything fast in the position becomes noise in the speed, and that speed is what a speed controller would feed back.

## What the data showed

- Sampling: 10 runs × 1050 samples, median interval 10.00 ms, no missing samples (only the first interval of each run is 9.06 ms).
- Clockwise rotation is clean (σ = 0.79 rpm). **Counter-clockwise rotation carries a ripple of σ = 9.4 rpm with a narrow-band peak at 38.7 Hz** — 73 % of the noise power is in 35–42 Hz. It appears in only one direction, so the source is most likely mechanical (worm gear / driver asymmetry); the shaft frequency (~126 Hz) is above Nyquist, so it may be an aliased component.
- Signal band: motor time constant τ ≈ 26 ms (bandwidth ≈ 6 Hz); 99.9 % of the signal power is below 10 Hz.

![Welch PSD](figures/f3_psd.png)

## Specification and designs

| | f (Hz) | ω̂ | gain |
|---|---|---|---|
| Passband edge | 8 | 0.16π | ≥ −1 dB |
| Stopband edge | 30 | 0.60π | ≤ −35 dB (brings the ripple below one encoder count) |

- **IIR:** Butterworth via the bilinear transform with prewarping → N = 3, f_c = 9.9 Hz. Coefficients derived by hand (one second-order + one first-order section) and checked against `butter()`.
- **FIR:** window method; Hann is the cheapest window reaching 35 dB → M = 15 taps (type I, linear phase, delay 7 samples).

## Results (mean of 10 runs)

| Metric | IIR (Butterworth, N = 3) | FIR (Hann, M = 15) |
|---|---|---|
| Noise reduction above 30 Hz | 48.9 dB | 52.3 dB |
| CCW plateau ripple (9.40 rpm raw) | **0.59 rpm** | 1.39 rpm |
| Step delay (50 % point) | **37 ms** | 72 ms |
| 10–90 % rise time (50.5 ms raw) | 54.3 ms | 51.2 ms |
| Multiplications per sample | **7** | 13 (7 with symmetry) |

**Recommendation: the IIR filter.** In a speed loop the delay costs phase margin; the IIR has half the delay, less residual ripple and fewer operations. The FIR's linear phase (step shape preserved) only pays off for offline analysis.

## Repository

```
hw2_motor_filter.m   analysis, both designs, filtering, all figures and results.txt
prepare_data.m       extracts the used experiment from the original spreadsheet
data/                squarewave_motorB.csv (the 10 runs used here)
figures/             generated plots
results.txt          all numbers printed by the script
```

Run `hw2_motor_filter.m` in MATLAB (R2024b, Signal Processing Toolbox). `prepare_data.m` is only needed to regenerate the CSV: download `MotorsData_rev.xlsx` from the dataset page below into `data/raw/`.

## Data

W. dos Reis, G. Couto, O. Morandin Jr., *Permanent Magnet Direct Current Worm Geared Motor Data: Voltage, Current, and Speed*, Mendeley Data, V2, 2021, [doi:10.17632/2rkpsss6fd.2](https://doi.org/10.17632/2rkpsss6fd.2) — licensed CC BY 4.0. Only the `SquareWave-MotorB` sheet (selected columns) is redistributed here.

## Background

Individual design project for an undergraduate Digital Signal Processing course (Control and Automation Engineering). The code and plots were developed with the help of an AI assistant; the hand calculations were checked against MATLAB.
