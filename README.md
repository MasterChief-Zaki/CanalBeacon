# Canal Beacon

ECE 231 · Team 18 · Fall 2026

Mahmoud Zaki, Ziad Fayed, Ahmed Amir, Mariam Mahmoud, Youssef Habashi, Yehia Galal

Each script in [submission](submission/) runs independently in base MATLAB. The scripts use a 32 Hz square wave at ±4 V, a 1.7 ms cable time constant and a 2 V hum at 50 Hz. Each recording contains 100,000 samples over one second.

| Problem | MATLAB | Figure | Measurements |
| --- | --- | --- | --- |
| 2 · Fourier series | [P2](submission/Team18_P2.m) | [Reconstruction and edge detail](results/Team18_P2.png) | [Overshoot](results/P2_peaks.csv) |
| 4 · Cable response | [P4](submission/Team18_P4.m) | [Fourier series and convolution](results/Team18_P4.png) | [Cable response](results/P4_cable.csv) |
| 5 · Received signal | [P5](submission/Team18_P5.m) | [Waveform and spectrum](results/Team18_P5.png) | [Amplitudes](results/P5_amplitudes.csv) · [Gains](results/P5_gains.csv) |
| 6 · Hum removal | [P6](submission/Team18_P6.m) | [Before and after filtering](results/Team18_P6.png) | [Peaks](results/P6_peaks.csv) · [RMS error](results/P6_rms.csv) |
| 8 · Bonus | [P8](submission/Team18_P8.m) | [Inverse filtering at two bandwidths](results/Team18_P8.png) | [RMS errors](results/P8_errors.csv) |

![Received waveform and spectrum with the 50 Hz hum marked in orange](results/Team18_P5.png)

## Reproduce the results

In MATLAB, open the repository root and run these commands to check the scripts and rebuild the PNG and CSV files. Tested with MATLAB R2026b.

```matlab
assertSuccess(runtests('tests'))
exportResults
```
