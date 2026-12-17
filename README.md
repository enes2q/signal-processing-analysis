# Signal Processing Analysis (MATLAB)

Project for Signals and Systems (EEE202), May 2026. A 4 Hz sine input x(t) is passed through a system with impulse response h(t) = e^(-3t), first in continuous time and then in discrete time.

## What the script does

1. **Continuous convolution:** computes y(t) = x(t) * h(t) numerically and marks the peak (0.067 at about 0.116 s).
2. **Fourier spectrum:** single-sided FFT of x, h and y, with the dominant frequency and the -3 dB point of |H(f)| (about 0.49 Hz, close to the theoretical 3/(2π) ≈ 0.48 Hz).
3. **Sampling and discrete convolution:** samples with Ts = 0.01 s (Fs = 100 Hz, well above the 8 Hz Nyquist rate) and compares y[n]·Ts with y(t).
4. **Discrete Fourier analysis:** FFT of x[n] and y[n], frequency resolution about 0.332 Hz.

The system behaves like a low-pass filter. At 4 Hz the gain is |H(4)| ≈ 0.0395 against a DC gain of 0.333, which is about 88% attenuation, so the output is much smaller than the input.

## Run

Open `signal_analysis.m` in MATLAB and run it. It opens four figure windows. The script also runs in GNU Octave, and the figures in `figures/` were exported from Octave. `test_signal_analysis.m` runs the script and checks the -3 dB point and |H(4)| against the theory.

![Continuous convolution](figures/graph1-3_continuous_convolution.png)
![Spectrum](figures/graph4_spectrum.png)
