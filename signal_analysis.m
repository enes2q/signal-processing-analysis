% Signals and Systems project: continuous- and discrete-time analysis
% Enes Küçükşahin, EEE202 Signals and Systems, May 2026
%
% Parameters come from the assignment formulas:
%   a  = 1 + mod(N, 5) = 3
%   f0 = 2 + mod(N, 7) = 4 Hz
%   T  = 3 + mod(N, 4) = 3 s
% Run the whole file in MATLAB; it opens four figure windows.

%% Part 1A: Continuous-time convolution
a = 3;
f0 = 4;
T = 3;
dt = 0.001;

t_x = 0:dt:T;         
t_h = 0:dt:(5/a);     

x_t = sin(2*pi*f0*t_x); 
h_t = exp(-a*t_h);      

y_t = conv(x_t, h_t) * dt; 
t_y = 0:dt:(t_x(end) + t_h(end));

[peak_val, peak_idx] = max(y_t);
peak_time = t_y(peak_idx);

figure('Name', 'Part 1A: Continuous-Time Convolution', 'NumberTitle', 'off');

subplot(3,1,1);
plot(t_x, x_t, 'b', 'LineWidth', 1.5);
title('Graph 1: x(t) Input Signal');
xlabel('Time t (s)'); ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t_h, h_t, 'r', 'LineWidth', 1.5);
title('Graph 2: h(t) Impulse Response');
xlabel('Time t (s)'); ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_y, y_t, 'Color', [0 0.6 0.2], 'LineWidth', 1.5);
hold on;
plot(peak_time, peak_val, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r'); 
text(peak_time + 0.1, peak_val, sprintf('Peak: (%.3f s, %.3f)', peak_time, peak_val)); 
title('Graph 3: y(t) Output Signal');
xlabel('Time t (s)'); ylabel('Amplitude');
grid on;
hold off;

%% Part 1B: Fourier spectrum analysis
Fs = 1/dt;

L_x = length(x_t);
X_f = fft(x_t);
P2_x = abs(X_f/L_x);
P1_x = P2_x(1:floor(L_x/2)+1);
P1_x(2:end-1) = 2*P1_x(2:end-1);
f_x = Fs*(0:(L_x/2))/L_x;

% h(t) is not periodic, so its spectrum is the gain |H(f)| = |FFT|*dt.
% Zero padding gives a fine frequency grid, needed to find the -3 dB point.
L_h = 2^16;
H_f = fft(h_t, L_h) * dt;
P1_h = abs(H_f(1:L_h/2+1));
f_h = Fs*(0:(L_h/2))/L_h;

L_y = length(y_t);
Y_f = fft(y_t);
P2_y = abs(Y_f/L_y);
P1_y = P2_y(1:floor(L_y/2)+1);
P1_y(2:end-1) = 2*P1_y(2:end-1);
f_y = Fs*(0:(L_y/2))/L_y;

figure('Name', 'Part 1B: Fourier Spectrum Analysis', 'NumberTitle', 'off');
plot(f_x, P1_x, 'b', 'LineWidth', 1.5);
hold on;
plot(f_h, P1_h, 'r', 'LineWidth', 1.5);
plot(f_y, P1_y, 'Color', [0 0.6 0.2], 'LineWidth', 1.5);

[max_Y, idx_max_Y] = max(P1_y);
dom_freq = f_y(idx_max_Y);
plot(dom_freq, max_Y, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'y');

H_max = max(P1_h);
H_3dB = H_max / sqrt(2);
[~, idx_3dB] = min(abs(P1_h - H_3dB));
f_3dB = f_h(idx_3dB);
plot(f_3dB, H_3dB, 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

xlim([0 15]);
title('Graph 4: Single-Sided Magnitude Spectra');
xlabel('Frequency f (Hz)');
ylabel('Magnitude');
legend('|X(f)|', '|H(f)|', '|Y(f)|', 'Dominant Frequency', '-3 dB Point');
grid on;
hold off;

%% Part 2A: Sampling and discrete convolution
Ts = 0.01;
n_x = 0:Ts:T;
n_h = 0:Ts:(5/a);
x_n = sin(2*pi*f0*n_x);
h_n = exp(-a*n_h);

y_n = conv(x_n, h_n);
n_y = 0:Ts:(n_x(end) + n_h(end));

figure('Name', 'Part 2A: Discrete-Time Convolution', 'NumberTitle', 'off');

subplot(3,1,1);
stem(n_x, x_n, 'b', 'filled', 'MarkerSize', 3);
title('Graph 5: x[n] Discrete Input Signal');
xlabel('Time (s)'); ylabel('Amplitude');
grid on;

subplot(3,1,2);
stem(n_h, h_n, 'r', 'filled', 'MarkerSize', 3);
title('Graph 6: h[n] Discrete Impulse Response');
xlabel('Time (s)'); ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_y, y_t, 'Color', [0 0.6 0.2], 'LineWidth', 1.5);
hold on;
stem(n_y, y_n * Ts, 'm', 'filled', 'MarkerSize', 3); 
title('Graph 7: y(t) vs y[n] Comparison');
xlabel('Time (s)'); ylabel('Amplitude');
legend('Continuous y(t)', 'Discrete y[n] * Ts');
grid on;
hold off;

%% Part 2B: Discrete Fourier analysis
Fs_d = 1/Ts;

L_xn = length(x_n);
X_d = fft(x_n);
P2_xn = abs(X_d/L_xn);
P1_xn = P2_xn(1:floor(L_xn/2)+1);
P1_xn(2:end-1) = 2*P1_xn(2:end-1);
f_xn = Fs_d*(0:(L_xn/2))/L_xn;

L_yn = length(y_n);
Y_d = fft(y_n);
P2_yn = abs(Y_d/L_yn);
P1_yn = P2_yn(1:floor(L_yn/2)+1);
P1_yn(2:end-1) = 2*P1_yn(2:end-1);
f_yn = Fs_d*(0:(L_yn/2))/L_yn;

figure('Name', 'Part 2B: Discrete Fourier Analysis', 'NumberTitle', 'off');
plot(f_xn, P1_xn, 'b', 'LineWidth', 1.5);
hold on;
plot(f_yn, P1_yn, 'm', 'LineWidth', 1.5);
xlim([0 15]);
title('Graph 8: Discrete Single-Sided Magnitude Spectra');
xlabel('Frequency f (Hz)');
ylabel('Magnitude');
legend('|X_d(f)|', '|Y_d(f)|');
grid on;
hold off;

