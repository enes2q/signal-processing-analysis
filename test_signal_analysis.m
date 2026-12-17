% Runs the whole analysis and checks the results against the theory.
% h(t) = e^(-at) has |H(f)| = 1/sqrt(a^2 + (2*pi*f)^2), so the -3 dB point is a/(2*pi).
% Run: matlab -batch test_signal_analysis
signal_analysis;

assert(abs(f_3dB - a/(2*pi)) < 0.01, '-3 dB point is %.4f Hz, expected %.4f Hz', f_3dB, a/(2*pi));

H_f0 = interp1(f_h, P1_h, f0);
H_f0_theory = 1/sqrt(a^2 + (2*pi*f0)^2);
assert(abs(H_f0 - H_f0_theory) < 0.001, '|H(f0)| is %.4f, expected %.4f', H_f0, H_f0_theory);

disp('All checks passed.');
