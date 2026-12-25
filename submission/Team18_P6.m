% Team 18 | Problem 6 | Remove the 50 Hz hum and check the heartbeat peaks.
TeamNo = 18;
fs = 100000;
t = 0:1 / fs:1 - 1 / fs;
N = numel(t);
f0 = 32;
A = 4;
tau = 1.7e-3;
B = 2;
humHz = 50;
K = 75;

% Use the same odd harmonics through k = 75 as in P5.
k = 1:2:K;
omega = 2 * pi * f0 * k;
ak = 2 * A ./ (1i * pi * k);
H = 1 ./ (1 + 1i * omega * tau);
bk = ak .* H;
y = zeros(size(t));
for m = 1:numel(k)
    y = y + 2 * real(bk(m) * exp(1i * omega(m) * t));
end

% Reuse the team seed so the noise matches P5 sample for sample.
rng(TeamNo);
n = 0.05 * randn(size(t));
r = y + B * cos(2 * pi * humHz * t) + n;

% DC is at index 1. Remove both members of the 50 Hz conjugate pair.
R = fft(r);
humBin = round(humHz * N / fs);
Rclean = R;
Rclean([1 + humBin 1 + N - humBin]) = 0;
cleaned = real(ifft(Rclean));
rmsErrorV = sqrt(mean((cleaned - y).^2));

% Measure the reconstructed samples again to check what survived the filter.
f = (0:N / 2) * fs / N;
afterFFT = fft(cleaned);
cleanAmplitude = abs(afterFFT(1:N / 2 + 1)) / N;
cleanAmplitude(2:end - 1) = 2 * cleanAmplitude(2:end - 1);

% 50 Hz falls between our 32 and 96 Hz peaks. With a 10 Hz heartbeat,
% this filter would remove the fifth harmonic too.
tones = [k(1:3) * f0 humHz];
bins = round(tones * N / fs) + 1;
beforeV = 2 * abs(R(bins)) / N;
afterV = cleanAmplitude(bins);
peakCheck = table(tones', beforeV', afterV', ...
                  'VariableNames', {'Frequency_Hz', 'Before_V', 'After_V'});
disp(peakCheck);
fprintf('RMS error relative to the cable output = %.6f V\n', rmsErrorV);

% The dashed line is the noise-free cable output, before the hum was added.
show = t <= 2 / f0;
ms = 1000 * t(show);
fig = figure('Name', 'P6 | Hum removal', 'NumberTitle', 'off', ...
             'Position', [80 80 1040 730], 'Color', 'w');
if isprop(fig, 'Theme')
    fig.Theme = 'light';
end
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(ms, r(show), 'Color', '#BD4B0B', 'LineWidth', 0.9);
hold on;
plot(ms, cleaned(show), 'Color', '#007F70', 'LineWidth', 1.3);
plot(ms, y(show), '--', 'Color', '#132A4B', 'LineWidth', 1.6);
title(sprintf('50 Hz hum removal (RMS error %.5f V)', rmsErrorV));
legend('Received', 'Cleaned', 'Ideal cable output', ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
xlabel('Time (ms)');
ylabel('Voltage (V)');
xlim([0 2000 / f0]);
ylim([-7 7]);
grid on;
box off;
set(gca, 'FontSize', 11);

% The circles mark the original amplitudes for comparison with the cleaned bins.
nexttile;
band = f <= 20 * f0;
stem(f(band), cleanAmplitude(band), 'Marker', 'none', 'Color', '#007F70', 'LineWidth', 1.7);
hold on;
plot(tones, beforeV, 'o', 'Color', '#BD4B0B', 'MarkerSize', 7, 'LineWidth', 1.6);
text(humHz + 7, beforeV(4), '50 Hz hum', 'Color', '#A23F08', 'FontSize', 11, ...
     'VerticalAlignment', 'bottom');
title('Single-sided amplitude spectrum after cleaning');
legend('Cleaned spectrum', 'Peaks before cleaning', 'Location', 'northeast', 'Box', 'off');
xlabel('Frequency (Hz)');
ylabel('Amplitude (V)');
xlim([0 20 * f0]);
ylim([0 5.6]);
grid on;
box off;
set(gca, 'FontSize', 11);
