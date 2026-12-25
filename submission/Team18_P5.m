% Team 18 | Problem 5 | Measure the heartbeat and the 50 Hz hum in the FFT.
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

% Rebuild Method A from P4. The cable attenuates the higher odd harmonics more.
k = 1:2:K;
omega = 2 * pi * f0 * k;
ak = 2 * A ./ (1i * pi * k);
H = 1 ./ (1 + 1i * omega * tau);
bk = ak .* H;
y = zeros(size(t));
for m = 1:numel(k)
    y = y + 2 * real(bk(m) * exp(1i * omega(m) * t));
end

% The hum and noise enter at the receiver, after the cable.
rng(TeamNo);
n = 0.05 * randn(size(t));
r = y + B * cos(2 * pi * humHz * t) + n;

% Double the paired bins. DC and Nyquist have no negative-frequency partners.
R = fft(r);
f = (0:N / 2) * fs / N;
amplitude = abs(R(1:N / 2 + 1)) / N;
amplitude(2:end - 1) = 2 * amplitude(2:end - 1);

% Compare k = 1, 3, 5 with twice the magnitude of bk, and the hum with B.
tones = [k(1:3) * f0 humHz];
bins = round(tones * N / fs) + 1;
measuredV = amplitude(bins);
predictedV = [2 * abs(bk(1:3)) B];
amplitudes = table(tones', measuredV', predictedV', ...
                   'VariableNames', {'Frequency_Hz', 'Measured_V', 'Predicted_V'});
measuredGain = measuredV(1:3) ./ (2 * abs(ak(1:3)));
gains = table(tones(1:3)', measuredGain', abs(H(1:3))', ...
              'VariableNames', {'Frequency_Hz', 'Measured', 'Predicted'});
disp(amplitudes);
disp(gains);

% Plot two periods in time, but use the full second for 1 Hz resolution.
show = t <= 2 / f0;
band = f <= 20 * f0;
fig = figure('Name', 'P5 | Received signal', 'NumberTitle', 'off', ...
             'Position', [80 80 1040 690], 'Color', 'w');
if isprop(fig, 'Theme')
    fig.Theme = 'light';
end
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(1000 * t(show), r(show), 'Color', '#2455B2', 'LineWidth', 1);
title('Received signal with hum and noise');
xlabel('Time (ms)');
ylabel('Voltage (V)');
xlim([0 2000 / f0]);
ylim([-7 7]);
grid on;
box off;
set(gca, 'FontSize', 11);

nexttile;
stem(f(band), amplitude(band), 'Marker', 'none', 'Color', '#2455B2', 'LineWidth', 1.6);
hold on;
stem(humHz, measuredV(4), 'filled', 'Color', '#BD4B0B', 'LineWidth', 2);
text(tones(1:3) + 6, measuredV(1:3), compose('%d Hz', tones(1:3)), ...
     'Color', '#18448A', 'FontSize', 11, 'VerticalAlignment', 'bottom');
text(humHz + 6, measuredV(4), '50 Hz hum', ...
     'Color', '#A23F08', 'FontSize', 11, 'VerticalAlignment', 'bottom');
title('Single-sided amplitude spectrum');
xlabel('Frequency (Hz)');
ylabel('Amplitude (V)');
xlim([0 20 * f0]);
ylim([0 5.6]);
grid on;
box off;
set(gca, 'FontSize', 11);
