% Team 18 | Problem 8 | Undo the cable response over two different bandwidths.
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

% Rebuild the cable output through its last simulated harmonic.
k = 1:2:K;
omega = 2 * pi * f0 * k;
ak = 2 * A ./ (1i * pi * k);
H = 1 ./ (1 + 1i * omega * tau);
bk = ak .* H;
y = zeros(size(t));
for m = 1:numel(k)
    y = y + 2 * real(bk(m) * exp(1i * omega(m) * t));
end

% Start with the same recording as P6.
rng(TeamNo);
n = 0.05 * randn(size(t));
r = y + B * cos(2 * pi * humHz * t) + n;

% Center the FFT so the mask and the inverse use signed frequencies in Hz.
f = (-N / 2:N / 2 - 1) * fs / N;
Rclean = fftshift(fft(r));
Rclean(abs(f) == humHz) = 0;

% The inverse gain grows with frequency, so it also boosts high-frequency noise.
Xfull = Rclean .* (1 + 1i * 2 * pi * f * tau);
% The Nyquist bin has no separate conjugate partner, so it must stay real.
Xfull(1) = real(Xfull(1));
Xlimited = Xfull;
Xlimited(abs(f) > K * f0) = 0;
xLimited = real(ifft(ifftshift(Xlimited)));
xFull = real(ifft(ifftshift(Xfull)));

% Compare both estimates with the original square wave over the full second.
x = A * sign(sinpi(2 * f0 * (0:N - 1) / fs));
bandwidth = [K * f0; fs / 2];
rmsV = [sqrt(mean((xLimited - x).^2)); sqrt(mean((xFull - x).^2))];
errors = table(bandwidth, rmsV, 'VariableNames', {'Bandwidth_Hz', 'RMS_Error_V'});
disp(errors);

% The full-band noise needs a much wider voltage scale.
show = t <= 2 / f0;
ms = 1000 * t(show);
fig = figure('Name', 'P8 | Inverse filter', 'NumberTitle', 'off', ...
             'Position', [80 80 1040 710], 'Color', 'w');
if isprop(fig, 'Theme')
    fig.Theme = 'light';
end
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(ms, xLimited(show), 'Color', '#007F70', 'LineWidth', 1.2);
hold on;
plot(ms, x(show), '--', 'Color', '#132A4B', 'LineWidth', 1.6);
title(sprintf('Inverse filter to %g Hz (RMS error %.4f V)', bandwidth(1), rmsV(1)));
legend('Recovered', 'Original square wave', 'Location', 'northoutside', ...
       'Orientation', 'horizontal', 'Box', 'off');
xlabel('Time (ms)');
ylabel('Voltage (V)');
xlim([0 2000 / f0]);
ylim([-6 6]);
grid on;
box off;
set(gca, 'FontSize', 11);

nexttile;
plot(ms, xFull(show), 'Color', '#D97C43', 'LineWidth', 0.55);
hold on;
plot(ms, x(show), '--', 'Color', '#132A4B', 'LineWidth', 2);
title(sprintf('Inverse filter to %g Hz (RMS error %.4f V)', bandwidth(2), rmsV(2)));
legend('Recovered', 'Original square wave', 'Location', 'northoutside', ...
       'Orientation', 'horizontal', 'Box', 'off');
xlabel('Time (ms)');
ylabel('Voltage (V)');
xlim([0 2000 / f0]);
ylim([-1 1] * 1.1 * max(abs(xFull(show))));
grid on;
box off;
set(gca, 'FontSize', 11);
