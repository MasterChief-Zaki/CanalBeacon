% Team 18 | Problem 4 | Compare the cable output from Fourier series and convolution.
fs = 100000;
t = 0:1 / fs:1 - 1 / fs;
N = numel(t);
f0 = 32;
A = 4;
tau = 1.7e-3;
K = 75;

% Method A. The +k and -k terms are conjugates, so their sum is twice
% the real part of the +k term.
k = 1:2:K;
omega = 2 * pi * f0 * k;
ak = 2 * A ./ (1i * pi * k);
H = 1 ./ (1 + 1i * omega * tau);
bk = ak .* H;
yA = zeros(size(t));
for m = 1:numel(k)
    yA = yA + 2 * real(bk(m) * exp(1i * omega(m) * t));
end

% Method B. Each second holds 32 periods, so [x x] stays periodic.
% The first copy gives the startup transient time to decay.
x = A * sign(sinpi(2 * f0 * (0:N - 1) / fs));
th = 0:1 / fs:10 * tau;
h = exp(-th / tau) / tau;
yConv = conv([x x], h) / fs;
% Keep 1 <= t < 2 s and leave out the convolution tail.
yB = yConv(N + 1:2 * N);

% The finite series smooths the edges. Convolution uses a sampled, finite h(t).
diffPct = 100 * (yA - yB) / A;
maxDiffPct = max(abs(diffPct));
gain = abs(H(1));
phaseDeg = angle(H(1)) * 180 / pi;
inputV = 2 * abs(ak(1));
outputV = 2 * abs(bk(1));
cutoffHz = 1 / (2 * pi * tau);
fprintf('Largest difference = %.4f%% of A\n', maxDiffPct);
fprintf('Gain at %g Hz = %.5f, phase = %.3f degrees\n', f0, gain, phaseDeg);
fprintf('Fundamental = %.5f V in, %.5f V out\n', inputV, outputV);
fprintf('Cable cutoff = %.3f Hz\n', cutoffHz);

% The two outputs nearly overlap, so plot their difference on its own scale.
show = t <= 2 / f0;
ms = 1000 * t(show);
fig = figure('Name', 'P4 | Cable response', 'NumberTitle', 'off', ...
             'Position', [80 80 1040 690], 'Color', 'w');
if isprop(fig, 'Theme')
    fig.Theme = 'light';
end
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile([2 1]);
plot(ms, x(show), '--', 'Color', '#59677A', 'LineWidth', 1.4);
hold on;
plot(ms, yA(show), 'Color', '#2455B2', 'LineWidth', 3);
plot(ms, yB(show), '--', 'Color', '#D56713', 'LineWidth', 1.6);
title('Cable response over two periods');
legend('Input', 'Fourier series (K = 75)', 'Convolution', ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
ylabel('Voltage (V)');
xlabel('Time (ms)');
xlim([0 2000 / f0]);
ylim([-5 5]);
grid on;
box off;
set(gca, 'FontSize', 11);

nexttile;
plot(ms, diffPct(show), 'Color', '#007F70', 'LineWidth', 1.25);
title(sprintf('Fourier series minus convolution (peak difference %.3f%% of A)', maxDiffPct));
ylabel('Difference (% of A)');
xlabel('Time (ms)');
xlim([0 2000 / f0]);
ylim([-1 1] * ceil(maxDiffPct));
grid on;
box off;
set(gca, 'FontSize', 11);
