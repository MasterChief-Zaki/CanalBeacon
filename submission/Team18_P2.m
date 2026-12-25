% Team 18 | Problem 2 | Rebuild the 32 Hz square wave and measure overshoot.
fs = 100000;
t = 0:1 / fs:1 - 1 / fs;
f0 = 32;
A = 4;
K = [5 25 75];

% sinpi gives exactly zero when a sample lands on a jump.
sample = 0:numel(t) - 1;
x = A * sign(sinpi(2 * f0 * sample / fs));

% Each sine combines the +k and -k terms. DC and the even harmonics vanish.
xK = zeros(numel(K), numel(t));
for row = 1:numel(K)
    for k = 1:2:K(row)
        xK(row, :) = xK(row, :) + 4 * A / (pi * k) * sin(2 * pi * k * f0 * t);
    end
end

% The reference level is A, half the size of the jump.
peakV = max(xK, [], 2);
overshootPct = 100 * (peakV - A) / A;
peakTable = table(K', peakV, overshootPct, ...
                  'VariableNames', {'K', 'Peak_V', 'Overshoot_pct'});
disp(peakTable);

% The second panel shows how the ringing narrows as K grows.
show = t <= 2 / f0;
ms = 1000 * t(show);
fig = figure('Name', 'P2 | Fourier series', 'NumberTitle', 'off', ...
             'Position', [80 80 1040 690], 'Color', 'w');
if isprop(fig, 'Theme')
    fig.Theme = 'light';
end
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for panel = 1:2
    nexttile;
    plot(ms, x(show), '--', 'Color', '#344356', 'LineWidth', 1.6);
    hold on;
    plot(ms, xK(1, show), 'Color', '#BD4B0B', 'LineWidth', 1.5);
    plot(ms, xK(2, show), 'Color', '#2455B2', 'LineWidth', 1.5);
    plot(ms, xK(3, show), 'Color', '#007F70', 'LineWidth', 1.5);
    grid on;
    box off;
    set(gca, 'FontSize', 11);
    xlabel('Time (ms)');
    ylabel('Voltage (V)');
    ylim([-5.5 5.5]);
    yticks([-4 -2 0 2 4]);
    if panel == 1
        title('Square wave and Fourier reconstructions');
        xlim([0 2000 / f0]);
        legend('Ideal', 'K = 5', 'K = 25', 'K = 75', ...
               'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
    else
        title('First falling edge');
        xlim(500 / f0 + [-3 3]);
    end
end
