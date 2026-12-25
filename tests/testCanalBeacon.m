function tests = testCanalBeacon
tests = functiontests(localfunctions);
end

function setup(tc)
tc.addTeardown(@rng, rng);
tc.addTeardown(@set, groot, 'DefaultFigureVisible', get(groot, 'DefaultFigureVisible'));
tc.addTeardown(@removeNewFigures, findall(groot, 'Type', 'figure'));
set(groot, 'DefaultFigureVisible', 'off');
end

function removeNewFigures(previous)
current = findall(groot, 'Type', 'figure');
delete(setdiff(current, previous));
end

function file = scriptPath(name)
root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root, 'submission', name);
end

function testP2(tc)
run(scriptPath('Team18_P2.m'));
checkGrid(tc, fs, t);
tc.verifyEqual(x, squareReference());
tc.verifyEqual(K, [5 25 75]);
tc.assertSize(xK, [3 100000]);
for row = 1:3
    % Each positive coefficient has a matching negative-frequency partner.
    expected = seriesReference(K(row), 0);
    tc.verifyEqual(xK(row,:), expected, 'AbsTol', 2e-10);
    tc.verifyEqual(peakV(row), max(expected), 'AbsTol', 1e-10);
    tc.verifyEqual(overshootPct(row), 25 * (max(expected) - 4), 'AbsTol', 1e-9);
end
tc.verifyGreaterThan(overshootPct, 17.8);
tc.verifyLessThan(overshootPct, 19.0);
checkPlots(tc, fig, false);
checkTraces(tc, fig, [x; xK]);
end

function testP4(tc)
run(scriptPath('Team18_P4.m'));
checkGrid(tc, fs, t);
tc.verifyEqual(x, squareReference());
tc.verifyEqual(yA, seriesReference(75, 0.0017), 'AbsTol', 1e-10);

% Circular convolution over 32 periods gives the steady state without a warm-up.
weights = zeros(1,100000);
weights(1:1701) = exp(-(0:1700)/170) / 170;
steady = real(ifft(fft(squareReference()) .* fft(weights)));
tc.verifyEqual(h / fs, weights(1:1701), 'AbsTol', 1e-14);
tc.verifyEqual(yB, steady, 'AbsTol', 1e-10);
tc.verifyEqual(maxDiffPct, 25 * max(abs(yA - steady)), 'AbsTol', 1e-9);
tc.verifyGreaterThan(maxDiffPct, 1);
tc.verifyLessThan(maxDiffPct, 5);
tc.verifyEqual(gain, 0.946250886, 'AbsTol', 1e-8);
tc.verifyEqual(phaseDeg, -18.87069905, 'AbsTol', 1e-7);
tc.verifyEqual([inputV outputV], [5.09295818 4.81921619], 'AbsTol', 1e-7);
tc.verifyEqual(cutoffHz, 93.62055476, 'AbsTol', 1e-7);
checkPlots(tc, fig, false);
checkTraces(tc, fig, [x; yA; yB]);
end

function checkGrid(tc, fs, t)
tc.verifyEqual(fs, 100000);
tc.verifyEqual(t, (0:99999) / 100000, 'AbsTol', 2e-15);
end

function x = squareReference()
% Each 3,125-sample period starts at a jump. The falling edge is between samples.
x = repmat([0, 4 * ones(1,1562), -4 * ones(1,1562)], 1, 32);
end

function y = seriesReference(limit, tau)
% Build the reference in FFT bins so the test never sums sinusoids.
N = 100000;
k = 1:2:limit;
f = 32 * k;
bins = zeros(1,N);
bins(1+f) = -8i * N ./ (pi*k) ./ (1 + 2i*pi*f*tau);
bins(1+N-f) = conj(bins(1+f));
y = real(ifft(bins));
end

function checkTraces(tc, fig, signals)
% Compare plotted samples to the actual first two periods of each waveform.
lines = findall(fig, 'Type', 'line');
seen = false(size(signals,1), 1);
for i = 1:numel(lines)
    if numel(lines(i).XData) >= 6250 && lines(i).XData(1) == 0
        tc.verifyEqual(lines(i).XData(1:6250), (0:6249)/100, 'AbsTol', 1e-10);
        seen = seen | all(abs(signals(:,1:6250) - lines(i).YData(1:6250)) < 1e-9, 2);
    end
end
tc.verifyTrue(all(seen), 'Missing or misaligned time trace.');
end

function checkPlots(tc, fig, needsSpectrum)
ax = findall(fig, 'Type', 'axes');
tc.assertNotEmpty(ax);
hasTime = false;
hasSpectrum = false;
for i = 1:numel(ax)
    tc.verifyNotEmpty(ax(i).Title.String);
    tc.verifyTrue(contains(ax(i).YLabel.String, '(V)') || contains(ax(i).YLabel.String, '(% of A)'));
    tc.verifyNotEmpty(ax(i).Children);
    if contains(ax(i).XLabel.String, '(ms)')
        hasTime = hasTime || all(abs(ax(i).XLim - [0 62.5]) < 1e-9);
    elseif contains(ax(i).XLabel.String, '(Hz)')
        tc.verifyEqual(ax(i).XLim, [0 640], 'AbsTol', 1e-9);
        hasSpectrum = true;
    else
        tc.assertFail('A plot is missing its time or frequency units.');
    end
end
tc.verifyTrue(hasTime);
tc.verifyEqual(hasSpectrum, needsSpectrum);
end
