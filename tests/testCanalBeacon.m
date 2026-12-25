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

function testSubmissionFiles(tc)
    problems = [2 4 5 6 8];
    files = dir(scriptPath('*.m'));
    tc.assertEqual(numel(files), numel(problems));
    for i = 1:numel(problems)
        p = problems(i);
        name = sprintf('Team18_P%d.m', p);
        tc.assertEqual(files(i).name, name);
        file = scriptPath(name);
        tc.verifyTrue(startsWith(fileread(file), sprintf('%% Team 18 | Problem %d | ', p)));
        [dependencies, products] = matlab.codetools.requiredFilesAndProducts(file);
        tc.verifyEqual(dependencies, {file});
        tc.verifyEqual({products.Name}, {'MATLAB'});
    end
end

function testP2(tc)
    run(scriptPath('Team18_P2.m'));
    checkGrid(tc, fs, t);
    tc.verifyEqual(x, squareReference());
    tc.verifyEqual(K, [5 25 75]);
    expected = zeros(3, 100000);
    for row = 1:3
        % With tau = 0 the cable gain is 1, so this gives the input series.
        expected(row, :) = seriesReference(K(row), 0);
    end
    expectedPeaks = max(expected, [], 2);
    tc.verifyEqual(xK, expected, 'AbsTol', 2e-10);
    tc.verifyEqual(peakV, expectedPeaks, 'AbsTol', 1e-10);
    tc.verifyEqual(overshootPct, 25 * (expectedPeaks - 4), 'AbsTol', 1e-9);
    tc.verifyGreaterThan(overshootPct, 17.8);
    tc.verifyLessThan(overshootPct, 19.0);
    tc.verifyEqual(peakTable.K, [5; 25; 75]);
    tc.verifyEqual(peakTable.Peak_V, peakV);
    tc.verifyEqual(peakTable.Overshoot_pct, overshootPct);
    checkPlots(tc, fig, false);
    checkPanel(tc, fig, 1, [x; xK], {'Ideal', 'K = 5', 'K = 25', 'K = 75'});
    checkPanel(tc, fig, 2, [x; xK], {}, [12.625 18.625]);
end

function testP4(tc)
    run(scriptPath('Team18_P4.m'));
    checkGrid(tc, fs, t);
    tc.verifyEqual(x, squareReference());
    tc.verifyEqual(yA, seriesReference(75, 0.0017), 'AbsTol', 1e-10);

    % Circular convolution over 32 periods gives the steady state without a warm-up.
    weights = zeros(1, 100000);
    weights(1:1701) = exp(-(0:1700) / 170) / 170;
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
    checkPanel(tc, fig, 1, [x; yA; yB], {'Input', 'Fourier series (K = 75)', 'Convolution'});
    checkPanel(tc, fig, 3, 25 * (yA - steady), {});
end

function testP5(tc)
    rng(71);
    run(scriptPath('Team18_P5.m'));
    checkGrid(tc, fs, t);
    checkRecording(tc, y, r);
    checkPlots(tc, fig, true);
    checkPanel(tc, fig, 1, r, {});
    checkSpectrum(tc, fig, r, amplitude);

    % Project the samples directly onto each tone, independently of the FFT.
    tones = [32; 96; 160; 50];
    measured = 2 * abs(exp(-2i * pi * tones * t) * r.') / numel(t);
    predicted = [4.819216188; 1.185265001; 0.514415864; 2];
    tc.verifyEqual(amplitudes.Frequency_Hz, tones);
    tc.verifyEqual(amplitudes.Measured_V, measured, 'AbsTol', 1e-10);
    tc.verifyEqual(amplitudes.Predicted_V, predicted, 'AbsTol', 1e-8);
    tc.verifyEqual(gains.Frequency_Hz, tones(1:3));
    tc.verifyEqual(gains.Measured, measured(1:3) .* (pi * [1; 3; 5] / 16), 'AbsTol', 1e-10);
    tc.verifyEqual(gains.Predicted, [0.946250886; 0.698178716; 0.505026593], 'AbsTol', 1e-8);
end

function testP6(tc)
    rng(38);
    run(scriptPath('Team18_P6.m'));
    checkGrid(tc, fs, t);
    checkRecording(tc, y, r);

    % Project out both phases of 50 Hz in time, without using a frequency mask.
    basis = [cos(100 * pi * t); sin(100 * pi * t)];
    expected = r - 2 / numel(t) * (r * basis.') * basis;
    tc.verifyTrue(isreal(cleaned));
    tc.verifyEqual(cleaned, expected, 'AbsTol', 1e-10);
    before = fft(r);
    after = fft(cleaned);
    removed = [51 99951];
    kept = setdiff(1:100000, removed);
    tc.verifyLessThan(max(abs(after(removed))), 1e-8);
    tc.verifyEqual(after(kept), before(kept), 'AbsTol', 1e-8);
    tc.verifyEqual(rmsErrorV, norm(expected - y) / sqrt(100000), 'AbsTol', 1e-12);
    tc.verifyEqual(rmsErrorV, 0.05, 'AbsTol', 0.001);
    tc.verifyEqual(peakCheck.Frequency_Hz, [32; 96; 160; 50]);
    tc.verifyEqual(peakCheck.Before_V, abs(before([33 97 161 51]))' / 50000, 'AbsTol', 1e-10);
    tc.verifyEqual(peakCheck.After_V, abs(after([33 97 161 51]))' / 50000, 'AbsTol', 1e-10);
    checkPlots(tc, fig, true);
    checkPanel(tc, fig, 1, [r; cleaned; y], {'Received', 'Cleaned', 'Ideal cable output'});
    checkSpectrum(tc, fig, cleaned, cleanAmplitude);
end

function testP8(tc)
    rng(24);
    run(scriptPath('Team18_P8.m'));
    checkGrid(tc, fs, t);
    checkRecording(tc, y, r);
    tc.verifyEqual(x, squareReference());
    tc.verifyTrue(isreal(xLimited) && isreal(xFull));

    % Below Nyquist, the cable should turn the full-band result back into the
    % cleaned recording. The unpaired Nyquist bin keeps its original real value.
    target = fft(r) / 100000;
    target([51 99951]) = 0;
    full = fft(xFull) / 100000;
    limited = fft(xLimited) / 100000;
    cable = 1 ./ (1 + 2i * pi * (0:49999) * 0.0017);
    tc.verifyEqual(full(1:50000) .* cable, target(1:50000), 'AbsTol', 1e-10);
    tc.verifyEqual(full(50001), target(50001), 'AbsTol', 1e-10);
    % Include 2,400 Hz in the limited result and reject everything above it.
    tc.verifyEqual(limited(1:2401), full(1:2401), 'AbsTol', 1e-10);
    tc.verifyLessThan(max(abs(limited(2402:97600))), 1e-10);
    tc.verifyEqual(errors.Bandwidth_Hz, [2400; 50000]);
    tc.verifyEqual(errors.RMS_Error_V, [norm(xLimited - x); norm(xFull - x)] / sqrt(100000), ...
                   'AbsTol', 1e-10);
    tc.verifyLessThan(errors.RMS_Error_V(1), 0.5);
    tc.verifyGreaterThan(errors.RMS_Error_V(2), 14);
    checkPlots(tc, fig, false);
    checkPanel(tc, fig, 1, [xLimited; x], {'Recovered', 'Original square wave'});
    checkPanel(tc, fig, 2, [xFull; x], {'Recovered', 'Original square wave'});
end

function checkRecording(tc, cable, received)
    time = (0:99999) / 100000;
    rng(18);
    expected = seriesReference(75, 0.0017);
    tc.verifyEqual(cable, expected, 'AbsTol', 1e-10);
    tc.verifyEqual(received, expected + 2 * cos(100 * pi * time) + 0.05 * randn(size(time)), ...
                   'AbsTol', 1e-10);
end

function checkSpectrum(tc, fig, waveform, spectrum)
    % DC and Nyquist each occur once. All other frequencies have two bins.
    twoSided = abs(fft(waveform)) / 100000;
    expected = twoSided(1:50001) + [0 twoSided(end:-1:50002) 0];
    tc.verifyEqual(spectrum, expected, 'AbsTol', 1e-11);
    traces = findall(fig, '-property', 'XData');
    for i = 1:numel(traces)
        if isequal(traces(i).XData(:)', 0:640)
            tc.verifyEqual(traces(i).YData(:)', expected(1:641), 'AbsTol', 1e-11);
            return
        end
    end
    tc.assertFail('The spectrum must show every 1 Hz bin from 0 to 640 Hz.');
end

function checkGrid(tc, fs, t)
    tc.verifyEqual(fs, 100000);
    tc.verifyEqual(t, (0:99999) / 100000, 'AbsTol', 2e-15);
end

function x = squareReference()
    % Each 3,125-sample period starts at a jump. The falling edge is between samples.
    x = repmat([0, 4 * ones(1, 1562), -4 * ones(1, 1562)], 1, 32);
end

function y = seriesReference(limit, tau)
    % An inverse FFT gives a reference independent of the scripts' harmonic loops.
    N = 100000;
    k = 1:2:limit;
    f = 32 * k;
    bins = zeros(1, N);
    bins(1 + f) = -8i * N ./ (pi * k) ./ (1 + 2i * pi * f * tau);
    bins(1 + N - f) = conj(bins(1 + f));
    y = real(ifft(bins));
end

function checkPanel(tc, fig, tile, signals, labels, timeLimits)
    if nargin < 6
        timeLimits = [0 62.5];
    end
    axesList = findall(fig, 'Type', 'axes');
    ax = axesList(arrayfun(@(a) a.Layout.Tile == tile, axesList));
    tc.assertNumElements(ax, 1);
    tc.verifyEqual(ax.XLim, timeLimits, 'AbsTol', 1e-9);
    % MATLAB lists the most recently drawn line first.
    lines = flipud(findall(ax, 'Type', 'line'));
    tc.assertNumElements(lines, size(signals, 1));
    for i = 1:numel(lines)
        tc.verifyEqual(lines(i).XData, (0:6250) / 100, 'AbsTol', 1e-10);
        tc.verifyEqual(lines(i).YData, signals(i, 1:6251), 'AbsTol', 1e-9);
        if ~isempty(labels)
            tc.verifyEqual(lines(i).DisplayName, labels{i});
        end
        % Leave enough space to distinguish a peak from the plot border.
        margin = 0.02 * diff(ax.YLim);
        tc.verifyGreaterThan(min(lines(i).YData), ax.YLim(1) + margin);
        tc.verifyLessThan(max(lines(i).YData), ax.YLim(2) - margin);
    end
end

function checkPlots(tc, fig, needsSpectrum)
    ax = findall(fig, 'Type', 'axes');
    tc.assertNotEmpty(ax);
    hasTime = false;
    hasSpectrum = false;
    for i = 1:numel(ax)
        tc.verifyNotEmpty(ax(i).Title.String);
        tc.verifyTrue(contains(ax(i).YLabel.String, {'(V)', '(% of A)'}));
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
