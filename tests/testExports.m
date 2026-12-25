function tests = testExports
    tests = functiontests(localfunctions);
end

function testFiguresAndTables(tc)
    import matlab.unittest.fixtures.PathFixture
    import matlab.unittest.fixtures.TemporaryFolderFixture
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(PathFixture(root));
    scratch = tc.applyFixture(TemporaryFolderFixture());
    folder = fullfile(scratch.Folder, 'results');
    seed = rng;
    visibility = get(groot, 'DefaultFigureVisible');
    openFigures = findall(groot, 'Type', 'figure');

    exportResults(folder);
    tc.verifyEqual(rng, seed);
    tc.verifyEqual(get(groot, 'DefaultFigureVisible'), visibility);
    tc.verifyEqual(findall(groot, 'Type', 'figure'), openFigures);

    % Read the exported files back, including the units in each CSV header.
    for p = [2 4 5 6 8]
        info = imfinfo(fullfile(folder, sprintf('Team18_P%d.png', p)));
        tc.verifyGreaterThan(info.Width, 1500);
        tc.verifyGreaterThan(info.Height, 960);
    end
    peaks = readtable(fullfile(folder, 'P2_peaks.csv'));
    tc.verifyEqual(peaks.K, [5; 25; 75]);
    tc.verifyEqual(peaks.Overshoot_pct, 25 * (peaks.Peak_V - 4), 'AbsTol', 1e-10);
    cable = readtable(fullfile(folder, 'P4_cable.csv'));
    tc.verifyEqual(cable.Max_difference_pct, 2.4681, 'AbsTol', 0.0001);
    tc.verifyEqual(cable.Output_V / cable.Input_V, cable.Gain, 'AbsTol', 1e-12);
    tc.verifyEqual([cable.Phase_deg cable.Cutoff_Hz], [-18.8707 93.6206], 'AbsTol', 1e-4);

    % P5 and P6 must start with exactly the same recording.
    tones = readtable(fullfile(folder, 'P5_amplitudes.csv'));
    gains = readtable(fullfile(folder, 'P5_gains.csv'));
    hum = readtable(fullfile(folder, 'P6_peaks.csv'));
    noise = readtable(fullfile(folder, 'P6_rms.csv'));
    tc.verifyEqual(tones.Frequency_Hz, [32; 96; 160; 50]);
    tc.verifyEqual(tones.Measured_V, hum.Before_V, 'AbsTol', 1e-12);
    tc.verifyEqual(gains.Measured, gains.Predicted, 'AbsTol', 0.002);
    tc.verifyEqual(hum.After_V, [hum.Before_V(1:3); 0], 'AbsTol', 1e-12);
    tc.verifyEqual(noise.RMS_Error_V, 0.05, 'AbsTol', 0.001);
    inverse = readtable(fullfile(folder, 'P8_errors.csv'));
    tc.verifyEqual(inverse.Bandwidth_Hz, [2400; 50000]);
    tc.verifyLessThan(inverse.RMS_Error_V(1), 0.5);
    tc.verifyGreaterThan(inverse.RMS_Error_V(2), 14);
end
