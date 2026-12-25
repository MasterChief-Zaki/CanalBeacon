function exportResults(folder)
    % Save the Team 18 figures and measurements without changing the submission files.
    root = fileparts(mfilename('fullpath'));
    if nargin == 0
        folder = fullfile(root, 'results');
    end
    if ~isfolder(folder)
        mkdir(folder);
    end

    % The scripts seed the noise and open figures. Restore the caller's settings.
    seed = rng;
    visibility = get(groot, 'DefaultFigureVisible');
    restoreSeed = onCleanup(@() rng(seed));
    restoreFigures = onCleanup(@() set(groot, 'DefaultFigureVisible', visibility));
    set(groot, 'DefaultFigureVisible', 'off');
    for problem = [2 4 5 6 8]
        exportOne(root, folder, problem);
    end
end

function exportOne(root, folder, problem)
    % Run each script in a separate workspace so it cannot use a previous result.
    name = sprintf('Team18_P%d', problem);
    run(fullfile(root, 'submission', [name '.m']));
    closeFigure = onCleanup(@() close(fig));
    exportgraphics(fig, fullfile(folder, [name '.png']), 'Resolution', 300, 'Padding', 42);

    switch problem
        case 2
            writetable(peakTable, fullfile(folder, 'P2_peaks.csv'));
        case 4
            cable = table(f0, gain, phaseDeg, inputV, outputV, cutoffHz, maxDiffPct, ...
                          'VariableNames', {'Frequency_Hz', 'Gain', 'Phase_deg', 'Input_V', ...
                                            'Output_V', 'Cutoff_Hz', 'Max_difference_pct'});
            writetable(cable, fullfile(folder, 'P4_cable.csv'));
        case 5
            writetable(amplitudes, fullfile(folder, 'P5_amplitudes.csv'));
            writetable(gains, fullfile(folder, 'P5_gains.csv'));
        case 6
            writetable(peakCheck, fullfile(folder, 'P6_peaks.csv'));
            residual = table(rmsErrorV, 'VariableNames', {'RMS_Error_V'});
            writetable(residual, fullfile(folder, 'P6_rms.csv'));
        case 8
            writetable(errors, fullfile(folder, 'P8_errors.csv'));
    end
end
