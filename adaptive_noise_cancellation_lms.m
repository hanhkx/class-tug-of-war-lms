function result = adaptive_noise_cancellation_lms(outputDir, showFigure)
% Reproducible LMS experiment on synthetic signals, using base MATLAB.
% Run adaptive_noise_cancellation_lms() to view the plots.
% Run adaptive_noise_cancellation_lms('data', false) to export CSV data.
% This is a new implementation based on the project design.

    if nargin < 1
        outputDir = '';
    end
    if nargin < 2
        showFigure = true;
    end

    seed = 2026;
    sampleRate = 8000;
    time = (0:(2 * sampleRate - 1))' / sampleRate;
    warmup = 0.5;
    filterLength = 16;
    stepSize = 0.015;
    noisePath = [0.85; -0.45; 0.27; 0.14];

    rng(seed, 'twister');
    clean = 0.7 * sin(2 * pi * 180 * time) + 0.3 * sin(2 * pi * 310 * time);
    reference = 0.6 * randn(size(time));
    unrelated = randn(size(time));
    unrelated = unrelated * (norm(reference) / norm(unrelated));
    noise = filter(noisePath, 1, reference);
    noisy = clean + noise;

    [recovered, weights] = cancel_noise(reference, noisy, filterLength, stepSize);
    control = cancel_noise(unrelated, noisy, filterLength, stepSize);
    afterWarmup = time >= warmup;
    signalRatios = [measure_snr(clean, noisy), measure_snr(clean, recovered), measure_snr(clean, control); ...
        measure_snr(clean(afterWarmup), noisy(afterWarmup)), ...
        measure_snr(clean(afterWarmup), recovered(afterWarmup)), ...
        measure_snr(clean(afterWarmup), control(afterWarmup))];

    result = struct('time', time, 'clean', clean, 'noisy', noisy, 'recovered', recovered, ...
        'control', control, 'weights', weights, 'snr', signalRatios, 'seed', seed, ...
        'sampleRate', sampleRate, 'warmup', warmup, 'filterLength', filterLength, 'stepSize', stepSize);

    fprintf('Synthetic LMS experiment | %s\n', version);
    fprintf('Seed %d | Fs %d Hz | L %d | mu %.3f\n', seed, sampleRate, filterLength, stepSize);
    fprintf('SNR columns (dB): without filter | linked reference | independent reference\n');
    fprintf('All samples      %8.2f %8.2f %8.2f\n', signalRatios(1, :));
    fprintf('After %.1f s      %8.2f %8.2f %8.2f\n', warmup, signalRatios(2, :));

    if ~isempty(outputDir)
        if ~exist(outputDir, 'dir')
            mkdir(outputDir);
        end
        write_csv(fullfile(outputDir, 'lms-signals.csv'), ...
            'time_s,clean,noisy,lms_linked,lms_independent', [time, clean, noisy, recovered, control]);
        write_csv(fullfile(outputDir, 'lms-snr.csv'), ...
            'window_start_s,no_filter_db,lms_linked_db,lms_independent_db', [[0; warmup], signalRatios]);
    end

    if showFigure
        figure('Name', 'LMS on synthetic signals', 'Color', 'w');
        showTime = time >= 0.9 & time <= 0.94;
        traces = [clean, noisy, recovered];
        visibleSamples = traces(showTime, :);
        peak = max(abs(visibleSamples(:)));
        names = {'Clean reference', 'Input with added noise', 'Adaptive output with linked reference'};
        for index = 1:3
            subplot(3, 1, index);
            plot(time(showTime) * 1000, traces(showTime, index), 'LineWidth', 1.2);
            ylim([-peak, peak] * 1.1);
            title(names{index});
            xlabel('Time (ms)');
            ylabel('Amplitude');
            grid on;
        end
    end
end

function [estimate, weights] = cancel_noise(reference, noisy, filterLength, stepSize)
    weights = zeros(filterLength, 1);
    history = zeros(filterLength, 1);
    estimate = zeros(size(noisy));
    for index = 1:numel(noisy)
        history = [reference(index); history(1:end-1)];
        predictedNoise = weights' * history;
        estimate(index) = noisy(index) - predictedNoise;
        weights = weights + stepSize * estimate(index) * history;
    end
end

function value = measure_snr(clean, observed)
    value = 10 * log10(sum(clean.^2) / sum((observed - clean).^2));
end

function write_csv(fileName, header, rows)
    stream = fopen(fileName, 'w');
    if stream < 0
        error('Could not open %s', fileName);
    end
    cleanup = onCleanup(@() fclose(stream)); %#ok<NASGU>
    fprintf(stream, '%s\n', header);
    format = [repmat('%.12g,', 1, size(rows, 2) - 1), '%.12g\n'];
    fprintf(stream, format, rows');
end
