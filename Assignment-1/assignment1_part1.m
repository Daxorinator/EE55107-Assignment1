%% EE5107 Assignment 1 - Impact of Noise on QRS Detection Performance
%% Author: Seán Kelly, s.kelly178@universityofgalway.ie, 21421506
clear; close all; clc;

%% Load data
%% Worth noting that this dataset stores baseline wander in `bw`, which *normally* stands for bandwidth...
load('assignment1_data.mat');  % Variables: ecg, annotations, bw, fs

%% Configuration
sample_pct = 0.5; % Fraction of samples to use from dataset (default: 1.0)
num_samples = length(ecg) * sample_pct;

tolerance_sec = 0.050; % Tolerance when detecting R-peaks (default 50ms)
tolerance_samples = round(tolerance_sec * fs);

% Truncate signals to num_samples
ecg = ecg(1:num_samples);
bw = bw(1:num_samples);
annotations = annotations(annotations <= num_samples);

%% SNR values: 40 (clean), then 0 to -36 in steps of -3
snr_values = [40, 0:-3:-36];
num_snr = length(snr_values);

% Pre-allocate results
TP_results  = zeros(1, num_snr);
FP_results  = zeros(1, num_snr);
FN_results  = zeros(1, num_snr);
DER_results = zeros(1, num_snr);
sensitivity_results  = zeros(1, num_snr);
precision_results  = zeros(1, num_snr);

%% Calculate signal power (average over entire signal)
P_signal = mean(ecg.^2);
P_noise  = mean(bw.^2);

%% Main loop over SNR values
for idx = 1:num_snr
    snr_db = snr_values(idx);
    fprintf('Processing SNR = %d dB ...\n', snr_db);

    % Calculate required noise power for this SNR,
    % Working backwards, this can be done as:
    % `P_noise_scaled = P_signal / 10^(SNR/10)`
    % `SNR = 10*log10(P_signal / P_noise_scaled)`
    % and then the scaling factor for `P_noise_scaled` can be gotten by:

    P_noise_desired = P_signal / (10^(snr_db / 10));
    scale_factor = sqrt(P_noise_desired / P_noise);

    % Create the noisy ECG signal
    ecg_noisy = ecg + scale_factor * bw;

    % Run Pan-Tompkins QRS detection
    [~, qrs_i_raw, ~] = pan_tompkin2(ecg_noisy, fs, 0);

    % Compare detected peaks with annotations.
    detected = qrs_i_raw(:);
    ref = annotations(:);

    % Pair detected beats to their nearest reference annotations
    % These boolean arrays tracks whether a given beat has been paired
    matched_ref = false(size(ref));
    matched_det = false(size(detected));

    for d = 1:length(detected)
        % Find the closest annotation to the detected beat
        diffs = abs(detected(d) - ref);
        [min_diff, min_idx] = min(diffs);
        % Only count as a match if within tolerance AND the annotation has not been matched with a beat already
        if min_diff <= tolerance_samples && ~matched_ref(min_idx)
            matched_det(d) = true;
            matched_ref(min_idx) = true;
        end
    end

    % TP: detected beats that matched an annotation (true positives)
    % FP: detected beats with no matching annotation (false positives)
    % FN: annotations that were never matched with a detection (false negatives)
    % (`~matched_det` inverts the boolean array, so `sum(~matched_det)` counts the unmatched detections)
    TP = sum(matched_det);
    FP = sum(~matched_det);
    FN = sum(~matched_ref);

    % Calculate metrics
    DER = (FP + FN) / (TP + FN) * 100;
    sensitivity = TP / (TP + FN) * 100;
    precision = TP / (TP + FP) * 100;

    % Store results
    TP_results(idx)  = TP;
    FP_results(idx)  = FP;
    FN_results(idx)  = FN;
    DER_results(idx) = DER;
    sensitivity_results(idx)  = sensitivity;
    precision_results(idx)  = precision;

    fprintf('   TP=%d, FP=%d, FN=%d, Sens=%.2f%%, Prec=%.2f%%, DER=%.2f%%\n', TP, FP, FN, sensitivity, precision, DER);
end

%% Display results table
fprintf('\n===== QRS Detection Performance (Baseline Wander) =====\n');
fprintf('%6s %6s %6s %6s %10s %10s %10s\n', ...
    'SNR', 'TP', 'FP', 'FN', 'Sens (%)', 'Prec (%)', 'DER (%)');
fprintf('%s\n', repmat('-', 1, 62));
for idx = 1:num_snr
    fprintf('%6d %6d %6d %6d %10.2f %10.2f %10.2f\n', ...
        snr_values(idx), TP_results(idx), FP_results(idx), FN_results(idx), ...
        sensitivity_results(idx), precision_results(idx), DER_results(idx));
end

%% Plot results (exclude 40 dB clean reference, much easier to read)
snr_plot = snr_values(2:end);
sens_plot = sensitivity_results(2:end);
prec_plot = precision_results(2:end);
der_plot = DER_results(2:end);

figure('Name', 'QRS Detection Performance vs SNR (Baseline Wander)', 'Position', [100 100 900 500]);

subplot(2,1,1);
plot(snr_plot, sens_plot, 'b-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
hold on;
plot(snr_plot, prec_plot, 'r-s', 'LineWidth', 1.5, 'MarkerFaceColor', 'r');
grid on;
xlabel('SNR (dB)');
ylabel('Performance (%)');
title('Sensitivity and Precision vs SNR');
legend('Sensitivity', 'Precision', 'Location', 'northeast');
set(gca, 'XDir', 'reverse');

subplot(2,1,2);
plot(snr_plot, der_plot, 'k-^', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
grid on;
xlabel('SNR (dB)');
ylabel('DER (%)');
title('Detection Error Rate vs SNR');
set(gca, 'XDir', 'reverse');

sgtitle('QRS Detection Performance with Baseline Wander Noise');
