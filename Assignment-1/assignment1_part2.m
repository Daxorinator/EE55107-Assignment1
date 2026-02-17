%% EE5107 Assignment 1 Part 2 - DC Notch Filter for Baseline Wander Removal
%% Author: Seán Kelly, s.kelly178@universityofgalway.ie, 21421506
clear; close all; clc;

%% Load data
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

%% Pole radius values for the DC notch filter
% H(z) = (1 - z^{-1}) / (1 - r*z^{-1})
% Zero at z=1 (DC) creates the notch, pole at z=r controls the bandwidth
r_values = [0.99, 0.96, 0.93];
num_r = length(r_values);

%% Calculate and display the -3dB cutoff frequencies for each pole radius
fprintf('DC Notch Filter High-Pass Cutoff Frequencies:\n');
fprintf('%-10s %-20s\n', 'r', 'Cutoff Freq (Hz)');
fprintf('%s\n', repmat('-', 1, 30));

cutoff_freqs = zeros(1, num_r);
for k = 1:num_r
    r = r_values(k);
    b_notch = [1, -1];
    a_notch = [1, -r];

    % Compute frequency response
    [H, W] = freqz(b_notch, a_notch, 8192, fs);
    mag = abs(H);

    % Normalise to passband gain (gain at Nyquist)
    passband_gain = mag(end);
    mag_norm = mag / passband_gain;

    % Find -3dB point (where normalised magnitude first reaches 1/sqrt(2))
    idx_3dB = find(mag_norm >= 1/sqrt(2), 1, 'first');
    cutoff_freqs(k) = W(idx_3dB);

    fprintf('r = %.2f    fc = %.4f Hz\n', r, cutoff_freqs(k));
end

%% Calculate signal power
P_signal = mean(ecg.^2);
P_noise  = mean(bw.^2);

%% Pre-allocate results: rows = r values, cols = SNR values
TP_results  = zeros(num_r, num_snr);
FP_results  = zeros(num_r, num_snr);
FN_results  = zeros(num_r, num_snr);
DER_results = zeros(num_r, num_snr);
sensitivity_results = zeros(num_r, num_snr);
precision_results   = zeros(num_r, num_snr);

%% Main loop over pole radius values and SNR values
for k = 1:num_r
    r = r_values(k);
    b_notch = [1, -1];
    a_notch = [1, -r];

    fprintf('\n===== Processing with pole radius r = %.2f (fc = %.4f Hz) =====\n', ...
        r, cutoff_freqs(k));

    for idx = 1:num_snr
        snr_db = snr_values(idx);
        fprintf('  SNR = %d dB ... ', snr_db);

        % Calculate required noise scaling for this SNR
        P_noise_desired = P_signal / (10^(snr_db / 10));
        scale_factor = sqrt(P_noise_desired / P_noise);

        % Create the noisy ECG signal
        ecg_noisy = ecg + scale_factor * bw;

        % Apply DC notch filter to remove baseline wander
        ecg_filtered = filtfilt(b_notch, a_notch, ecg_noisy);

        % Run Pan-Tompkins QRS detection
        [~, qrs_i_raw, ~] = pan_tompkin2(ecg_filtered, fs, 0);

        % Compare detected peaks with annotations
        detected = qrs_i_raw(:);
        ref = annotations(:);

        matched_ref = false(size(ref));
        matched_det = false(size(detected));

        for d = 1:length(detected)
            diffs = abs(detected(d) - ref);
            [min_diff, min_idx] = min(diffs);
            if min_diff <= tolerance_samples && ~matched_ref(min_idx)
                matched_det(d) = true;
                matched_ref(min_idx) = true;
            end
        end

        TP = sum(matched_det);
        FP = sum(~matched_det);
        FN = sum(~matched_ref);

        DER = (FP + FN) / (TP + FN) * 100;
        sensitivity = TP / (TP + FN) * 100;
        if (TP + FP) > 0
            precision = TP / (TP + FP) * 100;
        else
            precision = 0;
        end

        % Store results
        TP_results(k, idx)  = TP;
        FP_results(k, idx)  = FP;
        FN_results(k, idx)  = FN;
        DER_results(k, idx) = DER;
        sensitivity_results(k, idx) = sensitivity;
        precision_results(k, idx)   = precision;

        fprintf('TP=%d, FP=%d, FN=%d, Sens=%.2f%%, Prec=%.2f%%\n', ...
            TP, FP, FN, sensitivity, precision);
    end
end

%% Display results tables
for k = 1:num_r
    fprintf('\n===== QRS Detection Performance (DC Notch Filter, r=%.2f, fc=%.4f Hz) =====\n', ...
        r_values(k), cutoff_freqs(k));
    fprintf('%6s %6s %6s %6s %10s %10s %10s\n', ...
        'SNR', 'TP', 'FP', 'FN', 'Sens (%)', 'Prec (%)', 'DER (%)');
    fprintf('%s\n', repmat('-', 1, 62));
    for idx = 1:num_snr
        fprintf('%6d %6d %6d %6d %10.2f %10.2f %10.2f\n', ...
            snr_values(idx), TP_results(k,idx), FP_results(k,idx), FN_results(k,idx), ...
            sensitivity_results(k,idx), precision_results(k,idx), DER_results(k,idx));
    end
end

%% Plot results (exclude 40 dB clean reference for readability)
snr_plot = snr_values(2:end);
colors  = {'b', 'r', 'g'};
markers = {'o', 's', '^'};

% Figure 1: Sensitivity vs SNR for all three pole radii
figure('Name', 'Sensitivity vs SNR (DC Notch Filter)', 'Position', [100 100 900 500]);
hold on;
for k = 1:num_r
    plot(snr_plot, sensitivity_results(k, 2:end), ...
        [colors{k} '-' markers{k}], 'LineWidth', 1.5, ...
        'MarkerFaceColor', colors{k}, ...
        'DisplayName', sprintf('r = %.2f (f_c = %.2f Hz)', r_values(k), cutoff_freqs(k)));
end
grid on;
xlabel('SNR (dB)');
ylabel('Sensitivity (%)');
title('QRS Detection Sensitivity vs SNR with DC Notch Filter');
legend('Location', 'southwest');
set(gca, 'XDir', 'reverse');
hold off;

% Figure 2: Precision vs SNR for all three pole radii
figure('Name', 'Precision vs SNR (DC Notch Filter)', 'Position', [100 100 900 500]);
hold on;
for k = 1:num_r
    plot(snr_plot, precision_results(k, 2:end), ...
        [colors{k} '-' markers{k}], 'LineWidth', 1.5, ...
        'MarkerFaceColor', colors{k}, ...
        'DisplayName', sprintf('r = %.2f (f_c = %.2f Hz)', r_values(k), cutoff_freqs(k)));
end
grid on;
xlabel('SNR (dB)');
ylabel('Precision (%)');
title('QRS Detection Precision vs SNR with DC Notch Filter');
legend('Location', 'southwest');
set(gca, 'XDir', 'reverse');
hold off;
