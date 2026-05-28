%% Neurophotonics Lab - Assignment 1: NIRS Hemodynamic Analysis
% Author: Eshed Fenster | ID: 315036053
% Date: 01/06/26
clear; clc; close all;

%% Global Settings and Parameters
SDS = 3; % Source-Detector Separation in cm
tissueType = 'adult_head'; % Target tissue type for DPF
plotChannels = [1, 2];    

% Data file names 
file1 = 'FN_031_V2_Postdose2_Nback.mat';
file2 = 'FN_032_V1_Postdose1_Nback.mat';

%% Section 1: Hemodynamic Analysis for File 1 (Task 2)
% Calculate and plot concentration changes for the first two channels of File 1
fprintf('Processing concentrations for File 1: %s...\n', file1);

% Running CalcNIRS for File 1 
[dHbR1, dHbO1, fig1] = CalcNIRS(file1, SDS, tissueType, plotChannels);

if ~isempty(fig1)
    figure(fig1); % Make fig1 the current figure
    set(fig1, 'Name', ['Hemodynamics - ', file1]);
    sgtitle(['Relative Concentration Changes (HbO/HbR): ', file1]); % Title on the plot
end

%% Section 2: Hemodynamic Analysis for File 2 (Task 2)
% Calculate and plot concentration changes for the first two channels of File 2
fprintf('Processing concentrations for File 2: %s...\n', file2);

% Running CalcNIRS for File 2 
[dHbR2, dHbO2, fig2] = CalcNIRS(file2, SDS, tissueType, plotChannels);

if ~isempty(fig2)
    figure(fig2); 
    set(fig2, 'Name', ['Hemodynamics - ', file2]);
    sgtitle(['Relative Concentration Changes (HbO/HbR): ', file2]); % Title on the plot
end

%% Section 3: Heart Rate Extraction and SNR Calculation (Task 3)
% Fourier analysis for the first channel of the first file to extract pulse 
fprintf('Performing FFT Analysis for File 1, Channel 1...\n');

% Load time vector from the file
load(file1, 't'); 
ch1_signal = dHbO1(:, 1); % Selecting oxygenated hemoglobin from the FIRST channel
t_vector = t;

% Remove DC component (mean) to isolate the heartbeat "jitter" spectrum
signal_no_dc = ch1_signal - mean(ch1_signal);

% Perform Fast Fourier Transform (FFT)
L = length(signal_no_dc);
fs = 1 / mean(diff(t_vector)); % Sampling frequency
Y = fft(signal_no_dc);
P2 = abs(Y/L);
P1 = P2(1:floor(L/2)+1);
P1(2:end-1) = 2*P1(2:end-1);
f = fs*(0:(floor(L/2)))/L; % Frequency axis

% Identify heartbeat peak within logical range (0.5Hz to 3Hz) 
heartbeat_range = find(f >= 0.5 & f <= 3);
[signal_strength, peak_idx] = max(P1(heartbeat_range));
heartbeat_freq = f(heartbeat_range(peak_idx));
heartbeat_bpm = heartbeat_freq * 60;

% Calculate Signal-to-Noise Ratio (SNR)
% Noise is defined as average magnitude for frequencies above 2.5Hz
noise_range = find(f > 2.5);
avg_noise = mean(P1(noise_range));
snr_value = signal_strength / avg_noise;

% Display results in the Command Window
fprintf('\n--- FFT Results (File 1, Channel 1) ---\n');
fprintf('Heart Rate: %.2f BPM\n', heartbeat_bpm);
fprintf('SNR: %.2f\n', snr_value);

% Plot the Fourier Transform spectrum
fig3 = figure('Name', ['FFT Analysis - ', file1]);
plot(f, P1, 'LineWidth', 1.2); hold on;
% Mark the heartbeat peak with a red circle
plot(heartbeat_freq, signal_strength, 'ro', 'MarkerSize', 10, 'LineWidth', 2);
title(['Fourier Transform: ', file1, ' (Channel 1)']);
subtitle(['Heart Rate: ', num2str(heartbeat_bpm, '%.1f'), ' BPM | SNR: ', num2str(snr_value, '%.2f')]);
xlabel('Frequency [Hz]'); ylabel('Magnitude');
xlim(); % Focus on relevant frequency range
grid on;

fprintf('\nAll processing sections completed.\n');