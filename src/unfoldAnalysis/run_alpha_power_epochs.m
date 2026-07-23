% RUN_ALPHA_POWER_EPOCHS - Example script to run alpha power analysis using epoched fixations
%
% This script demonstrates how to use the new epoch-based alpha power calculation
% workflow, which:
%   1. Epochs raw EEG data around each fixation start
%   2. Labels epochs as MW or non-MW
%   3. Calculates alpha power for each epoch
%   4. Compares MW vs non-MW conditions
%
% Usage:
%   Edit the data_path variable below and run this script

% --- Configuration ---
% Set path to your Data folder
data_path = '/Users/lincolnlewisesquerre/My Drive/MindlessReadingAnalysis/Data';

% Optional: Customize epoch window (default: [-0.5 0.8] seconds)
% epoch_window = [-0.5 0.8]; % 500ms pre-fixation, 800ms post-fixation

% Optional: Customize alpha band (default: [8 12] Hz)
% alpha_band = [8 12];

% --- Run Analysis ---
fprintf('Starting alpha power analysis using epoched fixations...\n');
fprintf('Data path: %s\n', data_path);

% Calculate alpha power from epoched fixations
all_subjects_results = calculate_alpha_power_epochs(data_path);

% --- Save Results ---
save_path = fullfile(data_path, 'Files', 'alpha_power_epochs_results.mat');
save(save_path, 'all_subjects_results', '-v7.3');
fprintf('Results saved to: %s\n', save_path);

% --- Visualization ---
% Load channel locations from one of the subjects (if available)
% You may need to load an EEG file to get chanlocs
% Example:

% If you have chanlocs, you can visualize:
plot_alpha_topo_bars(all_subjects_results, ans.chanlocs);

fprintf('Analysis complete!\n');

