% RUN_ALL_FRP_VISUALIZATIONS - Script to run all FRP visualization functions
%
% This script generates all FRP visualizations and saves them to the
% FRP_Group_Plots directory.
%
% Usage:
%   1. Load your data:
%      load('path/to/your/all_subjects_results.mat');
%      % or load from EEG structure:
%      % all_subjects_results = ... (your data structure)
%
%   2. Load channel locations:
%      % If you have an EEG structure:
%      chanlocs = EEG.chanlocs;
%      % Or load from a file:
%      % load('path/to/chanlocs.mat');
%
%   3. Run this script:
%      run_all_FRP_visualizations;
%
%   4. Or call with specific data:
%      run_all_FRP_visualizations(all_subjects_results, chanlocs, {'Oz', 'Fz'});
%
% Inputs (optional):
%   all_subjects_results - Struct array with results for each subject.
%                          If not provided, will try to use variable from workspace.
%   chanlocs             - EEGLAB channel location structure.
%                          If not provided, will try to use variable from workspace.
%   channels_of_interest - Cell array with exactly TWO channel names to highlight.
%                          Default: {'Oz', 'Fz'}

function run_all_FRP_visualizations(all_subjects_results, chanlocs, channels_of_interest)

    % --- 1. Input Handling ---
    if nargin < 1 || isempty(all_subjects_results)
        if evalin('caller', 'exist(''all_subjects_results'', ''var'')')
            all_subjects_results = evalin('caller', 'all_subjects_results');
        else
            error('Please provide all_subjects_results or ensure it exists in the workspace.');
        end
    end
    
    if nargin < 2 || isempty(chanlocs)
        if evalin('caller', 'exist(''chanlocs'', ''var'')')
            chanlocs = evalin('caller', 'chanlocs');
        elseif evalin('caller', 'exist(''EEG'', ''var'')')
            EEG = evalin('caller', 'EEG');
            if isfield(EEG, 'chanlocs')
                chanlocs = EEG.chanlocs;
            else
                error('Please provide chanlocs or ensure EEG.chanlocs exists in the workspace.');
            end
        else
            error('Please provide chanlocs or ensure it exists in the workspace.');
        end
    end
    
    if nargin < 3 || isempty(channels_of_interest)
        channels_of_interest = {'Oz', 'Fz'}; % Default channels
    end
    
    % --- 2. Display Information ---
    fprintf('========================================\n');
    fprintf('Running All FRP Visualizations\n');
    fprintf('========================================\n');
    fprintf('Channels of interest: %s and %s\n', channels_of_interest{1}, channels_of_interest{2});
    fprintf('Number of subjects: %d\n', numel(all_subjects_results));
    fprintf('Output directory: FRP_Group_Plots/\n');
    fprintf('========================================\n\n');
    
    % --- 3. Run All Visualization Functions ---
    
    % 3.1. FRP Groups (by spatial regions)
    fprintf('--- Running plot_FRP_groups... ---\n');
    try
        plot_FRP_groups(all_subjects_results, chanlocs);
        fprintf('✓ Completed: plot_FRP_groups\n\n');
    catch ME
        warning('plot_FRP_groups failed: %s', ME.message);
        fprintf('✗ Failed: plot_FRP_groups\n\n');
    end
    
    % 3.2. Control FRPs (Intercept vs MW)
    fprintf('--- Running plot_control_FRPs... ---\n');
    try
        plot_control_FRPs(all_subjects_results, chanlocs, channels_of_interest);
        fprintf('✓ Completed: plot_control_FRPs\n\n');
    catch ME
        warning('plot_control_FRPs failed: %s', ME.message);
        fprintf('✗ Failed: plot_control_FRPs\n\n');
    end
    
    % 3.3. FRP with Components (MW, On-Task, and Difference)
    fprintf('--- Running plot_FRP_with_components... ---\n');
    try
        plot_FRP_with_components(all_subjects_results, chanlocs, channels_of_interest);
        fprintf('✓ Completed: plot_FRP_with_components\n\n');
    catch ME
        warning('plot_FRP_with_components failed: %s', ME.message);
        fprintf('✗ Failed: plot_FRP_with_components\n\n');
    end

    % 3.4. Difference topomaps only (MW - On-Task, Posterior ROI white for N1 & Late)
    fprintf('--- Running plot_FRP_diff_topos... ---\n');
    try
        plot_FRP_diff_topos(all_subjects_results, chanlocs);
        fprintf('✓ Completed: plot_FRP_diff_topos\n\n');
    catch ME
        warning('plot_FRP_diff_topos failed: %s', ME.message);
        fprintf('✗ Failed: plot_FRP_diff_topos\n\n');
    end

    % 3.5. Hero Plot: Posterior ROI overlay (On-Task vs MW, SEM, N1 & Late highlights)
    fprintf('--- Running plot_FRP_posterior... ---\n');
    try
        plot_FRP_posterior(all_subjects_results, chanlocs);
        fprintf('✓ Completed: plot_FRP_posterior\n\n');
    catch ME
        warning('plot_FRP_posterior failed: %s', ME.message);
        fprintf('✗ Failed: plot_FRP_posterior\n\n');
    end

    % 3.6. Hemispheric Asymmetry
    fprintf('--- Running plot_hemispheric_asymmetry... ---\n');
    try
        plot_hemispheric_asymmetry(all_subjects_results, chanlocs);
        fprintf('✓ Completed: plot_hemispheric_asymmetry\n\n');
    catch ME
        warning('plot_hemispheric_asymmetry failed: %s', ME.message);
        fprintf('✗ Failed: plot_hemispheric_asymmetry\n\n');
    end

    % 3.7. Temporal-Parietal Asymmetry
    fprintf('--- Running plot_temporoparietal_asymmetry... ---\n');
    try
        plot_temporoparietal_asymmetry(all_subjects_results, chanlocs);
        fprintf('✓ Completed: plot_temporoparietal_asymmetry\n\n');
    catch ME
        warning('plot_temporoparietal_asymmetry failed: %s', ME.message);
        fprintf('✗ Failed: plot_temporoparietal_asymmetry\n\n');
    end
    
    % --- 4. Summary ---
    fprintf('========================================\n');
    fprintf('All FRP visualizations complete!\n');
    fprintf('Check the FRP_Group_Plots/ directory for saved figures.\n');
    fprintf('========================================\n');
    
end

