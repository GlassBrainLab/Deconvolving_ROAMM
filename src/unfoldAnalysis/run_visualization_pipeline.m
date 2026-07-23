function run_visualization_pipeline(all_subjects_results, chanlocs)
% RUN_VISUALIZATION_PIPELINE - Runs visualization pipeline using visualizationFunctions
%
% This function generates various visualizations from the all_subjects_results
% structure using the functions in the visualizationFunctions folder.
%
% Usage:
%   load('all_subjects_results.mat');
%   % Load chanlocs from any EEG file or use default
%   EEG = pop_loadset('filename', 's10014.set', 'filepath', 'Data/s10014/eeg/unfold_analysis');
%   run_visualization_pipeline(all_subjects_results, EEG.chanlocs);
%
% Inputs:
%   all_subjects_results - Structure array from combine_across_participants
%   chanlocs             - EEGLAB channel locations structure

    if nargin < 2 || isempty(chanlocs)
        warning('Channel locations not provided. Attempting to load from first subject...');
        % Try to load chanlocs from the first subject
        if ~isempty(all_subjects_results)
            try
                % Assume standard path structure
                subj_id = all_subjects_results(1).subject_id;
                eeg_file = fullfile('Data', subj_id, 'eeg', 'unfold_analysis', [subj_id, '_all.set']);
                if exist(eeg_file, 'file')
                    EEG_temp = pop_loadset('filename', [subj_id, '_all.set'], ...
                        'filepath', fullfile('Data', subj_id, 'eeg', 'unfold_analysis'));
                    chanlocs = EEG_temp.chanlocs;
                else
                    error('Could not find EEG file to load chanlocs');
                end
            catch ME
                error('Could not load channel locations: %s', ME.message);
            end
        else
            error('all_subjects_results is empty and chanlocs not provided');
        end
    end
    
    fprintf('========================================================\n');
    fprintf('STARTING VISUALIZATION PIPELINE\n');
    fprintf('========================================================\n');
    fprintf('Number of subjects: %d\n', length(all_subjects_results));
    
    % Add visualizationFunctions to path if needed
    vis_func_path = fileparts(mfilename('fullpath'));
    vis_func_path = fullfile(vis_func_path, '..', 'visualizationFunctions');
    if exist(vis_func_path, 'dir')
        addpath(vis_func_path);
    end
    
    % --- Visualization 1: Alpha Topography Bars ---
    fprintf('\n--- Generating Alpha Topography Bar Plots ---\n');
    try
        plot_alpha_topo_bars(all_subjects_results, chanlocs);
        fprintf('  ✓ Alpha topography bars complete\n');
    catch ME
        warning('Failed to generate alpha topography bars: %s', ME.message);
    end
    
    % --- Visualization 2: Alpha Time Course ---
    fprintf('\n--- Generating Alpha Time Course Plots ---\n');
    try
        plot_alpha_timecourse(all_subjects_results, chanlocs);
        fprintf('  ✓ Alpha time course complete\n');
    catch ME
        warning('Failed to generate alpha time course: %s', ME.message);
    end
    
    % --- Visualization 3: Topography Time Series ---
    fprintf('\n--- Generating Topography Time Series ---\n');
    try
        plot_topo_timeseries(all_subjects_results, chanlocs, 50, true);
        fprintf('  ✓ Topography time series complete\n');
    catch ME
        warning('Failed to generate topography time series: %s', ME.message);
    end
    
    % --- Visualization 4: FRP Groups ---
    fprintf('\n--- Generating FRP Group Plots ---\n');
    try
        plot_FRP_groups(all_subjects_results, chanlocs, true);
        fprintf('  ✓ FRP group plots complete\n');
    catch ME
        warning('Failed to generate FRP group plots: %s', ME.message);
    end
    
    % --- Visualization 5: Control Topography Time Series (if intercept field exists) ---
    fprintf('\n--- Generating Control Topography Time Series ---\n');
    try
        if isfield(all_subjects_results(1), 'intercept')
            plot_control_topo_timeseries(all_subjects_results, chanlocs, 50);
            fprintf('  ✓ Control topography time series complete\n');
        else
            fprintf('  ⊘ Skipping: intercept field not found in results\n');
        end
    catch ME
        warning('Failed to generate control topography time series: %s', ME.message);
    end
    
    % --- Visualization 6: Alpha Topography Bars (Grouped) ---
    fprintf('\n--- Generating Grouped Alpha Topography Bars ---\n');
    try
        if exist('plot_alpha_topo_bars_grouped', 'file')
            plot_alpha_topo_bars_grouped(all_subjects_results, chanlocs);
            fprintf('  ✓ Grouped alpha topography bars complete\n');
        else
            fprintf('  ⊘ Skipping: plot_alpha_topo_bars_grouped not found\n');
        end
    catch ME
        warning('Failed to generate grouped alpha topography bars: %s', ME.message);
    end
    
    % --- Visualization 7: Alpha Time Course (Grouped) ---
    fprintf('\n--- Generating Grouped Alpha Time Course ---\n');
    try
        if exist('plot_alpha_timecourse_grouped', 'file')
            plot_alpha_timecourse_grouped(all_subjects_results, chanlocs);
            fprintf('  ✓ Grouped alpha time course complete\n');
        else
            fprintf('  ⊘ Skipping: plot_alpha_timecourse_grouped not found\n');
        end
    catch ME
        warning('Failed to generate grouped alpha time course: %s', ME.message);
    end
    
    fprintf('\n========================================================\n');
    fprintf('VISUALIZATION PIPELINE COMPLETE\n');
    fprintf('========================================================\n');
end

